"""Simulate hDeltaB, hDeltaC and hDeltaJ from their real wiring.

    python pipeline/simulate.py            # run the experiments, no token
    python pipeline/simulate.py --plot     # also draw media/simulation.png

PFN rates are prescribed: a compass bump times a gain set by movement (PFNd,
PFNv) or airflow (PFNa). Everything after that uses FlyWire synapse counts:

    x[arbor] = sum over inputs (synapses * rate) / the cell's total input
    drive    = 2 * (axon_weight * x[axon] + (1 - axon_weight) * x[dendrite])
    tau dr/dt = -r + tanh(gain * drive / (1 + inhibition * inhibitory share * mean rate))

What is assumed rather than measured from the wiring:
  - PFN tuning (PREFERRED), from Lu et al. 2022, Lyu et al. 2022 and Currier
    et al. 2020, and the cosine shape of both bump and gain.
  - gain, axon_weight, inhibition and tau. See the sweep in the output.
  - Inhibition is one shared pool. Tangential cells are not simulated.
  - PFN-to-PFN connections are ignored, because PFN rates are prescribed.

Angles are in degrees. Egocentric: 0 = ahead, positive = the fly's right.
Compass angles share the arbitrary zero of cx_phases.csv. Their direction is
fixed by the assumption that a left/right pair shifts the bump the same way as
its tuning; that also makes positive phase a turn to the right.
"""
import argparse
import json
import os
from dataclasses import dataclass, replace

import numpy as np
import pandas as pd

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
DATA = os.path.join(ROOT, "data")
PFN = ["PFNa", "PFNd", "PFNv"]
HDELTA = ["hDeltaB", "hDeltaC", "hDeltaJ"]
ARBORS = ["dendrite", "axon"]
# Preferred direction of right-side cells; left-side cells mirror it. PFNd and
# PFNa prefer their own side in front, PFNv the opposite side behind.
PREFERRED = {"PFNa": 45.0, "PFNd": 31.0, "PFNv": -135.0}


@dataclass(frozen=True)
class Params:
    gain: float = 3.0
    axon_weight: float = 0.5     # 0 = dendrite only, 1 = axon only
    inhibition: float = 5.0
    tau: float = 0.05            # s
    dt: float = 0.005            # s


@dataclass(frozen=True)
class Stimulus:
    """What the fly senses. Speeds run from 0 to 1, where 1 saturates tuning."""
    heading: float = 0.0
    travel: float = 0.0          # egocentric direction of travel
    travel_speed: float = 0.0
    airflow: float = 0.0         # egocentric direction the air comes FROM
    airflow_speed: float = 0.0

    @classmethod
    def from_world(cls, heading, fly_dir=0.0, fly_speed=0.0, wind_to=0.0, wind_speed=0.0):
        """From compass directions. Felt airflow includes the fly's own motion."""
        fly = fly_speed * np.exp(1j * np.radians(fly_dir))
        source = fly - wind_speed * np.exp(1j * np.radians(wind_to))
        ego = lambda z: float(wrap(np.degrees(np.angle(z)) - heading)) if abs(z) > 1e-9 else 0.0
        return cls(heading, ego(fly), min(abs(fly), 1.0), ego(source), min(abs(source), 1.0))


def wrap(deg):
    """To [-180, 180)."""
    return (np.asarray(deg) + 180.0) % 360.0 - 180.0


def fit_columns(x, phase, weight, group):
    """Fit phase = centre + shift[group] - 360 * x / width, weighted by synapses.

    x is FB position (nm), phase the PFN compass phase and group its type and
    side. Shifts are read as left/right pairs about a shared centre.
    """
    groups = np.unique(group)

    def at(width):
        z = weight * np.exp(1j * (np.radians(phase) + 2 * np.pi * x / width))
        sums = np.array([z[group == g].sum() for g in groups])
        return abs(sums).sum() / weight.sum(), np.degrees(np.angle(sums))
    widths = np.arange(60e3, 140e3, 250.0)
    best = max(widths, key=lambda w: at(w)[0])
    quality, shifts = at(best)
    centre = float(np.degrees(np.angle(np.exp(1j * np.radians(shifts)).sum())))
    return {"width_nm": float(best), "centre_deg": centre, "fit": float(quality),
            "shift_deg": {g: round(float(wrap(s - centre)), 1) for g, s in zip(groups, shifts)}}


class Model:
    def __init__(self, folder=DATA, params=Params()):
        neurons = pd.read_csv(os.path.join(folder, "cx_neurons.csv")).set_index("root_id")
        phases = pd.read_csv(os.path.join(folder, "cx_phases.csv")).set_index("root_id")
        arbors = pd.read_csv(os.path.join(folder, "hdelta_arbors.csv")).set_index("root_id")
        edges = pd.read_csv(os.path.join(folder, "hdelta_edges.csv.gz"), keep_default_na=False)
        self.params = params

        pfn = phases[phases["type"].isin(PFN) & phases["phase_deg"].notna()]
        hd = neurons[neurons["type"].isin(HDELTA)].sort_values("type", kind="stable")
        self.pfn_type, self.pfn_phase = pfn["type"].to_numpy(), pfn["phase_deg"].to_numpy()
        self.pfn_right = (pfn["side"] == "right").to_numpy()
        self.hd_ids, self.hd_type = hd.index, hd["type"].to_numpy()

        into = edges[edges["post"].isin(hd.index)]
        total = hd["syn_in_total"].to_numpy(float)
        self.total = total

        def counts(source, arbor):
            e = into[into["pre"].isin(source) & (into["post_arbor"] == arbor)]
            m = np.zeros((len(hd), len(source)))
            np.add.at(m, (hd.index.get_indexer(e["post"]), source.get_indexer(e["pre"])), e["weight"])
            return m
        # [arbor, target, source] synapse counts. All these sources are cholinergic.
        self.C_pfn = np.stack([counts(pfn.index, a) for a in ARBORS])
        self.C_hd = np.stack([counts(hd.index, a) for a in ARBORS])
        signs = neurons["sign"]
        if not (signs.loc[pfn.index].eq(1).all() and signs.loc[hd.index].eq(1).all()):
            raise ValueError("PFN and hDelta cells are expected to be excitatory")
        inhibitory = into[into["pre"].map(signs) == -1].groupby("post")["weight"].sum()
        self.inhibitory_share = inhibitory.reindex(hd.index).fillna(0).to_numpy() / total

        # Where each hDelta cell's output sits, as a compass phase.
        e = into[into["pre"].isin(pfn.index)]
        x = np.where(e["post_arbor"] == "axon", arbors["axon_x_nm"].reindex(e["post"]),
                     arbors["dendrite_x_nm"].reindex(e["post"])).astype(float)
        src = pfn.reindex(e["pre"])
        self.columns = fit_columns(x, src["phase_deg"].to_numpy(), e["weight"].to_numpy(float),
                                   (src["type"] + "_" + src["side"]).to_numpy())
        axon_x = arbors["axon_x_nm"].reindex(hd.index).to_numpy(float)
        self.hd_phase = (self.columns["centre_deg"] - 360 * axon_x / self.columns["width_nm"]) % 360

    def pfn_rates(self, stim, silence=()):
        bump = 0.5 * (1 + np.cos(np.radians(self.pfn_phase - stim.heading)))
        pref = np.array([PREFERRED[t] for t in self.pfn_type]) * np.where(self.pfn_right, 1, -1)
        air = self.pfn_type == "PFNa"
        direction = np.where(air, stim.airflow, stim.travel)
        speed = np.where(air, stim.airflow_speed, stim.travel_speed)
        rate = bump * 0.5 * (1 + speed * np.cos(np.radians(direction - pref)))
        rate[np.isin(self.pfn_type, list(silence))] = 0.0
        return rate

    def target(self, r, pfn, params):
        x = (self.C_pfn @ pfn + self.C_hd @ r) / self.total
        drive = 2 * ((1 - params.axon_weight) * x[0] + params.axon_weight * x[1])
        return np.tanh(params.gain * drive / (1 + params.inhibition * self.inhibitory_share * r.mean()))

    def run(self, stimuli, params=None, silence=(), r0=None):
        """Rates over time for one stimulus per time step: (hDelta, PFN)."""
        p = params or self.params
        r = np.zeros(len(self.hd_ids)) if r0 is None else r0
        out, inputs = [], []
        for stim in stimuli:
            pfn = self.pfn_rates(stim, silence)
            r = r + p.dt / p.tau * (self.target(r, pfn, p) - r)
            out.append(r)
            inputs.append(pfn)
        return np.array(out), np.array(inputs)

    def steady(self, stim, params=None, silence=(), tol=1e-10, max_steps=5000):
        """Settled rates under a constant stimulus: (hDelta, PFN)."""
        p = params or self.params
        pfn, r = self.pfn_rates(stim, silence), np.zeros(len(self.hd_ids))
        for _ in range(max_steps):
            new = r + p.dt / p.tau * (self.target(r, pfn, p) - r)
            if np.max(abs(new - r)) < tol:
                return new, pfn
            r = new
        raise RuntimeError("the network did not settle")

    def bump(self, r, cell_type):
        """Population vector: (phase in degrees, amplitude, mean rate)."""
        k = self.hd_type == cell_type
        z = vector_of(self, r, cell_type)
        return float(np.degrees(np.angle(z)) % 360), float(abs(z)), float(r[k].mean())

    def flow(self, r, pfn):
        """Synapses * presynaptic rate, summed by source type, target and arbor."""
        rows = []
        for a, arbor in enumerate(ARBORS):
            for post in HDELTA:
                k = self.hd_type == post
                for types, rate, counts in ((self.pfn_type, pfn, self.C_pfn), (self.hd_type, r, self.C_hd)):
                    carried = counts[a][k] * rate
                    for pre in np.unique(types):
                        rows.append((pre, post, arbor, float(carried[:, types == pre].sum())))
        return pd.DataFrame(rows, columns=["pre", "post", "post_arbor", "flow"])

    def shuffled(self, rng):
        """Copy with PFN identities permuted within each type: same counts, no map."""
        other = object.__new__(Model)
        other.__dict__.update(self.__dict__)
        order = np.arange(len(self.pfn_type))
        for t in PFN:
            k = np.flatnonzero(self.pfn_type == t)
            order[k] = rng.permutation(k)
        other.C_pfn = self.C_pfn[:, :, order]
        return other


def vector_of(model, r, cell_type):
    k = model.hd_type == cell_type
    return (r[k] * np.exp(1j * np.radians(model.hd_phase[k]))).mean()


def tracking_error(model, params=None, cell_type="hDeltaB", n=24, kind="travel", silence=()):
    """Mean absolute error, over n directions and 4 headings, between the bump and
    the true compass direction of travel (or of the airflow source). 90 is chance.

    "bump" uses the bump itself. "change" uses its change from standing still in
    still air at the same heading, which removes the uneven resting bump.
    """
    bump, change = [], []
    for heading in (0, 90, 180, 270):
        rest = vector_of(model, model.steady(Stimulus(heading), params, silence)[0], cell_type)
        for d in np.arange(n) * 360 / n:
            stim = Stimulus(heading, **{kind: d, f"{kind}_speed": 1.0})
            z = vector_of(model, model.steady(stim, params, silence)[0], cell_type)
            for store, v in ((bump, z), (change, z - rest)):
                store.append(abs(wrap(np.degrees(np.angle(v)) - heading - d)))
    return {"bump": round(float(np.mean(bump)), 1), "change": round(float(np.mean(change)), 1)}


CONDITIONS = {
    "still": {},
    "airflow": {"airflow_speed": 1.0},
    "motion": {"travel_speed": 1.0},
    "both": {"airflow_speed": 1.0, "travel_speed": 1.0},
}


def direction_sweep(model, n=24):
    """Bumps and flows for each condition, against direction. Heading is 0. In
    'both', air comes from the direction of travel, as in flight through still air."""
    bumps, flows = [], []
    for name, speeds in CONDITIONS.items():
        for d in np.arange(n) * 360 / n:
            r, pfn = model.steady(Stimulus(0.0, travel=d, airflow=d, **speeds))
            for t in HDELTA:
                phase, amp, mean = model.bump(r, t)
                bumps.append((name, d, t, phase, amp, mean))
            flows.append(model.flow(r, pfn).assign(condition=name, direction=d))
    return (pd.DataFrame(bumps, columns=["condition", "direction", "type", "bump_deg", "amplitude", "mean_rate"]),
            pd.concat(flows, ignore_index=True))


def interaction(model, n=12):
    """Largest departure from adding separate effects, over all n*n pairs of airflow
    and travel direction, relative to the largest combined effect, per type."""
    dirs = np.arange(n) * 360 / n
    rest = model.steady(Stimulus())[0]
    air = [model.steady(Stimulus(airflow=a, airflow_speed=1))[0] - rest for a in dirs]
    move = [model.steady(Stimulus(travel=t, travel_speed=1))[0] - rest for t in dirs]
    out = {}
    both = np.array([[model.steady(Stimulus(airflow=a, airflow_speed=1, travel=t, travel_speed=1))[0] - rest
                      for t in dirs] for a in dirs])
    added = np.array(air)[:, None] + np.array(move)[None]
    for t in HDELTA:
        k = model.hd_type == t
        out[t] = {"airflow_effect": round(float(abs(np.array(air)[:, k]).max()), 4),
                  "motion_effect": round(float(abs(np.array(move)[:, k]).max()), 4),
                  "interaction": round(float(abs((both - added)[..., k]).max()), 4)}
    return out


def experiments(model):
    rng = np.random.default_rng(0)
    p = model.params
    summary = {
        "params": p.__dict__, "columns": model.columns,
        "cells": {t: int((model.hd_type == t).sum()) for t in HDELTA},
        "pfn_share_of_input": {t: {s: round(float(
            model.C_pfn[:, model.hd_type == t][:, :, model.pfn_type == s].sum()
            / model.total[model.hd_type == t].sum()), 4) for s in PFN} for t in HDELTA},
        "travel_error_deg": {t: tracking_error(model, cell_type=t) for t in HDELTA},
        "airflow_error_deg": {t: tracking_error(model, cell_type=t, kind="airflow") for t in HDELTA},
        "travel_error_silenced_deg": {s: tracking_error(model, silence=(s,)) for s in PFN},
        "travel_error_shuffled_deg": [tracking_error(model.shuffled(rng), n=12) for _ in range(20)],
        "travel_error_sweep_deg": [
            {"axon_weight": w, "gain": g, "inhibition": i,
             **tracking_error(model, replace(p, axon_weight=w, gain=g, inhibition=i), n=12)}
            for w in (0.0, 0.25, 0.4, 0.5, 0.6, 0.75, 1.0) for g in (1.0, 3.0, 10.0) for i in (0.0, 5.0)],
        "interaction": interaction(model),
    }
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--data", default=DATA, help="folder with the input files, also used for output")
    parser.add_argument("--plot", action="store_true", help="draw media/simulation.png (needs matplotlib)")
    args = parser.parse_args()
    model = Model(args.data)
    summary = experiments(model)
    bumps, flows = direction_sweep(model)
    bumps.round(4).to_csv(os.path.join(args.data, "sim_bumps.csv"), index=False)
    flows.round(2).to_csv(os.path.join(args.data, "sim_flows.csv"), index=False)
    with open(os.path.join(args.data, "sim_summary.json"), "w") as fh:
        json.dump(summary, fh, indent=1)
    print(json.dumps(summary))
    if args.plot:
        from plot_simulation import draw
        print("wrote", draw(bumps, flows, summary, os.path.join(ROOT, "media", "simulation.png")))


if __name__ == "__main__":
    main()
