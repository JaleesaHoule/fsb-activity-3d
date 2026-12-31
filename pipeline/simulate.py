"""Simulate the fan-shaped body's columnar and tangential cells from their wiring.

    python pipeline/simulate.py            # run the experiments, no token
    python pipeline/simulate.py --plot     # also draw media/simulation.png

About 1,870 cells are simulated: hDelta, vDelta, FC, FS, FR, PFL, PFR, PFG and the
FB tangential cells. PFN and compass cells are inputs with prescribed rates.
Everything else follows signed FlyWire synapse counts:

    x = sum over inputs (sign * synapses * rate) / the cell's total input
    tau dr/dt = -r + tanh(gain * max(0, x + bias))

hDelta cells have two arbors. Inputs to the axon count 2 * axon_weight and those
to the dendrite 2 * (1 - axon_weight), so 0.5 treats every synapse alike.

What is assumed rather than measured from the wiring:
  - Input tuning, from recordings. Movement (PFNd, PFNv): Lu et al. 2022, preferred
    directions of 31 and 137 degrees and a gain of 1 + 5 * max(0, velocity along
    the preferred direction). Airflow (PFNa): Currier et al. 2020, about 45 degrees
    to the cell's own side, with inhibition from the other side.
  - PFNm and PFNp follow the compass only. Their sensory input is not modelled.
  - gain, bias and tau. bias stands for all input from outside the model.
  - Cells with no known fast transmitter (PFL2, PFR, PFG, a few others) receive
    input but send none.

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
import scipy.sparse as sp

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
DATA = os.path.join(ROOT, "data")
PFN = ["PFNa", "PFNd", "PFNv"]                # tuned to movement or airflow
HDELTA = ["hDeltaB", "hDeltaC", "hDeltaJ"]    # reported in detail
# Preferred direction of right-side cells; left-side cells mirror it. PFNd and
# PFNa prefer their own side in front, PFNv the opposite side behind.
PREFERRED = {"PFNa": 45.0, "PFNd": 31.0, "PFNv": -137.0}
REST = 1 / 6                                  # PFN gain at rest, relative to peak


@dataclass(frozen=True)
class Params:
    gain: float = 2.0
    bias: float = 0.05           # assumed; see travel_sweep in the output
    axon_weight: float = 0.5     # 0 = dendrite only, 1 = axon only
    tau: float = 0.05            # s
    dt: float = 0.01             # s


@dataclass(frozen=True)
class Stimulus:
    """What the fly senses. Speeds run from 0 to 1, where 1 gives the peak response."""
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
            "shift_deg": {str(g): round(float(wrap(s - centre)), 1) for g, s in zip(groups, shifts)}}


class Model:
    def __init__(self, folder=DATA, params=Params()):
        read = lambda name, **k: pd.read_csv(os.path.join(folder, name), **k)
        neurons = read("cx_neurons.csv").set_index("root_id")
        neurons["type"] = neurons["type"].fillna("")
        phases = read("cx_phases.csv").set_index("root_id")["phase_deg"].dropna()
        arbors = read("hdelta_arbors.csv").set_index("root_id")
        edges, split = read("cx_edges.csv.gz"), read("hdelta_edges.csv.gz", keep_default_na=False)
        self.params = params

        is_pfn = neurons["type"].str.startswith("PFN")
        compass = neurons["group"].isin(["compass", "bridge_local"]) & neurons.index.isin(phases.index)
        cells = neurons[neurons["group"].isin(["columnar", "fb_tangential"]) & ~is_pfn]
        inputs = neurons[is_pfn | compass]
        self.ids, self.type, self.group = cells.index, cells["type"].to_numpy(), cells["group"].to_numpy()
        self.total = cells["syn_in_total"].to_numpy(float)
        self.in_ids, self.in_type = inputs.index, inputs["type"].to_numpy()
        self.in_right = (inputs["side"] == "right").to_numpy()
        self.in_phase = phases.reindex(inputs.index).to_numpy()
        if not neurons.loc[is_pfn, "sign"].eq(1).all():
            raise ValueError("PFN cells are expected to be excitatory")

        # Edges onto simulated cells, with hDelta targets split by arbor. Sources are
        # numbered with simulated cells first, then inputs.
        sources = self.ids.append(self.in_ids)
        whole = edges[edges["post"].isin(self.ids) & ~edges["post"].isin(arbors.index)].assign(post_arbor="")
        both = pd.concat([whole, split[split["post"].isin(arbors.index)]], ignore_index=True)
        both = both[both["pre"].isin(sources)]
        table = pd.DataFrame({
            "post": self.ids.get_indexer(both["post"]), "pre": sources.get_indexer(both["pre"]),
            "axon": both["post_arbor"].eq("axon"), "split": both["post_arbor"].ne(""),
            "weight": both["weight"] * both["pre"].map(neurons["sign"])})
        self.edges = (table[table["weight"] != 0].groupby(["post", "pre", "axon", "split"], as_index=False)
                      ["weight"].sum().sort_values(["post", "pre", "axon"], ignore_index=True))
        self._cache = {}

        # Where each hDelta cell's output sits, as a compass phase.
        e = split[split["post"].isin(arbors.index) & split["pre"].isin(phases.index)]
        e = e[e["pre"].map(neurons["type"]).isin(PFN) & e["post"].map(neurons["type"]).isin(HDELTA)]
        x = np.where(e["post_arbor"] == "axon", arbors["axon_x_nm"].reindex(e["post"]),
                     arbors["dendrite_x_nm"].reindex(e["post"])).astype(float)
        src = neurons.loc[e["pre"]]
        self.columns = fit_columns(x, phases.loc[e["pre"]].to_numpy(), e["weight"].to_numpy(float),
                                   (src["type"] + "_" + src["side"]).to_numpy())
        axon_x = arbors["axon_x_nm"].reindex(self.ids).to_numpy(float)
        self.phase = (self.columns["centre_deg"] - 360 * axon_x / self.columns["width_nm"]) % 360

    def matrix(self, axon_weight):
        """Signed weights / total input: (from simulated cells, from inputs)."""
        if axon_weight not in self._cache:
            e = self.edges
            scale = np.where(e["split"], np.where(e["axon"], 2 * axon_weight, 2 * (1 - axon_weight)), 1.0)
            m = sp.csr_matrix((e["weight"] * scale / self.total[e["post"]], (e["post"], e["pre"])),
                              shape=(len(self.ids), len(self.ids) + len(self.in_ids)))
            self._cache[axon_weight] = m[:, :len(self.ids)], m[:, len(self.ids):]
        return self._cache[axon_weight]

    def input_rates(self, stim, silence=()):
        phase, t = self.in_phase, self.in_type
        bump = 0.5 * (1 + np.cos(np.radians(np.nan_to_num(phase) - stim.heading)))
        bump[np.isnan(phase)] = 0.5                      # position unknown: average rate
        pref = np.array([PREFERRED.get(x, 0.0) for x in t]) * np.where(self.in_right, 1, -1)
        move = stim.travel_speed * np.cos(np.radians(stim.travel - pref))
        air = stim.airflow_speed * np.cos(np.radians(stim.airflow - pref))
        gain = np.select([np.isin(t, ["PFNd", "PFNv"]), t == "PFNa", np.isin(t, ["PFNm", "PFNp"])],
                         [REST + (1 - REST) * np.maximum(0, move), 0.5 * (1 + air), REST], 1.0)
        rate = bump * gain
        rate[np.isin(t, list(silence))] = 0.0
        return rate

    def steady(self, stimuli, params=None, silence=(), tol=1e-8, max_steps=5000):
        """Settled (cell rates, input rates). A list of stimuli gives one column each.

        silence takes cell types, or the group "fb_tangential"."""
        p = params or self.params
        single = isinstance(stimuli, Stimulus)
        inp = np.stack([self.input_rates(s, silence) for s in ([stimuli] if single else stimuli)], axis=1)
        rec, ff = self.matrix(p.axon_weight)
        keep = ~(np.isin(self.type, list(silence)) | np.isin(self.group, list(silence)))
        drive, r = ff @ inp + p.bias, np.zeros((len(self.ids), inp.shape[1]))
        for _ in range(max_steps):
            step = p.dt / p.tau * (np.tanh(p.gain * np.maximum(0, rec @ r + drive)) * keep[:, None] - r)
            r = r + step
            if abs(step).max() < tol:
                return (r[:, 0], inp[:, 0]) if single else (r, inp)
        raise RuntimeError("the network did not settle")

    def run(self, stimuli, params=None, r0=None):
        """Cell rates over time, for one stimulus per time step."""
        p = params or self.params
        rec, ff = self.matrix(p.axon_weight)
        r, out = np.zeros(len(self.ids)) if r0 is None else r0, []
        for s in stimuli:
            target = np.tanh(p.gain * np.maximum(0, rec @ r + ff @ self.input_rates(s) + p.bias))
            r = r + p.dt / p.tau * (target - r)
            out.append(r)
        return np.array(out)

    def bump(self, r, cell_type):
        """Population vector of an hDelta type's output (complex; one per column of r)."""
        k = self.type == cell_type
        return np.tensordot(np.exp(1j * np.radians(self.phase[k])), r[k], 1) / k.sum()

    def flow(self, r, inp):
        """Signed synapses * presynaptic rate, summed by type pair and arbor."""
        e = self.edges
        types = np.concatenate([self.type, self.in_type])
        carried = e["weight"].to_numpy() * np.concatenate([r, inp])[e["pre"]]
        arbor = np.where(e["split"], np.where(e["axon"], "axon", "dendrite"), "")
        return (pd.DataFrame({"pre": types[e["pre"]], "post": self.type[e["post"]], "post_arbor": arbor,
                              "flow": carried}).groupby(["pre", "post", "post_arbor"], as_index=False)["flow"].sum())

    def shuffled(self, rng):
        """Copy with PFN identities permuted within each type: same counts, no map."""
        other = object.__new__(Model)
        other.__dict__.update(self.__dict__)
        order = np.arange(len(self.ids) + len(self.in_ids))
        for t in PFN:
            k = len(self.ids) + np.flatnonzero(self.in_type == t)
            order[k] = rng.permutation(k)
        other.edges = self.edges.assign(pre=order[self.edges["pre"]])
        other._cache = {}
        return other


HEADINGS = tuple(range(0, 360, 45))


def tracking(model, params=None, cell_types=HDELTA, n=24, kind="travel", silence=()):
    """Mean absolute error, over n directions and 8 headings, between the bump and
    the true compass direction of travel (or of the airflow source). 90 is chance.

    "worst" is the largest "change" error.
    "bump" uses the bump itself. "change" uses its change from standing still in
    still air at the same heading. "size" is the mean length of that change.
    """
    dirs = np.arange(n) * 360 / n
    stims = [Stimulus(h) for h in HEADINGS]
    stims += [Stimulus(h, **{kind: d, f"{kind}_speed": 1.0}) for h in HEADINGS for d in dirs]
    r, _ = model.steady(stims, params, silence, tol=1e-6)
    truth = np.array([h + d for h in HEADINGS for d in dirs])
    out = {}
    for t in cell_types:
        z = model.bump(r, t)
        change = z[len(HEADINGS):] - np.repeat(z[:len(HEADINGS)], n)
        err = lambda v: abs(wrap(np.degrees(np.angle(v)) - truth))
        out[t] = {"bump": round(float(err(z[len(HEADINGS):]).mean()), 1),
                  "change": round(float(err(change).mean()), 1), "worst": round(float(err(change).max()), 1),
                  "size": round(float(abs(change).mean()), 5)}
    return out


CONDITIONS = {
    "still": {},
    "airflow": {"airflow_speed": 1.0},
    "motion": {"travel_speed": 1.0},
    "both": {"airflow_speed": 1.0, "travel_speed": 1.0},
}


def direction_sweep(model, n=24):
    """Activity and flows for each condition, against direction, averaged over eight
    headings. In 'both', air comes from the direction of travel, as in still air."""
    rates, flows = [], []
    families = [(t, model.type == t) for t in HDELTA + ["PFL3"]]
    families.append(("tangential", model.group == "fb_tangential"))
    for name, speeds in CONDITIONS.items():
        for d in np.arange(n) * 360 / n:
            r, inp = model.steady([Stimulus(h, travel=d, airflow=d, **speeds) for h in HEADINGS], tol=1e-6)
            r, inp = r.mean(1), inp.mean(1)              # flow is linear in the rates
            rates += [(name, d, t, float(r[k].mean())) for t, k in families]
            if d % 90 == 0:
                f = model.flow(r, inp)
                flows.append(f[f["post"].isin(HDELTA)].assign(condition=name, direction=d))
    return (pd.DataFrame(rates, columns=["condition", "direction", "type", "mean_rate"]),
            pd.concat(flows, ignore_index=True))


def interaction(model, n=8):
    """How far airflow and motion together depart from adding their separate effects,
    over all n*n pairs of directions at heading 0. Root-mean-square, per type."""
    dirs = np.arange(n) * 360 / n
    go = lambda stims: model.steady(stims, tol=1e-6)[0]
    rest = go([Stimulus()])
    air = go([Stimulus(airflow=a, airflow_speed=1) for a in dirs]) - rest
    move = go([Stimulus(travel=t, travel_speed=1) for t in dirs]) - rest
    both = go([Stimulus(airflow=a, airflow_speed=1, travel=t, travel_speed=1) for a in dirs for t in dirs]) - rest
    extra = both - np.repeat(air, n, axis=1) - np.tile(move, n)
    rms = lambda v: round(float(np.sqrt((v ** 2).mean())), 5)
    return {t: {"airflow": rms(air[model.type == t]), "motion": rms(move[model.type == t]),
                "interaction": rms(extra[model.type == t])} for t in HDELTA}


def experiments(model):
    rng = np.random.default_rng(0)
    p = model.params
    rest = model.steady([Stimulus(h) for h in HEADINGS])[0].mean(1)
    seen = np.bincount(model.edges["post"], abs(model.edges["weight"]), len(model.ids))
    hd = {"cell_types": ["hDeltaB"]}
    return {
        "params": p.__dict__, "columns": model.columns,
        "cells": {"simulated": len(model.ids), "inputs": len(model.in_ids)},
        "input_share_simulated": {t: round(float(seen[model.type == t].sum() / model.total[model.type == t].sum()), 3)
                                  for t in HDELTA},
        "rest_rate": {t: round(float(rest[model.type == t].mean()), 4) for t in HDELTA + ["PFL2", "PFL3"]},
        "travel": tracking(model), "airflow": tracking(model, kind="airflow"),
        "travel_silenced": {s: tracking(model, silence=(s,), n=12) for s in PFN + ["fb_tangential"]},
        "airflow_silenced": {s: tracking(model, silence=(s,), kind="airflow", n=12) for s in PFN + ["fb_tangential"]},
        "travel_shuffled": [tracking(model.shuffled(rng), n=8, **hd)["hDeltaB"] for _ in range(20)],
        "travel_sweep": [
            {"gain": g, "bias": b, "axon_weight": w,
             **tracking(model, replace(p, gain=g, bias=b, axon_weight=w), n=8, **hd)["hDeltaB"]}
            for w in (0.0, 0.25, 0.5, 0.75, 1.0) for g in (1.0, 2.0, 4.0) for b in (0.0, 0.05, 0.15)],
        "interaction_rms": interaction(model),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--data", default=DATA, help="folder with the input files, also used for output")
    parser.add_argument("--plot", action="store_true", help="draw media/simulation.png (needs matplotlib)")
    args = parser.parse_args()
    model = Model(args.data)
    summary = experiments(model)
    rates, flows = direction_sweep(model)
    rates.round(5).to_csv(os.path.join(args.data, "sim_rates.csv"), index=False)
    flows.round(2).to_csv(os.path.join(args.data, "sim_flows.csv"), index=False)
    with open(os.path.join(args.data, "sim_summary.json"), "w") as fh:
        json.dump(summary, fh, indent=1)
    print(json.dumps(summary))
    if args.plot:
        from plot_simulation import draw
        print("wrote", draw(rates, flows, os.path.join(ROOT, "media", "simulation.png")))


if __name__ == "__main__":
    main()
