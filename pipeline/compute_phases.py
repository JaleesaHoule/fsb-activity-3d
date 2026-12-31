"""Recover each neuron's compass phase from wiring alone.

EPG cells are ordered into a ring by their connections with PEN, PEG and
Delta7 cells. Every other compass-aligned type then gets the average phase of
its EPG and Delta7 inputs. Delta7 is inhibitory and sits about half a turn from
EPG, so that offset is measured and removed.

    python pipeline/compute_phases.py      # reads data/cx_*, no token needed

Writes to data/:
  cx_phases.csv        root_id, type, side, phase_deg, confidence, n_syn
  cx_phases_meta.json  settings and checks

Phases are relative. Zero is the EPG cell with the lowest root ID, and the
direction is chosen so that left minus right is positive for PFNa -> hDeltaC.
Neither is anchored to anatomy or to a real heading.

A phase describes a cell's position in the ellipsoid body or bridge. For PFN
cells it does not include the left/right shift in their FB projection.
hDelta cells are left out: they have two arbors about half the FB apart, so one
phase per cell would be wrong. They need synapse positions.
"""
import argparse
import json
import os

import numpy as np
import pandas as pd

DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data")
RING_PARTNERS = ["PEN_a(PEN1)", "PEN_b(PEN2)", "PEG", "Delta7"]
TARGETS = ["EPGt", "PEN_a(PEN1)", "PEN_b(PEN2)", "PEG", "PFNa", "PFNd", "PFNm",
           "PFNp", "PFNv", "PFL1", "PFL2", "PFL3", "PFR"]
MIN_SYN = 5            # fewer EPG + Delta7 synapses than this: no phase
N_SHUFFLE = 500
# (source, target, harmonic). PFNd meets hDeltaB on both arbors, half a turn
# apart, which cancels in the first harmonic but not in the second.
OFFSET_CHECKS = [("PFNa", "hDeltaC", 1), ("PFNa", "hDeltaJ", 1),
                 ("PFNv", "hDeltaB", 1), ("PFNd", "hDeltaB", 2)]


class Net:
    def __init__(self, folder):
        self.n = pd.read_csv(os.path.join(folder, "cx_neurons.csv")).set_index("root_id")
        self.e = pd.read_csv(os.path.join(folder, "cx_edges.csv.gz"))

    def ids(self, cell_type):
        return self.n.index[self.n["type"] == cell_type]

    def matrix(self, pre, post):
        """Synapse counts, rows = post cells, columns = pre cells."""
        a, b = self.ids(pre), self.ids(post)
        e = self.e[self.e["pre"].isin(a) & self.e["post"].isin(b)]
        m = np.zeros((len(b), len(a)))
        m[b.get_indexer(e["post"]), a.get_indexer(e["pre"])] = e["weight"]
        return m


def ring_phases(net):
    """EPG phases from the first two nontrivial eigenvectors of their similarity."""
    f = np.hstack([net.matrix("EPG", p).T for p in RING_PARTNERS]
                  + [net.matrix(p, "EPG") for p in RING_PARTNERS])
    f = np.sqrt(f)
    f /= np.linalg.norm(f, axis=1, keepdims=True)
    s = f @ f.T
    d = s.sum(1)
    w, v = np.linalg.eigh(s / np.sqrt(np.outer(d, d)))
    x = v[:, [-2, -3]] / np.sqrt(d)[:, None]
    x /= np.sqrt((x ** 2).mean(0))
    return np.arctan2(x[:, 1], x[:, 0]), np.hypot(*x.T), w[::-1]


def vector(m, phase, harmonic=1):
    """Synapse-weighted sum of unit vectors, and the synapse count, per row."""
    ok = np.isfinite(phase)
    return m[:, ok] @ np.exp(1j * harmonic * phase[ok]), m[:, ok].sum(1)


def circ_mean(angles):
    z = np.exp(1j * angles).mean()
    return np.angle(z), abs(z)


def offset(net, phases, pre, post, harmonic, rng):
    """Left minus right input phase per target cell, against shuffled phases."""
    m, side = net.matrix(pre, post), net.n.loc[net.ids(pre), "side"].to_numpy()
    p = phases[pre]

    def measure(p):
        zl, nl = vector(m[:, side == "left"], p[side == "left"], harmonic)
        zr, nr = vector(m[:, side == "right"], p[side == "right"], harmonic)
        k = (nl > 0) & (nr > 0)
        mean, consistency = circ_mean(np.angle(zl[k]) - np.angle(zr[k]))
        return np.degrees(mean) / harmonic, consistency, int(k.sum())

    deg, consistency, cells = measure(p)
    null = [measure(rng.permutation(p))[1] for _ in range(N_SHUFFLE)]
    return {"pathway": f"{pre} -> {post}", "harmonic": harmonic, "synapses": int(m.sum()),
            "target_cells": cells, "left_minus_right_deg": round(float(deg), 1),
            "consistency": round(float(consistency), 2),
            "shuffled_consistency_95th": round(float(np.percentile(null, 95)), 2)}


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--data", default=DATA, help="folder with cx_neurons.csv and cx_edges.csv.gz")
    args = parser.parse_args()
    net = Net(args.data)
    rng = np.random.default_rng(0)

    epg, radius, eig = ring_phases(net)
    epg = epg - epg[np.argmin(net.ids("EPG"))]

    def propagate(epg):
        phases = {"EPG": epg}
        conf = {"EPG": np.full(len(epg), np.nan)}
        syn = {"EPG": np.zeros(len(epg), int)}
        z, k = vector(net.matrix("EPG", "Delta7"), epg)
        phases["Delta7"] = np.where(k >= MIN_SYN, np.angle(z), np.nan)
        conf["Delta7"], syn["Delta7"] = abs(z) / np.maximum(k, 1), k
        inputs = {t: vector(net.matrix("EPG", t), epg)
                  + vector(net.matrix("Delta7", t), phases["Delta7"]) for t in TARGETS}
        # EPG minus Delta7, from all PFN and PFL cells that get both.
        diff = np.concatenate([(np.angle(ze) - np.angle(zd))[(ke >= MIN_SYN) & (kd >= MIN_SYN)]
                               for t, (ze, ke, zd, kd) in inputs.items() if t.startswith(("PFN", "PFL"))])
        shift, agree = circ_mean(diff)
        for t, (ze, ke, zd, kd) in inputs.items():
            z, k = ze + zd * np.exp(1j * shift), ke + kd
            phases[t] = np.where(k >= MIN_SYN, np.angle(z), np.nan)
            conf[t], syn[t] = abs(z) / np.maximum(k, 1), k
        return phases, conf, syn, shift, agree, len(diff)

    result = propagate(epg)
    if offset(net, result[0], "PFNa", "hDeltaC", 1, rng)["left_minus_right_deg"] < 0:
        result = propagate(-epg)
    phases, conf, syn, shift, agree, n_both = result

    out = pd.concat([pd.DataFrame({
        "root_id": net.ids(t), "type": t, "side": net.n.loc[net.ids(t), "side"].to_numpy(),
        "phase_deg": np.round(np.degrees(p) % 360, 1) % 360,
        "confidence": np.where(np.isfinite(p), np.round(conf[t], 3), np.nan),
        "n_syn": syn[t].astype(int)}) for t, p in phases.items()], ignore_index=True)

    meta = {
        "min_syn": MIN_SYN,
        "ring_eigenvalues": [round(float(x), 3) for x in eig[:6]],
        "epg_ring_radius_min_max": [round(float(radius.min()), 2), round(float(radius.max()), 2)],
        "largest_gap_between_epg_deg": round(float(np.max(np.diff(np.sort(np.append(
            np.degrees(phases["EPG"]) % 360, (np.degrees(phases["EPG"]) % 360).min() + 360))))), 1),
        "epg_minus_delta7_deg": round(float(np.degrees(shift)) % 360, 1),
        "epg_delta7_agreement": round(float(agree), 2), "cells_with_both": n_both,
        "assigned": {t: f"{int(np.isfinite(p).sum())}/{len(p)}" for t, p in phases.items()},
        "median_confidence": {t: round(float(np.nanmedian(c)), 2)
                              for t, c in conf.items() if t != "EPG"},
        "left_right_offsets": [offset(net, phases, *c, rng) for c in OFFSET_CHECKS],
    }
    out.to_csv(os.path.join(args.data, "cx_phases.csv"), index=False)
    with open(os.path.join(args.data, "cx_phases_meta.json"), "w") as fh:
        json.dump(meta, fh, indent=1)
    print(json.dumps(meta, indent=1))


if __name__ == "__main__":
    main()
