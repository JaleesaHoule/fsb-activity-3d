"""Split each hDelta cell into its two arbors, and the edges with it.

Each cell's synapses are cut in two along the FB's left-right axis (x, which
the data's main axis follows closely). The arbor with the larger share of
inputs is called the dendrite and the other the axon. Both arbors have some of
each, so the names say which dominates, not that the other is absent.

    python pipeline/split_hdelta_arbors.py    # no token needed

Reads cx_neurons.csv, cx_phases.csv, hdelta_synapses.csv.gz. Writes to data/:
  hdelta_arbors.csv         per cell: arbor positions, synapse counts, split quality
  hdelta_edges.csv.gz       pre, pre_arbor, post, post_arbor, weight for every
                            edge that touches an hDelta cell ("" = not hDelta)
  hdelta_arbors_meta.json   checks

hdelta_edges replaces the matching rows of cx_edges.csv.gz; it does not add to them.
"""
import argparse
import json
import os

import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment

from compute_phases import DATA, N_SHUFFLE, circ_mean, vector

MIN_SPLIT = 0.80       # variance in x explained by the split; lower is flagged
MIN_ROWS = 200         # cells with fewer synapses are flagged
SOURCES = ["PFNa", "PFNd", "PFNv"]


def best_cut(x):
    """Threshold that best divides x in two, and the variance it explains."""
    x = np.sort(x.astype(float))
    k, n = np.arange(1, len(x)), len(x)
    total = np.cumsum(x)
    left, right = total[:-1] / k, (total[-1] - total[:-1]) / (n - k)
    between = k * (n - k) / n ** 2 * (right - left) ** 2
    i = between.argmax()
    return (x[i] + x[i + 1]) / 2, between[i] / x.var()


def split_cells(syn, neurons):
    syn["arbor"] = ""
    rows = []
    for cell, g in syn.groupby("cell"):
        cut, quality = best_cut(g["x"].to_numpy())
        low, is_input = g["x"] < cut, g["post"] == cell
        dendrite_low = is_input[low].mean() > is_input[~low].mean()
        dend = low if dendrite_low else ~low
        syn.loc[g.index, "arbor"] = np.where(dend, "dendrite", "axon")
        rows.append({
            "root_id": cell, "type": neurons.at[cell, "type"], "side": neurons.at[cell, "side"],
            "dendrite_x_nm": int(g["x"][dend].median()), "axon_x_nm": int(g["x"][~dend].median()),
            "dendrite_in": int((dend & is_input).sum()), "dendrite_out": int((dend & ~is_input).sum()),
            "axon_in": int((~dend & is_input).sum()), "axon_out": int((~dend & ~is_input).sum()),
            "split_quality": round(float(quality), 3),
            "ok": bool(quality >= MIN_SPLIT and len(g) >= MIN_ROWS)})
    return syn, pd.DataFrame(rows)


def split_edges(syn, hdelta):
    """Edge list with arbors. hDelta-to-hDelta synapses appear twice in syn, once
    per cell; the two rows are paired by position to get both arbors."""
    pre_h, post_h = syn["pre"].isin(hdelta), syn["post"].isin(hdelta)
    one = syn[~(pre_h & post_h)].copy()
    is_post = one["cell"] == one["post"]
    one["post_arbor"] = np.where(is_post, one["arbor"], "")
    one["pre_arbor"] = np.where(is_post, "", one["arbor"])
    keep = ["pre", "pre_arbor", "post", "post_arbor"]
    pairs, dist = [], []
    for (pre, post), g in syn[pre_h & post_h].groupby(["pre", "post"]):
        a, b = g[g["cell"] == pre], g[g["cell"] == post]
        if len(a) != len(b):
            raise SystemExit(f"unpaired synapses for {pre} -> {post}")
        d = np.linalg.norm(a[["x", "y", "z"]].to_numpy(float)[:, None]
                           - b[["x", "y", "z"]].to_numpy(float)[None], axis=2)
        i, j = linear_sum_assignment(d)
        dist.append(d[i, j])
        pairs.append(pd.DataFrame({"pre": pre, "pre_arbor": a["arbor"].to_numpy()[i],
                                   "post": post, "post_arbor": b["arbor"].to_numpy()[j]}))
    rows = pd.concat([one[keep]] + pairs, ignore_index=True)
    return rows.groupby(keep).size().rename("weight").reset_index(), np.concatenate(dist)


def offsets(edges, neurons, phases, source, target, rng):
    """Phase of source input on each arbor: focus, and left minus right."""
    src = phases[(phases["type"] == source) & phases["phase_deg"].notna()]
    p = np.radians(src["phase_deg"].to_numpy())
    side = src["side"].to_numpy()
    cols = pd.Index(src["root_id"])
    cells = neurons.index[neurons["type"] == target]
    out = []
    mean_phase = {}
    for arbor in ("dendrite", "axon"):
        e = edges[edges["pre"].isin(cols) & edges["post"].isin(cells) & (edges["post_arbor"] == arbor)]
        m = np.zeros((len(cells), len(cols)))
        m[cells.get_indexer(e["post"]), cols.get_indexer(e["pre"])] = e["weight"]

        def measure(p):
            z = {s: vector(m[:, side == s], p[side == s]) for s in ("left", "right")}
            k = (z["left"][1] > 0) & (z["right"][1] > 0)
            if not k.any():
                return np.nan, np.nan, np.nan, 0, z
            ang, cons = circ_mean(np.angle(z["left"][0][k]) - np.angle(z["right"][0][k]))
            focus = np.median([abs(v[k]) / n[k] for v, n in z.values()])
            return np.degrees(ang), cons, focus, int(k.sum()), z
        deg, cons, focus, k, z = measure(p)
        mean_phase[arbor] = z
        if not k:
            continue
        null = np.array([measure(rng.permutation(p))[1:3] for _ in range(N_SHUFFLE)])
        out.append({"pathway": f"{source} -> {target}", "arbor": arbor, "synapses": int(m.sum()),
                    "cells": k, "left_minus_right_deg": round(float(deg), 1),
                    "consistency": round(float(cons), 2), "focus": round(float(focus), 2),
                    "shuffled_95th": {"consistency": round(float(np.nanpercentile(null[:, 0], 95)), 2),
                                      "focus": round(float(np.nanpercentile(null[:, 1], 95)), 2)}})
    # Half a turn between arbors is what "half the FB apart" predicts.
    diff = []
    for s in ("left", "right"):
        (zd, nd), (za, na) = mean_phase["dendrite"][s], mean_phase["axon"][s]
        k = (nd >= 5) & (na >= 5)
        diff.append((np.angle(zd) - np.angle(za))[k])
    diff = np.concatenate(diff)
    if len(diff) >= 5:
        ang, cons = circ_mean(diff)
        out.append({"pathway": f"{source} -> {target}", "dendrite_minus_axon_deg":
                    round(float(np.degrees(ang)) % 360, 1), "consistency": round(float(cons), 2),
                    "comparisons": len(diff)})
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--data", default=DATA, help="folder with the input files")
    args = parser.parse_args()
    path = lambda name: os.path.join(args.data, name)

    neurons = pd.read_csv(path("cx_neurons.csv")).set_index("root_id")
    phases = pd.read_csv(path("cx_phases.csv"))
    syn, arbors = split_cells(pd.read_csv(path("hdelta_synapses.csv.gz")), neurons)
    hdelta = set(arbors["root_id"])
    edges, dist = split_edges(syn, hdelta)

    # Summed over arbors, the split edges must equal the original ones.
    old = pd.read_csv(path("cx_edges.csv.gz"))
    old = old[old["pre"].isin(hdelta) | old["post"].isin(hdelta)]
    same = (edges.groupby(["pre", "post"])["weight"].sum()
            .equals(old.set_index(["pre", "post"])["weight"].sort_index()))
    if not same:
        raise SystemExit("split edges do not add up to cx_edges.csv.gz")

    rng = np.random.default_rng(0)
    typed = edges.assign(source=edges["pre"].map(neurons["type"]), target=edges["post"].map(neurons["type"]))
    checks = []
    for s in SOURCES:
        t = typed[(typed["source"] == s) & typed["target"].fillna("").str.startswith("hDelta")]
        totals = t.groupby("target")["weight"].sum()
        for target in totals[totals >= 200].sort_values(ascending=False).index:
            checks += offsets(edges, neurons, phases, s, target, rng)
    meta = {
        "cells": len(arbors), "flagged": arbors.loc[~arbors["ok"], "type"].value_counts().to_dict(),
        "median_separation_um": round(float((arbors["dendrite_x_nm"] - arbors["axon_x_nm"]).abs().median() / 1000), 1),
        "input_share_median": {
            "dendrite": round(float((arbors["dendrite_in"] / (arbors["dendrite_in"] + arbors["dendrite_out"])).median()), 2),
            "axon": round(float((arbors["axon_in"] / (arbors["axon_in"] + arbors["axon_out"])).median()), 2)},
        "edges_match_cx_edges": bool(same),
        "hdelta_pair_distance_nm": {"median": round(float(np.median(dist))), "max": round(float(dist.max()))},
        "checks": checks,
    }
    arbors.to_csv(path("hdelta_arbors.csv"), index=False)
    edges.to_csv(path("hdelta_edges.csv.gz"), index=False)
    with open(path("hdelta_arbors_meta.json"), "w") as fh:
        json.dump(meta, fh, indent=1)
    print(json.dumps(meta))


if __name__ == "__main__":
    main()
