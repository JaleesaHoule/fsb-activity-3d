"""Pull synapse positions for the hDelta cells, to separate their two arbors.

Each hDelta cell has arbors in two FB columns about half the FB apart. The
edge list cannot say which arbor an input lands on, but the positions can.

    python pipeline/pull_hdelta_synapses.py   # needs ~/flywire.secret

Reads data/cx_neurons.csv and writes to data/:
  hdelta_synapses.csv.gz      one row per synapse between an hDelta cell and any
                              cell in cx_neurons.csv: pre, post, x, y, z
  hdelta_synapses_meta.json   counts and checks

x, y, z are in nanometres (FlyWire space), on the hDelta cell's own side of the
synapse: the postsynaptic point for its inputs, the presynaptic point for its
outputs. A synapse between two hDelta cells therefore gets two rows, told apart
by the column `cell` (the hDelta cell the position belongs to).
"""
import argparse
import json
import os

import pandas as pd

from pull_model_edges import DATA, DATASET, MATERIALIZATION

CHUNK = 10             # neurons per query
MAX_ROWS = 100_000     # split a query above this; the server truncates silently


def fetch(flywire, ids, direction):
    """Synapses onto (direction='post') or from (direction='pre') ids."""
    syn = flywire.get_synapses(
        ids, pre=direction == "pre", post=direction == "post", attach=False,
        materialization=MATERIALIZATION, dataset=DATASET,
        batch_size=len(ids), progress=False)
    if len(syn) < MAX_ROWS:
        return [syn]
    if len(ids) == 1:
        raise SystemExit(f"{ids[0]} alone returns {len(syn)} rows; result may be truncated")
    mid = len(ids) // 2
    return fetch(flywire, ids[:mid], direction) + fetch(flywire, ids[mid:], direction)


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--data", default=DATA, help="folder with cx_neurons.csv")
    args = parser.parse_args()

    neurons = pd.read_csv(os.path.join(args.data, "cx_neurons.csv"))
    hdelta = neurons[neurons["type"].fillna("").str.startswith("hDelta")]
    ids, model = hdelta["root_id"].tolist(), set(neurons["root_id"])

    from fafbseg import flywire
    secret = os.path.expanduser("~/flywire.secret")
    if os.path.exists(secret):
        with open(secret) as fh:
            flywire.set_chunkedgraph_secret(fh.read().strip(), overwrite=True)

    print(f"pulling synapses for {len(ids)} hDelta cells (several minutes) ...")
    parts, n_inputs = [], 0
    for i in range(0, len(ids), CHUNK):
        for direction, partner in (("post", "pre"), ("pre", "post")):
            syn = pd.concat(fetch(flywire, ids[i:i + CHUNK], direction), ignore_index=True)
            if direction == "post":
                n_inputs += len(syn)
            syn = syn[syn[partner].isin(model)]
            parts.append(pd.DataFrame({
                "cell": syn[direction], "pre": syn["pre"], "post": syn["post"],
                **{a: syn[f"{direction}_{a}"] for a in "xyz"}}))
        print(f"  {min(i + CHUNK, len(ids))}/{len(ids)} neurons", flush=True)
    out = (pd.concat(parts, ignore_index=True).astype("int64")
           .sort_values(["cell", "post", "pre", "x", "y", "z"]).reset_index(drop=True))

    # The edge list came from a different server view of the same synapses.
    edges = pd.read_csv(os.path.join(args.data, "cx_edges.csv.gz"))
    is_input = out["cell"] == out["post"]
    meta = {
        "dataset": DATASET, "materialization": MATERIALIZATION, "units": "nm",
        "n_cells": int(out["cell"].nunique()), "n_expected": len(ids),
        "rows": len(out),
        "all_inputs": {"here": n_inputs, "cx_neurons": int(hdelta["syn_in_total"].sum())},
        "model_inputs": {"here": int(is_input.sum()),
                         "cx_edges": int(edges.loc[edges["post"].isin(ids), "weight"].sum())},
        "model_outputs": {"here": int((~is_input).sum()),
                          "cx_edges": int(edges.loc[edges["pre"].isin(ids), "weight"].sum())},
        "extent_nm": {a: [int(out[a].min()), int(out[a].max())] for a in "xyz"},
    }
    out.to_csv(os.path.join(args.data, "hdelta_synapses.csv.gz"), index=False)
    with open(os.path.join(args.data, "hdelta_synapses_meta.json"), "w") as fh:
        json.dump(meta, fh, indent=1)
    print(json.dumps(meta, indent=1))


if __name__ == "__main__":
    main()
