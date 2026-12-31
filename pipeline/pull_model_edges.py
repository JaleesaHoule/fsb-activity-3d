"""Pull a neuron-level central-complex network from FlyWire for simulation.

pull_connectivity.py sums everything to subtype x subtype, which is all the
viewer needs. A model needs individual neurons, plus the heading, airflow,
self-motion and inhibitory cells the viewer leaves out. This script writes
those to new files and does not touch the viewer's data.

    python pipeline/pull_model_edges.py --dry-run   # neurons only, no token
    python pipeline/pull_model_edges.py             # needs ~/flywire.secret

Writes to data/:
  cx_neurons.csv    one row per neuron: type, group, side, transmitter, sign,
                    and total input synapses (from the whole brain)
  cx_edges.csv.gz   pre, post, weight (unsigned synapse count)
  cx_meta.json      versions, counts and checks

cx_neurons.csv and cx_meta.json from a dry run have no synapse totals.

Signs are kept per neuron, not baked into the edges, so they can be changed
without another pull. Signed weight = sign[pre] * weight. A sign of 0 means
"no fast transmitter known", not "no effect": decide those by hand.

Root IDs exceed 2**53. Read them as int64 or strings, never as floats.
"""
import argparse
import json
import os
import re

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "..", "data")
DATASET = "public"
MATERIALIZATION = 783      # pinned, so root IDs match the annotations
CHUNK = 25                 # neurons per query
MAX_ROWS = 100_000         # split a query above this; the server truncates at 200k+

# First match wins. Tested against hemibrain_type, else cell_type.
GROUPS = [
    ("columnar",      r"^(PFN|PFL|PFR|PFG|hDelta|vDelta|FC\d|FS\d|FR\d)"),
    ("fb_tangential", r"^(FB\d|SAF)"),
    ("compass",       r"^(EPG|PEN|PEG|EL$)"),
    ("bridge_local",  r"^(Delta7|P6-8P9)"),
    ("bridge_input",  r"^(SpsP|IbSpsP|LPsP)"),
    ("noduli_input",  r"^(LNO|LCNO|GLNO)"),
    ("ring",          r"^ER\d"),
    ("extrinsic_ring", r"^ExR\d"),
]

# Glutamate is treated as inhibitory (GluCl), the usual assumption in the fly CNS.
FAST_SIGN = {"acetylcholine": 1, "gaba": -1, "glutamate": -1}


def group_of(cell_type, sub_class):
    for name, pattern in GROUPS:
        if re.search(pattern, cell_type):
            return name
    return {"tangential": "fb_tangential", "columnar": "columnar"}.get(sub_class, "other")


def parse_known(text):
    """Curated transmitter string -> (fast transmitters present, ones ruled out)."""
    if not isinstance(text, str):
        return set(), set()
    tokens = {t.strip().lower() for t in re.split(r"[;,]", text)}
    return ({t for t in FAST_SIGN if t in tokens},
            {t for t in FAST_SIGN if t + "-negative" in tokens})


def assign_transmitters(df):
    """Add nt, sign and nt_source.

    Order of trust: the neuron's own curated label, the curated label of its
    type, then the image-based prediction most common in its type. Pooling by
    type matters because single-neuron predictions are noisy.
    """
    parsed = [parse_known(t) for t in df["known_nt"]]
    pools = {}
    for (present, absent), t, top in zip(parsed, df["type"], df["top_nt"]):
        p = pools.setdefault(t, {"present": set(), "absent": set(), "top": []})
        p["present"] |= present
        p["absent"] |= absent
        if isinstance(top, str):
            p["top"].append(top.lower())

    rows = []
    for (present, absent), t, top in zip(parsed, df["type"], df["top_nt"]):
        # An untyped neuron has no type to borrow from.
        pool = pools[t] if t else {"present": present, "absent": absent,
                                   "top": [top.lower()] if isinstance(top, str) else []}
        guess = pd.Series(pool["top"]).mode().iloc[0] if pool["top"] else "unknown"
        found, source = (present, "curated") if present else (pool["present"], "curated_type")
        signs = {FAST_SIGN[x] for x in found}
        if len(signs) == 1:
            rows.append(("+".join(sorted(found)), signs.pop(), source))
        elif len(signs) == 2:                      # e.g. glutamate and acetylcholine
            if guess in found:
                rows.append((guess, FAST_SIGN[guess], "curated_mixed"))
            else:
                rows.append(("+".join(sorted(found)), 0, "curated_mixed"))
        elif guess in FAST_SIGN and guess not in (absent | pool["absent"]):
            rows.append((guess, FAST_SIGN[guess], "predicted"))
        else:
            rows.append(("unresolved", 0, "unresolved"))
    df[["nt", "sign", "nt_source"]] = pd.DataFrame(rows, index=df.index)
    return df


def select_neurons(ann):
    """All central-complex neurons, plus FB cells missing that class label."""
    ann = ann.copy()
    ann["type"] = ann["hemibrain_type"].fillna(ann["cell_type"]).fillna("").astype(str)
    df = ann[ann["cell_class"].eq("CX") | ann["type"].str.match(r"FB\d")].copy()
    df["root_id"] = df["root_id"].astype("int64")
    if df["root_id"].duplicated().any():
        raise SystemExit("duplicate root IDs in the annotation table")
    df["group"] = [group_of(t, s) for t, s in zip(df["type"], df["cell_sub_class"])]
    df = assign_transmitters(df)
    cols = ["root_id", "type", "group", "side", "nt", "sign", "nt_source",
            "top_nt", "top_nt_conf", "known_nt", "status"]
    return df[cols].sort_values(["group", "type", "side", "root_id"]).reset_index(drop=True)


def fetch_inputs(flywire, ids):
    """Every input connection onto ids, from the whole brain."""
    conn = flywire.get_connectivity(
        ids, upstream=True, downstream=False, proofread_only=False,
        materialization=MATERIALIZATION, dataset=DATASET,
        batch_size=len(ids), progress=False)
    if len(conn) < MAX_ROWS:
        return [conn[["pre", "post", "weight"]]]
    if len(ids) == 1:
        raise SystemExit(f"{ids[0]} alone returns {len(conn)} rows; result may be truncated")
    mid = len(ids) // 2
    return fetch_inputs(flywire, ids[:mid]) + fetch_inputs(flywire, ids[mid:])


def pull_edges(flywire, neurons):
    """Return (edges within the network, total input synapses per neuron)."""
    ids = neurons["root_id"].tolist()
    idset = set(ids)
    inside, totals = [], []
    for i in range(0, len(ids), CHUNK):
        conn = pd.concat(fetch_inputs(flywire, ids[i:i + CHUNK]), ignore_index=True)
        conn = conn[conn["post"].isin(idset)]
        totals.append(conn.groupby("post")["weight"].sum())
        inside.append(conn[conn["pre"].isin(idset)])
        print(f"  {min(i + CHUNK, len(ids))}/{len(ids)} neurons", flush=True)
    edges = (pd.concat(inside, ignore_index=True)
             .groupby(["pre", "post"], as_index=False)["weight"].sum())
    return edges.astype("int64"), pd.concat(totals)


def summarize(neurons, edges=None):
    meta = {
        "dataset": DATASET, "materialization": MATERIALIZATION,
        "n_neurons": len(neurons),
        "groups": neurons["group"].value_counts().to_dict(),
        "sign_counts": {str(k): int(v) for k, v in neurons["sign"].value_counts().items()},
        "nt_source": neurons["nt_source"].value_counts().to_dict(),
        "unresolved_types": sorted(t for t in neurons.loc[neurons["sign"] == 0, "type"].unique() if t),
    }
    if edges is None:
        return meta
    sign = edges["pre"].map(neurons.set_index("root_id")["sign"])
    meta["n_edges"] = len(edges)
    meta["synapses"] = int(edges["weight"].sum())
    meta["synapses_by_sign"] = {
        name: int(edges.loc[sign == s, "weight"].sum())
        for name, s in (("excitatory", 1), ("inhibitory", -1), ("unresolved", 0))}
    has_input = neurons["syn_in_total"] > 0
    frac = neurons["syn_in_model"] / neurons["syn_in_total"].where(has_input)
    meta["median_input_fraction_in_model"] = {
        g: round(float(v), 3) for g, v in frac.groupby(neurons["group"]).median().items()
        if pd.notna(v)}
    meta["neurons_without_input"] = int((~has_input).sum())
    # Same cells as the viewer: the two totals should be close.
    with open(os.path.join(DATA, "fsb_layout.json")) as fh:
        viewer = {int(n["id"]) for n in json.load(fh)["neurons"]}
    with open(os.path.join(DATA, "conn_embed.json")) as fh:
        old = np.abs(np.array(json.load(fh)["W"])).sum()
    both = edges["pre"].isin(viewer) & edges["post"].isin(viewer)
    meta["viewer_cells_check"] = {
        "synapses_here": int(edges.loc[both, "weight"].sum()),
        # Lower bound: opposite signs within a subtype pair cancel in the old matrix.
        "synapses_in_conn_embed": int(old)}
    return meta


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--dry-run", action="store_true",
                        help="select neurons and signs only; no token or connectivity")
    parser.add_argument("--out", default=DATA, help="output folder (default: data/)")
    args = parser.parse_args()

    from fafbseg import flywire
    # materialization=False skips the root ID lookup that would need an account.
    ann = flywire.search_annotations(None, materialization=False, dataset=DATASET)
    neurons = select_neurons(ann)
    print(f"selected {len(neurons)} neurons")

    edges = None
    if not args.dry_run:
        secret = os.path.expanduser("~/flywire.secret")
        if os.path.exists(secret):
            with open(secret) as fh:
                flywire.set_chunkedgraph_secret(fh.read().strip(), overwrite=True)
        print("pulling inputs (several minutes) ...")
        edges, totals = pull_edges(flywire, neurons)
        in_model = edges.groupby("post")["weight"].sum()
        for col, s in (("syn_in_total", totals), ("syn_in_model", in_model)):
            neurons[col] = neurons["root_id"].map(s).fillna(0).astype("int64")

    meta = summarize(neurons, edges)
    os.makedirs(args.out, exist_ok=True)
    neurons.to_csv(os.path.join(args.out, "cx_neurons.csv"), index=False)
    if edges is not None:
        edges.to_csv(os.path.join(args.out, "cx_edges.csv.gz"), index=False)
    with open(os.path.join(args.out, "cx_meta.json"), "w") as fh:
        json.dump(meta, fh, indent=1)
    print(json.dumps(meta, indent=1))


if __name__ == "__main__":
    main()
