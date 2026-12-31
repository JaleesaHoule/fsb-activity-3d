"""Pack the simulation and measured cell positions into data/model_embed.json.

    python pipeline/embed_model.py      # then run pipeline/build.py

The viewer runs the same equations as simulate.py, from the same synapse counts.
Positions come from where each cell contacts hDelta cells: x is the FB's
left-right axis, height is dorsoventral with the FB's curve removed. An hDelta
cell is placed at its output (axon) arbor. Cells with few contacts keep x = -1
and the viewer falls back to its schematic layout for them.
"""
import base64
import json
import os

import numpy as np
import pandas as pd

from simulate import DATA, HEADINGS, PREFERRED, REST, Model, Stimulus

MIN_CONTACTS = 10
AXON, DENDRITE = 1 << 15, 1 << 14      # flags on the source index


def pack(values, dtype):
    return base64.b64encode(np.asarray(values, dtype).tobytes()).decode()


def positions(folder, ids):
    """(x, height) in 0..1 for each root ID, or -1 where contacts are too few."""
    syn = pd.read_csv(os.path.join(folder, "hdelta_synapses.csv.gz"))
    arbors = pd.read_csv(os.path.join(folder, "hdelta_arbors.csv")).set_index("root_id")
    x = syn["x"].to_numpy(float)
    down = 0.94 * syn["y"].to_numpy(float) - 0.33 * syn["z"].to_numpy(float)   # FB's own vertical
    t = (x - x.mean()) / x.std()
    down -= np.polyval(np.polyfit(t, down, 2), t)
    lo, hi = np.percentile(x, [0.5, 99.5])
    top, bottom = np.percentile(down, [0.5, 99.5])
    syn["u"], syn["h"] = np.clip((x - lo) / (hi - lo), 0, 1), np.clip((bottom - down) / (bottom - top), 0, 1)

    middle = syn["cell"].map((arbors["axon_x_nm"] + arbors["dendrite_x_nm"]) / 2)
    left_axon = syn["cell"].map(arbors["axon_x_nm"] < arbors["dendrite_x_nm"])
    on_axon = syn[(syn["x"] < middle) == left_axon]
    partner = np.where(syn["cell"] == syn["pre"], syn["post"], syn["pre"])
    other = syn.assign(cell=partner)
    other = other[~other["cell"].isin(arbors.index)]
    g = pd.concat([on_axon, other]).groupby("cell")
    table = g[["u", "h"]].median()[g.size() >= MIN_CONTACTS].reindex(ids)
    return table["u"].fillna(-1).to_numpy(), table["h"].fillna(-1).to_numpy()


def build(folder=DATA):
    model = Model(folder)
    with open(os.path.join(folder, "fsb_layout.json")) as fh:
        shown = np.array([n["id"] for n in json.load(fh)["neurons"]], dtype="int64")
    sources = model.ids.append(model.in_ids)
    e = model.edges
    signs = np.zeros(len(sources), int)
    signs[e["pre"]] = np.sign(e["weight"])
    # One byte per weight: the few above 255 become several entries.
    weight = e["weight"].abs().to_numpy()
    parts = (weight + 254) // 255
    row = np.repeat(np.arange(len(e)), parts)
    first = np.r_[True, row[1:] != row[:-1]]
    bytes_ = np.where(first, weight[row] - 255 * (parts[row] - 1), 255)
    flag = np.where(e["split"], np.where(e["axon"], AXON, DENDRITE), 0)
    source = (e["pre"].to_numpy() | flag)[row]
    starts = np.r_[0, np.cumsum(np.bincount(e["post"].to_numpy()[row], minlength=len(model.ids)))]

    # Peak rate of each shown cell's type, so brightness is comparable within a type.
    dirs = np.arange(12) * 30
    stims = [Stimulus(h) for h in HEADINGS]
    stims += [Stimulus(h, travel=d, travel_speed=1) for h in HEADINGS for d in dirs]
    stims += [Stimulus(h, airflow=d, airflow_speed=1) for h in HEADINGS for d in dirs]
    r, inp = model.steady(stims, tol=1e-6)
    top = pd.Series(np.r_[r, inp].max(1)).groupby(np.r_[model.type, model.in_type]).max()

    index = sources.get_indexer(shown)
    if (index < 0).any():
        raise SystemExit("some viewer cells are missing from the model")
    types = np.r_[model.type, model.in_type]
    u, h = positions(folder, shown)
    tuned = [PREFERRED.get(t, 0.0) * (1 if right else -1) for t, right in zip(model.in_type, model.in_right)]
    kind = [{"PFNd": 1, "PFNv": 1, "PFNa": 2, "PFNm": 3, "PFNp": 3}.get(t, 0) for t in model.in_type]
    b = model.type == "hDeltaB"
    return {
        "params": {**model.params.__dict__, "rest": REST},
        "n": len(model.ids), "n_in": len(model.in_ids),
        "total": pack(model.total, "<f4"), "sign": pack(signs, "<i1"),
        "start": pack(starts, "<u4"), "source": pack(source, "<u2"), "weight": pack(bytes_, "<u1"),
        "in_phase": [None if np.isnan(p) else round(float(p), 1) for p in model.in_phase],
        "in_pref": tuned, "in_kind": kind,
        "hdb": np.flatnonzero(b).tolist(), "hdb_phase": [round(float(p), 2) for p in model.phase[b]],
        "shown": index.tolist(), "x": [round(float(v), 3) for v in u], "h": [round(float(v), 3) for v in h],
        "peak": [round(max(float(top[t]), 1e-3), 4) for t in types[index]],
    }


if __name__ == "__main__":
    out = build()
    path = os.path.join(DATA, "model_embed.json")
    with open(path, "w") as fh:
        json.dump(out, fh, separators=(",", ":"))
    placed = sum(v >= 0 for v in out["x"])
    print(f"wrote {path} ({os.path.getsize(path) / 1e6:.2f} MB); {placed}/{len(out['x'])} cells at measured positions")
