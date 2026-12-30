"""Compact data/fsb_layout.json into the data/layout_embed.json the GUI inlines.

Drops root IDs and stores each neuron as small integer indices, in file order.

Run:  python pipeline/embed_layout.py
"""
import json
from pathlib import Path

DATA = Path(__file__).resolve().parent.parent / "data"


def compact(layout):
    meta, neurons = layout["meta"], layout["neurons"]
    if meta["synthetic"]:
        raise SystemExit("fsb_layout.json is the synthetic fallback, not FlyWire data; "
                         "fix the pull and re-run pull_layout.py")
    families = meta["lane_order"]
    types = sorted({n["type"] for n in neurons})
    return {
        "family_order": families,
        "types": types,
        "n_columns": meta["n_columns"],
        "synthetic": meta["synthetic"],
        "family_counts": meta["family_counts"],
        "fam": [families.index(n["family"]) for n in neurons],
        "col": [n["column"] for n in neurons],
        "side": [1 if n["side"] == "R" else 0 for n in neurons],
        "typ": [types.index(n["type"]) for n in neurons],
    }


if __name__ == "__main__":
    out = compact(json.loads((DATA / "fsb_layout.json").read_text()))
    dst = DATA / "layout_embed.json"
    dst.write_text(json.dumps(out, separators=(",", ":")))
    print(f"wrote {dst} ({len(out['fam'])} neurons)")
