"""Light FlyWire pull -> fsb_layout.json for the FSB/PFN activity GUI.

Uses ONLY flywire.search_annotations, which reads the community annotation
table (published via GitHub) -- no CAVE query, no VPN, no token required.

We pull the real columnar cell identities (PFN, hDelta, vDelta, FC, PFR, PFG,
PFL), tag each with a family + role, and assign a schematic FB column index
(0..N-1). Somata sit in the cell-body rind (not the FB neuropil), so real soma
coords do not show the columnar organisation -- the GUI lays cells out by
(family, side, column) instead.

Run:  python pipeline/pull_layout.py
Falls back to a synthetic layout (representative counts) if the pull fails, so
GUI work is never blocked. The fallback overwrites data/fsb_layout.json, but
embed_layout.py refuses to pass a synthetic layout on to the GUI.
"""
import json
import os
import re
import sys

N_COLUMNS = 16  # schematic FB columns

# family -> (regex on hemibrain_type, role, display lane order bottom->top)
FAMILIES = {
    "PFN":  (r"^PFN",                 "input"),
    "hDelta": (r"^h(Delta|Δ)",   "local"),
    "vDelta": (r"^v(Delta|Δ)",   "local"),
    "FC":   (r"^FC[123]",             "readout"),
    "PFR":  (r"^PFR",                 "readout"),
    "PFG":  (r"^PFG",                 "readout"),
    "PFL":  (r"^PFL[123]",            "output"),
}

OUT_PATH = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data", "fsb_layout.json")


def classify(hemibrain_type):
    """Return (family, role) for a hemibrain_type string, or (None, None)."""
    if not isinstance(hemibrain_type, str):
        return None, None
    for fam, (pat, role) in FAMILIES.items():
        if re.search(pat, hemibrain_type):
            return fam, role
    return None, None


def side_token(side):
    s = str(side).lower()
    if s.startswith("l"):
        return "L"
    if s.startswith("r"):
        return "R"
    return "C"  # center / unknown


def assign_columns(neurons):
    """Distribute each (type, side) group evenly across N_COLUMNS.

    Deterministic and stable: sort within group by root_id, then spread.
    """
    from collections import defaultdict
    groups = defaultdict(list)
    for n in neurons:
        groups[(n["type"], n["side"])].append(n)
    for key, members in groups.items():
        members.sort(key=lambda m: m["id"])
        k = len(members)
        for i, m in enumerate(members):
            # spread across columns; if k < N, use evenly spaced columns
            m["column"] = int(round(i * N_COLUMNS / max(k, 1))) % N_COLUMNS


def build_from_dataframe(df):
    neurons = []
    for _, row in df.iterrows():
        htype = row.get("hemibrain_type")
        fam, role = classify(htype)
        if fam is None:
            continue
        try:
            rid = int(row["root_id"])
        except (KeyError, TypeError, ValueError):
            continue
        neurons.append({
            "id": rid,
            "family": fam,
            "type": str(htype),
            "role": role,
            "side": side_token(row.get("side")),
        })
    return neurons


def synthetic_layout():
    """Representative per-type counts (order-of-magnitude, hemibrain-ish)."""
    spec = {
        "PFN":  (["PFNd", "PFNa", "PFNv", "PFNp_c"], "input", 20),
        "hDelta": (["hDeltaA", "hDeltaB", "hDeltaC", "hDeltaK", "hDeltaJ"], "local", 16),
        "vDelta": (["vDeltaA", "vDeltaB", "vDeltaC"], "local", 12),
        "FC":   (["FC1", "FC2", "FC3"], "readout", 16),
        "PFR":  (["PFR_a", "PFR_b"], "readout", 12),
        "PFG":  (["PFGs"], "readout", 16),
        "PFL":  (["PFL2", "PFL3"], "output", 12),
    }
    neurons = []
    rid = 1
    for fam, (types, role, per_type) in spec.items():
        for t in types:
            for side in ("L", "R"):
                for _ in range(per_type // 2):
                    neurons.append({"id": rid, "family": fam, "type": t,
                                    "role": role, "side": side})
                    rid += 1
    return neurons, True


def main():
    synthetic = False
    neurons = []
    try:
        from fafbseg import flywire
        print("Querying FlyWire annotation table (GitHub; no VPN needed) ...")
        # One broad regex over hemibrain_type catches all columnar families.
        pat = r"hemibrain_type:(PFN|hDelta|hΔ|vDelta|vΔ|FC[123]|PFR|PFG|PFL[123])"
        df = flywire.search_annotations(pat, regex=True)
        print(f"  got {len(df)} annotation rows")
        neurons = build_from_dataframe(df)
        print(f"  matched {len(neurons)} columnar neurons")
        if not neurons:
            raise RuntimeError("no columnar neurons matched; using synthetic fallback")
    except Exception as e:  # noqa: BLE001 - fallback is intentional
        print(f"  pull failed ({e!r}); using synthetic layout", file=sys.stderr)
        neurons, synthetic = synthetic_layout()

    assign_columns(neurons)

    # counts per type for the meta block
    from collections import Counter
    type_counts = Counter(n["type"] for n in neurons)
    family_counts = Counter(n["family"] for n in neurons)

    out = {
        "meta": {
            "n_columns": N_COLUMNS,
            "synthetic": synthetic,
            "n_neurons": len(neurons),
            "family_counts": dict(sorted(family_counts.items())),
            "type_counts": dict(sorted(type_counts.items())),
            "lane_order": ["PFN", "hDelta", "vDelta", "FC", "PFR", "PFG", "PFL"],
        },
        "neurons": neurons,
    }
    with open(OUT_PATH, "w") as fh:
        json.dump(out, fh, indent=1)

    print(f"\nWrote {OUT_PATH}")
    print(f"  synthetic={synthetic}  n_neurons={len(neurons)}")
    print(f"  families: {dict(sorted(family_counts.items()))}")
    print(f"  types:    {dict(sorted(type_counts.items()))}")


if __name__ == "__main__":
    main()
