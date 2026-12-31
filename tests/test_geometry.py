"""Compass phases and hDelta arbors."""
import numpy as np
import pandas as pd
import pytest

import compute_phases as cp
import split_hdelta_arbors as arbors


def test_ring_is_recovered_from_synthetic_wiring():
    true = np.radians(np.random.default_rng(1).permutation(np.arange(0, 360, 10)))
    partner = np.radians(np.arange(0, 360, 15))

    class Net:
        def matrix(self, pre, post):
            a = true if pre == "EPG" else partner
            b = true if post == "EPG" else partner
            return np.exp(3 * np.cos(b[:, None] - a[None]))
    phase, radius, _ = cp.ring_phases(Net())
    # Zero and direction are arbitrary, so allow a rotation and a flip.
    fit = max(abs(np.exp(1j * (phase - s * true)).mean()) for s in (1, -1))
    assert fit > 0.999
    assert radius.min() > 0.9


def test_vector_ignores_cells_without_a_phase():
    z, n = cp.vector(np.array([[2.0, 5.0, 2.0]]), np.array([0.0, np.nan, np.pi / 2]))
    assert n[0] == 4 and np.degrees(np.angle(z[0])) == pytest.approx(45)


def test_committed_phases_reproduce(data, tmp_path, monkeypatch):
    for name in ("cx_neurons.csv", "cx_edges.csv.gz"):
        (tmp_path / name).symlink_to(data / name)
    monkeypatch.setattr("sys.argv", ["x", "--data", str(tmp_path)])
    cp.main()
    new, old = (pd.read_csv(d / "cx_phases.csv") for d in (tmp_path, data))
    assert (new["root_id"] == old["root_id"]).all()
    assert (new["phase_deg"].isna() == old["phase_deg"].isna()).all()
    gap = (new["phase_deg"] - old["phase_deg"] + 180) % 360 - 180
    assert gap.abs().max() < 0.5


@pytest.mark.parametrize("pre, post, harmonic", cp.OFFSET_CHECKS)
def test_left_right_offset_beats_shuffled_wiring(data, pre, post, harmonic):
    net = cp.Net(data)
    table = pd.read_csv(data / "cx_phases.csv").set_index("root_id")["phase_deg"]
    phases = {pre: np.radians(table.loc[net.ids(pre)].to_numpy())}
    got = cp.offset(net, phases, pre, post, harmonic, np.random.default_rng(0))
    assert got["consistency"] > got["shuffled_consistency_95th"]
    assert 60 < got["left_minus_right_deg"] < 100


def test_best_cut_separates_two_clusters():
    rng = np.random.default_rng(0)
    x = np.concatenate([rng.normal(0, 1, 50), rng.normal(20, 1, 200)])
    cut, quality = arbors.best_cut(x)
    assert (x < cut).sum() == 50 and quality > 0.95


def test_synapses_between_hdeltas_keep_both_arbors():
    # Cells 1 and 2 synapse twice, at x = 0 and x = 100; rows are out of order.
    syn = pd.DataFrame({"cell": [1, 1, 2, 2, 1], "pre": [1, 1, 1, 1, 9], "post": [2, 2, 2, 2, 1],
                        "x": [0, 100, 101, 1, 0], "y": 0, "z": 0,
                        "arbor": ["dendrite", "axon", "axon", "dendrite", "dendrite"]})
    edges, dist = arbors.split_edges(syn, {1, 2})
    got = {(r.pre, r.pre_arbor, r.post, r.post_arbor): r.weight for r in edges.itertuples()}
    assert got == {(1, "dendrite", 2, "dendrite"): 1, (1, "axon", 2, "axon"): 1, (9, "", 1, "dendrite"): 1}
    assert dist.max() == 1


def test_split_edges_add_up_to_the_original(data, edges):
    split = pd.read_csv(data / "hdelta_edges.csv.gz", keep_default_na=False)
    cells = set(pd.read_csv(data / "hdelta_arbors.csv")["root_id"])
    assert len(cells) == 189
    original = edges[edges["pre"].isin(cells) | edges["post"].isin(cells)]
    pd.testing.assert_series_equal(split.groupby(["pre", "post"])["weight"].sum(),
                                   original.set_index(["pre", "post"])["weight"].sort_index())


def test_hdeltab_arbors(data):
    cells = pd.read_csv(data / "hdelta_arbors.csv").query("type == 'hDeltaB'")
    assert len(cells) == 18 and cells["ok"].all()
    assert (cells["dendrite_in"] / (cells["dendrite_in"] + cells["dendrite_out"]) > 0.9).all()
    assert ((cells["dendrite_x_nm"] - cells["axon_x_nm"]).abs() > 30_000).all()
