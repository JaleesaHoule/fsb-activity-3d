"""Pulling the network: transmitter signs, query splitting, committed data."""
import json
import sys
import types

import numpy as np
import pandas as pd
import pytest

import pull_hdelta_synapses
import pull_model_edges as pull


def cells(rows):
    df = pd.DataFrame(rows, columns=["type", "known_nt", "top_nt"])
    return pull.assign_transmitters(df)[["nt", "sign", "nt_source"]].values.tolist()


def test_parse_known():
    assert pull.parse_known("glutamate, Nplp1, acetylcholine-negative; gaba-negative") == (
        {"glutamate"}, {"acetylcholine", "gaba"})
    assert pull.parse_known(np.nan) == (set(), set())


def test_curated_label_beats_prediction():
    assert cells([("LNOa", "glutamate, gaba-negative", "gaba")]) == [["glutamate", -1, "curated"]]


def test_missing_label_is_borrowed_from_the_type():
    assert cells([("PFNp", "acetylcholine", "serotonin"), ("PFNp", None, "serotonin")])[1] == [
        "acetylcholine", 1, "curated_type"]


def test_untyped_cells_do_not_share_labels():
    assert cells([("", "gaba", "gaba"), ("", None, "acetylcholine")])[1] == ["acetylcholine", 1, "predicted"]


def test_prediction_is_pooled_and_can_be_ruled_out():
    assert [r[1] for r in cells([("X", None, "gaba"), ("X", None, "gaba"), ("X", None, "acetylcholine")])] == [-1] * 3
    assert cells([("EL", "octopamine, gaba-negative", "gaba")])[0][1:] == [0, "unresolved"]


def test_conflicting_labels_use_the_prediction_or_stay_unsigned():
    both = "glutamate; glutamate, acetylcholine"
    assert cells([("FB1D", both, "glutamate")])[0][1] == -1
    assert cells([("FB1D", both, "serotonin")])[0][1] == 0


@pytest.mark.parametrize("name, sub_class, group", [
    ("PFNa", None, "columnar"), ("FB4C", "tangential", "fb_tangential"), ("Delta7", None, "bridge_local"),
    ("EL", "columnar", "compass"), ("ER4d", "ring neuron", "ring"), ("ExR1", None, "extrinsic_ring"),
    ("LNOa", "LNOa", "noduli_input"), ("", "tangential", "fb_tangential"), ("SA1", None, "other")])
def test_group_of(name, sub_class, group):
    assert pull.group_of(name, sub_class) == group


def fake_connectivity(n_rows, calls):
    def get_connectivity(ids, **kwargs):
        calls.append(len(ids))
        assert kwargs["materialization"] == 783 and not kwargs["downstream"]
        return pd.concat([pd.DataFrame({"pre": np.arange(n_rows) + 720575940000000001, "post": i, "weight": 2})
                          for i in ids], ignore_index=True)
    return types.SimpleNamespace(get_connectivity=get_connectivity)


def test_large_queries_are_split_without_losing_rows(monkeypatch):
    monkeypatch.setattr(pull, "MAX_ROWS", 25)
    calls = []
    ids = [720575940600000000 + i for i in range(8)]
    got = pd.concat(pull.fetch_inputs(fake_connectivity(10, calls), ids))
    assert calls == [8, 4, 2, 2, 4, 2, 2]
    assert len(got) == 80 and set(got["post"]) == set(ids)


def test_possibly_truncated_result_stops_the_pull(monkeypatch):
    monkeypatch.setattr(pull, "MAX_ROWS", 25)
    with pytest.raises(SystemExit, match="truncated"):
        pull.fetch_inputs(fake_connectivity(30, []), [1, 2])


def test_pull_edges_separates_model_input_from_total():
    ids = [720575940000000001, 720575940000000002]      # also two of the fake sources
    neurons = pd.DataFrame({"root_id": ids})
    edges, totals = pull.pull_edges(fake_connectivity(10, []), neurons)
    assert totals.tolist() == [20, 20]
    assert edges["weight"].sum() == 8 and set(edges["pre"]) == set(ids)
    assert edges["pre"].dtype == "int64"                # IDs do not survive as floats


def test_hdelta_pull_uses_the_cells_own_side(tmp_path, monkeypatch):
    h, p = 720575940000000001, 720575940000000003
    pd.DataFrame({"root_id": [h, p], "type": ["hDeltaB", "PFNd"], "syn_in_total": [2, 0]}).to_csv(
        tmp_path / "cx_neurons.csv", index=False)
    pd.DataFrame({"pre": [p, h], "post": [h, p], "weight": [1, 1]}).to_csv(tmp_path / "cx_edges.csv.gz", index=False)
    syn = pd.DataFrame({"pre": [p, h, 99], "post": [h, p, h], "pre_x": [1, 2, 3], "pre_y": 0, "pre_z": 0,
                        "post_x": [10, 20, 30], "post_y": 0, "post_z": 0})
    flywire = types.SimpleNamespace(get_synapses=lambda ids, pre, post, **k: syn[
        (syn["pre"].isin(ids) & pre) | (syn["post"].isin(ids) & post)])
    monkeypatch.setitem(sys.modules, "fafbseg", types.SimpleNamespace(flywire=flywire))
    monkeypatch.setenv("HOME", str(tmp_path))           # so no real token is read
    monkeypatch.setattr(sys, "argv", ["x", "--data", str(tmp_path)])
    pull_hdelta_synapses.main()
    out = pd.read_csv(tmp_path / "hdelta_synapses.csv.gz").set_index("pre")
    assert len(out) == 2                                # the partner outside the model is dropped
    assert out.at[p, "x"] == 10 and out.at[h, "x"] == 2


def test_committed_network_is_consistent(data, neurons, edges):
    meta = json.loads((data / "cx_meta.json").read_text())
    assert neurons["root_id"].is_unique and len(neurons) == meta["n_neurons"]
    assert not edges.duplicated(["pre", "post"]).any() and len(edges) == meta["n_edges"]
    assert set(edges["pre"]) | set(edges["post"]) <= set(neurons["root_id"])
    received = edges.groupby("post")["weight"].sum().reindex(neurons["root_id"]).fillna(0)
    assert (received.to_numpy() == neurons["syn_in_model"]).all()
    assert (neurons["syn_in_model"] <= neurons["syn_in_total"]).all()


def test_viewer_cells_are_in_the_network(data, neurons):
    layout = json.loads((data / "fsb_layout.json").read_text())
    assert {n["id"] for n in layout["neurons"]} <= set(neurons["root_id"])
