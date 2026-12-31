"""The simulation: stimulus geometry, network behaviour, and headline results."""
import json
from dataclasses import replace

import numpy as np
import pytest

from simulate import Params, Stimulus, fit_columns, tracking_error, wrap


def test_flying_through_still_air_feels_like_headwind():
    s = Stimulus.from_world(heading=90, fly_dir=90, fly_speed=0.5)
    assert (s.travel, s.airflow) == pytest.approx((0, 0))
    assert (s.travel_speed, s.airflow_speed) == pytest.approx((0.5, 0.5))


def test_drifting_with_the_wind_feels_no_air():
    s = Stimulus.from_world(heading=0, fly_dir=90, fly_speed=0.5, wind_to=90, wind_speed=0.5)
    assert s.airflow_speed == pytest.approx(0) and s.travel == pytest.approx(90)


def test_wind_on_a_still_fly_comes_from_upwind():
    s = Stimulus.from_world(heading=0, wind_to=90, wind_speed=1)       # blowing to the right
    assert s.airflow == pytest.approx(-90) and s.travel_speed == 0


def test_fit_columns_recovers_known_geometry():
    rng = np.random.default_rng(0)
    x = rng.uniform(470e3, 580e3, 400)
    group = np.where(rng.random(400) < 0.5, "l", "r")
    phase = 200 + np.where(group == "l", 40, -40) - 360 * x / 90e3
    fit = fit_columns(x, phase, np.ones(400), group)
    assert fit["width_nm"] == 90e3 and fit["fit"] == pytest.approx(1)
    assert fit["shift_deg"] == {"l": 40.0, "r": -40.0}
    assert float(wrap(fit["centre_deg"] - 200)) == pytest.approx(0, abs=1)


@pytest.mark.parametrize("cell_type, direction, louder", [
    ("PFNd", 45, "right"), ("PFNd", -45, "left"), ("PFNv", 135, "left"), ("PFNv", -135, "right")])
def test_pfn_movement_tuning(model, cell_type, direction, louder):
    r = model.pfn_rates(Stimulus(travel=direction, travel_speed=1)) - model.pfn_rates(Stimulus())
    k = model.pfn_type == cell_type
    right, left = r[k & model.pfn_right].sum(), r[k & ~model.pfn_right].sum()
    assert max(right, left) == (right if louder == "right" else left) and max(right, left) > 0


def test_airflow_only_drives_pfna(model):
    change = model.pfn_rates(Stimulus(airflow=30, airflow_speed=1)) - model.pfn_rates(Stimulus())
    assert np.any(change[model.pfn_type == "PFNa"]) and not np.any(change[model.pfn_type != "PFNa"])


def test_rates_are_bounded_and_silent_without_input(model):
    r, pfn = model.steady(Stimulus(travel_speed=1, airflow_speed=1))
    assert pfn.min() >= 0 and r.min() >= 0 and r.max() < 1
    assert not model.steady(Stimulus(), silence=("PFNa", "PFNd", "PFNv"))[0].any()


def test_run_settles_to_steady_state(model):
    stim = Stimulus(40, travel=90, travel_speed=1)
    rates, _ = model.run([stim] * 400)
    assert rates[-1] == pytest.approx(model.steady(stim)[0], abs=1e-6)
    assert abs(rates[0] - rates[-1]).max() > 0.01        # it did have to move


def test_time_step_does_not_change_the_answer(model):
    stim = [Stimulus(travel_speed=1)]
    coarse = model.run(stim * 20)[0][-1]                 # 0.1 s
    fine = model.run(stim * 200, replace(model.params, dt=0.0005))[0][-1]
    assert coarse == pytest.approx(fine, abs=0.02)


def test_flow_equals_the_drive_it_describes(model):
    r, pfn = model.steady(Stimulus(travel_speed=1))
    flow = model.flow(r, pfn).query("post == 'hDeltaB' and post_arbor == 'axon'")["flow"].sum()
    k = model.hd_type == "hDeltaB"
    assert flow == pytest.approx((model.C_pfn[1][k] @ pfn + model.C_hd[1][k] @ r).sum())


def test_shuffling_keeps_synapse_counts(model):
    other = model.shuffled(np.random.default_rng(0))
    assert not np.array_equal(other.C_pfn, model.C_pfn)
    for t in ("PFNa", "PFNd", "PFNv"):
        k = model.pfn_type == t
        assert np.array_equal(other.C_pfn[:, :, k].sum(2), model.C_pfn[:, :, k].sum(2))


def test_hdeltab_change_tracks_travel_only_with_real_wiring(model):
    real = tracking_error(model, n=8)["change"]
    shuffled = [tracking_error(model.shuffled(np.random.default_rng(s)), n=8)["change"] for s in range(5)]
    assert real < 25 and min(shuffled) > 2 * real


def test_result_fails_when_the_dendrite_dominates(model):
    """Guards the caveat in the docs: this depends on how the arbors combine."""
    assert tracking_error(model, Params(axon_weight=0.0), n=8)["change"] > 90


def test_committed_summary_matches_the_code(data, model):
    saved = json.loads((data / "sim_summary.json").read_text())
    assert saved["params"] == model.params.__dict__
    now = tracking_error(model)
    assert now == pytest.approx(saved["travel_error_deg"]["hDeltaB"], abs=0.3)
