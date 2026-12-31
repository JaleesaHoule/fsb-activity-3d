"""The simulation: stimulus geometry, network behaviour, and headline results."""
import json
from dataclasses import replace

import numpy as np
import pytest

from simulate import HDELTA, HEADINGS, REST, Params, Stimulus, fit_columns, tracking, wrap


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
    r = model.input_rates(Stimulus(travel=direction, travel_speed=1)) - model.input_rates(Stimulus())
    k = model.in_type == cell_type
    right, left = r[k & model.in_right].sum(), r[k & ~model.in_right].sum()
    assert max(right, left) == (right if louder == "right" else left) and max(right, left) > 0


def test_movement_gain_matches_lu_et_al(model):
    """1 + 5 * max(0, velocity along the preferred direction), so peak is 6 times rest."""
    k = np.flatnonzero((model.in_type == "PFNd") & model.in_right)
    at = lambda **s: model.input_rates(Stimulus(**s))[k]
    rest = at()
    assert at(travel=31, travel_speed=1) == pytest.approx(6 * rest)
    assert at(travel=31, travel_speed=0.5) == pytest.approx(3.5 * rest)
    assert at(travel=31 + 180, travel_speed=1) == pytest.approx(rest)      # never below rest
    assert REST == pytest.approx(1 / 6)


def test_airflow_only_drives_pfna(model):
    change = model.input_rates(Stimulus(airflow=30, airflow_speed=1)) - model.input_rates(Stimulus())
    assert np.any(change[model.in_type == "PFNa"]) and not np.any(change[model.in_type != "PFNa"])


def test_rates_are_bounded(model):
    r, inp = model.steady(Stimulus(travel_speed=1, airflow_speed=1))
    assert inp.min() >= 0 and inp.max() <= 1 and r.min() >= 0 and r.max() < 1


def test_run_settles_to_steady_state(model):
    stim = Stimulus(40, travel=90, travel_speed=1)
    rates = model.run([stim] * 300)
    assert rates[-1] == pytest.approx(model.steady(stim)[0], abs=1e-5)


def test_time_step_does_not_change_the_answer(model):
    stim = [Stimulus(travel_speed=1)]
    coarse = model.run(stim * 10)[-1]                    # 0.1 s
    fine = model.run(stim * 100, replace(model.params, dt=0.001))[-1]
    assert coarse == pytest.approx(fine, abs=0.02)


def test_silencing_removes_a_group(model):
    k = model.group == "fb_tangential"
    intact, silenced = model.steady(Stimulus())[0], model.steady(Stimulus(), silence=("fb_tangential",))[0]
    assert intact[k].any() and not silenced[k].any()
    assert silenced[~k].mean() > intact[~k].mean()       # they are mostly inhibitory


def test_flow_equals_the_drive_it_describes(model):
    r, inp = model.steady(Stimulus(travel_speed=1))
    flow = model.flow(r, inp).query("post == 'hDeltaB'")["flow"].sum()
    k = model.type == "hDeltaB"
    recurrent, feedforward = model.matrix(0.5)           # every synapse counts once
    drive = (recurrent @ r + feedforward @ inp) * model.total
    assert flow == pytest.approx(drive[k].sum())


def test_shuffling_keeps_synapse_counts(model):
    other = model.shuffled(np.random.default_rng(0))
    types = np.concatenate([model.type, model.in_type])
    assert not other.edges["pre"].equals(model.edges["pre"])
    count = lambda e: e["weight"].groupby([e["post"], types[e["pre"]]]).sum()
    assert count(other.edges).equals(count(model.edges))


def test_hdeltab_change_tracks_travel_only_with_real_wiring(model):
    go = lambda m: tracking(m, cell_types=["hDeltaB"], n=8)["hDeltaB"]["change"]
    real = go(model)
    shuffled = [go(model.shuffled(np.random.default_rng(s))) for s in range(5)]
    assert real < 30 and min(shuffled) > 2 * real


def test_result_fails_when_the_dendrite_dominates(model):
    """Guards the caveat in the docs: this depends on how the arbors combine."""
    assert tracking(model, Params(axon_weight=0.0), ["hDeltaB"], n=8)["hDeltaB"]["change"] > 80


def test_motion_suppresses_hdeltac_through_tangential_cells(model):
    """The wind and self-motion interaction described in the docs."""
    k = model.type == "hDeltaC"

    def change(silence=()):
        still, moving = (model.steady([Stimulus(h, travel_speed=v) for h in HEADINGS], silence=silence)[0][k].mean()
                         for v in (0, 1))
        return moving / still - 1
    assert change() < -0.3
    assert change(("fb_tangential",)) > -0.1


def test_committed_summary_matches_the_code(data, model):
    saved = json.loads((data / "sim_summary.json").read_text())
    assert saved["params"] == model.params.__dict__
    now = tracking(model)
    for t in HDELTA:
        assert now[t]["change"] == pytest.approx(saved["travel"][t]["change"], abs=0.3)
