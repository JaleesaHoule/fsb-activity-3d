"""The viewer page, its embedded data, and the launcher."""
import json
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import pytest

import build
import embed_layout
import pull_layout
from fsb3d import PAGE, __main__ as launcher
from simulate import Stimulus

CHROME = next((c for c in ("/Applications/Google Chrome.app/Contents/MacOS/Google Chrome",
                           shutil.which("google-chrome"), shutil.which("chromium")) if c and Path(c).exists()), None)


def test_committed_page_is_up_to_date():
    assert PAGE.read_text(encoding="utf-8") == build.render()


def test_page_makes_no_network_requests():
    assert not re.findall(r"""(?:src|href)=["']https?:|fetch\(|XMLHttpRequest|@import""", build.render())


def test_embedded_layout_matches_source(data):
    layout = json.loads((data / "fsb_layout.json").read_text())
    embedded = json.loads((data / "layout_embed.json").read_text())
    assert embedded == embed_layout.compact(layout)
    assert len(embedded["fam"]) == layout["meta"]["n_neurons"] == 1360


def test_synthetic_layout_is_refused(data):
    layout = json.loads((data / "fsb_layout.json").read_text())
    layout["meta"]["synthetic"] = True
    with pytest.raises(SystemExit):
        embed_layout.compact(layout)


def test_connectivity_matrix_shape(data):
    conn = json.loads((data / "conn_embed.json").read_text())
    n = len(conn["subtypes"])
    assert n == 38 == len(conn["family"]) == len(conn["W"])
    assert {len(row) for row in conn["W"]} == {n}
    assert sum(conn["counts"].values()) == 1360


@pytest.mark.parametrize("name, family", [
    ("PFNd", "PFN"), ("hDeltaB", "hDelta"), ("hΔB", "hDelta"), ("vDeltaA_a", "vDelta"),
    ("FC2A", "FC"), ("PFL3", "PFL"), ("FB4C", None), ("EPG", None), (None, None)])
def test_classify(name, family):
    assert pull_layout.classify(name)[0] == family


def test_columns_are_spread_evenly_and_do_not_depend_on_order():
    cells = [{"id": i, "type": "PFNd", "side": "L"} for i in range(16)]
    pull_layout.assign_columns(cells)
    assert sorted(c["column"] for c in cells) == list(range(16))
    again = [{"id": i, "type": "PFNd", "side": "L"} for i in reversed(range(16))]
    pull_layout.assign_columns(again)
    assert {c["id"]: c["column"] for c in again} == {c["id"]: c["column"] for c in cells}


def test_launcher_opens_browser(monkeypatch):
    opened = []
    monkeypatch.setattr(launcher.webbrowser, "open", opened.append)
    monkeypatch.setattr(sys, "argv", ["fsb3d", "--browser"])
    launcher.main()
    assert opened == [PAGE.as_uri()]


def test_launcher_falls_back_without_pywebview(monkeypatch, capsys):
    opened = []
    monkeypatch.setattr(launcher.webbrowser, "open", opened.append)
    monkeypatch.setitem(sys.modules, "webview", None)
    monkeypatch.setattr(sys, "argv", ["fsb3d"])
    launcher.main()
    assert opened == [PAGE.as_uri()] and "pywebview" in capsys.readouterr().out


def dump_dom(page, tmp_path):
    """The page's DOM after two seconds of running it in headless Chrome."""
    out = tmp_path / "dom.html"
    with open(out, "wb") as fh:
        chrome = subprocess.Popen(
            [CHROME, "--headless=new", "--disable-gpu", "--no-sandbox", "--no-first-run",
             "--disable-background-networking", "--disable-component-update",
             f"--user-data-dir={tmp_path / 'profile'}", "--virtual-time-budget=2000", "--dump-dom", page.as_uri()],
            stdout=fh, stderr=subprocess.DEVNULL)
    try:
        # Chrome can linger after printing the page, so wait for the page, not the process.
        deadline = time.monotonic() + 30
        while not out.read_bytes().rstrip().endswith(b"</html>") and time.monotonic() < deadline:
            time.sleep(0.1)
    finally:
        chrome.kill()
        chrome.wait()
    return out.read_text(encoding="utf-8")


needs_chrome = pytest.mark.skipif(CHROME is None, reason="Chrome is not installed")


@needs_chrome
def test_page_runs_in_chrome(tmp_path):
    """The script must get through setup and the frame loop, which fills these in."""
    dom = dump_dom(PAGE, tmp_path)
    assert dom.count('class="subchip') == 38
    assert int(re.search(r'id="stAct"[^>]*>(\d+)<', dom).group(1)) > 0
    assert re.search(r'id="stAir"[^>]*>135° L<', dom)       # wind toward 45 degrees, heading 0


@needs_chrome
def test_viewer_runs_the_same_model_as_python(tmp_path, model):
    """Settle the page's network on several stimuli and compare every cell."""
    cases = [Stimulus(), Stimulus(30, travel=0, travel_speed=1), Stimulus(200, travel=140, travel_speed=0.6),
             Stimulus(75, airflow=-60, airflow_speed=1), Stimulus(310, 90, 0.8, -20, 0.5)]
    js = [{"heading": c.heading, "travel": c.travel, "travelSpeed": c.travel_speed,
           "airflow": c.airflow, "airflowSpeed": c.airflow_speed} for c in cases]
    probe = """<script>{const out=%s.map(st=>{const r=new Float32Array(NS+NI);setInputs(r,st);
      for(let k=0;k<400;k++)stepNet(r,.02);return [...r].map(v=>+v.toFixed(6));});
      const e=document.createElement("pre");e.id="probe";e.textContent=JSON.stringify(out);document.body.append(e);}</script>"""
    page = tmp_path / "probe.html"
    page.write_text(PAGE.read_text(encoding="utf-8").replace("</body>", probe % json.dumps(js) + "</body>"),
                    encoding="utf-8")
    got = np.array(json.loads(re.search(r'<pre id="probe">(.*?)</pre>', dump_dom(page, tmp_path)).group(1)))
    assert got.T == pytest.approx(np.vstack(model.steady(cases)), abs=1e-4)


def test_embedded_model_is_up_to_date(data):
    import embed_model
    saved, now = json.loads((data / "model_embed.json").read_text()), embed_model.build()
    assert saved.keys() == now.keys()
    for key, value in now.items():
        if isinstance(value, list) and isinstance(value[0], float):
            assert saved[key] == pytest.approx(value, abs=2e-3), key
        elif key != "in_phase":
            assert saved[key] == value, key


def test_measured_positions_separate_the_layers(data):
    """PFN cells contact hDelta cells ventrally, FC cells further up."""
    m = json.loads((data / "model_embed.json").read_text())
    cells = json.loads((data / "fsb_layout.json").read_text())["neurons"]
    height = lambda family: np.median([h for h, n in zip(m["h"], cells) if h >= 0 and n["family"] == family])
    assert height("PFN") + 0.1 < height("FC")
    assert sum(x >= 0 for x in m["x"]) > 900
