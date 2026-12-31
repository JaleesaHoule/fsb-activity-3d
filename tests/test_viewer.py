"""The viewer page, its embedded data, and the launcher."""
import json
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

import pytest

import build
import embed_layout
import pull_layout
from fsb3d import PAGE, __main__ as launcher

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


@pytest.mark.skipif(CHROME is None, reason="Chrome is not installed")
def test_page_runs_in_chrome(tmp_path):
    """The script must get through setup and the frame loop, which fills these in."""
    out = tmp_path / "dom.html"
    with open(out, "wb") as fh:
        chrome = subprocess.Popen(
            [CHROME, "--headless=new", "--disable-gpu", "--no-sandbox", "--no-first-run",
             "--disable-background-networking", "--disable-component-update",
             f"--user-data-dir={tmp_path / 'profile'}", "--virtual-time-budget=2000", "--dump-dom", PAGE.as_uri()],
            stdout=fh, stderr=subprocess.DEVNULL)
    try:
        # Chrome can linger after printing the page, so wait for the page, not the process.
        deadline = time.monotonic() + 30
        while not out.read_bytes().rstrip().endswith(b"</html>") and time.monotonic() < deadline:
            time.sleep(0.1)
    finally:
        chrome.kill()
        chrome.wait()
    dom = out.read_text(encoding="utf-8")
    assert dom.count('class="subchip') == 38
    assert int(re.search(r'id="stAct"[^>]*>(\d+)<', dom).group(1)) > 0
    assert re.search(r'id="stHd"[^>]*>\d+°<', dom)
