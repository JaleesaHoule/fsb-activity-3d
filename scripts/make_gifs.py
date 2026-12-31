"""Re-record the README GIFs. Needs Google Chrome, ffmpeg and `pip install playwright`.

The page's clock is replaced so that every captured frame advances the model by
exactly 1/FPS seconds, which makes playback real-time and recordings repeatable.

Run:  python scripts/make_gifs.py
"""
import subprocess
import sys
import tempfile
from pathlib import Path

from playwright.sync_api import sync_playwright

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from fsb3d import PAGE  # noqa: E402

FPS = 12.5
CLOCK = """
let now = 0, queue = [];
performance.now = () => now;
window.requestAnimationFrame = f => queue.push(f);
window.step = ms => { now += ms; const q = queue; queue = []; q.forEach(f => f(now)); };
"""


def set_slider(page, name, value):
    page.evaluate("([n, v]) => { const s = document.getElementById(n); s.value = v;"
                  " s.dispatchEvent(new Event('input')); }", [name, value])


def at(t, when):
    """True on the first frame at or after `when` seconds."""
    return when <= t < when + 1 / FPS - 1e-9


def steer(page, t):
    """Turn, move, then show the change from still while turning with the wind swinging."""
    if at(t, 1.0): page.keyboard.down("ArrowRight")
    if at(t, 2.2):
        page.keyboard.up("ArrowRight")
        page.keyboard.down("ArrowUp")
    if at(t, 3.6): page.click("#modeBtn")
    if 4.2 <= t <= 5.9: set_slider(page, "wdir", min(225, round(45 + 180 * (t - 4.2) / 1.6)))
    if at(t, 6.2): page.keyboard.down("ArrowLeft")
    if at(t, 7.0): page.keyboard.up("ArrowLeft")


def families(page, t):
    """Isolate families in turn while the slab rotates."""
    for k, family in enumerate(["PFN", "hΔ", "vΔ", "FC", "PFL"]):
        if at(t, 1.6 * k):
            page.click("#noneBtn")
            page.locator(".fambtn", has_text=family).click()


def record(browser, name, seconds, action, selector, width):
    page = browser.new_page(viewport={"width": 1180, "height": 760}, color_scheme="dark")
    page.add_init_script(CLOCK)
    page.goto(PAGE.as_uri())
    for _ in range(25):  # let the bumps settle
        page.evaluate("ms => step(ms)", 1000 / FPS)
    page.evaluate("cam.yaw = -0.9; cam.dist = 4.6")  # sweep across the broad face, zoomed in
    with tempfile.TemporaryDirectory() as tmp:
        for i in range(round(seconds * FPS)):
            action(page, i / FPS)
            page.evaluate("ms => step(ms)", 1000 / FPS)
            page.locator(selector).screenshot(path=f"{tmp}/{i:04d}.png")
        out = ROOT / "media" / f"{name}.gif"
        subprocess.run(
            ["ffmpeg", "-y", "-loglevel", "error", "-framerate", str(FPS), "-i", f"{tmp}/%04d.png",
             "-vf", f"scale={width}:-1:flags=lanczos,split[a][b];"
                    "[a]palettegen=max_colors=128:stats_mode=diff[p];"
                    "[b][p]paletteuse=dither=bayer:bayer_scale=4:diff_mode=rectangle",
             str(out)], check=True)
    page.close()
    print(f"wrote {out} ({out.stat().st_size / 1e6:.1f} MB)")


if __name__ == "__main__":
    with sync_playwright() as p:
        browser = p.chromium.launch(channel="chrome")
        record(browser, "steering", 8, steer, ".app", 880)
        record(browser, "families", 8, families, ".panels", 880)
        browser.close()
