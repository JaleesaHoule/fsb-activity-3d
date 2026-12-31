"""Inline the connectome data into the template -> fsb3d/fsb_3d_gui.html.

Run:  python pipeline/build.py           rebuild the page
      python pipeline/build.py --check   fail if the committed page is stale
"""
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
PAGE = ROOT / "fsb3d" / "fsb_3d_gui.html"


def render():
    html = (ROOT / "fsb3d" / "template.html").read_text(encoding="utf-8")
    for token, name in (("__LAYOUT__", "layout_embed.json"), ("__CONN__", "conn_embed.json"),
                        ("__MODEL__", "model_embed.json")):
        if html.count(token) != 1:
            raise SystemExit(f"template must contain {token} exactly once")
        html = html.replace(token, (ROOT / "data" / name).read_text(encoding="utf-8").strip())
    return html


if __name__ == "__main__":
    html = render()
    if "--check" in sys.argv[1:]:
        if PAGE.read_text(encoding="utf-8") != html:
            raise SystemExit("fsb_3d_gui.html is stale; run python pipeline/build.py")
        print("fsb_3d_gui.html is up to date")
    else:
        PAGE.write_text(html, encoding="utf-8")
        print(f"wrote {PAGE} ({len(html)} chars)")
