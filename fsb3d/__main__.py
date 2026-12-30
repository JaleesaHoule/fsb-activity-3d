"""Open the viewer: `python -m fsb3d` (desktop window) or `--browser`."""
import argparse
import webbrowser

from . import PAGE


def main():
    parser = argparse.ArgumentParser(prog="fsb3d", description="Fan-shaped body 3D activity viewer")
    parser.add_argument("--browser", action="store_true",
                        help="open in the default web browser instead of a desktop window")
    args = parser.parse_args()

    if not args.browser:
        try:
            import webview
        except ImportError:
            print("pywebview is not installed, so opening in your browser instead.\n"
                  'For a desktop window: pip install -e ".[gui]"')
        else:
            webview.create_window("Fan-shaped body · 3D activity", url=PAGE.as_uri(),
                                  width=1280, height=860, min_size=(720, 600))
            webview.start()
            return
    webbrowser.open(PAGE.as_uri())


if __name__ == "__main__":
    main()
