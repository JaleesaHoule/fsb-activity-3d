"""Draw where the fan-shaped body sits in the brain: media/brain-{light,dark}.png.

Uses the 78 neuropil meshes that ship with fafbseg (JFRC2 template, CC0,
transformed to FlyWire space), so it needs no token or network access. The images behind FlyWire
are mirrored left to right; the front view is flipped back so that the fly's
right is on the viewer's left, as when facing it.

Run:  python scripts/draw_brain.py      # needs fafbseg and matplotlib
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.collections import PolyCollection  # noqa: E402
from matplotlib.colors import to_rgb  # noqa: E402

MEDIA = Path(__file__).resolve().parent.parent / "media"
THEMES = {  # background, text, muted text, darkest and lightest grey, fan-shaped body
    "light": ("#ffffff", "#191919", "#666666", 0.50, 0.93, "#257de0"),
    "dark": ("#131416", "#efefef", "#9c9c9c", 0.17, 0.52, "#4a9bf2"),
}
# Screen axes as (right, up, toward the viewer), from x (fly's right), y (down), z (back).
FRONT = np.array([[-1, 0, 0], [0, -1, 0], [0, 0, -1]], float)
SIDE = np.array([[0, 0, 1], [0, -1, 0], [-1, 0, 0]], float)      # front of the head on the left
LIGHT = np.array([-0.35, 0.55, 0.76])


def triangles(mesh, view):
    """Screen triangles, depth and brightness (0..1) of the faces turned to the viewer."""
    v = np.asarray(mesh.vertices, float) @ view.T / 1000        # micrometres
    f = np.asarray(mesh.faces)
    normal = np.cross(v[f[:, 1]] - v[f[:, 0]], v[f[:, 2]] - v[f[:, 0]])
    volume = np.einsum("ij,ij->i", v[f[:, 0]], np.cross(v[f[:, 1]], v[f[:, 2]])).sum()
    normal *= np.sign(volume)                                    # point outward
    smooth = np.zeros_like(v)
    for k in range(3):
        np.add.at(smooth, f[:, k], normal)
    smooth /= np.maximum(np.linalg.norm(smooth, axis=1, keepdims=True), 1e-9)
    shade = np.clip(smooth[f].mean(1) @ LIGHT, 0, 1)
    front = normal[:, 2] > 0
    return v[f][front][:, :, :2], v[f][front][:, :, 2].mean(1), shade[front]


def draw(ax, meshes, names, view, theme, see_through=True):
    """Shaded meshes, all grey but the fan-shaped body. With see_through it is drawn on
    top, as if the tissue in front of it were clear; otherwise by its true depth."""
    _, _, _, dark, light, blue = THEMES[theme]
    parts = []
    for name in names:
        tri, depth, shade = triangles(meshes[name], view)
        if name == "FB":
            color = np.clip(np.array(to_rgb(blue)) * (0.62 + 0.5 * shade[:, None]), 0, 1)
            depth = depth + (1e6 if see_through else 0)
        else:
            color = np.repeat((dark + (light - dark) * shade)[:, None], 3, axis=1)
        parts.append((tri, depth, color))
    tri, depth, color = (np.concatenate(p) for p in zip(*parts))
    order = np.argsort(depth)
    ax.add_collection(PolyCollection(tri[order], facecolors=color[order], edgecolors=color[order], linewidths=0.25))
    ax.set_aspect("equal")
    ax.autoscale_view()
    ax.axis("off")


def center(meshes, name, view):
    return (np.asarray(meshes[name].vertices, float).mean(0) @ view.T / 1000)[:2]


def label(ax, point, text, offset, color, **style):
    ax.annotate(text, point, xytext=offset, textcoords="offset points", color=color,
                ha="center", va="center", arrowprops={"arrowstyle": "-", "color": color, "lw": 0.9}, **style)


def scale_bar(ax, length, color):
    x0, x1 = ax.get_xlim()
    y0, y1 = ax.get_ylim()
    y = y0 - 0.03 * (y1 - y0)
    ax.plot([x0, x0 + length], [y, y], color=color, lw=2, solid_capstyle="butt", clip_on=False)
    ax.text(x0 + length / 2, y - 0.02 * (y1 - y0), f"{length} µm", color=color, ha="center", va="top", fontsize=8)
    ax.set_xlim(x0, x1)
    ax.set_ylim(y0, y1)


def figure(meshes, theme):
    bg, ink, muted, *_ = THEMES[theme]
    fig = plt.figure(figsize=(11, 7.6), dpi=150, facecolor=bg)
    whole = fig.add_axes([0.02, 0.49, 0.96, 0.44])
    side = fig.add_axes([0.05, 0.05, 0.36, 0.33])
    close = fig.add_axes([0.52, 0.05, 0.42, 0.33])
    draw(whole, meshes, meshes, FRONT, theme)
    draw(side, meshes, meshes, SIDE, theme)
    draw(close, meshes, ["PB", "EB", "NO", "FB"], FRONT, theme, see_through=False)
    for ax, title in ((whole, "Whole brain, from the front"), (side, "From the side"),
                      (close, "Central complex, from the front")):
        ax.set_title(title, loc="left", color=ink, fontsize=11, weight="bold", pad=8)
    fb = np.asarray(meshes["FB"].vertices, float) @ FRONT.T / 1000
    top = fb[fb[:, 1].argmax(), :2]
    label(whole, top - [0, 8], "fan-shaped body", (75, 62), ink, fontsize=10, weight="bold")
    whole.text(0.0, 0.02, "fly's right", transform=whole.transAxes, color=muted, fontsize=9)
    whole.text(1.0, 0.02, "fly's left", transform=whole.transAxes, color=muted, fontsize=9, ha="right")
    side.text(0.0, 0.99, "front", transform=side.transAxes, color=muted, fontsize=9)
    side.text(1.0, 0.99, "back", transform=side.transAxes, color=muted, fontsize=9, ha="right")
    small = {"fontsize": 9}
    pb = np.asarray(meshes["PB"].vertices, float) @ FRONT.T / 1000
    label(close, top - [0, 12], "fan-shaped body", (135, 4), ink, weight="bold", **small)
    label(close, pb[pb[:, 0].argmin(), :2] + [5, 0], "protocerebral bridge", (-72, 22), muted, **small)
    label(close, center(meshes, "EB", FRONT) - [14, 0], "ellipsoid body", (-150, -30), muted, **small)
    label(close, center(meshes, "NO", FRONT) - [-8, 12], "noduli", (110, -14), muted, **small)
    scale_bar(whole, 100, muted)
    scale_bar(side, 100, muted)
    scale_bar(close, 50, muted)
    path = MEDIA / f"brain-{theme}.png"
    fig.savefig(path, facecolor=bg)
    plt.close(fig)
    return path


if __name__ == "__main__":
    from fafbseg import flywire
    meshes = {str(n): flywire.get_neuropil_volumes(str(n)) for n in flywire.get_neuropil_volumes(None)}
    for theme in THEMES:
        print("wrote", figure(meshes, theme))
