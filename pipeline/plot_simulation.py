"""Draw the simulation summary figure. Called by simulate.py --plot."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

INK, MUTED, GRID = "#191919", "#666666", "#e4e4e4"
COLORS = {"airflow": "#257de0", "motion": "#f47230", "both": "#00b894"}
NAMES = {"airflow": "Airflow only", "motion": "Self-motion only", "both": "Both, same direction"}
LABEL = {"hDeltaB": "hΔB", "hDeltaC": "hΔC", "hDeltaJ": "hΔJ"}
FLOW_ROWS = [("PFNd", "hDeltaB", "axon"), ("PFNd", "hDeltaB", "dendrite"), ("PFNv", "hDeltaB", "dendrite"),
             ("hDeltaB", "hDeltaJ", "axon"), ("PFNa", "hDeltaJ", "dendrite"), ("PFNa", "hDeltaC", "dendrite"),
             ("FB6A", "hDeltaC", None), ("FB4D", "hDeltaJ", None)]


def draw(rates, flows, path):
    plt.rcParams.update({"font.family": "sans-serif", "font.size": 9, "text.color": INK,
                         "axes.labelcolor": MUTED, "xtick.color": MUTED, "ytick.color": MUTED,
                         "axes.edgecolor": GRID})
    fig = plt.figure(figsize=(10, 7.2), dpi=160, facecolor="white")
    grid = fig.add_gridspec(2, 6, height_ratios=[1, 1.15], hspace=0.42, wspace=1.1,
                            left=0.08, right=0.97, top=0.83, bottom=0.08)
    fig.text(0.08, 0.955, "Simulated response to airflow and self-motion", fontsize=13, weight="bold")
    fig.text(0.08, 0.925, "Averaged over eight headings. PFN tuning comes from recordings; everything after it uses FlyWire synapse counts.",
             color=MUTED)

    still = rates[rates["condition"] == "still"].set_index(["type", "direction"])["mean_rate"]
    for c, cell in enumerate(LABEL):
        ax = fig.add_subplot(grid[0, 2 * c:2 * c + 2])
        for cond, color in COLORS.items():
            b = rates[(rates["condition"] == cond) & (rates["type"] == cell)].sort_values("direction")
            x = np.append(b["direction"], 360.0)
            y = 100 * (b["mean_rate"].to_numpy() / still[cell].loc[b["direction"]].to_numpy() - 1)
            ax.plot(x, np.append(y, y[0]), color=color, solid_capstyle="round", label=NAMES[cond],
                    # wide and underneath, so a line it coincides with still shows
                    lw=5 if cond == "both" else 2, zorder=2 if cond == "both" else 3)
        ax.axhline(0, color=MUTED, lw=0.8)
        ax.set_title(LABEL[cell], loc="left", fontsize=10, weight="bold")
        ax.set_xticks([0, 90, 180, 270, 360], ["ahead", "right", "behind", "left", ""])
        ax.set_xlim(0, 360)
        ax.set_ylim(-75, 225)
        ax.set_yticks([-50, 0, 50, 100, 150, 200])
        ax.yaxis.set_major_formatter(lambda v, _: f"{v:+.0f}%" if v else "0")
        ax.grid(axis="y", color=GRID, lw=0.8)
        ax.set_axisbelow(True)
        ax.spines[["top", "right", "left", "bottom"]].set_visible(False)
        ax.tick_params(length=0, pad=7)
        if c == 0:
            ax.set_ylabel("Mean activity vs still")
            handles = ax.get_legend_handles_labels()
    fig.legend(*handles, loc="upper left", bbox_to_anchor=(0.073, 0.915), ncol=3, frameon=False,
               handlelength=1.4, columnspacing=1.6)

    ax = fig.add_subplot(grid[1, 1:5])
    dirs = [0, 90, 180, 270]
    def total(cond, pre, post, arbor, d):
        k = flows[(flows["condition"] == cond) & (flows["pre"] == pre) & (flows["post"] == post)
                  & (flows["direction"] == d)]
        return k.loc[k["post_arbor"].eq(arbor) if arbor else k.index == k.index, "flow"].sum()

    table = np.array([[100 * (total("both", *row, d) / total("still", *row, d) - 1) for d in dirs]
                      for row in FLOW_ROWS])
    top = np.ceil(abs(table).max() / 10) * 10
    cmap = matplotlib.colors.LinearSegmentedColormap.from_list("div", ["#257de0", "#efefef", "#ec4647"])
    ax.pcolormesh(table, cmap=cmap, vmin=-top, vmax=top, edgecolors="white", linewidth=2)
    for i, line in enumerate(table):
        for j, v in enumerate(line):
            ax.text(j + 0.5, i + 0.5, f"{v:+.0f}%", ha="center", va="center", color=INK, fontsize=8.5)
    ax.invert_yaxis()
    ax.set_xticks(np.arange(4) + 0.5, ["ahead", "right", "behind", "left"])
    ax.set_yticks(np.arange(len(FLOW_ROWS)) + 0.5,
                  [f"{LABEL.get(a, a)} → {LABEL[b]}{' ' + arbor if arbor else ' (inhibitory)'}" for a, b, arbor in FLOW_ROWS])
    ax.set_title("Change in signal carried by each connection, vs still (airflow and motion together)",
                 loc="left", fontsize=10, weight="bold", x=-0.25)
    ax.set_xlabel("Direction of travel, which is also where the air comes from")
    ax.spines[["top", "right", "left", "bottom"]].set_visible(False)
    ax.tick_params(length=0)
    fig.savefig(path)
    plt.close(fig)
    return path
