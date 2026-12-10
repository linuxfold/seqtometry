"""Plot held-out population metrics from evaluate_tissue_recovery.py."""

import argparse
import csv
from pathlib import Path
import matplotlib

matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D


def main(directory):
    with (directory / "population-recovery.csv").open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    by = {(r["cell_type"], r["method"]): r for r in rows}
    labels = sorted(
        {r["cell_type"] for r in rows},
        key=lambda t: -int(by[t, "gate_derived"]["positive"]),
    )
    aliases = {
        "basal epithelial cell of tracheobronchial tree": "Tracheobronchial basal epithelial",
        "smooth muscle cell of trachea": "Tracheal smooth muscle",
    }
    figure, axes = plt.subplots(1, 2, figsize=(11.8, 7.1), sharey=True)
    figure.subplots_adjust(left=0.299, right=0.964, bottom=0.18, top=0.79, wspace=0.12)
    xcolor = "#243642"
    palette = {
        "named_default": ("#334d65", "o", -0.22),
        "best_of_top10": ("#c06d21", "s", 0),
        "gate_derived": ("#147968", "D", 0.22),
    }
    for ax, metric, title in zip(
        axes,
        ["average_precision", "f1"],
        ["Average precision", "F1 at discovery threshold"],
    ):
        ax.set_axisbelow(True)
        ax.set_ylim(len(labels) - 0.5, -0.55)
        ax.set_xlim(-0.026, 1.026)
        ax.set_xticks([0, 0.25, 0.5, 0.75, 1.0])
        ax.grid(axis="x", lw=0.65, color="#d6dddf")
        ax.spines[["top", "right", "left"]].set_visible(False)
        ax.spines["bottom"].set_color("#b1bec2")
        ax.tick_params(axis="y", length=0, pad=10, labelsize=10)
        ax.tick_params(axis="x", length=0, colors=xcolor, pad=7)
        ax.set_title(
            title, loc="left", fontsize=12, fontweight="bold", color=xcolor, pad=11
        )
        for i, t in enumerate(labels):
            ax.axhline(i + 0.5, color="#e6ebec", lw=0.5, zorder=0)
            npos = int(by[t, "best_of_top10"]["positive"])
            if not npos:
                ax.text(
                    0.018,
                    i,
                    "Absent from held-out pool",
                    va="center",
                    fontsize=9,
                    color="#667d84",
                )
                continue
            if metric == "average_precision":
                ax.scatter(
                    float(by[t, "gate_derived"]["prevalence"]),
                    i,
                    s=85,
                    marker="|",
                    lw=1.6,
                    color="#758a93",
                    zorder=2,
                )
            for method, (color, marker, dy) in palette.items():
                v = by[t, method][metric]
                if v:
                    ax.scatter(
                        float(v), i + dy, s=32, marker=marker, color=color, zorder=3
                    )
    axes[0].set_yticks(
        range(len(labels)),
        [
            f"{aliases.get(t, t.capitalize())}  ({by[t, 'best_of_top10']['positive']})"
            for t in labels
        ],
    )
    figure.text(
        0.023,
        0.95,
        "Signature recovery in held-out mouse trachea",
        fontsize=19,
        color=xcolor,
        weight="bold",
    )
    figure.text(
        0.024,
        0.902,
        "One-vs-rest discrimination and gate performance on a separate donor pool. Counts are held-out positives after QC.",
        fontsize=10.4,
        color="#465b65",
    )
    legend = [
        Line2D(
            [],
            [],
            marker=palette[k][1],
            linestyle="",
            color=palette[k][0],
            markersize=6,
            label=label,
        )
        for k, label in [
            ("named_default", "Prespecified named default"),
            ("best_of_top10", "Discovery fit among top 10 suggestions"),
            ("gate_derived", "Gate-derived signature"),
        ]
    ]
    legend.append(
        Line2D(
            [],
            [],
            marker="|",
            linestyle="",
            color="#758a93",
            markersize=9,
            label="Class prevalence",
        )
    )
    figure.legend(
        handles=legend,
        loc="lower left",
        bbox_to_anchor=(0.015, 0.055),
        frameon=False,
        ncol=2,
        fontsize=10,
        columnspacing=2,
        handletextpad=0.4,
    )
    figure.text(
        0.024,
        0.022,
        "A missing named-default point indicates no prespecified catalog equivalent. All gate thresholds were fixed in discovery.",
        fontsize=9,
        color="#536871",
    )
    figure.savefig(directory / "population-recovery.png", dpi=170, facecolor="white")
    plt.close(figure)


def plot_ranked_gates(directory):
    with (directory / "blind-recommendations.csv").open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    figure, ax = plt.subplots(figsize=(10.6, 6.5))
    figure.subplots_adjust(left=0.44, right=0.96, bottom=0.16, top=0.78)
    aliases = {
        "basal epithelial cell of tracheobronchial tree": "basal epithelial",
        "mesenchymal progenitor cell": "mesenchymal progenitor",
    }
    axis_labels = []
    for i, r in enumerate(rows):
        name = r["signature"].removeprefix("Mouse · ")
        assigned = aliases.get(r["discovery_majority"], r["discovery_majority"])
        axis_labels.append(f"{int(r['rank']):>2}.  {name}   →   {assigned}")
        precision = float(r["precision"]) if r["precision"] else None
        recall = float(r["recall"]) if r["recall"] else None
        if int(r["positive"]) == 0:
            ax.text(
                0.01,
                i,
                "Discovery label absent in holdout",
                va="center",
                color="#596f76",
                fontsize=9,
            )
            continue
        if precision is not None and recall is not None:
            ax.plot([precision, recall], [i, i], color="#cdd6d8", zorder=1, lw=2)
        for v, mark, color in [(precision, "o", "#147968"), (recall, "s", "#b56823")]:
            if v is not None:
                ax.scatter(v, i, marker=mark, s=40, color=color, zorder=3)
    ax.set_ylim(len(rows) - 0.6, -0.4)
    ax.set_xlim(-0.02, 1.02)
    ax.set_xticks([0, 0.25, 0.5, 0.75, 1.0])
    ax.set_yticks(range(len(rows)), axis_labels)
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.spines["bottom"].set_color("#a8b8bc")
    ax.tick_params(axis="y", length=0, pad=10, labelsize=9.3)
    ax.tick_params(axis="x", length=0, pad=7)
    ax.grid(axis="x", lw=0.65, color="#d8e0e0")
    ax.set_axisbelow(True)
    figure.text(
        0.026,
        0.95,
        "The first ten suggestions in the discovery pool",
        size=18,
        weight="bold",
        color="#243642",
    )
    figure.text(
        0.026,
        0.898,
        "Each signature gated its highest-scoring discovery decile. Its cutoff and most common atlas label were then frozen.",
        size=10,
        color="#455d68",
    )
    figure.text(
        0.033,
        0.818,
        "Ranked signature   →   discovery plurality",
        size=10,
        weight="bold",
        color="#344a55",
    )
    ax.set_title(
        "Held-out performance for that atlas label",
        loc="left",
        size=11,
        weight="bold",
        color="#344a55",
        pad=14,
    )
    entries = [
        Line2D([], [], linestyle="", marker=m, color=c, label=l)
        for m, c, l in [("o", "#147968", "Precision"), ("s", "#b56823", "Recall")]
    ]
    figure.legend(
        handles=entries,
        loc="lower left",
        bbox_to_anchor=(0.02, 0.055),
        ncol=2,
        frameon=False,
    )
    figure.text(
        0.026,
        0.031,
        "Atlas labels were first consulted after discovery gates were drawn. Repeated labels represent independent overlapping gates.",
        size=9,
        color="#536871",
    )
    figure.savefig(directory / "suggestion-recovery.png", dpi=170, facecolor="white")
    plt.close(figure)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("directory", type=Path)
    destination = cli.parse_args().directory
    main(destination)
    plot_ranked_gates(destination)
