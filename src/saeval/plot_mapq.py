"""
Plot fraction of mapped reads against the error rate of mapped reads at each
MAPQ threshold (like Fig. 2 of the minibwa paper). The x axis (error rate)
grows to the right. One panel per read length, one curve per tool and mode.

Input files are the TSVs written by saeval.mapq_curve, named
runs/{program}/{dataset}-{genome}-{read_length}/{ends}.{bam,paf}.mapq.tsv
"""
import argparse
import math
from pathlib import Path

import matplotlib

matplotlib.use("PDF")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

from .plots import configure

LABELED_MAPQS = (0, 5, 10, 20, 60)
MODE_LINESTYLES = {"align": "-", "map": "--"}


def read_tsv(path: Path):
    """Return (total, {mapq: (mapped, wrong)})"""
    counts = {}
    total = None
    with open(path) as f:
        for line in f:
            fields = line.split()
            if line.startswith("#"):
                if fields[1] == "total":
                    total = int(fields[2])
                continue
            if fields[0] == "mapq":
                continue
            counts[int(fields[0])] = (int(fields[1]), int(fields[2]))
    if total is None:
        raise ValueError(f"{path}: missing '# total' line")
    return total, counts


def parse_path(path: Path):
    """Return (program, read_length, mode)"""
    program = path.parts[-3]
    read_length = int(path.parts[-2].rsplit("-", 1)[1])
    mode = "map" if ".paf." in path.name else "align"
    return program, read_length, mode


def threshold_curve(total: int, counts: dict):
    """
    Return a list of (threshold, fraction mapped, error rate) for all MAPQ
    thresholds that occur in the data plus the labeled ones, from the highest
    threshold to the lowest
    """
    thresholds = sorted(set(counts) | set(LABELED_MAPQS), reverse=True)
    mapqs = sorted(counts, reverse=True)
    points = []
    mapped = wrong = 0
    i = 0
    for t in thresholds:
        while i < len(mapqs) and mapqs[i] >= t:
            m, w = counts[mapqs[i]]
            mapped += m
            wrong += w
            i += 1
        if mapped > 0 and total > 0:
            points.append((t, mapped / total, wrong / mapped))
    return points


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--config", "-c", help="YAML configuration")
    parser.add_argument("--title", default="")
    parser.add_argument("--output", "-o", type=Path, required=True, help="Output PDF")
    parser.add_argument("tsvs", nargs="+", type=Path)
    args = parser.parse_args()

    palette, _, _, tools, _ = configure(args.config)

    curves = {}  # read_length -> list of (program, mode, points)
    for path in args.tsvs:
        program, read_length, mode = parse_path(path)
        total, counts = read_tsv(path)
        curves.setdefault(read_length, []).append((program, mode, threshold_curve(total, counts)))

    tool_order = list(tools)
    read_lengths = sorted(curves)
    ncols = min(len(read_lengths), 5)
    nrows = math.ceil(len(read_lengths) / ncols)
    fig, axes = plt.subplots(nrows, ncols, figsize=(4.2 * ncols, 3.8 * nrows), squeeze=False)

    for ax in axes.flat[len(read_lengths):]:
        ax.set_visible(False)

    for ax, read_length in zip(axes.flat, read_lengths):
        panel = sorted(
            curves[read_length],
            key=lambda c: (tool_order.index(c[0]) if c[0] in tool_order else len(tool_order), c[1]),
        )
        nonzero = [e for _, _, points in panel for _, _, e in points if e > 0]
        # Error rate 0 cannot be shown on a log scale: draw it at a floor value
        floor = 10 ** (math.floor(math.log10(min(nonzero))) - 1) if nonzero else 1e-6
        for program, mode, points in panel:
            if not points:
                continue
            color = palette.get(program, "gray")
            xs = [max(e, floor) for _, _, e in points]
            ys = [f for _, f, _ in points]
            ax.plot(xs, ys, linestyle=MODE_LINESTYLES[mode], color=color, linewidth=1.5, alpha=0.8)
            for t, f, e in points:
                if t in LABELED_MAPQS:
                    x = max(e, floor)
                    ax.plot([x], [f], marker="o", markersize=3.5, color=color, linestyle="none")
                    ax.annotate(
                        str(t), (x, f), xytext=(3, 3), textcoords="offset points", fontsize=7, color=color
                    )
        ax.axvline(floor, color="gray", linestyle=":", linewidth=0.8)
        ax.set_xscale("log")
        ax.set_xlim(left=floor / 2)
        ax.set_title(f"read length {read_length}")
        ax.grid(True, which="major", alpha=0.3)
        ax.set_xlabel("Error rate of mapped reads")
        ax.set_ylabel("Fraction of mapped reads")

    present = {(program, mode) for c in curves.values() for program, mode, _ in c}
    handles = [
        Line2D([], [], color=palette.get(p, "gray"), linewidth=2, label=tools.get(p, p))
        for p in tool_order + sorted({p for p, _ in present} - set(tool_order))
        if any(p == q for q, _ in present)
    ]
    modes = sorted({m for _, m in present})
    if len(modes) > 1:
        handles += [Line2D([], [], color="black", linestyle=MODE_LINESTYLES[m], label=m) for m in modes]
    fig.legend(handles=handles, loc="center left", bbox_to_anchor=(1.0, 0.5), frameon=False)
    fig.suptitle(
        f"{args.title}\nLabels: MAPQ threshold; dotted line: zero errors".strip()
    )
    fig.tight_layout()
    fig.savefig(args.output, bbox_inches="tight")


if __name__ == "__main__":
    main()
