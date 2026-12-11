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

# Highest threshold drawn. Above it, single MAPQ values have too few reads for
# their error rate to be measured, so the curve ends at "MAPQ >= MAX_THRESHOLD"
# (the same pooling as in saeval.mapq_metrics).
MAX_THRESHOLD = 40
LABELED_MAPQS = (0, 5, 10, 20, MAX_THRESHOLD)
MODE_LINESTYLES = {"align": "-", "map": "--"}
# With n reads and no errors, the 95% upper bound on the error rate is ~3/n
# ("rule of three"). That is the resolution limit of n reads: error rates
# below it (including 0) are drawn at 3/n and marked as upper limits.
RULE_OF_THREE = 3.0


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
    Return a list of (threshold, fraction mapped, error rate, mapped reads) for
    all MAPQ thresholds up to MAX_THRESHOLD that occur in the data plus the
    labeled ones, from the highest threshold to the lowest
    """
    thresholds = sorted({t for t in counts if t <= MAX_THRESHOLD} | set(LABELED_MAPQS), reverse=True)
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
            points.append((t, mapped / total, wrong / mapped, mapped))
    return points


def resolution_limit(mapped: int) -> float:
    return min(1.0, RULE_OF_THREE / mapped)


def plotted_error(error: float, mapped: int) -> float:
    """Error rate to draw: the observed one, but not below the resolution limit 3/n"""
    return max(error, resolution_limit(mapped))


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
        for program, mode, points in panel:
            if not points:
                continue
            color = palette.get(program, "gray")
            xs = [plotted_error(e, m) for _, _, e, m in points]
            ys = [f for _, f, _, _ in points]
            ax.plot(xs, ys, linestyle=MODE_LINESTYLES[mode], color=color, linewidth=1.5, alpha=0.8)
            for t, f, e, m in points:
                if t in LABELED_MAPQS:
                    x = plotted_error(e, m)
                    marker = "o" if e > resolution_limit(m) else "<"
                    ax.plot([x], [f], marker=marker, markersize=4, color=color, linestyle="none")
                    ax.annotate(
                        str(t), (x, f), xytext=(3, 3), textcoords="offset points", fontsize=7, color=color
                    )
        ax.set_xscale("log")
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
    handles += [
        Line2D([], [], color="black", marker="o", markersize=4, linestyle="none", label="observed error rate"),
        Line2D(
            [], [], color="black", marker="<", markersize=4, linestyle="none",
            label="error rate <= 3 / n_reads",
        ),
    ]
    fig.legend(handles=handles, loc="center left", bbox_to_anchor=(1.0, 0.5), frameon=False)
    fig.suptitle(
        f"{args.title}\nLabels: MAPQ threshold".strip()
    )
    fig.tight_layout()
    fig.savefig(args.output, bbox_inches="tight")


if __name__ == "__main__":
    main()
