"""
Write Markdown tables of MAPQ metrics from the CSV made by saeval.mapq_metrics.

For each metric, ends (single/paired) and mode (align/map):
- one table per genome and tool: dataset (variation level) x read length
- one summary table: genome x tool, the mean over datasets and read lengths
"""
import argparse
from pathlib import Path

import pandas as pd

from .plots import configure

METRICS = [
    ("calibration_error", "Calibration error (|claimed − observed| MAPQ, lower is better)"),
    ("calibration_bias", "Calibration bias (claimed − observed MAPQ; > 0 overconfident, < 0 underconfident)"),
    ("log_loss", "Mean log loss (nats per mapped read, lower is better)"),
]
ENDS_NAMES = {"se": "single-end", "pe": "paired-end"}


def markdown(df: pd.DataFrame, index_name: str) -> str:
    """Format a table, with index, as Markdown"""
    header = [index_name] + [str(c) for c in df.columns]
    lines = ["| " + " | ".join(header) + " |", "|" + "---|" * len(header)]
    for index, row in df.iterrows():
        cells = ["" if pd.isna(v) else f"{v:.2f}" if abs(v) >= 0.1 else f"{v:.3f}" for v in row]
        lines.append("| " + " | ".join([str(index)] + cells) + " |")
    return "\n".join(lines)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--config", "-c", help="YAML configuration")
    parser.add_argument("--output", "-o", type=Path, required=True, help="Output Markdown file")
    parser.add_argument("csv", type=Path, help="CSV from saeval.mapq_metrics")
    args = parser.parse_args()

    _, datasets, _, tools, _ = configure(args.config)
    df = pd.read_csv(args.csv)
    tool_order = [t for t in tools if t in set(df["tool"])] + sorted(set(df["tool"]) - set(tools))
    dataset_order = [d for d in datasets if d in set(df["dataset"])] + sorted(set(df["dataset"]) - set(datasets))
    genome_order = list(dict.fromkeys(df["genome"]))

    out = ["# MAPQ metrics", ""]
    for metric, description in METRICS:
        out += [f"## {description}", ""]
        for (ends, mode), part in df.groupby(["ends", "mode"], sort=False):
            setting = f"{ENDS_NAMES.get(ends, ends)}, mode: {mode}"
            summary = (
                part.groupby(["genome", "tool"])[metric].mean().unstack("tool")
                .reindex(index=genome_order, columns=[t for t in tool_order if t in set(part["tool"])])
            )
            summary.columns = [tools.get(t, t) for t in summary.columns]
            out += [
                f"### Summary ({setting}): mean over datasets and read lengths",
                "",
                markdown(summary, "genome"),
                "",
            ]
            for genome in genome_order:
                for tool in tool_order:
                    table = part[(part["genome"] == genome) & (part["tool"] == tool)]
                    if table.empty:
                        continue
                    pivot = table.pivot(index="dataset", columns="read_length", values=metric)
                    pivot = pivot.reindex(index=[d for d in dataset_order if d in pivot.index])
                    out += [
                        f"#### {genome}, {tools.get(tool, tool)} ({setting})",
                        "",
                        markdown(pivot, "dataset \\ read length"),
                        "",
                    ]
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text("\n".join(out))


if __name__ == "__main__":
    main()
