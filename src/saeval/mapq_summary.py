"""
One-row-per-tool summary of the MAPQ evaluation.

Reads the CSV from saeval.mapq_metrics and the result.csv of the workflow
(for runtimes) and writes a table (CSV and Markdown) with, per tool and mode:

- mean calibration error, calibration bias and log loss over all runs
- runtime vs. reference: mean over runs of time / reference time − 1, in %.
  Runs are matched on mode, dataset, genome, ends and read length.
  "time" is the mapping time from result.csv (for strobealign without index
  construction; for other tools it may include index loading).
- accuracy vs. reference at each MAPQ threshold t: mean over runs of
  accuracy_mapq{t} − reference accuracy_mapq{t}, in percentage points

The reference is the first strobealign version in the configuration
(normally strobealign main). Rows are sorted by calibration error.
"""
import argparse
from pathlib import Path

import pandas as pd

from .mapq_metrics import ACCURACY_THRESHOLDS
from .plots import configure

RUN_KEYS = ["mode", "dataset", "genome", "ends", "read_length"]


def reference_tool(config_path) -> str:
    """Program name of the first strobealign version in the configuration"""
    _, _, _, tools, _ = configure(config_path)
    for program in tools:
        if program.startswith("strobealign-"):
            return program
    raise ValueError("No strobealign version in the configuration")


def summary_table(metrics: pd.DataFrame, results: pd.DataFrame, reference: str) -> pd.DataFrame:
    """Return the summary as a DataFrame indexed by (tool, mode)"""
    rows = []
    reference_metrics = metrics[metrics["tool"] == reference].set_index(RUN_KEYS)
    reference_times = results[results["tool"] == reference].set_index(RUN_KEYS)["time"]
    for (tool, mode), part in metrics.groupby(["tool", "mode"], sort=False):
        row = {
            "tool": tool,
            "mode": mode,
            "runs": len(part),
            "calibration_error": part["calibration_error"].mean(),
            "calibration_bias": part["calibration_bias"].mean(),
            "log_loss": part["log_loss"].mean(),
        }
        times = results[(results["tool"] == tool) & (results["mode"] == mode)].set_index(RUN_KEYS)["time"]
        ratio = (times / reference_times).dropna()
        ratio = ratio[ratio.index.isin(part.set_index(RUN_KEYS).index)]
        row["runtime_vs_reference"] = 100 * (ratio.mean() - 1) if len(ratio) else float("nan")
        indexed = part.set_index(RUN_KEYS)
        for t in ACCURACY_THRESHOLDS:
            column = f"accuracy_mapq{t}"
            diff = (indexed[column] - reference_metrics[column]).dropna()
            row[f"accuracy_mapq{t}_vs_reference"] = diff.mean() if len(diff) else float("nan")
        rows.append(row)
    table = pd.DataFrame(rows).sort_values("calibration_error").set_index(["tool", "mode"])
    return table


def display_table(table: pd.DataFrame, tools: dict) -> pd.DataFrame:
    """Rounded table with display names and column headers, for Markdown and PDF"""
    out = pd.DataFrame(index=table.index)
    out["Tool"] = [tools.get(tool, tool) for tool, _ in table.index]
    out["Mode"] = [mode for _, mode in table.index]
    out["Runs"] = table["runs"].astype(int).astype(str)
    out["Calibration error"] = table["calibration_error"].map("{:.2f}".format)
    out["Bias"] = table["calibration_bias"].map("{:.2f}".format)
    out["Log loss"] = table["log_loss"].map("{:.3f}".format)
    out["Runtime vs main"] = table["runtime_vs_reference"].map(lambda v: "" if pd.isna(v) else f"{v:+.0f} %")
    for t in ACCURACY_THRESHOLDS:
        out[f"Accuracy vs main, MAPQ ≥ {t}"] = table[f"accuracy_mapq{t}_vs_reference"].map(
            lambda v: "" if pd.isna(v) else f"{v:+.2f}"
        )
    return out.reset_index(drop=True)


def markdown(table: pd.DataFrame) -> str:
    header = list(table.columns)
    lines = ["| " + " | ".join(header) + " |", "|" + "---|" * len(header)]
    for _, row in table.iterrows():
        lines.append("| " + " | ".join(str(v) for v in row) + " |")
    return "\n".join(lines)


NOTES = (
    "Means over all runs of each tool. Runtime: mean ratio of mapping time to "
    "the reference run on the same dataset, minus 1. Accuracy: percentage of "
    "correctly placed reads among mapped reads with MAPQ ≥ t, as difference to "
    "the reference in percentage points. Reference: {reference}."
)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--config", "-c", required=True, help="YAML configuration")
    parser.add_argument("--csv", type=Path, required=True, help="Output CSV")
    parser.add_argument("--markdown", type=Path, required=True, help="Output Markdown")
    parser.add_argument("metrics", type=Path, help="CSV from saeval.mapq_metrics")
    parser.add_argument("results", type=Path, help="result.csv of the workflow")
    args = parser.parse_args()

    _, _, _, tools, _ = configure(args.config)
    reference = reference_tool(args.config)
    table = summary_table(pd.read_csv(args.metrics), pd.read_csv(args.results), reference)
    args.csv.parent.mkdir(parents=True, exist_ok=True)
    table.to_csv(args.csv, float_format="%.4f")
    text = [
        "# MAPQ summary",
        "",
        markdown(display_table(table, tools)),
        "",
        NOTES.format(reference=tools.get(reference, reference)),
        "",
    ]
    args.markdown.parent.mkdir(parents=True, exist_ok=True)
    args.markdown.write_text("\n".join(text))


if __name__ == "__main__":
    main()
