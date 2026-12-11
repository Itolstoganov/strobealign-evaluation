"""
Summarize how well MAPQ values predict alignment errors.

Reads TSVs written by saeval.mapq_curve, named
runs/{program}/{dataset}-{genome}-{read_length}/{ends}.{bam,paf}.mapq.tsv
and writes a CSV with one row per TSV and these metrics, computed over
mapped reads (MAPQ 255, "not available", is excluded):

calibration_error
    Read-weighted mean of the distance between the claimed MAPQ,
    min(q, CAP), and the observed MAPQ, for each MAPQ value q with m mapped
    and w wrong reads. The observed MAPQ is not a point but the interval
    -10 log10 of a 95% Wilson confidence interval for w/m (capped at CAP),
    and the distance is 0 if the claim lies inside it. This way, a MAPQ
    value with few reads, or with zero wrong reads in a small dataset,
    is not penalized for what the data cannot resolve (with m reads and no
    errors, the observed MAPQ can at best be shown to be ~10 log10(m/3.8)).
    Read as "on average, a read's MAPQ is off by at least this much".

calibration_bias
    The same mean with signs: positive means MAPQ is overconfident (claims
    fewer errors than observed), negative means underconfident.

log_loss
    Mean log loss (cross-entropy, in nats per mapped read) of MAPQ read as
    a probability of being wrong, p = 10^(-q/10), clipped to
    [P_MIN, P_MAX]. Lower is better. Unlike calibration, this also
    rewards separating correct from wrong reads, and it includes the
    tool's mapping accuracy.
"""
import argparse
import csv
import math
import sys
from pathlib import Path

from .plot_mapq import read_tsv

CAP = 60
P_MIN = 1e-6
P_MAX = 0.5
MAPQ_UNAVAILABLE = 255

FIELDS = [
    "tool",
    "mode",
    "dataset",
    "genome",
    "ends",
    "read_length",
    "read_count",
    "mapped",
    "wrong",
    "calibration_error",
    "calibration_bias",
    "log_loss",
]


def parse_path(path: Path) -> dict:
    """Extract tool, mode, dataset, genome, ends and read length from a TSV path"""
    program = path.parts[-3]
    dataset, genome, read_length = path.parts[-2].rsplit("-", 2)
    ends, bampaf = path.name.split(".")[:2]
    return {
        "tool": program,
        "mode": "map" if bampaf == "paf" else "align",
        "dataset": dataset,
        "genome": genome,
        "ends": ends,
        "read_length": int(read_length),
    }


Z = 1.96  # 95% confidence


def wilson_interval(n: int, k: int) -> tuple[float, float]:
    """Wilson score interval for a proportion of k successes in n trials"""
    p = k / n
    denominator = 1 + Z * Z / n
    center = (p + Z * Z / (2 * n)) / denominator
    half = Z / denominator * math.sqrt(p * (1 - p) / n + Z * Z / (4 * n * n))
    return max(0.0, center - half), min(1.0, center + half)


def phred(p: float) -> float:
    return CAP if p <= 0 else min(CAP, -10 * math.log10(p))


def calibration_difference(mapq: int, mapped: int, wrong: int) -> float:
    """
    Claimed minus observed MAPQ, or 0 if the claim is within the confidence
    interval of the observed MAPQ
    """
    claimed = min(mapq, CAP)
    low_p, high_p = wilson_interval(mapped, wrong)
    observed_low, observed_high = phred(high_p), phred(low_p)
    if claimed > observed_high:
        return claimed - observed_high
    if claimed < observed_low:
        return claimed - observed_low
    return 0.0


def metrics(counts: dict[int, tuple[int, int]]) -> dict:
    """counts maps a MAPQ value to (mapped, wrong)"""
    total_mapped = total_wrong = 0
    abs_sum = signed_sum = loss_sum = 0.0
    for mapq, (mapped, wrong) in counts.items():
        if mapq == MAPQ_UNAVAILABLE or mapped == 0:
            continue
        total_mapped += mapped
        total_wrong += wrong
        diff = calibration_difference(mapq, mapped, wrong)
        abs_sum += mapped * abs(diff)
        signed_sum += mapped * diff
        p = min(P_MAX, max(P_MIN, 10 ** (-mapq / 10)))
        loss_sum -= wrong * math.log(p) + (mapped - wrong) * math.log(1 - p)
    if total_mapped == 0:
        nan = float("nan")
        return {"mapped": 0, "wrong": 0, "calibration_error": nan, "calibration_bias": nan, "log_loss": nan}
    return {
        "mapped": total_mapped,
        "wrong": total_wrong,
        "calibration_error": abs_sum / total_mapped,
        "calibration_bias": signed_sum / total_mapped,
        "log_loss": loss_sum / total_mapped,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("tsvs", nargs="+", type=Path)
    args = parser.parse_args()

    writer = csv.DictWriter(sys.stdout, fieldnames=FIELDS, lineterminator="\n")
    writer.writeheader()
    for path in args.tsvs:
        total, counts = read_tsv(path)
        row = parse_path(path)
        row["read_count"] = total
        row.update(metrics(counts))
        for key in ("calibration_error", "calibration_bias", "log_loss"):
            row[key] = f"{row[key]:.4f}"
        writer.writerow(row)


if __name__ == "__main__":
    main()
