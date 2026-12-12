"""
Summarize how well MAPQ values predict alignment errors.

Reads TSVs written by saeval.mapq_curve, named
runs/{program}/{dataset}-{genome}-{read_length}/{ends}.{bam,paf}.mapq.tsv
and writes a CSV with one row per TSV and these metrics, computed over
mapped reads (MAPQ 255, "not available", is excluded):

calibration_error
    Read-weighted mean of the distance between the claimed and the observed
    MAPQ, computed per bin. Each MAPQ value below POOL_FROM is its own bin
    (claimed MAPQ = min(q, CAP)). All MAPQ values >= POOL_FROM form one bin,
    because no single value up there has enough reads to be checked: with m
    reads and no errors, the observed MAPQ can at best be shown to be
    ~10 log10(m/3), so confirming MAPQ 40 needs ~30,000 reads in that value
    alone. The pooled bin's claimed MAPQ is -10 log10 of its expected error
    rate, the mean of 10^(-min(q, CAP)/10) over its reads.
    The observed MAPQ is not a point but the interval -10 log10 of a 95%
    Wilson confidence interval for wrong/mapped in the bin (capped at CAP),
    and the distance is 0 if the claim lies inside it. This way, a bin
    with few reads, or with zero wrong reads in a small dataset, is not
    penalized for what the data cannot resolve.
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

accuracy_mapq{t}, kept_mapq{t} for t in ACCURACY_THRESHOLDS
    What a downstream tool sees when it skips reads with MAPQ < t (most
    variant callers use t = 20, e.g. GATK HaplotypeCaller, Mutect2 and
    Strelka2; DeepVariant uses 5): accuracy_mapq{t} is the percentage of
    correctly placed reads among mapped reads with MAPQ >= t, and
    kept_mapq{t} the percentage of all reads that have MAPQ >= t. For
    t = 0, these are accuracy among mapped reads and the mapped percentage.
"""
import argparse
import csv
import math
import sys
from pathlib import Path

from .plot_mapq import MAX_THRESHOLD, read_tsv

CAP = 60
POOL_FROM = MAX_THRESHOLD  # MAPQ values >= this form a single calibration bin
P_MIN = 1e-6
P_MAX = 0.5
MAPQ_UNAVAILABLE = 255
ACCURACY_THRESHOLDS = (0, 5, 20)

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
] + [f"{name}_mapq{t}" for t in ACCURACY_THRESHOLDS for name in ("accuracy", "kept")]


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


def calibration_difference(claimed: float, mapped: int, wrong: int) -> float:
    """
    Claimed minus observed MAPQ, or 0 if the claim is within the confidence
    interval of the observed MAPQ
    """
    low_p, high_p = wilson_interval(mapped, wrong)
    observed_low, observed_high = phred(high_p), phred(low_p)
    if claimed > observed_high:
        return claimed - observed_high
    if claimed < observed_low:
        return claimed - observed_low
    return 0.0


def error_probability(mapq: int) -> float:
    return 10 ** (-min(mapq, CAP) / 10)


def calibration_bins(counts: dict[int, tuple[int, int]]) -> list[tuple[float, int, int]]:
    """
    Return (claimed MAPQ, mapped, wrong) per calibration bin: one bin per MAPQ
    value below POOL_FROM and one pooled bin for all values >= POOL_FROM
    """
    bins = []
    pool_mapped = pool_wrong = 0
    pool_expected = 0.0
    for mapq, (mapped, wrong) in sorted(counts.items()):
        if mapq == MAPQ_UNAVAILABLE or mapped == 0:
            continue
        if mapq < POOL_FROM:
            bins.append((float(min(mapq, CAP)), mapped, wrong))
        else:
            pool_mapped += mapped
            pool_wrong += wrong
            pool_expected += mapped * error_probability(mapq)
    if pool_mapped > 0:
        bins.append((phred(pool_expected / pool_mapped), pool_mapped, pool_wrong))
    return bins


def metrics(counts: dict[int, tuple[int, int]]) -> dict:
    """counts maps a MAPQ value to (mapped, wrong)"""
    total_mapped = total_wrong = 0
    abs_sum = signed_sum = loss_sum = 0.0
    for claimed, mapped, wrong in calibration_bins(counts):
        total_mapped += mapped
        total_wrong += wrong
        diff = calibration_difference(claimed, mapped, wrong)
        abs_sum += mapped * abs(diff)
        signed_sum += mapped * diff
    for mapq, (mapped, wrong) in counts.items():
        if mapq == MAPQ_UNAVAILABLE or mapped == 0:
            continue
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


def threshold_accuracy(total: int, counts: dict[int, tuple[int, int]]) -> dict:
    """accuracy_mapq{t} and kept_mapq{t} (in %) for each threshold t"""
    result = {}
    for t in ACCURACY_THRESHOLDS:
        mapped = wrong = 0
        for mapq, (m, w) in counts.items():
            if mapq != MAPQ_UNAVAILABLE and mapq >= t:
                mapped += m
                wrong += w
        result[f"accuracy_mapq{t}"] = 100 * (mapped - wrong) / mapped if mapped else float("nan")
        result[f"kept_mapq{t}"] = 100 * mapped / total if total else float("nan")
    return result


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
        row.update(threshold_accuracy(total, counts))
        for key in FIELDS[FIELDS.index("calibration_error"):]:
            row[key] = f"{row[key]:.4f}"
        writer.writerow(row)


if __name__ == "__main__":
    main()
