"""
Count mapped and incorrectly mapped reads per MAPQ value.

The output is a TSV with one row per MAPQ value that occurs and the columns
mapq, mapped and wrong. A first comment line "# total <n>" gives the total
number of reads. Cumulating the rows from the highest MAPQ downwards gives
the mapped/error-rate curve at each MAPQ threshold (see saeval.plot_mapq).

A read is correct with the same criterion as the "accuracy" measure in
saeval.get_accuracy: the predicted interval is on the same reference and
overlaps the true interval. Only primary alignments are considered.
"""
import sys
import random
import argparse
from collections import Counter
from itertools import zip_longest
from pathlib import Path

from pysam import AlignmentFile
from xopen import xopen

from .get_accuracy import (
    ReferenceInterval,
    filter_bam,
    overlap,
    pick_random_primary_paired_end_iter,
    pick_random_primary_single_end_iter,
    read_alignments,
    skip_r2_iter,
    zip_longest_synthesize_unmapped,
)


def bam_mapq_counts(
    truth: Path, predicted: Path, skip_r2: bool, multiple_primary: bool, synthesize_unmapped: bool
) -> tuple[int, Counter, Counter]:
    """
    Return (total, mapped, wrong), where mapped and wrong map a MAPQ value to
    a number of reads
    """
    mapped = Counter()
    wrong = Counter()
    n = 0
    with AlignmentFile(truth) as truth_file, AlignmentFile(predicted) as predicted_file:
        t_iter = truth_file
        p_iter = predicted_file
        if skip_r2:
            t_iter = skip_r2_iter(t_iter)
        if multiple_primary:
            if skip_r2:
                p_iter = pick_random_primary_single_end_iter(p_iter)
            else:
                p_iter = pick_random_primary_paired_end_iter(p_iter)
        if synthesize_unmapped:
            iterator = zip_longest_synthesize_unmapped(filter_bam(t_iter), filter_bam(p_iter))
        else:
            iterator = zip_longest(filter_bam(t_iter), filter_bam(p_iter))

        for t, p in iterator:
            if t is None or p is None:
                raise ValueError("unequal number of records in the input files")
            if t.query_name != p.query_name:
                if p.query_name.endswith("/1") or p.query_name.endswith("/2"):
                    p.query_name = p.query_name[:-2]
                if t.query_name != p.query_name:
                    raise ValueError(f"query name mismatch: {t.query_name} != {p.query_name}")
            n += 1
            if t.is_unmapped or p.is_unmapped:
                continue
            mapped[p.mapping_quality] += 1
            if not (
                t.reference_name == p.reference_name
                and overlap(p.reference_start, p.reference_end, t.reference_start, t.reference_end)
            ):
                wrong[p.mapping_quality] += 1
    return n, mapped, wrong


def read_paf_mapq(path: Path) -> dict[str, tuple[ReferenceInterval, int]]:
    """
    Read the first record of each query in a PAF file.
    Query names are normalized the same way as in get_accuracy.read_paf.
    """
    records = {}
    with xopen(path) as file:
        for line in file:
            vals = line.split("\t")
            query_name = vals[0]
            if query_name.endswith("/1/1") or query_name.endswith("/2/2"):
                query_name = query_name[:-2]
            if not query_name.endswith("/1") and not query_name.endswith("/2"):
                query_name += "/1"
            if query_name in records:
                continue
            interval = ReferenceInterval(vals[5], int(vals[7]), int(vals[8]))
            records[query_name] = (interval, int(vals[11]))
    return records


def paf_mapq_counts(truth: Path, predicted: Path, skip_r2: bool) -> tuple[int, Counter, Counter]:
    truth_positions = read_alignments(truth, skip_r2)
    predicted_records = read_paf_mapq(predicted)
    mapped = Counter()
    wrong = Counter()
    for query_name, (interval, mapq) in predicted_records.items():
        true_interval = truth_positions[query_name]
        if not true_interval:
            continue
        mapped[mapq] += 1
        if not interval.intersects(true_interval):
            wrong[mapq] += 1
    return len(truth_positions), mapped, wrong


def main():
    random.seed(0)
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--skip-r2", "--only-r1", default=False, action="store_true", help="Skip R2 reads in truth BAM")
    parser.add_argument("--multiple-primary", default=False, action="store_true", help="Allow multiple primary alignments and pick one randomly")
    parser.add_argument("--synthesize-unmapped", default=False, action="store_true", help="If an alignment is missing from predicted, assume the read is unmapped")
    parser.add_argument("--truth", type=Path, required=True, help="True SAM/BAM")
    parser.add_argument("--predicted", type=Path, required=True, help="Predicted SAM/BAM/PAF")
    args = parser.parse_args()

    if args.predicted.name.endswith(".paf") or args.predicted.name.endswith(".paf.gz"):
        n, mapped, wrong = paf_mapq_counts(args.truth, args.predicted, args.skip_r2)
    else:
        n, mapped, wrong = bam_mapq_counts(
            args.truth, args.predicted, args.skip_r2, args.multiple_primary, args.synthesize_unmapped
        )
    print(f"# total\t{n}")
    print("mapq", "mapped", "wrong", sep="\t")
    for mapq in sorted(mapped):
        print(mapq, mapped[mapq], wrong[mapq], sep="\t")


if __name__ == "__main__":
    main()
