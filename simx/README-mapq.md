# MAPQ evaluation: handoff notes

Notes for continuing the MAPQ project (strobealign mapping quality) on the
cluster. Scope: single-end reads, align mode.

## Background documents (Claude Docs, owner's claude.ai account)

- How BWA-MEM, minibwa and strobealign compute MAPQ:
  https://claude.ai/artifact/TUJcUhPTFc6zComAMbLjbi
- BWA-style MAPQ for strobealign (baseline, repeat scale, chain
  competitor), with results and open points:
  https://claude.ai/artifact/K6V2CqwqRtQ12hZjkkRYDV

Readable with the Claude Docs connector when logged in with the same
account.

## Code

| Repository | Branch | What |
|---|---|---|
| github.com/Itolstoganov/strobealign-evaluation | `mapq-eval` | MAPQ curves, metrics, tables and plots in `simx/` |
| github.com/ksahlin/strobealign | `bwa-mapq` (`59dccbb`) | `--mapq-model bwa`: minibwa-style single-end MAPQ with repeat scale and chain competitor; hidden `--no-perfect-stop` |

`config-mapq-full.yaml` in this folder compares strobealign `main`
(`f050427`), strobealign `--mapq-model=bwa` (`59dccbb`), BWA-MEM and minibwa
on all seven genomes. Copy it to `config.yaml` before running: the workflow
reads `config.yaml`, and the plot rules take tool names and colours from it
(`--configfile` alone is not enough). Snakemake
builds strobealign from the commit (`compile_strobealign`, default
repository ksahlin/strobealign) into `bin/strobealign/<commit>`.

## Setup

1. Create the conda environment from `../environment.yml` (Snakemake 9.9,
   Slurm executor plugin, bwa, samtools, pysam, ...).
2. Install `saeval` into that environment **editable**:
   `pip install -e ..` (from this folder). The workflow runs
   `python -m saeval.*`; with a non-editable install, changes in
   `../src/saeval` have no effect until it is reinstalled.
3. `genomes` and `datasets` here are symlinks to `../genomes` and
   `../datasets`, which the simulation workflow (`../Snakefile`) creates.
   Every genome and dataset in `config.yaml` must be simulated first.

## Running

From this folder:

    snakemake --profile ../slurm            # everything in rule final
    snakemake --profile ../slurm mapq_result.csv tables/mapq.md plots/mapq/summary.pdf

MAPQ outputs:

- `runs/<program>/<dataset>-<genome>-<read_length>/se.bam.mapq.tsv`: reads
  mapped and wrong per MAPQ value (`saeval.mapq_curve`)
- `mapq_result.csv`: calibration error, calibration bias and log loss per run
  (`saeval.mapq_metrics`). MAPQ values >= 40 are pooled into one calibration
  bin, because single values up there have too few reads to be checked.
  `accuracy_mapq{t}` / `kept_mapq{t}` (t = 0, 5, 20): accuracy among mapped
  reads with MAPQ >= t, and the percentage of reads kept. 20 is the default
  of GATK HaplotypeCaller, Mutect2 and Strelka2, 5 of DeepVariant.
- `tables/mapq_summary.md` / `.csv`: one row per tool with mean calibration
  error, bias, log loss, runtime vs. strobealign main and accuracy vs. main at
  MAPQ >= 0, 5, 20 (`saeval.mapq_summary`; the reference is the first
  strobealign version in `config.yaml`). Also the first page of
  `plots/mapq/summary.pdf`.
- `tables/mapq.md`: per genome and tool, dataset x read length, plus a summary
- `plots/mapq/<dataset>-<genome>-se.pdf`: fraction of mapped reads against
  error rate at each MAPQ threshold (like Fig. 2 of the minibwa paper); the
  curve ends at "MAPQ >= 40", and error rates below 3/n_reads are drawn at
  3/n_reads (◁)
- `plots/mapq/genome-<genome>-<metric>.pdf`, `plots/mapq/summary.pdf`

## Cluster resources

`mem_mb` of the mappers and index builders (bwa, minibwa, strobealign) is
set in `Snakefile`, scaled with the reference FASTA size, from peak memory
measured on fruitfly and CHM13 (+25 %). Fixed entries for these rules in
`../slurm/config.yaml` would override it, so there are none. A failed job
is retried once with twice the memory (`retries: 1`).

Approximate requests for the largest genome, rye (7.3 Gbp):

| Rule | Request |
|---|---|
| strobealign, reads <= 300 bp | 40 GB |
| BWA-MEM | 29 GB |
| minibwa | 35 GB |
| minibwa index | 115 GB |
| bwa index | 17 GB |

The index estimates (minibwa, bwa) are extrapolated from fruitfly only.

## Conventions and findings so far

- Strobealign's default MAPQ is 60 · (S1 − S2) / S1; `--mapq-model bwa`
  is a Phred-scaled score gap (minibwa short-read formula, length factor
  with the int-truncation bug fixed, near-best penalty
  10·log10(n_sub + 1)), multiplied by (1 − fraction of filtered seed
  lookups), with unextended chains as estimated competitors.
- On fruitfly and CHM13 (sim0, sim4, sim6, 50–10,000 bp) it had the lowest
  calibration error of all tools (6.1, against 10.7 BWA-MEM, 9.3 minibwa,
  17.7 strobealign main) at no measurable extra mapping time. Its log loss
  (0.12) stays above BWA-MEM's (0.07).
- Open points: the repeat scale also lowers correct reads (fewer reads at
  MAPQ >= 40 than BWA-MEM); paired-end MAPQ is not started.
