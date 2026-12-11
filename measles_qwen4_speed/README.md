# measles_qwen4_speed - Depth-adaptive, overlap-padded scatter-gather FreeBayes (vidrl-dev)

Makes the slowest step of the measles pipeline faster and safer. FreeBayes is
single-threaded by design, so on deep samples one FreeBayes process can take
13+ minutes and dominate the run. This change splits the reference into regions,
runs one FreeBayes per region in parallel, and merges the results - with two
refinements over a naive split:

1. **Depth-adaptive N.** The number of regions is chosen per sample from its BAM
   size, so shallow samples are NOT split (splitting them is pure overhead) and
   only deep samples get parallelised.
2. **Overlap padding + trim-on-merge.** Each region is *called* with padding on
   both sides (so haplotypes that cross a boundary keep full context) and then
   *trimmed* back to a disjoint core before merging, so the concatenated VCF has
   no duplicated or overlapping calls.

## What is in this folder

- modules/local/freebayes/main.nf
      Adds MAKE_REGIONS (adaptive split + padding), FREEBAYES_REGION (padded call
      + core trim) and FREEBAYES_CONCAT (merge disjoint cores). The original
      single-process FREEBAYES is kept as a fallback.
- subworkflows/local/illumina_consensus/main.nf
      Wires the scatter-gather behind a switch; PROCESS_VCF consumes the merged VCF.
- measeq-freebayes-parallel.config
      OPTIONAL overrides for on/off, padding and the split thresholds.
- README.md - this file.

## How the adaptive split works

MAKE_REGIONS reads each sample's BAM size and the reference length, then:

| BAM size | regions (N) | meaning |
|---|---|---|
| < freebayes_split_min_bytes (default 100 MB) | 1 | shallow sample - do not split |
| < freebayes_split_mid_bytes (default 500 MB) | 4 | medium - 4 parallel regions |
| >= freebayes_split_mid_bytes | 8 | deep - 8 parallel regions |

For each region it emits a padded call window [core_start-pad, core_end+pad]
(default pad 150 bp) and a disjoint core [core_start, core_end]. FREEBAYES_REGION
calls FreeBayes on the padded window, then keeps only core variants;
FREEBAYES_CONCAT concats the disjoint cores. N=1 reproduces unsplit calling.

## How to apply

From the root of your vidrl/measeq checkout:

```bash
SRC="/path/to/measles_qwen4_speed"
cp "$SRC/modules/local/freebayes/main.nf"                modules/local/freebayes/main.nf
cp "$SRC/subworkflows/local/illumina_consensus/main.nf"  subworkflows/local/illumina_consensus/main.nf
git add -A && git commit -m "Depth-adaptive overlap-padded FreeBayes (measles_qwen4_speed)"
```

Optional overrides:

```bash
nextflow run vidrl/measeq -r <branch> -c /path/to/measles_qwen4_speed/measeq-freebayes-parallel.config ...
```

## Validate before trusting it (important)

This is a draft wiring change; dry-run and spot-check first:

1. Dry-run to catch syntax/channel errors: `nextflow run ... -preview` (or `-stub-run`).
2. Run one DEEP sample and one SHALLOW sample. Diff the deep sample's merged VCF /
   consensus against the un-parallelised output, focusing on positions near region
   boundaries and on N450. Confirm the padded-call/trim-merge removes boundary
   discordance.
3. Confirm the shallow sample is NOT split (N=1) and its output is unchanged.
4. Then run the full batch and compare wall-clock with -with-timeline.

## Caveats

- **Thresholds are a depth proxy.** The 100 MB / 500 MB BAM-size cutoffs are a stand-in
  for depth; tune freebayes_split_min_bytes / freebayes_split_mid_bytes to your lab's
  BAM sizes so shallow samples stay at N=1 and deep ones split.
- **Single-contig assumption.** MAKE_REGIONS assumes one contig per reference (true for
  the measles references shipped here). Multi-contig references would need per-contig
  handling.
- **Padding default 150 bp.** Increase freebayes_overlap_pad if you see boundary
  discordance; it costs a little extra compute per region.
- **N450.** Boundaries are placed at fixed chunk offsets; if a boundary lands inside the
  N450 genotyping window, validate that genotype/DSId calls are unaffected.
- **Wall-clock, not CPU-hours.** More concurrent tasks; slightly more total CPU.
- **Params.** If your build validates params against nextflow_schema.json, add the four
  freebayes_* keys to the schema or pass them on the CLI.
- Feature is ON by default; revert with freebayes_parallel = false or by restoring files.

## Expected benefit

See MeaSeq_freebayes_scatter_gather_summary.pdf. Deep samples drop from ~13 min to
roughly ~3-4 min (N=4) or ~2 min (N=8); shallow samples are untouched; end-to-end
wall-clock on deep-sample-heavy runs falls by roughly a third to a half.

## Curated split positions (gene-junction ladder)

Instead of cutting the genome at fixed byte offsets, MAKE_REGIONS now uses
**curated boundaries at gene junctions and inside the conserved L gene**
(coordinates from the PV686488.1 annotation, ~15.9 kb genome). Two constraints
are honoured by every list below: no boundary falls inside **N450** (~1222-1671,
the genotyping window) or inside the **H gene** (7237-9194, the most variable
gene). Extra boundaries go inside **L**, which is conserved and safe to split.

| N | boundaries (bp) | what each region holds |
|---|---|---|
| 1 | (none) | whole genome |
| 2 | 7235 | N-P-M-F  /  H-L |
| 4 | 3390 7235 11000 | N+P / M+F / H+L-part / L-rest |
| 8 | 3390 4859 7235 9196 11000 12800 14300 | N+P / M / F / H / L x4 |
| 9 (full ladder) | 1700 3390 4859 7235 9196 11000 12800 14300 | N / P / M / F / H / L x4 |

### Which to use

- **N=4** - the default for deep samples. Regions ~2-4 kb; good parallelism with
  low per-region overhead. Keeps N450 and H whole.
- **N=8** - for the deepest samples (largest BAMs). Regions ~1.5-3.4 kb; more
  concurrency; still gene-respecting (H isolated in its own region).
- **N=9 (full curated ladder)** - maximum granularity: every gene (N, P, M, F, H)
  in its own region plus L in quartiles. Use when you have cores to spare and want
  each gene isolated; all cuts are at safe junctions, so variability is still
  bounded. Set `freebayes_regions = 9` (config or CLI) to force it.

By default N is chosen depth-adaptively (1 / 4 / 8 from BAM size). Set
`freebayes_regions` to pin any value (1, 2, 4, 8, 9) regardless of depth.
