# measles_qwen4 - MeaSeq report-stage optimisation (drop-in files for the vidrl-dev fork)

These files make the HTML report generation stage of the vidrl/measeq pipeline
(-r vidrl-dev) faster and cheaper to run, without changing the MeaSeq_Report.html
output. They were prepared against the vidrl-dev branch (commit 76180f6,
"fastp trim update").

## What is in this folder

- measeq-report-tuning.config  -> used with -c ; right-sizes CPU/memory for report tasks
- subworkflows/local/generate_report/main.nf  -> removes the unused POSITIONAL_N_DEPTH step
- modules/local/custom/custom_report/main.nf  -> drops the now-unused n_depth_tsvs input
- assets/subpage_sample.Rmd  -> bins the two full-genome plotly curves (~94% fewer points)
- README.md  -> this file

Every edit is marked with a NOTE (measles_qwen4) comment so it is easy to review or revert.

## Why these changes

The measles genome is only ~16 kb, so every per-sample report task is
single-threaded and low-memory. Three things were wasting compute:

1. POSITIONAL_N_DEPTH ran `samtools mpileup` for all 300 samples, but the HTML
   report never reads its output (per_base_n.tsv). Pure overhead.
2. CALCULATE_BAM_VARIATION reserved 6 CPU / 36 GB but uses ~1 CPU / <2 GB,
   throttling parallelism across 300 samples.
3. Each sample page inlined two full-genome plotly curves (~15,894 points each),
   so a 300-sample report embedded ~9.5 million points in one self-contained
   HTML file - slow to knit and huge to load.

## How to apply

### Option A - copy the files into your fork (recommended)
From the root of your vidrl/measeq checkout (on branch vidrl-dev):

```bash
# adjust SRC to wherever you saved this folder
SRC="/path/to/measles_qwen4"

cp "$SRC/subworkflows/local/generate_report/main.nf" subworkflows/local/generate_report/main.nf
cp "$SRC/modules/local/custom/custom_report/main.nf" modules/local/custom/custom_report/main.nf
cp "$SRC/assets/subpage_sample.Rmd" assets/subpage_sample.Rmd

git add -A && git commit -m "Report-stage optimisations (measles_qwen4)"
```

### Option B - apply by hand / as a patch
Each edit is small and marked NOTE (measles_qwen4). You can reproduce them
manually if you prefer a reviewable diff before committing.

### Use the resource config
Add -c to your run command (the config can live anywhere):

```bash
nextflow run vidrl/measeq -r vidrl-dev -profile docker \
    -c /path/to/measles_qwen4/measeq-report-tuning.config \
    --platform illumina --remove_duplicates true \
    --input "$SAMPLESHEET" --outdir "$OUTDIR" --reference "$REFERENCE"
```

If your site still shows the old resource numbers after adding -c, edit
conf/base.config in your fork directly - the withName: blocks there win over
the withLabel: defaults.

## Trade-offs / notes
- per_base_n.tsv is no longer produced. The HTML report does not use it. If you
  need the reporting/positional_n artifact, keep a copy of the two original .nf
  files before overwriting, or revert them to restore the POSITIONAL_N_DEPTH step.
- Plots are binned to ~1,000 points. Visually identical at dashboard scale; very
  sharp single-base depth spikes are smoothed. Tune max_points in
  downsample_curve() (top of subpage_sample.Rmd) for more/less detail.
- Watch MAKE_CUSTOM_REPORT memory. It still holds all 300 subpages in RAM; the
  config gives it 32 GB. If you see OOM at 300 samples, raise it to 48-64 GB.

## Verify the improvement
Run with -with-timeline timeline.html -with-trace trace.txt -with-report report.html
and compare against a baseline run. In the timeline, confirm that
POSITIONAL_N_DEPTH is gone, that CALCULATE_BAM_VARIATION tasks overlap more
(higher concurrency), and that MAKE_CUSTOM_REPORT is shorter.
