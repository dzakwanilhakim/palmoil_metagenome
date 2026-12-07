# Palm Oil Soil Metagenomics Pipeline

Reproducible `targets` pipeline for profiling soil microbiome under different
fertilizer treatments across multiple corporate fields (kebun), for two
amplicon markers (16S, ITS) and two plant stages (TM, Nursery).

The data is treated as **four isolated universes** — `16S_TM`, `16S_Nursery`,
`ITS_TM`, `ITS_Nursery` — which are never compared with one another.

## Setup

Run from the repository root.

```bash
# 1. Conda env: R 4.5 + system libs + Python 3.11/NumPy (for FAPROTAX)
mamba env create -f environment_r.yml      # or: conda env create -f ...
conda activate palmoil

# 2. Exact R package versions from renv.lock (CRAN + Bioconductor 3.22,
#    incl. ANCOMBC and phyloseq). Most packages compile from source on Linux.
R -e 'renv::restore(prompt = FALSE)'

# 3. Verify
R -q -e '
pkgs <- c("targets","tarchetypes","tidyverse","yaml","vegan","patchwork",
          "permute","igraph","ggraph","pheatmap","ggrepel","readxl","rvest",
          "xml2","phyloseq","ANCOMBC","openxlsx","viridisLite")
ok <- vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)
print(ok); if (!all(ok)) stop("missing: ", paste(pkgs[!ok], collapse=", "))
targets::tar_manifest(fields = name) |> nrow() |> cat("targets in DAG\n")
'
python3 -c "import sys, numpy; print(sys.version.split()[0], numpy.__version__)"

# 4. Input data (not tracked in git)
mkdir -p data/source
# copy in: <date>_metadata.xlsx, wf_16s_batch_<N>.html, wf_its_batch_<N>.html
```

Notes:

- Keep `palmoil` activated when running R: the FAPROTAX step calls `python3`
  (`faprotax.python_bin` in `config/analysis_thresholds.yaml`).
- `renv/settings.json` sets `ppm.enabled: false`, so packages build from
  source against the conda env's libraries. Posit Package Manager binaries
  are built for the host OS's system libraries and fail to load under conda
  R (e.g. `gsl`: `libgsl.so.28: cannot open shared object file`).
- `environment_r.yml` carries the compilers' build dependencies (cmake,
  pkg-config, `*-devel` libs). If a package still fails to compile on a
  missing library, add it there, run
  `mamba env update -n palmoil -f environment_r.yml`, and re-run the restore
  (already-built packages come from the renv cache).
- If restore reports missing `cairo.h` for `Cairo` or missing `rustc`/`cargo`
  for `clarabel`, update the environment and retry from the repository root.
  The environment file includes `cairo`, `xorg-xorgproto`, and `rust` for
  these builds. Cairo can be installed while its detection still fails if
  X11 protocol metadata such as `xproto.pc` is missing. The `pkg-config`
  check below reports these missing dependencies.

  ```bash
  conda activate palmoil
  mamba env update -n palmoil -f environment_r.yml
  pkg-config --print-errors --cflags --libs cairo
  rustc --version
  cargo --version
  R -e 'renv::restore(prompt = FALSE)'
  ```

  This also retries the dependent packages `ggrastr`, `scater`, and `mia`.
- `renv.lock` was recorded on R 4.5.3; pin `r-base=4.5.3` in
  `environment_r.yml` if renv warns about a version mismatch.
- `environment_py.yaml` (`palmoil_py`) is only needed for the standalone
  scraper scripts in `scripts/`, not for the pipeline.

## Run

```r
targets::tar_make()        # build everything (only stale targets rebuild)
targets::tar_visnetwork()  # view the dependency graph
```

All plotting functions export lossless PNG images using the shared settings
in `config/plot_style.yaml`:

```yaml
export:
  dpi: 600
  background: white
```

The DPI applies to stacked bars, alpha/beta diversity, ANCOM-BC2, FAPROTAX,
count tables, legends, rarefaction curves, dendrograms, and the older network
plotting functions. No PDF copies are created. Figure dimensions remain in
inches: a 12 by 8 inch figure at 600 DPI produces 7200 by 4800 pixels.
Increase `export.dpi` for more pixels; images use more memory and disk space
as resolution increases. Fonts and labels retain their physical sizes.

Genus and species stacked-bar legends also annotate product membership from
`config/microbes.yaml`. The configuration maps taxon names to product codes:

```yaml
Genus:
  Azotobacter: [PH1, PH3, PH5]
  Bacillus: [PH1, PH4, PH5]
Species:
  Aspergillus niger: [PH2, PH3]
  Azotobacter sp.: [PH1, PH3, PH5]
```

For example, labels become `Bacillus (PH1, PH4, PH5)` and
`Aspergillus niger (PH2, PH3)`. A species entry ending in `sp.` applies to all
species in that genus: both `Azotobacter vinelandii` and
`Azotobacter chroococcum` receive `(PH1, PH3, PH5)`. Exact matches and `sp.`
matches are combined, so `Bacillus subtilis` receives `(PH1, PH4, PH5)`, while
`Bacillus cereus` receives `(PH1, PH5)`. Matching ignores case, repeated spaces,
and underscores. PH codes describe the product's listed microbes.
Matched taxa and their PH suffixes are bold in the stacked-bar legend;
unmatched genus/species labels, Other, and Unknown use regular text.
These annotations affect legend text only; Top-N ranking and abundances are
unchanged. Phylum, unmatched taxa, Other, and Unknown keep their original labels.
The microbes config is tracked separately by `targets`, so editing it
invalidates stacked bars and the specific ANCOM-BC2 branch, alongside the
mapping targets.

Run `targets::tar_make()` to regenerate outdated outputs at the configured
resolution, or `targets::tar_make(names = gold_relabund_tree)` for stacked bars
only. The current ANCOM-BC2 target combines fitting and plotting, so rebuilding
all figures also reruns that analysis when its plot dependencies change.

New data = drop the metadata workbook and EPI2ME HTML reports into
`data/source/` and re-run `tar_make()`.
Nothing is merged by hand; the pipeline compiles by barcode string.

### Select analysis cohorts

Gold QC and recommendation files are always built for all cohorts. To limit
the downstream processing, dashboards, and analysis, edit
`config/analysis_cohorts.yaml`:

```yaml
selected: all                 # default
# selected: 16S_TM            # one cohort
# selected: [16S_TM, ITS_TM]  # multiple cohorts
```

Supported cohorts are `16S_TM`, `ITS_TM`, and `16S_Nursery`. Changing this
setting and running `targets::tar_make()` invalidates only the downstream
branch; the complete bronze, silver, and gold-QC layers remain unchanged. The
resolved selection is recorded in `Results/analysis/selected_cohorts.csv`.

Additional, overlapping kebun groups can be declared in the same file:

```yaml
selected: 16S_TM
combined_kebun:
  AAL:
    by_cohort:
      16S_TM: [AMR, NSA]
      16S_Nursery: [TPP, GSDI, LTW]
  Sampoerna:
    by_cohort:
      16S_TM: [AT, NSA]
```

Original kebun outputs are always retained. The example adds `AAL` and
`Sampoerna` to every per-kebun analysis (counts, alpha, beta, relative
abundance, temporal ANCOM-BC2, and FAPROTAX). Groups may overlap, but a sample
is included only once within one group. Combined groups are intentionally
excluded from pooled cross-kebun Goal C/D calculations and global dashboard
summaries so samples are not double-counted.

## Project layout

```
config/        schema.yaml, thresholds.yaml, comparisons.yaml  (the data contract)
R/             pipeline functions (ingest, QC, alpha, beta, relabund, counts)
_targets.R     the DAG
docs/          DATA_CONTRACT.md  (rules for incoming data deliveries)
data/raw/      immutable input matrices + metadata (read-only, never edited)
Results/       generated outputs (see below)
```

## Pipeline stages

1. **Ingest** — per-batch TSVs compiled and joined to metadata on the
   globally-unique barcode string (batch number ignored). Strict validation.
2. **QC** — taxonomic filter (Bacteria/Archaea for 16S; Fungi for ITS;
   organelles removed), sample-depth + OTU + 5% prevalence thresholds.
3. **Normalize** — synchronized rarefied + CLR tables (identical sample/OTU set).
4. **Analysis**, per universe and per goal:
   - Alpha (Observed, Pielou, Shannon): unpaired Kruskal-Wallis / Wilcoxon,
     n>=2 gate, BH-adjusted.
   - Beta (Aitchison/Bray-Curtis/Jaccard): ordinations, Ward.D2 dendrograms,
     PERMANOVA. Generated for Goals B and D.
   - Relative abundance: Top-100 stacked bars selected independently for
     phylum, genus, and species, with remaining taxa grouped as Other, plus
     full CSVs.
   - Temporal differential abundance: ANCOM-BC2 at genus and species levels,
     one model per cohort and kebun with fertilizers pooled; exports only
     consecutive contrasts (T0 vs T1, T1 vs T2, ...) as CSVs and dumbbell plots.
   - FAPROTAX functional inference (16S only): normalized species profiles are
     mapped to putative prokaryotic functions, then consecutive timepoints are
     compared per cohort and kebun with fertilizers pooled. Wilcoxon tests use
     BH correction. A cohort-level effect heatmap summarizes direction,
     magnitude, and significance across kebun; selected-function trajectory
     panels show sample distributions and means through time; pairwise
     dumbbells retain detailed comparisons.
   - Replicate-count tables per field.

## The four analysis goals

| Goal | Audience | Question |
|------|----------|----------|
| A | Palm Oil Consultant | Fertilizers within one field at one timepoint |
| B | Palm Oil Consultant | T0->T1 change within one field |
| C | Fertilizer Consultant | Fertilizers across fields at one timepoint |
| D | Fertilizer Consultant | T0->T1 change across all fields |

## Output structure

```
Results/
├── dashboard/
│   ├── data_audit.xlsx            metadata <-> wf mismatches (+ possible
│   │                              matches), repeat sequencing, queued rows
│   ├── low_pass_hypothesis.xlsx   LOW PASS samples + rule-based hypotheses
│   ├── data_report.xlsx           overview, QC per cohort, batches, coverage
│   └── dashboard_summary.xlsx, *.png   QC/diversity dashboard
├── legends/                       shared figure keys, built from
│                                  docs/supplementary.md: treatment_TM.png,
│                                  treatment_Nursery.png, biofertilizer_contents.png,
│                                  timepoint_colours.png, figure_legends.md
├── data_counts/<universe>/<field>_counts.png   replicate inventory tables
│                         Pooled_counts.png/.csv   cohort-wide counts
└── <universe>/
    ├── Goal_A_Intra_Snapshot/<field>/      alpha boxplots + sliced stats
    ├── Goal_B_Intra_Longitudinal/<field>/  alpha trajectories, beta, stacked bars
    ├── Goal_C_Cross_Snapshot/              pooled alpha snapshot
    ├── Goal_D_Cross_Longitudinal/          alpha trajectories, beta, stacked bars
    └── Differential_Abundance_Temporal/<field>/<T0_vs_T1>/<rank>/
                                             ANCOM-BC2 CSVs + dumbbell plot
    └── Functional_FAPROTAX/<field>/<T0_vs_T1>/
                                             functional CSVs + dumbbell plot
```

FAPROTAX annotation audit files are written to `data/gold/faprotax/`.
Cross-kebun run summaries and per-sample annotation coverage are written to
`Results/analysis/faprotax_temporal_summary.csv` and
`Results/analysis/faprotax_annotation_coverage.csv`. Each cohort's
`Functional_FAPROTAX/` root also contains `faprotax_effect_heatmap.png` and
`faprotax_trajectories.png`; the coverage QC plot is in `Results/analysis/`.
The same three visualizations are also generated inside every kebun directory,
using functions ranked from that kebun alone:
`faprotax_effect_heatmap.png`, `faprotax_trajectories.png`, and
`faprotax_annotation_coverage.png`.

Counts and ANCOM-BC2 also include a pooled analysis for each selected cohort:
`16S_TM`, `16S_Nursery`, and `ITS_TM`. Pooled count tables are saved as
`Results/data_counts/<cohort>/Pooled_counts.png` and `Pooled_counts.csv`.
Pooled ANCOM-BC2 CSVs, dumbbells, and trajectory panels are under
`Results/<cohort>/Differential_Abundance_Temporal/Pooled/`, at genus and species
levels. FAPROTAX adds pooled CSVs, dumbbells, heatmaps, trajectories, and
coverage plots under `Results/<16S_cohort>/Functional_FAPROTAX/Pooled/`;
FAPROTAX does not annotate ITS fungi.

Pooling retains individual samples from original kebun within one cohort;
overlapping combined-kebun groups never add duplicate samples. The existing
per-kebun statistical methods and cutoffs are reused for these pooled temporal
comparisons. The cohort/field gate still applies; `da.fields`, when set,
further limits the ANCOM-BC2 pool to the union of the selected groups' members.
Existing analysis summary CSVs include the additional rows as `field = Pooled`.

The additional `Differential_Abundance_Temporal_Specific` analysis first
filters each processed raw-count matrix to taxa matching `config/microbes.yaml`,
then fits separate ANCOM-BC2 models on those counts. Genus names match the
`Genus` mapping; species use exact names plus genus-wide `sp.` entries from
`Species`. Selecting a genus does not automatically select every species
unless that genus also has an `sp.` entry. Cohorts, original/combined kebun,
pooled groups, time contrasts, sensitivity checks, and significance thresholds
follow the regular temporal analysis settings.

These outputs are saved under
`Results/<cohort>/Differential_Abundance_Temporal_Specific/<kebun-or-Pooled>/`,
with pairwise CSVs/dumbbells and trajectory CSVs/PNGs at genus and species
levels. Specific-analysis dumbbell taxon labels and trajectory line labels
include PH product suffixes, such as `Bacillus (PH1, PH4, PH5)` and
`Aspergillus niger (PH2, PH3)`, using the same exact/`sp.` matching as stacked
bars. CSV taxon names remain unchanged. Existing full-community results stay
in their original directory.
Samples with zero matching reads are omitted before testing replication;
comparisons with insufficient samples or fewer than two nonzero taxa get
explicit skip statuses and placeholder plots. The original sample-QC depth
cutoff is not reapplied to the restricted microbe subset.

Audit files in `Results/analysis/` are `da_specific_taxa.csv` (matched taxa,
product codes and cohort counts), `da_specific_samples.csv` (target-read depth
per sample, before per-group replication checks), `da_specific_temporal_summary.csv`,
and `da_specific_trajectory_summary.csv`. These are refitted subset models;
their effect estimates and BH-adjusted values may differ from the full-community
analysis. To run only this branch:

```r
targets::tar_make(names = gold_temporal_da_specific_files)
```

To build these outputs with the existing targets:

```r
targets::tar_make(names = gold_count_tables)
targets::tar_make(names = gold_temporal_da_files)
targets::tar_make(names = faprotax_temporal_files)
```

## Important notes

- **Status: interim** — currently T0 and T1 only (study ongoing, up to T4).
- **Batch confound:** sequencing/extraction batch is confounded with timepoint.
  Within-timepoint comparisons (A, C) are clean; temporal comparisons (B, D)
  are reported descriptively with this caveat. ComBat is not applicable. ITS is
  more affected than 16S (fungal lysis sensitivity).
- **Replication:** 1-2 biological replicates per group; analyses are largely
  descriptive. Stats run only where a group has n>=2.
- **ITS is TM-only** — `ITS_Nursery` is skipped (no data).
- **Repeat sequencing:** one run per sample is used, the latest (`date run`,
  then seq batch). A barcode re-run in a later batch replaces, never adds to,
  the earlier counts.
- **T0 without Kode Pupuk** (e.g. `PAS-PHN-T0-08-SSUM`) is kept as fertilizer
  level `Untreated` (pre-treatment baseline). T1+ samples without one are
  excluded.
- **`-II` samples** are biological replicates from the latest sampling round
  and are pooled with the original replicate of the same kebun x pupuk x waktu.
- Rows with no **Batch Ekstraksi** are treated as queued and left out of QC.
- Stats use **raw p** for plot significance markers; CSVs carry raw + BH-adjusted.

## Reproducibility

Conda pins R + system libraries; `renv.lock` pins exact R package versions;
`targets` caches results and rebuilds only what changed. Rarefaction seed = 42.
