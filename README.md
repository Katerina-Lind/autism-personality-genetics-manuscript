# Genetic overlap between autism and the Big Five personality dimensions

Paper-specific analysis and supplementary materials for the manuscript examining genetic overlap with ASD factors associated with earlier and later diagnosis. This is a clean submission candidate, based on the expanded v1.1 analysis, not a continuation of the old exploratory repository. The final paper title, authors, journal and DOI will be added after author approval.

## Contents

- `tables/main/`: two editable TSV tables, extracted from the current Methods and Results manuscript.
- `figures/main/`: the two exact PNGs embedded in that manuscript (bubble matrix/forest plot and heatmap/grouped bars).
- `tables/supplementary/`: twenty full-precision result and provenance tables; see [table index](docs/table-index.md).
- `figures/supplementary/`: two additional figures, PNG and SVG.
- `supplementary/Supplementary_materials.docx`: supplementary methods, results, and table and figure guide.
- `scripts/`: retained LDSC acquisition, harmonisation and inference code, expanded trait-specific analyses, paper-specific rerun and figure scripts, and result validation.
- `config/`: GWAS file/column manifest, source accessions and analysis QC thresholds.
- `validation/`: input fingerprints where available, archive provenance and archived validation summaries.

The published tables contain aggregate estimates, not GWAS summary statistics or individual-level data. No raw inputs, fitted LDSC RDS files, S/V matrices, or personal filesystem paths are included. The main figure PNGs are the exact artwork in the current Word draft. The figure script redraws the same numerical content and panel types; regenerated main figure artwork is not pixel-identical to the Word draft. It writes to `build/figures/` by default and leaves the manuscript artwork untouched.

## Quick verification (no GWAS required)

```bash
conda env create -f environment.yml
conda activate autism-personality
make check
make test
make figures
```

Alternatively, install Python dependencies with `python -m pip install -r requirements.txt`. These commands check the distributed estimates, contrast identities and multiplicity adjustment, test inference on synthetic data, and redraw figures. They do not independently reproduce the GWAS/LDSC analysis.

## Recompute inference from original LDSC matrices

Use the original full-precision CSV matrices with labelled rows/columns. Supply the path to the `runs` directory of the original project (containing `baseline8`, `baseline8_common`, `baseline7`, `baseline7_common`, `pairwise`, `common` and `depression`, each with `results/main/S.csv` and `V.csv`).

```bash
make rerun RUNS="$HOME/Documents/autism-personality-genetics-paper/runs"
```

This writes a new `build/recomputed/` directory. It refuses to overwrite that directory and checks the expanded-analysis matrix hashes. To compare a new independently reconstructed matrix, explicitly use `python scripts/run_analysis.py --runs runs --out build/new_fit --allow-different-matrices` after investigating hash differences. Recomputed QC contains matrix-based statistics; the distributed QC and SNP intersection counts additionally reflect the original LDSC logs and harmonised SNP inputs. The overall ASD six-trait reference is derived as a submatrix of baseline8, not refitted as a separate LDSC run. The eight-trait indefinite correlation matrices are retained solely for provenance, common SNP definition and the admissible overall-ASD submatrix; no joint eight-trait regression is fitted.

The independent R calculation of the primary between-factor contrasts can be run using `Rscript scripts/validate_baseline.R /path/to/runs/baseline7/results/main build/baseline_R.tsv` (create `build/` first). Repeat with `baseline7_common` for the restricted analysis.

## Re-run LDSC from raw data

The original acquisition, harmonisation and LDSC procedures are retained. Obtain each exact GWAS release and the reference files under the applicable terms of use, review [data provenance](docs/data.md), and supply checksum-matched local files where required. The exact original GenomicSEM commit is not in the supplied archive. Set `GENOMICSEM_REF` to the actual original 40-character commit before installing it. Do not substitute a newer release and label it an exact reproduction.

```bash
make install                         # requires GENOMICSEM_REF
make acquire LOCAL=/path/to/original/raw-inputs
make references
make munge
make ldsc                            # seven LDSC fits; no separate overall6 fit
make rerun RUNS=runs
```

No raw-data or LDSC rerun has been carried out in the packaging environment. Full-precision matrices and original R session metadata are needed to verify end-to-end numerical reproduction. See the supplementary document and `docs/data.md` for outstanding metadata.

## Statistical conventions

The two primary omnibus tests are corrected jointly using Holm. The expanded tests in Tables S08–S12 are the authoritative results for personality correlations, regression coefficient contrasts, within- and between-factor coefficient changes and unique R². Corrections are separate within each stated family and analysis specification. The distinct original block, cognitive and commonality families are preserved in S15–S17. S14 uses the three-increment family; for the manuscript's fully adjusted personality block contrast use S15 (four-test family). S18 is the original six-model alternative cognitive specification family: its Baseline and Full entries are retained to make the 30-test family transparent, **not** to replace the expanded results in S09. Inference is first-order full-covariance delta method with pointwise normal confidence intervals. R² is stored as a fraction; multiply by 100 for percentages or percentage-point contrasts. Late_minus_early is a signed contrast, not an absolute difference.

## Release checklist

Before making the repository public, confirm: exact internalising accession; exact depression study citation and N convention; original GenomicSEM commit and session information; source terms for redistribution of derived statistics; author names, final title, citation details and code licence. The first eight raw GWAS SHA256 values were not available in the archive. Original authorship and copyright permissions must be confirmed; no new licence has been assigned. The analyses are exploratory except for the two stated primary tests. Sensitivity analyses are not independent replication.
