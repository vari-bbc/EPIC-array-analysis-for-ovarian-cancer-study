# EPIC-array-analysis-for-ovarian-cancer-study

# EPIC array analysis for an ovarian cancer study

Illumina MethylationEPIC v2 analysis of the OC3 ovarian cancer cell line, testing
**MAT2A knockdown**, **cisplatin (CDDP)**, and their combination. Built on the
Bioconductor package [SeSAMe](https://bioconductor.org/packages/sesame/).

## Files

- `analysis_workflow.R` — main workflow: IDAT import, QC, PCA, differential methylation, output
- `DML_DMR_func.R` — `run_DMP_DMR()`, a wrapper around SeSAMe's `DML()` and `DMR()`
- `run_R_rmd_from_command.sh` — SLURM submission script
- `SampleSheet.xlsx` — array positions, sample names, treatment groups

## What it does

IDATs are read with `openSesame()` (`CDPB` preprocessing, quality masking, probes collapsed
to prefix). chrY probes are dropped — the line is female, so chrY measures background — while
chrX is kept. After a PCA check, `DML()` fits a per-CpG model and `DMR()` merges significant
CpGs into regions, for three contrasts:

| Contrast | Comparison |
| --- | --- |
| `CDDP-Scramble` | cisplatin vs untreated |
| `siMAT2ACDDP-CDDP` | adding MAT2A knockdown to cisplatin |
| `siMAT2ACDDP-siMAT2A` | adding cisplatin to MAT2A knockdown |

Regions are then annotated and split into hyper- and hypo-methylated sets at
`|beta| > beta_thresh` (default 0.05) and adjusted p < 0.05.

## Requirements

R 4.6, with `sesame`, `sesameData`, `SummarizedExperiment`, `tidyverse`, `readxl`,
`ggrepel`, `cowplot`, `patchwork`. Run `sesameDataCache()` once if the machine has no
internet access at runtime.

## Running

Edit the four input paths at the top of `analysis_workflow.R` — they point at internal
storage: `idat_dir`, `sample_sheet`, `hg38_annt_loc` (EPIC v2 hg38 manifest, GENCODE v41),
and `sup_table7` (supplementary table 7 of Noguera-Castells et al. 2023).

```bash
sbatch run_R_rmd_from_command.sh     # SLURM
Rscript --vanilla analysis_workflow.R    # local
```

The import and QC blocks are commented out once cached: Step 1 writes
`data_save/data_OC3.rds`, and later steps read it back. Run that block once first.

## Outputs

Created at runtime, all gitignored:

- `data_save/` — beta matrices and annotated DMR tables (TSV)
- `data_save_RDS/` — per-contrast `DMLSummary`, test results, merged DMR objects
- `plots/` — PCA plots

## License

GNU General Public License v3.0 — see [LICENSE](LICENSE).
