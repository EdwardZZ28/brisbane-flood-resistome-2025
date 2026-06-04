# Pipeline implementation details (Chapter 5)

This document records tool versions, key parameters, and Bunya HPC paths for full reproducibility. Only the analyses on the medium-quality+ MAG set (n = 156) and Perfect+Strict RGI ARG hits (n = 461) are used in the published Chapter 5 statistics.

## Compute environment

- **HPC**: Bunya (University of Queensland), Rocky 9, EPYC3 nodes
- **Allocation**: `a_obrien`
- **Shared databases**:
  - GTDB R220: `/scratch/opendata/genomics/GTDB/release220/`
  - CheckM2 DB: `/QRISdata/Q9526/databases/checkm2_db/CheckM2_database/uniref100.KO.1.dmnd`
  - geNomad DB v1.9: `/QRISdata/Q9526/databases/genomad_db/`
  - CARD v4.0.1: bundled in RGI venv
- **R**: 4.3.3 (module `r/4.3.3-gfbf-2023a`); user library `~/R/library`; packages tidyverse + data.table

## Sample identifiers

| Sample ID | Timepoint | Matrix | Discharge (m³/s) | Rainfall (mm) |
|---|---|---|---|---|
| 35_S3_L001    | T0 | soil  | 1.64  | 12.4 |
| 35w_S7_L001   | T0 | water | 1.64  | 12.4 |
| 38_S1_L001    | T1 | soil  | 102.7 | 84.2 |
| 38w_S5_L001   | T1 | water | 102.7 | 84.2 |
| 310_S4_L001   | T2 | soil  | 725.4 | 244  |
| 310w_S6_L001  | T2 | water | 725.4 | 244  |
| 314_S2_L001   | T3 | soil  | 11.8  | 4.6  |
| 314w_S8_L001  | T3 | water | 11.8  | 4.6  |

## Pipeline steps and corresponding scripts

| Step | Tool / version | sbatch script | Output location (Bunya) |
|---|---|---|---|
| 0 | Filter contigs ≥1 kb | `scripts/sbatch/01_filter_contigs_1kb.sbatch` | `contigs_min1000/SAMPLE.min1000.fasta` |
| 1 | geNomad v1.12.0 + DB v1.9 (end-to-end) | `02_genomad.sbatch` | `genomad_output/SAMPLE/input_summary/` |
| 2 | RGI v6.0.7 + CARD v4.0.1 (contig mode, DIAMOND) | `03_rgi_main.sbatch` | `rgi_main_output/SAMPLE/SAMPLE_rgi.txt` |
| 3 | MetaBAT2 (`--minContig 1500 --seed 42`) | `04_metabat2.sbatch` | `metabat2_output/SAMPLE/SAMPLE_bin.*.fa` |
| 4 | CheckM2 v1.1.0 | `05_checkm2.sbatch` | `checkm2_output/quality_report.tsv` |
| 5 | GTDB-Tk v2.4.0 + GTDB R220 (`classify_wf --skip_ani_screen`) | `06_gtdbtk_classify.sbatch` | `gtdbtk_output/gtdbtk.bac120.summary.tsv` |
| 6 | CoverM v0.7.0 (genome mode, TPM, minimap2) | `07_coverm_mag_tpm.sbatch` | `coverm_output/SAMPLE_mag_tpm.tsv` |

ARGs-OAP v3.2.2 + SARG v3.2 and Kraken2 v2.1.2 + Bracken v2.8 outputs were pre-existing from upstream processing (read-based annotation) and are summarised in `scripts/R/`.

## Integration analysis (R)

| Script | What it does | Output(s) |
|---|---|---|
| `ch5_integration_analysis.R` | Joins RGI / geNomad / MetaBAT2 / CheckM2 / GTDB-Tk / CoverM / ARGs-OAP into a master ARG table; computes per-sample summary, drug class breakdown, host phylum, Spearman correlations, fold-change vs T0 | `01_master_arg_table.tsv` … `06_fold_change_vs_T0.tsv` |
| `ch5_supplementary.R` | Top 5 ARGs per sample; MAG winners/losers T0 vs T3 water; ARG Shannon/Pielou diversity; *Salmonella* MAG/family check | `07_top5_args_per_sample.tsv` … `10_arg_shannon_diversity.tsv` |
| `ch5_kraken_check.R` | Salmonella species-level relative abundance per sample; enteric pathogen genus panel; top 10 species per sample (Bracken) | `11_salmonella_per_sample.tsv`, `12_enteric_pathogens_bracken.tsv`, `13_top10_species_per_sample.tsv` |
