#!/usr/bin/env Rscript
# Ch5 整合分析:RGI / ARGs-OAP / geNomad / MetaBAT2 / CheckM2 / GTDB-Tk / CoverM

suppressPackageStartupMessages({
  library(tidyverse)
  library(data.table)
})

# ============================================================
# 0. CONFIG —— 你需要填的就这里
# ============================================================
ROOT <- "/QRISdata/Q8083/basespace_runs/project_10179169"
OUT  <- file.path(ROOT, "integration_analysis")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

# 样本元数据 —— discharge/rainfall T2 是 peak,其余 T0/T1/T3 你填实际值
sample_meta <- tribble(
  ~sample,        ~timepoint, ~matrix, ~date,        ~discharge_m3s, ~rainfall_mm,
  "35_S3_L001",   "T0", "soil",  "2025-03-05", 1.64,  12.4,
  "35w_S7_L001",  "T0", "water", "2025-03-05", 1.64,  12.4,
  "38_S1_L001",   "T1", "soil",  "2025-03-08", 102.7, 84.2,
  "38w_S5_L001",  "T1", "water", "2025-03-08", 102.7, 84.2,
  "310_S4_L001",  "T2", "soil",  "2025-03-10", 725.4, 244,
  "310w_S6_L001", "T2", "water", "2025-03-10", 725.4, 244,
  "314_S2_L001",  "T3", "soil",  "2025-03-14", 11.8,  4.6,
  "314w_S8_L001", "T3", "water", "2025-03-14", 11.8,  4.6
)
samples <- sample_meta$sample
cat("[",format(Sys.time()),"] Samples (n =", length(samples), ")\n")

# ============================================================
# 1. RGI ARG annotation (Perfect + Strict only)
# ============================================================
cat("\n[1] Loading RGI...\n")
rgi_all <- map_dfr(samples, function(s) {
  f <- file.path(ROOT, "rgi_main_output", s, paste0(s, "_rgi.txt"))
  if (!file.exists(f) || file.info(f)$size < 100) return(NULL)
  d <- fread(f, sep="\t", header=TRUE, na.strings=c("","NA"))
  d %>% filter(Cut_Off %in% c("Perfect","Strict")) %>%
    transmute(sample = s, ORF_ID, Contig, Cut_Off,
              ARG = Best_Hit_ARO,
              drug_class = `Drug Class`,
              mechanism  = `Resistance Mechanism`,
              amr_family = `AMR Gene Family`,
              pct_length = `Percentage Length of Reference Sequence`,
              identity   = Best_Identities)
})
cat("   Total Perfect+Strict ARG hits:", nrow(rgi_all), "\n")

# ============================================================
# 2. geNomad plasmid + virus
# ============================================================
cat("\n[2] Loading geNomad...\n")
plasmid_all <- map_dfr(samples, function(s) {
  f <- file.path(ROOT, "genomad_output", s, "input_summary", "input_plasmid_summary.tsv")
  if (!file.exists(f)) return(NULL)
  fread(f) %>% transmute(sample = s, Contig = seq_name,
                         plasmid_score, plasmid_hallmarks = n_hallmarks)
})
virus_all <- map_dfr(samples, function(s) {
  f <- file.path(ROOT, "genomad_output", s, "input_summary", "input_virus_summary.tsv")
  if (!file.exists(f)) return(NULL)
  fread(f) %>% transmute(sample = s, Contig = seq_name,
                         virus_score, virus_hallmarks = n_hallmarks)
})
cat("   Plasmid contigs:", nrow(plasmid_all), "| Virus contigs:", nrow(virus_all), "\n")

# ============================================================
# 3. MetaBAT2 contig → bin (从 bin.*.fa header 重建)
# ============================================================
cat("\n[3] Building contig→bin map...\n")
bin_map <- map_dfr(samples, function(s) {
  bin_dir <- file.path(ROOT, "metabat2_output", s)
  bfs <- list.files(bin_dir, pattern=paste0("^", s, "_bin\\.\\d+\\.fa$"), full.names=TRUE)
  map_dfr(bfs, function(bf) {
    bin_short <- sub("\\.fa$", "", basename(bf))     # 35_S3_L001_bin.7
    bin_full  <- paste0(s, "_", bin_short)            # 35_S3_L001_35_S3_L001_bin.7  (match GTDB-Tk)
    headers <- readLines(bf) %>% str_subset("^>")
    contigs <- str_extract(headers, "^>\\S+") %>% sub("^>", "", .)
    tibble(sample = s, Contig = contigs, bin_id = bin_full)
  })
})
cat("   Total contigs assigned to bins:", nrow(bin_map), "\n")
cat("   Bins per sample:\n")
print(bin_map %>% distinct(sample, bin_id) %>% count(sample), n = 8)

# ============================================================
# 4. CheckM2 + GTDB-Tk
# ============================================================
cat("\n[4] Loading CheckM2 + GTDB-Tk...\n")
checkm2 <- fread(file.path(ROOT, "checkm2_output", "quality_report.tsv")) %>%
  transmute(mag_id = Name,
            mag_completeness = Completeness,
            mag_contamination = Contamination,
            mag_size = Genome_Size,
            mag_n50 = Contig_N50)

passing_mags <- readLines(file.path(ROOT, "checkm2_output", "passing_mags.txt"))
cat("   CheckM2 medium-quality+ MAGs:", length(passing_mags), "\n")

gtdbtk <- bind_rows(
  fread(file.path(ROOT, "gtdbtk_output", "gtdbtk.bac120.summary.tsv")) %>%
    transmute(mag_id = user_genome, gtdb_classification = classification, gtdb_domain = "Bacteria"),
  fread(file.path(ROOT, "gtdbtk_output", "gtdbtk.ar53.summary.tsv")) %>%
    transmute(mag_id = user_genome, gtdb_classification = classification, gtdb_domain = "Archaea")
) %>%
  separate(gtdb_classification,
           into = c("domain","phylum","class","order","family","genus","species"),
           sep = ";", remove = FALSE, fill = "right") %>%
  mutate(across(c(domain:species), ~ str_replace(., "^[dpcofgs]__", "")))
cat("   GTDB-Tk classified MAGs:", nrow(gtdbtk), "\n")

# ============================================================
# 5. CoverM MAG TPM
# ============================================================
cat("\n[5] Loading CoverM TPM...\n")
tpm_long <- map_dfr(samples, function(s) {
  f <- file.path(ROOT, "coverm_output", paste0(s, "_mag_tpm.tsv"))
  if (!file.exists(f) || file.info(f)$size < 100) {
    cat("   WARN: missing/empty TPM for", s, "\n"); return(NULL)
  }
  d <- fread(f, sep="\t", header=TRUE)
  setnames(d, c("mag_id", "tpm"))
  d %>% mutate(sample = s)
})
cat("   TPM rows total:", nrow(tpm_long), "\n")

# ============================================================
# 6. ARGs-OAP (copies/16S)
# ============================================================
cat("\n[6] Loading ARGs-OAP...\n")
argoap_long <- map_dfr(samples, function(s) {
  f <- file.path(ROOT, "argoap_output_raw", s, "stage_two", "normalized_16S.subtype.txt")
  if (!file.exists(f)) return(NULL)
  d <- fread(f, sep="\t", header=TRUE)
  names(d) <- c("subtype","copies_per_16S")
  d %>% mutate(sample = s)
})
argoap_sample_total <- argoap_long %>%
  group_by(sample) %>%
  summarise(total_arg_copies_16S = sum(copies_per_16S, na.rm=TRUE), .groups="drop")
cat("   ARGs-OAP subtype rows:", nrow(argoap_long), "\n")

# ============================================================
# 7. Build MASTER ARG-contig-MGE-MAG-taxonomy table
# ============================================================
cat("\n[7] Building master table...\n")
master <- rgi_all %>%
  left_join(plasmid_all, by = c("sample","Contig")) %>%
  left_join(virus_all,   by = c("sample","Contig")) %>%
  left_join(bin_map,     by = c("sample","Contig")) %>%
  mutate(
    plasmid_flag = !is.na(plasmid_score),
    virus_flag   = !is.na(virus_score),
    mge_status   = case_when(
      plasmid_flag & virus_flag ~ "ambiguous",
      plasmid_flag ~ "plasmid",
      virus_flag   ~ "virus",
      TRUE         ~ "chromosomal"),
    in_mag = !is.na(bin_id),
    mag_passing = bin_id %in% passing_mags
  ) %>%
  left_join(gtdbtk %>% select(-gtdb_classification),
            by = c("bin_id" = "mag_id")) %>%
  left_join(checkm2 %>% select(mag_id, mag_completeness, mag_contamination),
            by = c("bin_id" = "mag_id")) %>%
  left_join(tpm_long, by = c("sample","bin_id" = "mag_id")) %>%
  left_join(sample_meta, by = "sample")

cat("   Master ARG-table:", nrow(master), "rows ×", ncol(master), "cols\n")
fwrite(master, file.path(OUT, "01_master_arg_table.tsv"), sep="\t")

# ============================================================
# 8. Per-sample summary
# ============================================================
cat("\n[8] Per-sample summary...\n")
per_sample <- master %>%
  group_by(sample, timepoint, matrix) %>%
  summarise(
    n_arg_hits      = n(),
    n_unique_args   = n_distinct(ARG),
    n_plasmid_borne = sum(mge_status == "plasmid"),
    n_virus_borne   = sum(mge_status == "virus"),
    n_chromosomal   = sum(mge_status == "chromosomal"),
    n_in_mag        = sum(in_mag),
    n_in_pass_mag   = sum(mag_passing, na.rm=TRUE),
    pct_plasmid     = 100 * n_plasmid_borne / n_arg_hits,
    .groups="drop"
  ) %>%
  left_join(argoap_sample_total, by="sample") %>%
  left_join(sample_meta %>% select(sample, discharge_m3s, rainfall_mm), by="sample") %>%
  arrange(matrix, timepoint)

fwrite(per_sample, file.path(OUT, "02_per_sample_summary.tsv"), sep="\t")
print(per_sample, n=8, width=Inf)

# ============================================================
# 9. Drug class × sample wide
# ============================================================
cat("\n[9] Drug class breakdown...\n")
drug_class_wide <- master %>%
  mutate(primary_class = str_split(drug_class, ";\\s*", simplify=TRUE)[,1]) %>%
  count(sample, primary_class) %>%
  pivot_wider(names_from = sample, values_from = n, values_fill = 0) %>%
  arrange(primary_class)
fwrite(drug_class_wide, file.path(OUT, "03_drug_class_by_sample.tsv"), sep="\t")

# ============================================================
# 10. ARG host phylum × sample
# ============================================================
host_phylum_wide <- master %>%
  filter(mag_passing) %>%
  count(sample, phylum) %>%
  pivot_wider(names_from = sample, values_from = n, values_fill = 0)
fwrite(host_phylum_wide, file.path(OUT, "04_host_phylum_by_sample.tsv"), sep="\t")

# ============================================================
# 11. Spearman ρ: ARG × discharge / rainfall, matrix-stratified
# ============================================================
cat("\n[11] Spearman correlations...\n")
run_spearman <- function(df, x, y) {
  df %>% group_by(matrix) %>%
    summarise(
      n = sum(!is.na(.data[[x]]) & !is.na(.data[[y]])),
      rho = ifelse(n >= 3, cor(.data[[x]], .data[[y]], method="spearman", use="pairwise.complete"), NA),
      p   = ifelse(n >= 3,
                   suppressWarnings(cor.test(.data[[x]], .data[[y]],
                                             method="spearman", exact=FALSE)$p.value), NA),
      .groups="drop"
    ) %>% mutate(x = x, y = y)
}
spearman_results <- bind_rows(
  run_spearman(per_sample, "discharge_m3s", "total_arg_copies_16S"),
  run_spearman(per_sample, "discharge_m3s", "n_arg_hits"),
  run_spearman(per_sample, "discharge_m3s", "n_plasmid_borne"),
  run_spearman(per_sample, "discharge_m3s", "pct_plasmid"),
  run_spearman(per_sample, "rainfall_mm",   "total_arg_copies_16S"),
  run_spearman(per_sample, "rainfall_mm",   "n_plasmid_borne")
)
fwrite(spearman_results, file.path(OUT, "05_spearman_correlations.tsv"), sep="\t")
print(spearman_results, n=Inf)

# ============================================================
# 12. Fold-change vs T0
# ============================================================
cat("\n[12] Fold-change vs T0...\n")
fold_change <- per_sample %>%
  group_by(matrix) %>%
  mutate(
    fc_arg_hits     = n_arg_hits  / n_arg_hits[timepoint == "T0"],
    fc_plasmid      = n_plasmid_borne / pmax(n_plasmid_borne[timepoint == "T0"], 1),
    fc_copies16S    = total_arg_copies_16S / total_arg_copies_16S[timepoint == "T0"]
  ) %>%
  ungroup() %>%
  select(sample, timepoint, matrix, fc_arg_hits, fc_plasmid, fc_copies16S,
         n_arg_hits, n_plasmid_borne, total_arg_copies_16S)
fwrite(fold_change, file.path(OUT, "06_fold_change_vs_T0.tsv"), sep="\t")
print(fold_change, n=8, width=Inf)

# ============================================================
# Done
# ============================================================
cat("\n[done] Outputs written to:", OUT, "\n")
print(list.files(OUT))
