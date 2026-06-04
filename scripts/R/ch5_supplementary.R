#!/usr/bin/env Rscript
suppressPackageStartupMessages({ library(tidyverse); library(data.table) })

ROOT <- "/QRISdata/Q8083/basespace_runs/project_10179169"
OUT  <- file.path(ROOT, "integration_analysis")

master <- fread(file.path(OUT, "01_master_arg_table.tsv"))
sample_meta <- tribble(
  ~sample,        ~timepoint, ~matrix,
  "35_S3_L001",   "T0", "soil",   "35w_S7_L001",  "T0", "water",
  "38_S1_L001",   "T1", "soil",   "38w_S5_L001",  "T1", "water",
  "310_S4_L001",  "T2", "soil",   "310w_S6_L001", "T2", "water",
  "314_S2_L001",  "T3", "soil",   "314w_S8_L001", "T3", "water"
)
samples <- sample_meta$sample

# ============================================================
# 1. Top 5 ARGs per sample (read-based, from ARGs-OAP)
# ============================================================
cat("\n[1] Top 5 ARGs per sample...\n")
argoap_long <- map_dfr(samples, function(s) {
  f <- file.path(ROOT, "argoap_output_raw", s, "stage_two", "normalized_16S.subtype.txt")
  if (!file.exists(f)) return(NULL)
  d <- fread(f); names(d) <- c("subtype","copies_per_16S")
  d %>% mutate(sample = s) %>% as_tibble()
})
top_args <- argoap_long %>%
  left_join(sample_meta, by="sample") %>%
  arrange(matrix, timepoint, desc(copies_per_16S)) %>%
  group_by(sample) %>% slice_head(n = 5) %>% mutate(rank = row_number()) %>% ungroup() %>%
  select(timepoint, matrix, sample, rank, subtype, copies_per_16S)
fwrite(top_args, file.path(OUT, "07_top5_args_per_sample.tsv"), sep="\t")
print(top_args, n=40, width=Inf)

# Focal ARGs of interest (qac, tet, van, sul, intI1, bla...)
focal_pat <- "tet[A-Z]?|tet\\(|van[A-Z]|qac[EJG]|sul[12]|intI1|blaTEM|blaCTX|blaOXA|erm[BF]|mefA|aac\\(|bacA|BcrA"
focal_timeline <- argoap_long %>%
  filter(str_detect(subtype, regex(focal_pat, ignore_case=TRUE))) %>%
  left_join(sample_meta, by="sample") %>%
  select(timepoint, matrix, subtype, copies_per_16S) %>%
  pivot_wider(names_from = c(matrix, timepoint), values_from = copies_per_16S, values_fill = 0,
              names_sort = TRUE)
fwrite(focal_timeline, file.path(OUT, "08_focal_args_timeline.tsv"), sep="\t")
cat("\nFocal ARG timeline (wide):\n"); print(focal_timeline, n=Inf, width=Inf)

# ============================================================
# 2. MAG-level differential abundance, T0 vs T3 water
# ============================================================
cat("\n[2] MAG TPM T0 vs T3 water...\n")
tpm <- map_dfr(samples, function(s) {
  f <- file.path(ROOT, "coverm_output", paste0(s, "_mag_tpm.tsv"))
  d <- fread(f); setnames(d, c("mag_id","tpm")); d$sample <- s; d
}) %>% as_tibble()

gtdbtk <- bind_rows(
  fread(file.path(ROOT, "gtdbtk_output", "gtdbtk.bac120.summary.tsv")) %>%
    transmute(mag_id = user_genome, classification),
  fread(file.path(ROOT, "gtdbtk_output", "gtdbtk.ar53.summary.tsv")) %>%
    transmute(mag_id = user_genome, classification)
) %>%
  separate(classification, into=c("d","phylum","class","order","family","genus","species"),
           sep=";", remove=FALSE, fill="right") %>%
  mutate(across(c(d:species), ~ str_replace(., "^[dpcofgs]__", "")))

mag_diff <- tpm %>%
  filter(sample %in% c("35w_S7_L001","314w_S8_L001")) %>%
  mutate(timepoint = ifelse(sample == "35w_S7_L001", "T0", "T3")) %>%
  select(mag_id, timepoint, tpm) %>%
  pivot_wider(names_from = timepoint, values_from = tpm, values_fill = 0) %>%
  mutate(log2fc_T3_T0 = log2((T3 + 0.01) / (T0 + 0.01))) %>%
  left_join(gtdbtk %>% select(mag_id, phylum, class, family, genus, species), by="mag_id") %>%
  filter(T0 > 0 | T3 > 0)

winners <- mag_diff %>% filter(T3 > T0) %>% arrange(desc(log2fc_T3_T0)) %>% slice_head(n=15)
losers  <- mag_diff %>% filter(T0 > T3) %>% arrange(log2fc_T3_T0) %>% slice_head(n=15)

cat("\nTop 15 WINNERS (T3 water >> T0 water):\n"); print(winners %>% select(mag_id, T0, T3, log2fc_T3_T0, phylum, class, family, genus), n=Inf, width=Inf)
cat("\nTop 15 LOSERS (T0 water >> T3 water):\n");  print(losers  %>% select(mag_id, T0, T3, log2fc_T3_T0, phylum, class, family, genus), n=Inf, width=Inf)
fwrite(mag_diff, file.path(OUT, "09_mag_diff_T0_T3_water.tsv"), sep="\t")

# ============================================================
# 3. ARG Shannon diversity per sample
# ============================================================
cat("\n[3] ARG Shannon diversity...\n")
shannon <- function(x) { x <- x[x>0]; if (!length(x)) return(0); p <- x/sum(x); -sum(p*log(p)) }
arg_div <- argoap_long %>%
  group_by(sample) %>%
  summarise(n_subtypes = sum(copies_per_16S > 0),
            total_copies_16S = sum(copies_per_16S),
            shannon_H = shannon(copies_per_16S),
            pielou_J = shannon_H / log(pmax(n_subtypes, 2)),
            .groups="drop") %>%
  left_join(sample_meta, by="sample") %>%
  arrange(matrix, timepoint) %>%
  select(timepoint, matrix, sample, n_subtypes, total_copies_16S, shannon_H, pielou_J)
print(arg_div, n=Inf, width=Inf)
fwrite(arg_div, file.path(OUT, "10_arg_shannon_diversity.tsv"), sep="\t")

# ============================================================
# 4. Salmonella check (3 paths)
# ============================================================
cat("\n[4] Salmonella check...\n")
# 4a. MAGs classified as Salmonella
salm_mags <- gtdbtk %>% filter(str_detect(classification, regex("Salmonella", ignore_case=TRUE)))
cat("  (4a) MAGs classified as Salmonella by GTDB-Tk:", nrow(salm_mags), "\n")
if (nrow(salm_mags) > 0) print(salm_mags %>% select(mag_id, classification))

# 4b. ARGs on Enterobacteriaceae/Salmonella MAGs
salm_args <- master %>%
  filter(str_detect(coalesce(family, ""), regex("Enterobacter", ignore_case=TRUE)) |
         str_detect(coalesce(genus, ""),  regex("Salmonella",  ignore_case=TRUE)))
cat("  (4b) ARG hits on Enterobacteriaceae/Salmonella-classified MAGs:", nrow(salm_args), "\n")
if (nrow(salm_args) > 0) print(salm_args %>% select(sample, ARG, family, genus, species) %>% head(20), width=Inf)

# 4c. Search Kraken/Bracken if exists
cat("\n  (4c) Searching for Kraken/Bracken outputs...\n")
candidates <- c(file.path(ROOT, "kraken_bracken_output"),
                file.path(ROOT, "bracken_output"),
                file.path(ROOT, "kraken2_output"))
found <- NULL
for (p in candidates) if (dir.exists(p)) found <- p
if (!is.null(found)) {
  files <- list.files(found, recursive=TRUE, full.names=TRUE, pattern="bracken|species")
  cat("    Found", length(files), "files. First few:\n")
  print(head(files, 5))
} else {
  cat("    No Kraken/Bracken output directory found in", ROOT, "\n")
  cat("    → 14× Salmonella soil enrichment 旧说法目前**无法直接验证**:\n")
  cat("       (i) GTDB-Tk MAGs 没回收到 Salmonella(常见,环境样本中 Salmonella 数量太少不够组装成 MAG)\n")
  cat("       (ii) 没有 Kraken2/Bracken 输出可以查 species-level abundance\n")
  cat("    建议:Results/Discussion 里去掉这个具体数字,或在 Methods 中加 Kraken2 species-level 检索作为 future step\n")
}

cat("\n[done] Supplementary outputs:\n")
print(list.files(OUT, pattern="^(0[789]|10)"))
