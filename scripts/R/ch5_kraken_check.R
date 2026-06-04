#!/usr/bin/env Rscript
suppressPackageStartupMessages({ library(tidyverse); library(data.table) })

ROOT <- "/QRISdata/Q8083/basespace_runs/project_10179169"
OUT  <- file.path(ROOT, "integration_analysis")
BD <- file.path(ROOT, "spades_output/kraken_bracken_out")

sample_meta <- tribble(
  ~sample,        ~timepoint, ~matrix,
  "35_S3_L001",   "T0", "soil",   "35w_S7_L001",  "T0", "water",
  "38_S1_L001",   "T1", "soil",   "38w_S5_L001",  "T1", "water",
  "310_S4_L001",  "T2", "soil",   "310w_S6_L001", "T2", "water",
  "314_S2_L001",  "T3", "soil",   "314w_S8_L001", "T3", "water"
)
samples <- sample_meta$sample

# Bracken report format: pct, n_reads_clade, n_reads_taxon, rank, ncbi_id, taxon
load_bracken <- function(s) {
  f <- file.path(BD, s, paste0(s, ".report_bracken_species.txt"))
  if (!file.exists(f)) { cat("MISSING:", f, "\n"); return(NULL) }
  d <- fread(f, sep="\t", header=FALSE, fill=TRUE)
  setnames(d, c("pct","n_reads_clade","n_reads_taxon","rank","ncbi_id","taxon"))
  d %>% mutate(sample = s, taxon = str_trim(taxon), rank = str_trim(rank))
}

bracken <- map_dfr(samples, load_bracken)
cat("Loaded Bracken from", n_distinct(bracken$sample), "samples,", nrow(bracken), "rows total\n")

# Species-level only + per-sample relative abundance
bracken_s <- bracken %>%
  filter(rank == "S") %>%
  group_by(sample) %>% mutate(rel_abund = n_reads_taxon / sum(n_reads_taxon)) %>% ungroup() %>%
  left_join(sample_meta, by="sample")

# ============================================================
# 1. Salmonella species detected
# ============================================================
cat("\n=== Salmonella species detected ===\n")
salm <- bracken_s %>% filter(str_detect(taxon, regex("Salmonella", ignore_case=TRUE))) %>%
  arrange(matrix, timepoint, desc(n_reads_taxon)) %>%
  select(sample, timepoint, matrix, taxon, n_reads_taxon, pct, rel_abund)
cat("Total Salmonella species hits:", nrow(salm), "\n")
print(salm, n=30, width=Inf)

# ============================================================
# 2. Per-sample Salmonella summary + soil/water ratio
# ============================================================
salm_per_sample <- bracken_s %>%
  filter(str_detect(taxon, regex("Salmonella", ignore_case=TRUE))) %>%
  group_by(sample, timepoint, matrix) %>%
  summarise(salm_reads = sum(n_reads_taxon),
            salm_rel_abund = sum(rel_abund), .groups="drop") %>%
  right_join(sample_meta, by=c("sample","timepoint","matrix")) %>%
  replace_na(list(salm_reads=0, salm_rel_abund=0)) %>%
  arrange(matrix, timepoint)

cat("\n=== Per-sample Salmonella summary ===\n")
print(salm_per_sample, n=Inf, width=Inf)

soil_m  <- mean(salm_per_sample$salm_rel_abund[salm_per_sample$matrix=="soil"])
water_m <- mean(salm_per_sample$salm_rel_abund[salm_per_sample$matrix=="water"])
cat("\nSoil mean Salmonella rel-abund: ", signif(soil_m, 3), "\n")
cat("Water mean Salmonella rel-abund:", signif(water_m, 3), "\n")
if (water_m > 0) cat("Soil/Water enrichment ratio:", round(soil_m/water_m, 2), "×\n") else cat("Water has 0 Salmonella; ratio = ∞\n")

# ============================================================
# 3. Other enteric pathogens for context
# ============================================================
cat("\n=== Other enteric pathogens (genus-level patterns) ===\n")
enteric_pat <- "Escherichia|Klebsiella|Shigella|Enterobacter|Enterococcus|Vibrio|Pseudomonas aeruginosa|Acinetobacter baumannii"
enteric <- bracken_s %>%
  filter(str_detect(taxon, regex(enteric_pat, ignore_case=TRUE))) %>%
  mutate(genus = word(taxon, 1)) %>%
  group_by(sample, timepoint, matrix, genus) %>%
  summarise(reads = sum(n_reads_taxon), rel = sum(rel_abund), .groups="drop") %>%
  arrange(genus, matrix, timepoint)
print(enteric, n=Inf, width=Inf)

# ============================================================
# 4. Top 10 species per sample (community context)
# ============================================================
cat("\n=== Top 10 species per sample ===\n")
top10 <- bracken_s %>%
  group_by(sample) %>% slice_max(rel_abund, n=10) %>% ungroup() %>%
  arrange(matrix, timepoint, desc(rel_abund)) %>%
  select(timepoint, matrix, sample, taxon, n_reads_taxon, pct, rel_abund)
print(top10, n=80, width=Inf)

# Save outputs
fwrite(salm_per_sample, file.path(OUT, "11_salmonella_per_sample.tsv"), sep="\t")
fwrite(enteric,         file.path(OUT, "12_enteric_pathogens_bracken.tsv"), sep="\t")
fwrite(top10,           file.path(OUT, "13_top10_species_per_sample.tsv"), sep="\t")

cat("\n[done] Saved 11/12/13 to integration_analysis/\n")
