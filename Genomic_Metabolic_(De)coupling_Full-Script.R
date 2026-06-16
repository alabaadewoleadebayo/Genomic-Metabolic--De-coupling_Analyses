###########################################################
# CLPP ANALYSES PIPELINE
# Purpose: Technical replicate averaging + variance testing 
# + post-hoc + Respiration pattern
###########################################################
## ---- Load libraries ----
library(dplyr)
library(readr)
library(tidyr)
library(vegan)
library(rstatix)
library(stringr)
library(tidyverse)
library(ggplot2)
library(ggdist)
library(pheatmap)
set.seed(123)
## =========================================================
## READ DATA
## =========================================================

clpp_raw <- read.csv(
  "CLPP_RawFile.csv",
  sep = ";",
  header = TRUE,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

metadata <- read_csv("Metadata.csv", show_col_types = FALSE)

## =========================================================
## CLEAN & STANDARDIZE
## =========================================================

clpp_raw <- clpp_raw %>%
  rename(
    CO2_rate = `CO2 Rate (ug CO2-C/g/h)`
  ) %>%
  mutate(
    ## Fix decimal commas
    CO2_rate = as.numeric(str_replace(CO2_rate, ",", ".")),
    
    SampleID       = factor(SampleID),
    Field          = factor(Field),
    CarbonSource   = factor(CarbonSource),
    SubstrateGroup = factor(SubstrateGroup)
  )

stopifnot(is.numeric(clpp_raw$CO2_rate))

## =========================================================
## AVERAGE TECHNICAL REPLICATES
## =========================================================

clpp_tech_avg <- clpp_raw %>%
  group_by(
    SampleID,
    Field,
    CarbonSource,
    SubstrateGroup
  ) %>%
  summarise(
    CO2_mean = mean(CO2_rate, na.rm = TRUE),
    CO2_sd   = sd(CO2_rate, na.rm = TRUE),
    n_tech   = sum(!is.na(CO2_rate)),
    .groups  = "drop"
  )

## =========================================================
## MERGE METADATA
## =========================================================

clpp_bio <- clpp_tech_avg %>%
  left_join(metadata, by = "SampleID") %>%
  mutate(
    GroupCode = factor(GroupCode)
  )

## ---- Save biological-replicate table ----
write_csv(clpp_bio, "CLPP_Biological_Averages.csv")

## =========================================================
## BIOLOGICAL MEANS ± SD (FINAL, CORRECT)
## =========================================================
clpp_bio_stats <- clpp_bio %>%
  group_by(
    GroupCode,
    CarbonSource,
    SubstrateGroup
  ) %>%
  summarise(
    mean_CO2 = mean(CO2_mean, na.rm = TRUE),
    sd_CO2   = sd(CO2_mean, na.rm = TRUE),
    n_bio    = n(),
    .groups  = "drop"
  )

write_csv(clpp_bio_stats, "CLPP_Group_Biological_Stats.csv")

## =========================================================
## FILTER VALID COMPARISONS
## =========================================================

clpp_valid <- clpp_bio %>%
  group_by(CarbonSource) %>%
  filter(
    n_distinct(GroupCode) >= 2,
    n_distinct(SampleID) >= 3
  ) %>%
  ungroup()

## =========================================================
## ASSUMPTION TESTS
## =========================================================

normality_tbl <- clpp_valid %>%
  group_by(CarbonSource) %>%
  shapiro_test(CO2_mean)

levene_tbl <- clpp_valid %>%
  group_by(CarbonSource) %>%
  levene_test(CO2_mean ~ GroupCode)

## =========================================================
## PARAMETRIC TESTS (INTERPRET ONLY WHERE ASSUMPTIONS HOLD)
## =========================================================

anova_tbl <- clpp_valid %>%
  group_by(CarbonSource) %>%
  anova_test(CO2_mean ~ GroupCode)

tukey_tbl <- clpp_valid %>%
  group_by(CarbonSource) %>%
  emmeans_test(
    CO2_mean ~ GroupCode,
    p.adjust.method = "tukey"
  )

## =========================================================
## NON-PARAMETRIC TESTS (ROBUST FALLBACK)
## =========================================================

kw_tbl <- clpp_valid %>%
  group_by(CarbonSource) %>%
  kruskal_test(CO2_mean ~ GroupCode)

dunn_tbl <- clpp_valid %>%
  group_by(CarbonSource) %>%
  dunn_test(
    CO2_mean ~ GroupCode,
    p.adjust.method = "BH"
  )

## =========================================================
## TABLE S1
## DESCRIPTIVE + ASSUMPTION TESTS
## =========================================================
desc_tbl <- clpp_bio %>%
  group_by(
    CarbonSource,
    SubstrateGroup,
    GroupCode
  ) %>%
  summarise(
    Mean = mean(CO2_mean, na.rm = TRUE),
    SD   = sd(CO2_mean, na.rm = TRUE),
    n    = n(),
    .groups = "drop"
  ) %>%
  mutate(
    Mean_SD = sprintf("%.2f ± %.2f", Mean, SD)
  ) %>%
  select(
    CarbonSource,
    SubstrateGroup,
    GroupCode,
    Mean_SD,
    n
  )

desc_wide <- desc_tbl %>%
  select(
    CarbonSource,
    SubstrateGroup,
    GroupCode,
    Mean_SD
  ) %>%
  pivot_wider(
    names_from = GroupCode,
    values_from = Mean_SD
  )

n_tbl <- desc_tbl %>%
  group_by(CarbonSource) %>%
  summarise(
    `n/group` = max(n),
    .groups = "drop"
  )

table_S1 <- desc_wide %>%
  left_join(
    n_tbl,
    by = "CarbonSource"
  ) %>%
  left_join(
    normality_tbl %>%
      select(
        CarbonSource,
        W = statistic,
        p
      ) %>%
      rename(
        `Shapiro-Wilk W` = W,
        `Shapiro p` = p
      ),
    by = "CarbonSource"
  ) %>%
  left_join(
    levene_tbl %>%
      select(
        CarbonSource,
        statistic,
        p
      ) %>%
      rename(
        `Levene F` = statistic,
        `Levene p` = p
      ),
    by = "CarbonSource"
  ) %>%
  rename(
    `Carbon Source` = CarbonSource,
    `Substrate Group` = SubstrateGroup,
    `BS Mean ± SD` = BS,
    `MCR Mean ± SD` = MCR,
    `SCR Mean ± SD` = SCR
  ) %>%
  arrange(
    `Substrate Group`,
    `Carbon Source`
  )

write_csv(
  table_S1,
  "Table_S1_CLPP_Descriptive_Assumptions.csv"
)

## =========================================================
## TABLE S2
## INFERENTIAL STATISTICS
## =========================================================

anova_clean <- anova_tbl %>%
  as.data.frame() %>%
  mutate(
    df = paste0(DFn, ", ", DFd)
  ) %>%
  select(
    CarbonSource,
    F,
    df,
    p,
    ges
  )

kw_clean <- kw_tbl %>%
  as.data.frame() %>%
  select(
    CarbonSource,
    statistic,
    df,
    p
  ) %>%
  rename(
    H = statistic,
    KW_p = p
  )

tukey_clean <- tukey_tbl %>%
  as.data.frame() %>%
  mutate(
    Contrast = paste(group1, group2, sep = "–")
  ) %>%
  select(
    CarbonSource,
    Contrast,
    p.adj
  ) %>%
  pivot_wider(
    names_from = Contrast,
    values_from = p.adj
  )

dunn_clean <- dunn_tbl %>%
  as.data.frame() %>%
  mutate(
    Contrast = paste(group1, group2, sep = "–")
  ) %>%
  select(
    CarbonSource,
    Contrast,
    p.adj
  ) %>%
  pivot_wider(
    names_from = Contrast,
    values_from = p.adj
  )

table_S2 <- anova_clean %>%
  left_join(
    kw_clean,
    by = "CarbonSource"
  ) %>%
  left_join(
    tukey_clean,
    by = "CarbonSource"
  ) %>%
  left_join(
    dunn_clean,
    by = "CarbonSource",
    suffix = c("_Tukey","_Dunn")
  ) %>%
  rename(
    `Carbon Source` = CarbonSource,
    `F-statistic` = F,
    `ANOVA df` = df.x,
    `ANOVA p-value` = p,
    `Effect Size (ges)` = ges,
    `H-statistics` = H,
    `KW df` = df.y,
    `KW p-value` = KW_p,
    
    `BS–MCR Tukey_Adj. p` = `BS–MCR_Tukey`,
    `BS–SCR Tukey_Adj. p` = `BS–SCR_Tukey`,
    `MCR–SCR Tukey_Adj. p` = `MCR–SCR_Tukey`,
    
    `BS–MCR Dunn_Adj. p` = `BS–MCR_Dunn`,
    `BS–SCR Dunn_Adj. p` = `BS–SCR_Dunn`,
    `MCR–SCR Dunn_Adj. p` = `MCR–SCR_Dunn`
  ) %>%
  select(
    `Carbon Source`,
    `F-statistic`,
    `ANOVA df`,
    `ANOVA p-value`,
    `Effect Size (ges)`,
    `H-statistics`,
    `KW df`,
    `KW p-value`,
    `BS–MCR Tukey_Adj. p`,
    `BS–SCR Tukey_Adj. p`,
    `MCR–SCR Tukey_Adj. p`,
    `BS–MCR Dunn_Adj. p`,
    `BS–SCR Dunn_Adj. p`,
    `MCR–SCR Dunn_Adj. p`
  ) %>%
  arrange(`Carbon Source`)

write_csv(
  table_S2,
  "Table_S2_CLPP_Inferential_Statistics.csv"
)

write_csv(
  table_S2,
  "Table_S2_CLPP_Inferential_Statistics.csv"
)

## =========================================================
## SAVE STATS OUTPUTS
## =========================================================

write_csv(normality_tbl, "CLPP_Normality_Tests.csv")
write_csv(levene_tbl,    "CLPP_Levene_Tests.csv")
write_csv(anova_tbl,     "CLPP_ANOVA_Results.csv")
write_csv(tukey_tbl,     "CLPP_Tukey_Posthoc.csv")
write_csv(kw_tbl,        "CLPP_Kruskal_Results.csv")
write_csv(dunn_tbl,      "CLPP_Dunn_Posthoc.csv")

## =========================================================
## Visualization: substrate-specific respiration
## =========================================================
clpp_bio %>%
  ggplot(aes(x = CarbonSource,
             y = CO2_mean,
             color = GroupCode)) +
  geom_jitter(
    width = 0.2,
    size = 2,
    alpha = 0.7
  ) +
  stat_summary(
    fun = mean,
    geom = "point",
    shape = 18,
    size = 3,
    color = "black"
  ) +
  facet_wrap(~ SubstrateGroup, scales = "free_x") +
  labs(
    x = "Carbon source",
    y = expression(CO[2]~"respiration rate (µg CO"[2]*"-C g"^{-1}~"h"^{-1}*")"),
    color = "Cropping system"
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      size = 8
    ),
    panel.grid.major.x = element_blank(),
    legend.position = "top"
  )

############################################
# Whole-profile CLPP Ordination
############################################
# STEP 3A.1 — BASELINE CORRECTION
############################################

# Extract water control per sample
water_ctrl <- clpp_bio %>%
  filter(CarbonSource == "Distilled water") %>%
  select(SampleID, water_CO2 = CO2_mean)

# Baseline-correct all substrates
clpp_corr <- clpp_bio %>%
  left_join(water_ctrl, by = "SampleID") %>%
  mutate(
    CO2_corr = CO2_mean - water_CO2,
    CO2_corr = ifelse(CO2_corr < 0, 0, CO2_corr)
  )

# STEP 3A.2 — CREATE SAMPLE × SUBSTRATE MATRIX
clpp_mat <- clpp_corr %>%
  select(SampleID, CarbonSource, CO2_corr) %>%
  pivot_wider(
    names_from  = CarbonSource,
    values_from = CO2_corr,
    values_fill = 0
  )

# Set row names
clpp_mat_df <- clpp_mat %>%
  column_to_rownames("SampleID")

# STEP 3A.3 — ATTACH METADATA
clpp_meta <- clpp_corr %>%
  select(SampleID, GroupCode, Field, Soil) %>%
  distinct()

# STEP 3A.4 — BRAY–CURTIS DISTANCE
clpp_dist <- vegdist(clpp_mat_df, method = "bray")

# STEP 3A.5 — PCoA (PRIMARY ANALYSIS)
pcoa_res <- cmdscale(clpp_dist, eig = TRUE, k = 2)

pcoa_df <- data.frame(
  SampleID = rownames(pcoa_res$points),
  Axis1    = pcoa_res$points[, 1],
  Axis2    = pcoa_res$points[, 2]
) %>%
  left_join(clpp_meta, by = "SampleID")

# Variance explained
pcoa_var <- round(100 * pcoa_res$eig / sum(pcoa_res$eig), 1)

# PCoA PLOT
p_pcoa <- ggplot(pcoa_df, aes(Axis1, Axis2, color = GroupCode)) +
  geom_point(size = 4) +
  stat_ellipse(type = "t", linetype = 2) +
  labs(
    x = paste0("PCoA 1 (", pcoa_var[1], "%)"),
    y = paste0("PCoA 2 (", pcoa_var[2], "%)"),
    title = "PCoA of CLPP respiration profiles (Bray–Curtis)"
  ) +
  theme_classic()

print(p_pcoa)

# STEP 3A.6 — PERMANOVA (LINKED TO ORDINATION)
adonis_res <- adonis2(
  clpp_dist ~ GroupCode,
  data = clpp_meta,
  permutations = 999
)

adonis_res

# STEP 3A.7 — NMDS (ROBUSTNESS CHECK)
set.seed(123)

nmds_res <- metaMDS(
  clpp_mat_df,
  distance = "bray",
  k = 2,
  trymax = 100,
  autotransform = FALSE
)

nmds_df <- data.frame(
  SampleID = rownames(nmds_res$points),
  NMDS1    = nmds_res$points[, 1],
  NMDS2    = nmds_res$points[, 2]
) %>%
  left_join(clpp_meta, by = "SampleID")

# NMDS PLOT
p_nmds <- ggplot(nmds_df, aes(NMDS1, NMDS2, color = GroupCode)) +
  geom_point(size = 4) +
  stat_ellipse(type = "t", linetype = 2) +
  labs(
    title = paste("NMDS of CLPP profiles (Stress =", round(nmds_res$stress, 3), ")")
  ) +
  theme_classic()

print(p_nmds)

##########################################
# 4. R Script — Substrate-Class Aggregation (CORE)
##########################################
# 4.1 Aggregate respiration by substrate class (per sample)

clpp_class <- clpp_bio %>%
  group_by(SampleID, GroupCode, SubstrateGroup) %>%
  summarise(
    CO2_class_mean = mean(CO2_mean, na.rm = TRUE),
    .groups = "drop"
  )

# Sanity check
clpp_class %>%
  count(GroupCode, SubstrateGroup)

# 4.2 Summary table (for reporting / supplement)
clpp_class_summary <- clpp_class %>%
  group_by(GroupCode, SubstrateGroup) %>%
  summarise(
    mean_CO2 = mean(CO2_class_mean),
    sd_CO2   = sd(CO2_class_mean),
    n        = n(),
    .groups = "drop"
  )

# 5. Statistics — Robust, Per-Class Testing
############################################
# 5.1 Kruskal–Wallis per substrate class

kw_results <- clpp_class %>%
  group_by(SubstrateGroup) %>%
  kruskal_test(CO2_class_mean ~ GroupCode)

kw_results

# 5.2 Effect size
effect_sizes <- clpp_class %>%
  group_by(SubstrateGroup) %>%
  kruskal_effsize(CO2_class_mean ~ GroupCode)

effect_sizes

# 5.3 Post hoc Dunn test (only if KW is meaningful)
dunn_results <- clpp_class %>%
  group_by(SubstrateGroup) %>%
  dunn_test(
    CO2_class_mean ~ GroupCode,
    p.adjust.method = "BH"
  )

dunn_results

# 6. Visualization — Publication-Ready
# Option A (Strongly recommended): Boxplots + points

p_class <- ggplot(
  clpp_class,
  aes(x = GroupCode, y = CO2_class_mean, fill = GroupCode)
) +
  geom_boxplot(outlier.shape = NA, alpha = 0.7) +
  geom_jitter(width = 0.15, size = 2, alpha = 0.8) +
  facet_wrap(~ SubstrateGroup, scales = "free_y") +
  labs(
    x = "Cropping system",
    y = expression(CO[2]~production~"(substrate-class mean)"),
    title = "Substrate-class-level CLPP respiration across cropping systems"
  ) +
  theme_classic() +
  theme(
    legend.position = "none",
    strip.background = element_blank(),
    strip.text = element_text(face = "bold")
  )

print(p_class)

# Option B (Supplementary): Heatmap (pattern-focused)

heatmap_df <- clpp_class %>%
  select(SampleID, SubstrateGroup, CO2_class_mean) %>%
  pivot_wider(
    names_from = SubstrateGroup,
    values_from = CO2_class_mean
  ) %>%
  column_to_rownames("SampleID")

pheatmap(
  as.matrix(heatmap_df),
  scale = "row",
  clustering_method = "complete",
  main = "Relative substrate-class respiration profiles"
)

############################################
#    TOTAL AVERAGE SUBSTRATE RESPONSE
############################################
# Total (mean) respiration per sample
# Exclude control (recommended)
clpp_total <- clpp_bio %>%
  filter(SubstrateGroup != "Control") %>%
  group_by(
    SampleID,
    GroupCode
  ) %>%
  summarise(
    Total_CO2_mean = mean(CO2_mean, na.rm = TRUE),
    .groups = "drop"
  )
clpp_total %>% count(GroupCode)

# Assumption checks (do this, even if weak)
# Normality (per group)
normality_total <- clpp_total %>%
  group_by(GroupCode) %>%
  shapiro_test(Total_CO2_mean)

normality_total

# Homogeneity of variance
levene_total <- clpp_total %>%
  levene_test(Total_CO2_mean ~ GroupCode)

levene_total

# Parametric test (ANOVA) — secondary
anova_total <- clpp_total %>%
  anova_test(Total_CO2_mean ~ GroupCode)

anova_total

# Effect size
anova_eff <- clpp_total %>%
  anova_test(Total_CO2_mean ~ GroupCode, effect.size = "ges")

anova_eff

# Non-parametric test (PRIMARY)
# Kruskal-Wallis
kw_total <- clpp_total %>%
  kruskal_test(Total_CO2_mean ~ GroupCode)

kw_total

# Effect size (eta² for KW)
kw_effsize <- clpp_total %>%
  kruskal_effsize(Total_CO2_mean ~ GroupCode)

kw_effsize

# Optional post hoc (only if p < 0.1)
dunn_total <- clpp_total %>%
  dunn_test(
    Total_CO2_mean ~ GroupCode,
    p.adjust.method = "BH"
  )

dunn_total

# Visualization (choose ONE, not both in main text)
# Option A — Clean boxplot (ISME-classic)
p_box <- ggplot(clpp_total, aes(GroupCode, Total_CO2_mean, fill = GroupCode)) +
  geom_boxplot(width = 0.6, outlier.shape = NA, alpha = 0.7) +
  geom_jitter(width = 0.08, size = 2) +
  labs(
    x = "Cropping system",
    y = "Mean respiration across substrates\n(µg CO₂–C g⁻¹ h⁻¹)"
  ) +
  theme_classic() +
  theme(legend.position = "none")

p_box

# Option B — Raincloud (modern, supplementary-friendly)
p_rain <- ggplot(clpp_total, aes(GroupCode, Total_CO2_mean, fill = GroupCode)) +
  stat_halfeye(
    adjust = 0.6,
    width = 0.6,
    .width = 0,
    justification = -0.2,
    alpha = 0.6
  ) +
  geom_boxplot(
    width = 0.15,
    outlier.shape = NA,
    alpha = 0.7
  ) +
  geom_jitter(width = 0.05, size = 2) +
  coord_flip() +
  labs(
    y = "Mean respiration across substrates\n(µg CO₂–C g⁻¹ h⁻¹)",
    x = NULL
  ) +
  theme_classic() +
  theme(legend.position = "none")

p_rain
############################################################
# END OF FUNCTIONAL PIPELINE
############################################################


############################################################
# FUNCTIONAL ANALYSIS PIPELINE
# LEVEL 1, LEVEL 2, LEVEL 3
############################################################
library(dplyr)
library(tidyr)
library(tibble)
library(vegan)
library(rstatix)
library(ggplot2)
library(pheatmap)
set.seed(123)
############################################################
# METADATA
############################################################

meta <- read.csv(
  "Metadata.csv",
  stringsAsFactors = FALSE
)

meta$SampleID <- trimws(meta$SampleID)

meta$GroupCode <- factor(
  meta$GroupCode,
  levels = c("BS","MCR","SCR")
)

############################################################
# FUNCTION
############################################################

run_functional_analysis <- function(
    raw_file,
    rel_file,
    level
){
  
  cat("\n============================\n")
  cat(level,"\n")
  cat("============================\n")
  
  ##########################################################
  # LOAD DATA
  ##########################################################
  
  func_raw <- read.csv(
    raw_file,
    sep = ";",
    check.names = FALSE
  )
  
  func_rel <- read.csv(
    rel_file,
    sep = ";",
    check.names = FALSE
  )
  
  colnames(func_raw) <- trimws(colnames(func_raw))
  colnames(func_rel) <- trimws(colnames(func_rel))
  
  ##########################################################
  # RAW MATRIX
  ##########################################################
  func_raw <- func_raw %>%
    filter(
      !is.na(Functional_Category),
      Functional_Category != "",
      Functional_Category != "#NAME?"
    )
  
  func_rel <- func_rel %>%
    filter(
      !is.na(Functional_Category),
      Functional_Category != "",
      Functional_Category != "#NAME?"
    )
  
  func_mat <- func_raw %>%
    select(-Description) %>%
    column_to_rownames("Functional_Category") %>%
    mutate(
      across(
        everything(),
        as.numeric
      )
    ) %>%
    as.matrix()
  
  ##########################################################
  # ALIGN SAMPLES
  ##########################################################
  
  common_samples <- intersect(
    meta$SampleID,
    colnames(func_mat)
  )
  
  func_mat <- func_mat[
    ,
    common_samples
  ]
  
  meta_sub <- meta %>%
    filter(
      SampleID %in% common_samples
    )
  
  meta_sub <- meta_sub[
    match(
      common_samples,
      meta_sub$SampleID
    ),
  ]
  
  stopifnot(
    identical(
      colnames(func_mat),
      meta_sub$SampleID
    )
  )
  
  ##########################################################
  # ALPHA DIVERSITY
  ##########################################################
  
  func_alpha <- data.frame(
    SampleID = colnames(func_mat),
    Richness = specnumber(
      t(func_mat)
    ),
    Shannon = diversity(
      t(func_mat),
      index = "shannon"
    )
  ) %>%
    left_join(
      meta_sub,
      by = "SampleID"
    )
  
  richness_kw <- kruskal_test(
    func_alpha,
    Richness ~ GroupCode
  )
  
  shannon_kw <- kruskal_test(
    func_alpha,
    Shannon ~ GroupCode
  )
  
  write.csv(
    richness_kw,
    paste0(level,"_Richness_KW.csv"),
    row.names = FALSE
  )
  
  write.csv(
    shannon_kw,
    paste0(level,"_Shannon_KW.csv"),
    row.names = FALSE
  )
  
  ##########################################################
  # BETA DIVERSITY
  ##########################################################
  
  func_bc <- vegdist(
    t(func_mat),
    method = "bray"
  )
  
  ##########################################################
  # DISPERSION
  ##########################################################
  
  disp <- betadisper(
    func_bc,
    meta_sub$GroupCode
  )
  
  disp_test <- permutest(
    disp,
    permutations = 999
  )
  
  disp_out <- data.frame(
    F_value =
      disp_test$tab[1,"F"],
    P_value =
      disp_test$tab[1,"Pr(>F)"]
  )
  
  write.csv(
    disp_out,
    paste0(level,"_Dispersion.csv"),
    row.names = FALSE
  )
  
  ##########################################################
  # PERMANOVA
  ##########################################################
  
  adonis_func <- adonis2(
    func_bc ~ GroupCode,
    data = meta_sub,
    permutations = 9999
  )
  
  write.csv(
    as.data.frame(adonis_func),
    paste0(level,"_PERMANOVA.csv")
  )
  
  ##########################################################
  # PAIRWISE PERMANOVA
  ##########################################################
  
  groups <- levels(
    droplevels(meta_sub$GroupCode)
  )
  
  pairwise_results <- data.frame()
  
  for(i in 1:(length(groups)-1)){
    
    for(j in (i+1):length(groups)){
      
      grp1 <- groups[i]
      grp2 <- groups[j]
      
      idx <- meta_sub$GroupCode %in%
        c(grp1,grp2)
      
      sub_meta <- meta_sub[idx, ]
      
      sub_mat <- func_mat[
        ,
        idx
      ]
      
      sub_bc <- vegdist(
        t(sub_mat),
        method = "bray"
      )
      
      ad <- adonis2(
        sub_bc ~ GroupCode,
        data = sub_meta,
        permutations = 9999
      )
      
      pairwise_results <- rbind(
        pairwise_results,
        data.frame(
          Comparison =
            paste(grp1,"vs",grp2),
          
          F =
            ad$F[1],
          
          R2 =
            ad$R2[1],
          
          p =
            ad$`Pr(>F)`[1]
        )
      )
    }
  }
  
  pairwise_results$p.adj <- p.adjust(
    pairwise_results$p,
    method = "BH"
  )
  
  write.csv(
    pairwise_results,
    paste0(level,"_Pairwise_PERMANOVA.csv"),
    row.names = FALSE
  )
  
  ##########################################################
  # PCOA
  ##########################################################
  
  func_pcoa <- cmdscale(
    func_bc,
    eig = TRUE,
    k = 2
  )
  
  func_var <- round(
    100 * func_pcoa$eig /
      sum(func_pcoa$eig),
    2
  )
  
  pcoa_df <- data.frame(
    SampleID =
      colnames(func_mat),
    
    PCoA1 =
      func_pcoa$points[,1],
    
    PCoA2 =
      func_pcoa$points[,2]
  ) %>%
    left_join(
      meta_sub,
      by = "SampleID"
    )
  
  p <- ggplot(
    pcoa_df,
    aes(
      PCoA1,
      PCoA2,
      color = GroupCode
    )
  ) +
    geom_point(size = 4) +
    stat_ellipse() +
    theme_classic() +
    labs(
      title =
        paste0(level," Functional Composition"),
      
      x =
        paste0(
          "PCoA1 (",
          func_var[1],
          "%)"
        ),
      
      y =
        paste0(
          "PCoA2 (",
          func_var[2],
          "%)"
        )
    )
  
  ggsave(
    paste0(level,"_PCOA.png"),
    p,
    width = 6,
    height = 5
  )
  
  ##########################################################
  # SAVE ALPHA TABLE
  ##########################################################
  
  write.csv(
    func_alpha,
    paste0(level,"_Alpha_Diversity.csv"),
    row.names = FALSE
  )
  
  cat(level," complete.\n")
}

############################################################
# RUN ALL LEVELS
############################################################

run_functional_analysis(
  "Functional_Raw1.csv",
  "Functional_Level1.csv",
  "Level1"
)

run_functional_analysis(
  "Functional_Raw2.csv",
  "Functional_Level2.csv",
  "Level2"
)

run_functional_analysis(
  "Functional_Raw3.csv",
  "Functional_Level3.csv",
  "Level3"
)

##########################################################
# RELATIVE ABUNDANCE VISUALIZATION
##########################################################

func_rel_df <- func_rel %>%
  
  select(
    -any_of("Description")
  ) %>%
  
  pivot_longer(
    cols = -Functional_Category,
    names_to = "SampleID",
    values_to = "Abundance"
  ) %>%
  
  mutate(
    SampleID = trimws(SampleID),
    Abundance = as.numeric(
      gsub(",", "", Abundance)
    ),
    Abundance = replace_na(
      Abundance,
      0
    )
  ) %>%
  
  left_join(
    meta,
    by = "SampleID"
  )

##########################################################
# TOP DISCRIMINATING FUNCTIONS
##########################################################
func_diff <- func_rel_df %>%
  group_by(
    Functional_Category,
    GroupCode
  ) %>%
  summarise(
    MeanAbundance =
      mean(Abundance),
    .groups = "drop"
  ) %>%
  pivot_wider(
    names_from = GroupCode,
    values_from = MeanAbundance
  ) %>%
  mutate(
    BS_enrichment =
      BS - ((MCR + SCR)/2),
    
    MCR_enrichment =
      MCR - ((BS + SCR)/2),
    
    SCR_enrichment =
      SCR - ((BS + MCR)/2)
  )

func_diff <- func_diff %>%
  filter(
    Functional_Category != "Others",
    Functional_Category != "Transcriptional regulator",
    Functional_Category != "transcriptional regulator"
  )

func_diff <- func_diff %>%
  mutate(
    max_enrichment =
      pmax(
        abs(BS_enrichment),
        abs(MCR_enrichment),
        abs(SCR_enrichment)
      )
  )

top_funcs <- func_diff %>%
  slice_max(
    max_enrichment,
    n = 20
  ) %>%
  pull(
    Functional_Category
  )
# -------------------------------
# Group Mean Stacked bar — per sample
# -------------------------------
func_group_mean <- func_rel_df %>%
  filter(
    Functional_Category %in% top_funcs
  ) %>%
  group_by(
    GroupCode,
    Functional_Category
  ) %>%
  summarise(
    MeanAbundance =
      mean(Abundance),
    .groups = "drop"
  )
level <- "Level3"
p_stack <- ggplot(
  func_group_mean,
  aes(
    GroupCode,
    MeanAbundance,
    fill = Functional_Category
  )
) +
  geom_col() +
  theme_bw() +
  labs(
    x = "Cropping system",
    y = "Mean relative abundance (%)"
  )

ggsave(
  paste0(level,"_StackedBar.png"),
  p_stack,
  width = 8,
  height = 6,
  dpi = 600
)
# -------------------------------
# Stacked bar — normalized by group
# -------------------------------
func_group_norm <- func_group_mean %>%
  group_by(GroupCode) %>%
  mutate(
    Relative =
      MeanAbundance /
      sum(MeanAbundance)
  )
level <- "Level3"
p_norm <- ggplot(
  func_group_norm,
  aes(
    GroupCode,
    Relative,
    fill = Functional_Category
  )
) +
  geom_col() +
  theme_bw() +
  labs(
    x = "Cropping system",
    y = "Relative composition"
  )

ggsave(
  paste0(level,"_NormalizedStackedBar.png"),
  p_norm,
  width = 8,
  height = 6,
  dpi = 600
)

# -------------------------------
# Heatmap (z-scored)
# -------------------------------
func_heat <- func_diff %>%
  filter(
    Functional_Category %in% top_funcs
  ) %>%
  select(
    Functional_Category,
    BS,
    MCR,
    SCR
  )

heat_mat <- func_heat %>%
  column_to_rownames(
    "Functional_Category"
  ) %>%
  as.matrix()

png(
  paste0(level,"_Heatmap.png"),
  width = 2200,
  height = 2600,
  res = 300
)

pheatmap(
  heat_mat,
  scale = "row",
  clustering_method = "complete",
  fontsize_row = 8,
  fontsize_col = 12,
  border_color = NA
)

#dev.off()

#-------------------------------------------
# Differential Functions Plot (MAIN FIGURE)
#-------------------------------------------
func_diff <- func_rel_df %>%
  group_by(
    Functional_Category,
    GroupCode
  ) %>%
  summarise(
    MeanAbundance =
      mean(Abundance),
    .groups = "drop"
  ) %>%
  pivot_wider(
    names_from = GroupCode,
    values_from = MeanAbundance
  )

func_diff <- func_diff %>%
  filter(
    Functional_Category != "Others",
    Functional_Category != "Transcriptional regulator",
    Functional_Category != "transcriptional regulator"
  )

func_diff <- func_diff %>%
  mutate(
    
    BS_enrichment =
      BS - ((MCR + SCR)/2),
    
    MCR_enrichment =
      MCR - ((BS + SCR)/2),
    
    SCR_enrichment =
      SCR - ((BS + MCR)/2)
  )

#-------------------------------------------
# Top enriched functions
#-------------------------------------------

top_bs <- func_diff %>%
  slice_max(
    BS_enrichment,
    n = 10
  ) %>%
  transmute(
    Functional_Category,
    Group = "Bulk soil",
    Enrichment = BS_enrichment
  )

top_mcr <- func_diff %>%
  slice_max(
    MCR_enrichment,
    n = 10
  ) %>%
  transmute(
    Functional_Category,
    Group = "Monoculture carrot",
    Enrichment = MCR_enrichment
  )

top_scr <- func_diff %>%
  slice_max(
    SCR_enrichment,
    n = 10
  ) %>%
  transmute(
    Functional_Category,
    Group = "Soybean–carrot rotation",
    Enrichment = SCR_enrichment
  )

top_enriched <- bind_rows(
  top_bs,
  top_mcr,
  top_scr
)

#-------------------------------------------
# Differential enrichment figure
#-------------------------------------------

p_diff <- ggplot(
  top_enriched,
  aes(
    x = reorder(
      Functional_Category,
      Enrichment
    ),
    y = Enrichment,
    fill = Group
  )
) +
  geom_col(
    width = 0.85
  ) +
  facet_wrap(
    ~Group,
    scales = "free_y",
    ncol = 1
  ) +
  coord_flip() +
  theme_bw(base_size = 12) +
  theme(
    strip.text =
      element_text(face = "bold"),
    
    axis.text.y =
      element_text(size = 9),
    
    legend.position = "none"
  ) +
  labs(
    x = NULL,
    y = "Relative enrichment (%)"
  )

ggsave(
  "Level3_DifferentialFunctions.png",
  p_diff,
  width = 9,
  height = 12,
  dpi = 600
)

############################################################
# END OF FUNCTIONAL PIPELINE
############################################################

############################################################
# ECOLOGICAL STRATEGY ALLOCATION ANALYSIS PIPELINE
############################################################
library(dplyr)
library(tidyr)
library(stringr)
library(vegan)
library(rstatix)
library(ggplot2)
library(readr)
set.seed(123)
# =====================================================
# METADATA
# =====================================================

meta <- read.csv(
  "Metadata.csv",
  stringsAsFactors = FALSE
)

meta$GroupCode <- factor(
  meta$GroupCode,
  levels = c("BS","MCR","SCR")
)

# =====================================================
# LEVEL 3 FUNCTIONAL DATA
# =====================================================

func3 <- read.csv(
  "Functional_Level3.csv",
  sep = ";",
  stringsAsFactors = FALSE,
  check.names = FALSE
)

# =====================================================
# ECOLOGICAL STRATEGY ASSIGNMENT
# =====================================================
desc <- tolower(func3$Description)

func3$Strategy <- case_when(
  
  #----------------------------------
  # Resource acquisition
  #----------------------------------
  str_detect(
    desc,
    "transporter|permease|uptake|abc transporter|efflux|
   facilitator superfamily|solute-binding|receptor family|ligand binding region|
   substrate-binding|symporter|import|major facilitator|facilitator superfamily|
    tonb|substrate-binding|solute-binding|binding protein|tonb dependent receptor|periplasmic binding protein|substrate-binding|amino acid"
  ) ~ "Resource_Acquisition",
  
  #----------------------------------
  # Environmental sensing
  #----------------------------------
  str_detect(
    desc,
    "regulator|sensor|kinase|signal|transduction|lux|lysr|xre|sigma-70|helix-turn-helix|helix_turn_helix|
   phytochrome|pas fold|helix_turn|receiver domain|lux regulon|lysr|xre-family|phytochrome|pas fold|
    dna-binding|receiver domain|cyclic nucleotide|pas motif|stas domain|rok family"
  ) ~ "Environmental_Sensing",
  
  #----------------------------------
  # Energy metabolism
  #----------------------------------
  str_detect(
    desc,
    "oxidoreductase|dehydrogenase|cytochrome|respiration|fad binding|nad(ph)h|rieske|
      4fe-4s|2fe-2s|cytochrome|monooxygenase|oxidase|reductase|redoxin|electron transport"
  ) ~ "Energy_Metabolism",
  
  #----------------------------------
  # Central metabolism
  #----------------------------------
  str_detect(
    desc,
    "hydrolase|amidase|polyketide|antibiotic biosynthesis|snoal|
    secondary metabolite|monooxygenase|esterase|deacetylase|racemase|
   peptidase|thiolase|epimerase|isomerase|phosphatase|glyoxalase|lyase|
   cupin|aldo_keto|metabolism|cupin|nudix|thioesterase|esterase|epimerase"  
  ) ~ "Central_Metabolism",
  
  #----------------------------------
  # Growth and biosynthesis
  #----------------------------------
  str_detect(
    desc,
    "synthetase|ligase|translation|ribosomal|biosynthesis|aminoacyl|glycosyltransferase|transferase|
      acetyl transferase|methyl transferase|amino transferase|acyltransferase|coa transferase|
      polymerase|glycosyltransferase|glycosyl transferase|methyltransferase|acetyltransferase|
      aminotransferase|coa-transferase|biosynthesis protein"
  ) ~ "Growth_Biosynthesis",
  
  #----------------------------------
  # Maintenance and repair
  #----------------------------------
  str_detect(
    desc,
    "repair|recombination|endonuclease|
      exonuclease|pin domain|transposase|integrase|phage|dde|
      dinb|recombination|chaperone|hsp|aaa atpase|aaa domain|integrase|transposase"
  ) ~ "Maintenance_Repair",
  
  #----------------------------------
  # Interaction / competition
  #----------------------------------
  str_detect(
    desc,
    "membrane|surface|
   secretion|export|
   beta-lactamase|
   antibiotic|antitoxin|toxin"
  ) ~ "Interaction_Competition",
  
  #----------------------------------
  # Stress response
  #----------------------------------
  str_detect(
    desc,
    "stress|detox|toxin-antitoxin|toxic component|alkyl hydroperoxidase|rhodanese|
    detoxification|antibiotic resistance|rnd|resistance|heat shock|
   antioxidant|hydroperoxide"
  ) ~ "Stress_Response",
  
  #----------------------------------
  # Motility_Colonization
  #----------------------------------
  str_detect(
    desc,
    "flagella|flagellar|diguanylate cyclase|phosphodiesterase|
   chemotaxis|motility|pilus|guanylyl cyclase"
  ) ~ "Motility_Colonization",
  
  #----------------------------------
  # Cellular organization
  #----------------------------------
  str_detect(
    desc,
    "tetratricopeptide|snare|golgi|cellular activities|polysaccharide biosynthesis|mannosyltransferase|cell wall"
  ) ~ "Cellular_Organization",
  
  #----------------------------------
  # Unannotated
  #----------------------------------
  is.na(desc) ~ "Unannotated",
  
  TRUE ~ "Other"
)

func3 %>%
  count(Strategy) %>%
  mutate(
    Percent = round(
      100 * n / sum(n),
      1
    )
  )

func3 %>%
  filter(Strategy == "Other") %>%
  count(Description, sort = TRUE) %>%
  head(100)
sum(is.na(func3$Description))
# =====================================================
# SUM FUNCTIONS INTO STRATEGIES
# =====================================================

strategy_table <- func3 %>%
  select(
    Strategy,
    SCR1,SCR2,SCR3,SCR4,
    BS1,BS2,BS3,BS4,
    MCR1,MCR2,MCR3,MCR4
  ) %>%
  group_by(Strategy) %>%
  summarise(
    across(everything(), sum),
    .groups = "drop"
  )

# =====================================================
# SAMPLE x STRATEGY MATRIX
# =====================================================

strategy_long <- strategy_table %>%
  pivot_longer(
    -Strategy,
    names_to = "SampleID",
    values_to = "Abundance"
  )

strategy_wide <- strategy_long %>%
  pivot_wider(
    names_from = Strategy,
    values_from = Abundance
  ) %>%
  as.data.frame()

rownames(strategy_wide) <- strategy_wide$SampleID

strategy_mat <- as.matrix(
  strategy_wide[
    ,
    setdiff(
      colnames(strategy_wide),
      "SampleID"
    )
  ]
)

# =====================================================
# METADATA
# =====================================================

meta <- read.csv(
  "Metadata.csv",
  stringsAsFactors = FALSE
)

meta <- meta %>%
  mutate(
    SampleID = trimws(SampleID),
    GroupCode = trimws(GroupCode)
  )

# verify IDs
print(meta$SampleID)

# =====================================================
# MATCH METADATA TO MATRIX
# =====================================================

meta2 <- data.frame(
  SampleID = rownames(strategy_mat),
  stringsAsFactors = FALSE
)

meta2 <- meta2 %>%
  left_join(
    meta %>%
      select(SampleID, GroupCode),
    by = "SampleID"
  )

print(meta2)

table(meta2$GroupCode, useNA = "ifany")

meta2$GroupCode <- factor(
  meta2$GroupCode,
  levels = c(
    "BS",
    "MCR",
    "SCR"
  )
)

# =====================================================
# RELATIVE STRATEGY ALLOCATION
# =====================================================

strategy_rel <- decostand(
  strategy_mat,
  method = "total"
) * 100
print(strategy_rel)

allocation <- as.data.frame(strategy_rel)

allocation$SampleID <- rownames(allocation)

allocation <- allocation %>%
  pivot_longer(
    -SampleID,
    names_to = "Strategy",
    values_to = "Allocation"
  ) %>%
  left_join(
    meta2,
    by = "SampleID"
  )

table(allocation$GroupCode, useNA = "ifany")

# =====================================================
# KRUSKAL-WALLIS
# =====================================================
allocation_test <- allocation %>%
  filter(
    !Strategy %in%
      c("Other","Unannotated")
  )

allocation_results <- allocation_test %>%
  group_by(Strategy) %>%
  kruskal_test(
    Allocation ~ GroupCode
  )

allocation_kw <- allocation_results %>%
  mutate(
    p.adj = p.adjust(
      p,
      method = "BH"
    )
  )
print(allocation_results)
print(allocation_kw)
write.csv(
  allocation_kw,
  "Allocation_KW_Adjusted.csv",
  row.names = FALSE
)
# =====================================================
# POST-HOC
# =====================================================

pairwise_results <- allocation_test %>%
  group_by(Strategy) %>%
  dunn_test(
    Allocation ~ GroupCode,
    p.adjust.method = "BH"
  )

print(pairwise_results)
write.csv(
  pairwise_results,
  "Allocation_Pairwise_Results.csv",
  row.names = FALSE
)
# =====================================================
# STRATEGY BETA DIVERSITY
# =====================================================
strategy_bc <- vegdist(
  strategy_rel,
  method = "bray"
)

meta_perm <- meta %>%
  filter(
    SampleID %in%
      rownames(strategy_rel)
  ) %>%
  arrange(
    match(
      SampleID,
      rownames(strategy_rel)
    )
  )

adonis_strategy <- adonis2(
  strategy_bc ~ GroupCode,
  data = meta,
  permutations = 9999
)

print(adonis_strategy)
# =====================================================
# DISPERSION TEST
# =====================================================

disp <- betadisper(
  strategy_bc,
  meta$GroupCode
)

permutest(
  disp,
  permutations = 999
)
# =====================================================
# PCOA
# =====================================================
strategy_pcoa <- cmdscale(
  strategy_bc,
  eig = TRUE,
  k = 2
)

pcoa_df <- data.frame(
  SampleID = rownames(strategy_rel),
  PCO1 = strategy_pcoa$points[,1],
  PCO2 = strategy_pcoa$points[,2]
) %>%
  left_join(meta, by = "SampleID")

ggplot(
  pcoa_df,
  aes(
    PCO1,
    PCO2,
    color = GroupCode
  )
) +
  geom_point(size = 4) +
  stat_ellipse(level = 0.95) +
  theme_bw()

# =====================================================
# ALLOCATION PLOT
# =====================================================
allocation_plot <- allocation %>%
  filter(
    Strategy != "Other",
    Strategy != "Unannotated"
  )

allocation_plot <- allocation_plot %>%
  mutate(
    Strategy = trimws(
      as.character(Strategy)
    ),
    
    Strategy = case_when(
      
      Strategy == "Energy_Metabolism" ~
        "Energy Metabolism",
      
      Strategy == "Central_Metabolism" ~
        "Central Metabolism",
      
      Strategy == "Environmental_Sensing" ~
        "Environmental Sensing",
      
      Strategy == "Growth_Biosynthesis" ~
        "Growth and Biosynthesis",
      
      Strategy == "Interaction_Competition" ~
        "Interaction and Competition",
      
      Strategy == "Maintenance_Repair" ~
        "Maintenance and Repair",
      
      Strategy == "Motility_Colonization" ~
        "Motility and Colonization",
      
      Strategy == "Resource_Acquisition" ~
        "Resource Acquisition",
      
      Strategy == "Stress_Response" ~
        "Stress Response",
      
      TRUE ~ Strategy
    )
  )

ggplot(
  allocation_plot,
  aes(
    GroupCode,
    Allocation,
    fill = GroupCode
  )
) +
  geom_boxplot() +
  facet_wrap(
    ~ Strategy,
    scales = "free_y"
  ) +
  theme_bw()

#-----------------------
# Main plot for Ms
#-----------------------
p_alloc <- ggplot(
  allocation_plot,
  aes(
    GroupCode,
    Allocation,
    fill = GroupCode
  )
) +
  geom_boxplot(
    outlier.shape = NA,
    alpha = 0.7
  ) +
  geom_jitter(
    width = 0.12,
    size = 1.8,
    alpha = 0.7
  ) +
  facet_wrap(
    ~ Strategy,
    scales = "free_y",
    ncol = 3
  ) +
  labs(
    x = NULL,
    y = "Relative allocation (%)"
  ) +
  theme_bw(base_size = 15) +
  theme(
    strip.text =
      element_text(face = "bold"),
    
    legend.position =
      "none",
    
    axis.text.x =
      element_text(
        angle = 20,
        hjust = 1
      )
  )

ggsave(
  "Strategy_Allocation.png",
  p_alloc,
  width = 12,
  height = 8,
  dpi = 600
)

# =====================================================
# SAVE OUTPUTS
# =====================================================

dir.create(
  "Strategy_Analysis_Output",
  showWarnings = FALSE
)

# -----------------------------------
# Kruskal-Wallis
# -----------------------------------

write.csv(
  allocation_results,
  "Strategy_Analysis_Output/Kruskal_Strategy_Results.csv",
  row.names = FALSE
)

# -----------------------------------
# Dunn post hoc
# -----------------------------------

write.csv(
  pairwise_results,
  "Strategy_Analysis_Output/Dunn_Strategy_Posthoc.csv",
  row.names = FALSE
)

# -----------------------------------
# Strategy allocation values
# -----------------------------------

write.csv(
  allocation,
  "Strategy_Analysis_Output/Strategy_Allocation_Percentages.csv",
  row.names = FALSE
)

# -----------------------------------
# Strategy matrix
# -----------------------------------

write.csv(
  strategy_rel,
  "Strategy_Analysis_Output/Strategy_Relative_Abundance_Matrix.csv"
)

# -----------------------------------
# PERMANOVA
# -----------------------------------

adonis_df <- as.data.frame(adonis_strategy)

write.csv(
  adonis_df,
  "Strategy_Analysis_Output/PERMANOVA_Strategy.csv"
)

# -----------------------------------
# Dispersion test
# -----------------------------------

disp_result <- permutest(
  disp,
  permutations = 999
)

disp_df <- data.frame(
  F_value = disp_result$tab[1,"F"],
  P_value = disp_result$tab[1,"Pr(>F)"]
)

write.csv(
  disp_df,
  "Strategy_Analysis_Output/Dispersion_Test.csv",
  row.names = FALSE
)

# -----------------------------------
# PCoA coordinates
# -----------------------------------

write.csv(
  pcoa_df,
  "Strategy_Analysis_Output/Strategy_PCoA_Coordinates.csv",
  row.names = FALSE
)

# =====================================================
# SAVE FIGURES
# =====================================================

p1 <- ggplot(
  pcoa_df,
  aes(
    PCO1,
    PCO2,
    color = GroupCode
  )
) +
  geom_point(size = 4) +
  stat_ellipse(level = 0.95) +
  theme_bw()

ggsave(
  filename = "Strategy_Analysis_Output/Strategy_PCoA.png",
  plot = p1,
  width = 7,
  height = 5,
  dpi = 600
)

p2 <- ggplot(
  allocation,
  aes(
    GroupCode,
    Allocation,
    fill = GroupCode
  )
) +
  geom_boxplot() +
  facet_wrap(
    ~ Strategy,
    scales = "free_y"
  ) +
  theme_bw()

ggsave(
  filename = "Strategy_Analysis_Output/Strategy_Allocation_Boxplots.png",
  plot = p2,
  width = 10,
  height = 8,
  dpi = 600
)

cat(
  "\nAll strategy-analysis outputs saved to:\n",
  getwd(),
  "/Strategy_Analysis_Output/\n"
)
############################################################
# END OF STRATEGY aLLOCATION PIPELINE
############################################################

############################################################
# GENOMIC POTENTIAL vs REALIZED METABOLISM
############################################################
library(dplyr)
library(tidyr)
library(tibble)
library(vegan)
library(ggplot2)
library(rstatix)
set.seed(123)
############################################################
# METADATA
############################################################
meta <- read.csv(
  "Metadata.csv",
  stringsAsFactors = FALSE
)

meta$SampleID <- trimws(meta$SampleID)

meta$GroupCode <- factor(
  meta$GroupCode,
  levels = c("BS","MCR","SCR")
)

rownames(meta) <- meta$SampleID
############################################################
# PART A
# LEVEL 3 FUNCTIONAL POTENTIAL
############################################################
func <- read.csv(
  "Functional_Raw3.csv",
  sep = ";",
  check.names = FALSE,
  stringsAsFactors = FALSE
)

func_mat <- func %>%
  select(-Description) %>%
  column_to_rownames(
    "Functional_Category"
  ) %>%
  mutate(
    across(
      everything(),
      as.numeric
    )
  ) %>%
  as.matrix()
############################################################
# ALIGN SAMPLES
############################################################
common_samples <- intersect(
  meta$SampleID,
  colnames(func_mat)
)

func_mat <- func_mat[
  ,
  common_samples
]

meta_sub <- meta[
  common_samples,
]
############################################################
# PART B
# CLPP MATRIX
############################################################
clpp <- read.csv(
  "CLPP_Biological_Averages.csv",
  stringsAsFactors = FALSE
)

clpp$SampleID <- trimws(
  clpp$SampleID
)
############################################################
# Aggregate by substrate class
############################################################
clpp_class <- clpp %>%
  group_by(
    SubstrateGroup,
    SampleID
  ) %>%
  summarise(
    Respiration =
      mean(CO2_mean),
    .groups = "drop"
  )
############################################################
# Convert to matrix
############################################################
clpp_mat <- clpp_class %>%
  pivot_wider(
    names_from = SampleID,
    values_from = Respiration,
    values_fill = 0
  ) %>%
  column_to_rownames(
    "SubstrateGroup"
  ) %>%
  as.matrix()

clpp_mat <- clpp_mat[
  ,
  common_samples
]
############################################################
# DISTANCE MATRICES
############################################################

func_dist <- vegdist(
  t(func_mat),
  method = "bray"
)

clpp_dist <- vegdist(
  t(clpp_mat),
  method = "bray"
)
############################################################
# 4A. MANTEL TEST
############################################################
mantel_all <- mantel(
  func_dist,
  clpp_dist,
  method = "spearman",
  permutations = 9999
)

print(mantel_all)
############################################################
# RHIZOSPHERE-ONLY MANTEL
############################################################
rhizo_samples <- meta_sub %>%
  filter(
    GroupCode != "BS"
  ) %>%
  pull(
    SampleID
  )

func_rhizo <- func_mat[
  ,
  rhizo_samples
]

clpp_rhizo <- clpp_mat[
  ,
  rhizo_samples
]

func_dist_r <- vegdist(
  t(func_rhizo),
  method = "bray"
)

clpp_dist_r <- vegdist(
  t(clpp_rhizo),
  method = "bray"
)

mantel_rhizo <- mantel(
  func_dist_r,
  clpp_dist_r,
  method = "spearman",
  permutations = 9999
)

print(mantel_rhizo)
############################################################
# 4B. PROTEST
############################################################

func_pcoa <- cmdscale(
  func_dist,
  k = 2,
  eig = TRUE
)

clpp_pcoa <- cmdscale(
  clpp_dist,
  k = 2,
  eig = TRUE
)

protest_result <- protest(
  func_pcoa$points,
  clpp_pcoa$points,
  permutations = 9999
)

print(protest_result)
############################################################
# PROCRUSTES
############################################################

proc <- procrustes(
  func_pcoa$points,
  clpp_pcoa$points
)

############################################################
# PUBLICATION QUALITY PROCRUSTES FIGURE
############################################################
pdf(
  "Potential_vs_Metabolism_Procrustes.pdf",
  width = 8,
  height = 7
)

plot(
  proc,
  kind = 1,
  main =
    "Functional Potential vs Realized Metabolism"
)

dev.off()

png(
  "Potential_vs_Metabolism_Procrustes.png",
  width = 2400,
  height = 2000,
  res = 300
)

plot(
  proc,
  kind = 1,
  main = 
    "Procrustes: Functional Potential vs Realized Metabolism"
)

dev.off()

############################################################
# 1- PUBLICATION-GRADE PROCRUSTES FIGURE
############################################################
proc_df$GroupCode <- recode(
  proc_df$GroupCode,
  "BS"  = "Bulk soil",
  "MCR" = "Monoculture carrot",
  "SCR" = "Soybean–carrot rotation"
)

############################################################
# COLOURS
############################################################
crop_cols <- c(
  "Bulk soil" = "#F8766D",
  "Monoculture carrot" = "#00BA38",
  "Soybean–carrot rotation" = "#619CFF"
)

############################################################
# PROCRUSTES PLOT
############################################################

p_proc <- ggplot(proc_df) +
  
  # grey panel like vegan plot
  theme_bw(base_size = 14) +
  
  theme(
    panel.background = element_rect(
      fill = "white",
      colour = "black"
    ),
    panel.grid = element_blank()
  ) +
  
  # dashed axes through origin
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    colour = "grey40",
    linewidth = 0.5
  ) +
  
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    colour = "grey40",
    linewidth = 0.5
  ) +
  
  # solid diagonal reference lines
  geom_abline(
    intercept = 0,
    slope = 0.5,
    colour = "grey40",
    linewidth = 0.5
  ) +
  
  geom_abline(
    intercept = 0,
    slope = -3,
    colour = "grey40",
    linewidth = 0.5
  ) +
  
  # arrows coloured by cropping system
  geom_segment(
    aes(
      x = Func1,
      y = Func2,
      xend = CLPP1,
      yend = CLPP2,
      colour = GroupCode
    ),
    linewidth = 0.5,
    arrow = arrow(
      length = unit(0.15, "cm")
    )
  ) +
  
  # starting points (filled)
  geom_point(
    aes(
      Func1,
      Func2,
      colour = GroupCode
    ),
    size = 3
  ) +
  
  # ending points (open circles)
  geom_point(
    aes(
      CLPP1,
      CLPP2,
      colour = GroupCode
    ),
    shape = 1,
    size = 3,
    stroke = 1
  ) +
  
  scale_colour_manual(
    values = crop_cols
  ) +
  
  labs(
    title = "Procrustes: Functional Potential vs Realized Metabolism",
    x = "Dimension 1",
    y = "Dimension 2",
    colour = "Cropping system"
  ) +
  
  coord_equal()

ggsave(
  "Integrated_Procrustes.png",
  p_proc,
  width = 12,
  height = 8,
  dpi = 600
)


############################################################
# 2- PUBLICATION-GRADE PROCRUSTES FIGURE
############################################################
proc <- procrustes(
  func_pcoa$points,
  clpp_pcoa$points
)

proc_df <- data.frame(
  SampleID = rownames(proc$X),
  
  Func1 = proc$X[,1],
  Func2 = proc$X[,2],
  
  CLPP1 = proc$Yrot[,1],
  CLPP2 = proc$Yrot[,2]
)

proc_df <- left_join(
  proc_df,
  meta_sub,
  by = "SampleID"
)

proc_df$GroupCode <- recode(
  proc_df$GroupCode,
  "BS"  = "Bulk soil",
  "MCR" = "Monoculture carrot",
  "SCR" = "Soybean–carrot rotation"
)

p_proc <- ggplot(proc_df) +
  
  geom_segment(
    aes(
      x = Func1,
      y = Func2,
      xend = CLPP1,
      yend = CLPP2,
      colour = GroupCode
    ),
    linewidth = 0.8,
    alpha = 0.8,
    arrow = arrow(
      length = unit(0.15,"cm")
    )
  ) +
  
  geom_point(
    aes(
      Func1,
      Func2,
      colour = GroupCode
    ),
    size = 4,
    shape = 16
  ) +
  
  geom_point(
    aes(
      CLPP1,
      CLPP2,
      colour = GroupCode
    ),
    size = 4,
    shape = 1,
    stroke = 1.2
  ) +
  
  theme_classic(base_size = 14) +
  
  labs(
    x = "Axis 1",
    y = "Axis 2",
    colour = "Cropping system",
    title = "Genomic functional potential versus realized metabolism"
  )

ggsave(
  "Potent_vs_Metabolism_Procrustes.png",
  p_proc,
  width = 8,
  height = 6,
  dpi = 600
)
############################################################
# 4C. DECOUPLING INDEX
############################################################
decouple <- sqrt(
  rowSums(
    (proc$Yrot - proc$X)^2
  )
)

decouple_df <- data.frame(
  SampleID = rownames(proc$X),
  Decoupling = decouple
)

decouple_df <- left_join(
  decouple_df,
  meta_sub,
  by = "SampleID"
)
############################################################
# KRUSKAL-WALLIS
############################################################
kw_decouple <- kruskal_test(
  decouple_df,
  Decoupling ~ GroupCode
)

print(kw_decouple)

write.csv(
  kw_decouple,
  "Decoupling_KruskalWallis.csv",
  row.names = FALSE
)
############################################################
# PAIRWISE DUNN TEST
############################################################
dunn_decouple <- dunn_test(
  decouple_df,
  Decoupling ~ GroupCode,
  p.adjust.method = "BH"
)

write.csv(
  dunn_decouple,
  "Decoupling_DunnTest.csv",
  row.names = FALSE
)

print(dunn_decouple)
############################################################
# CROPPING SYSTEM LABELS
############################################################
decouple_df$CroppingSystem <- recode(
  decouple_df$GroupCode,
  
  BS =
    "Bulk soil",
  
  MCR =
    "Monoculture carrot",
  
  SCR =
    "Soybean–carrot rotation"
)
############################################################
# DECOUPLING BOXPLOT
############################################################
p_decouple <- ggplot(
  decouple_df,
  aes(
    CroppingSystem,
    Decoupling,
    fill = CroppingSystem
  )
) +
  geom_boxplot(
    width = 0.7,
    outlier.shape = NA
  ) +
  geom_jitter(
    width = 0.08,
    size = 3
  ) +
  theme_bw(
    base_size = 14
  ) +
  labs(
    x = "Cropping system",
    y = "Genomic–metabolic decoupling"
  ) +
  theme(
    legend.position = "none"
  )

ggsave(
  "Decoupling_Boxplot.png",
  p_decouple,
  width = 7,
  height = 5,
  dpi = 600
)
############################################################
# SAVE SAMPLE VALUES
############################################################
write.csv(
  decouple_df,
  "Decoupling_PerSample.csv",
  row.names = FALSE
)
############################################################
# SAVE STATISTICS
############################################################
capture.output(
  mantel_all,
  file = "Mantel_AllSamples.txt"
)

capture.output(
  mantel_rhizo,
  file = "Mantel_Rhizosphere.txt"
)

capture.output(
  protest_result,
  file = "PROTEST_Result.txt"
)
############################################################
# SUMMARY
############################################################
cat(
  "\n===================================\n",
  "STEP 4 COMPLETE\n",
  "===================================\n",
  "Outputs generated:\n",
  "- Mantel_AllSamples.txt\n",
  "- Mantel_Rhizosphere.txt\n",
  "- PROTEST_Result.txt\n",
  "- Potential_vs_Metabolism_Procrustes.pdf\n",
  "- Decoupling_Boxplot.png\n",
  "- Decoupling_KruskalWallis.csv\n",
  "- Decoupling_DunnTest.csv\n",
  "- Decoupling_PerSample.csv\n"
)
############################################################
# END OF GENOMIC-METABOLIC DECOUPLING PIPELINE
############################################################