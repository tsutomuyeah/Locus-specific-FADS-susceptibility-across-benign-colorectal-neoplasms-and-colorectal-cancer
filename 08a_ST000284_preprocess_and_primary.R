# ================================================================
# ST000284: subject-level three-group metabolomics analysis
#
# Groups:
#   H = healthy
#   P = polyp
#   C = colorectal cancer
#
# Primary clinical contrast: C vs P
# Supportive contrast:        C vs H
# Background contrast:        P vs H
#
# Main preprocessing:
#   1) exact value 1 = censoring placeholder -> NA at CELL level
#   2) log2 transform
#   3) collapse repeated Patient ID on log2 scale
#   4) discordant smoking/alcohol metadata -> NA
#   5) main metabolite model uses log2 values WITHOUT z-scaling
#
# scale()/z-score is used only for:
#   - standardized-effect sensitivity analysis
#   - mechanistic module scores
#
# Uploaded dataset expected:
#   234 serum profiles
#   224 unique Patient IDs
#   113 metabolites
# ================================================================


# ================================================================
# 0. Packages and paths
# ================================================================

library(readxl)
library(dplyr)
library(tidyr)
library(purrr)
library(broom)
library(emmeans)
library(stringr)

file <- "CRC raw data for SUR analysis_ updated with patient ID.xlsx"

out_dir <- "ST000284_outputs"
dir.create(out_dir, showWarnings = FALSE)


# ================================================================
# 1. Read data
# ================================================================

raw <- read_excel(
  file,
  sheet = "Sheet1"
)

# In the uploaded dataset:
# columns 3:115 = 113 metabolite measurements
met_cols <- names(raw)[3:115]

stopifnot(length(met_cols) == 113)

bmi_col <- grep("^BMI", names(raw), value = TRUE)[1]
if (is.na(bmi_col)) stop("BMI column not found in raw ST000284 Excel file.")
names(raw)[names(raw) == bmi_col] <- "BMI_kg_m2"

required_cols <- c(
  "Groups",
  "Patient   ID",
  "Age at  Consent",
  "Gender",
  "Smoking condition",
  "Drink   Alcohol?",
  "Diagnosis",
  "Stage",
  "Height [cm]",
  "Weight [kg]",
  "BMI_kg_m2"
)

stopifnot(all(required_cols %in% names(raw)))


# ================================================================
# 2. Standardize variable names and data types
# ================================================================

dat <- raw %>%
  rename(
    group      = Groups,
    patient_id = `Patient   ID`,
    age        = `Age at  Consent`,
    sex        = Gender,
    smoking    = `Smoking condition`,
    alcohol    = `Drink   Alcohol?`,
    diagnosis  = Diagnosis,
    stage      = Stage,
    height     = `Height [cm]`,
    weight     = `Weight [kg]`,
    bmi        = BMI_kg_m2
  ) %>%
  mutate(
    patient_id = str_trim(as.character(patient_id)),
    group      = str_trim(as.character(group)),
    sex        = str_trim(as.character(sex)),
    smoking    = str_trim(as.character(smoking)),
    alcohol    = str_trim(as.character(alcohol)),
    diagnosis  = str_trim(as.character(diagnosis)),
    stage      = str_trim(as.character(stage)),
    
    age    = suppressWarnings(as.numeric(age)),
    height = suppressWarnings(as.numeric(height)),
    weight = suppressWarnings(as.numeric(weight)),
    bmi    = suppressWarnings(as.numeric(bmi)),
    
    across(
      all_of(met_cols),
      ~ suppressWarnings(as.numeric(.x))
    )
  )

# Convert empty strings to NA
dat <- dat %>%
  mutate(
    across(
      c(group, sex, smoking, alcohol, diagnosis, stage),
      ~ na_if(.x, "")
    )
  )

if (any(is.na(dat$patient_id) | dat$patient_id == "")) {
  stop("Missing Patient ID detected.")
}


# ================================================================
# 3. Raw dataset QC
# ================================================================

n_raw_profiles <- nrow(dat)
n_unique_id    <- n_distinct(dat$patient_id)

raw_group_counts <- dat %>%
  count(group, name = "n_profiles")

id_counts <- dat %>%
  count(patient_id, name = "n_profiles")

duplicate_ids <- id_counts %>%
  filter(n_profiles > 1)

cat("\n========================================\n")
cat("RAW DATA SUMMARY\n")
cat("========================================\n")
cat("Serum profiles:", n_raw_profiles, "\n")
cat("Unique Patient IDs:", n_unique_id, "\n")
cat("Duplicated Patient IDs:", nrow(duplicate_ids), "\n\n")

print(raw_group_counts)

cat("\nDuplicated IDs:\n")
print(duplicate_ids)


# ================================================================
# 4. QC exact value == 1 BEFORE transformation
# ================================================================

qc_equal1 <- map_dfr(
  met_cols,
  function(m) {
    
    x <- dat[[m]]
    
    tibble(
      metabolite = m,
      
      n_equal_1 =
        sum(x == 1, na.rm = TRUE),
      
      pct_equal_1 =
        sum(x == 1, na.rm = TRUE) / nrow(dat),
      
      n1_H =
        sum(x == 1 & dat$group == "H",
            na.rm = TRUE),
      
      n1_P =
        sum(x == 1 & dat$group == "P",
            na.rm = TRUE),
      
      n1_C =
        sum(x == 1 & dat$group == "C",
            na.rm = TRUE)
    )
  }
) %>%
  mutate(
    # Descriptive QC flag only.
    # Do NOT automatically delete the metabolite.
    high_censor_flag = pct_equal_1 >= 0.10
  ) %>%
  arrange(desc(pct_equal_1))

cat("\n========================================\n")
cat("EXACT VALUE = 1 QC\n")
cat("========================================\n")

print(
  qc_equal1 %>%
    filter(n_equal_1 > 0)
)

write.csv(
  qc_equal1,
  file.path(
    out_dir,
    "QC_exact1_by_metabolite.csv"
  ),
  row.names = FALSE
)


# ================================================================
# 5. QC duplicated Patient IDs and metadata disagreement
# ================================================================

paste_unique <- function(x) {
  
  if (is.numeric(x)) {
    u <- unique(x[!is.na(x)])
  } else {
    x <- str_trim(as.character(x))
    x[x == ""] <- NA_character_
    u <- unique(x[!is.na(x)])
  }
  
  if (length(u) == 0) {
    return(NA_character_)
  }
  
  paste(u, collapse = " | ")
}


duplicate_metadata_qc <- dat %>%
  filter(patient_id %in% duplicate_ids$patient_id) %>%
  group_by(patient_id) %>%
  summarise(
    n_profiles = n(),
    
    group_values =
      paste_unique(group),
    
    age_values =
      paste_unique(age),
    
    sex_values =
      paste_unique(sex),
    
    smoking_values =
      paste_unique(smoking),
    
    alcohol_values =
      paste_unique(alcohol),
    
    diagnosis_values =
      paste_unique(diagnosis),
    
    stage_values =
      paste_unique(stage),
    
    height_values =
      paste_unique(height),
    
    weight_values =
      paste_unique(weight),
    
    bmi_values =
      paste_unique(bmi),
    
    group_conflict =
      n_distinct(na.omit(group)) > 1,
    
    age_conflict =
      n_distinct(na.omit(age)) > 1,
    
    sex_conflict =
      n_distinct(na.omit(sex)) > 1,
    
    smoking_conflict =
      n_distinct(na.omit(smoking)) > 1,
    
    alcohol_conflict =
      n_distinct(na.omit(alcohol)) > 1,
    
    diagnosis_conflict =
      n_distinct(na.omit(diagnosis)) > 1,
    
    stage_conflict =
      n_distinct(na.omit(stage)) > 1,
    
    bmi_conflict =
      n_distinct(na.omit(bmi)) > 1,
    
    .groups = "drop"
  )

cat("\n========================================\n")
cat("DUPLICATED-ID METADATA QC\n")
cat("========================================\n")

print(duplicate_metadata_qc)

write.csv(
  duplicate_metadata_qc,
  file.path(
    out_dir,
    "QC_duplicate_patient_metadata.csv"
  ),
  row.names = FALSE
)


# ================================================================
# 6. Helper functions for subject-level metadata
# ================================================================

one_or_na_chr <- function(x) {
  
  x <- str_trim(as.character(x))
  x[x == ""] <- NA_character_
  
  u <- unique(x[!is.na(x)])
  
  if (length(u) == 1) {
    return(u[[1]])
  }
  
  NA_character_
}


one_or_na_num <- function(x) {
  
  x <- suppressWarnings(as.numeric(x))
  u <- unique(x[!is.na(x)])
  
  if (length(u) == 1) {
    return(u[[1]])
  }
  
  NA_real_
}


mean_or_na <- function(x) {
  
  if (all(is.na(x))) {
    return(NA_real_)
  }
  
  mean(x, na.rm = TRUE)
}


# ================================================================
# 7. Collapse SUBJECT-LEVEL metadata
#
# Important:
#   group / age / sex etc are NOT averaged.
#
# If smoking/alcohol is discordant within the same Patient ID:
#   -> flag conflict
#   -> set value to NA
#
# This avoids arbitrary first(), majority vote, or assumptions
# about which record is correct.
# ================================================================

meta_subj <- dat %>%
  group_by(patient_id) %>%
  summarise(
    
    n_profiles = n(),
    
    # ---------- conflict flags ----------
    
    group_conflict =
      n_distinct(na.omit(group)) > 1,
    
    age_conflict =
      n_distinct(na.omit(age)) > 1,
    
    sex_conflict =
      n_distinct(na.omit(sex)) > 1,
    
    smoking_conflict =
      n_distinct(na.omit(smoking)) > 1,
    
    alcohol_conflict =
      n_distinct(na.omit(alcohol)) > 1,
    
    diagnosis_conflict =
      n_distinct(na.omit(diagnosis)) > 1,
    
    stage_conflict =
      n_distinct(na.omit(stage)) > 1,
    
    height_conflict =
      n_distinct(na.omit(height)) > 1,
    
    weight_conflict =
      n_distinct(na.omit(weight)) > 1,
    
    bmi_conflict =
      n_distinct(na.omit(bmi)) > 1,
    
    # ---------- reconciled metadata ----------
    
    group =
      one_or_na_chr(group),
    
    age =
      one_or_na_num(age),
    
    sex =
      one_or_na_chr(sex),
    
    smoking =
      one_or_na_chr(smoking),
    
    alcohol =
      one_or_na_chr(alcohol),
    
    diagnosis =
      one_or_na_chr(diagnosis),
    
    stage =
      one_or_na_chr(stage),
    
    height =
      one_or_na_num(height),
    
    weight =
      one_or_na_num(weight),
    
    bmi =
      one_or_na_num(bmi),
    
    .groups = "drop"
  )


# Group conflict is particularly serious:
if (any(meta_subj$group_conflict)) {
  stop(
    "At least one Patient ID has discordant group assignments."
  )
}


# Show unresolved smoking/alcohol conflicts
cat("\n========================================\n")
cat("SMOKING / ALCOHOL CONFLICTS\n")
cat("========================================\n")

print(
  meta_subj %>%
    filter(
      smoking_conflict |
        alcohol_conflict
    ) %>%
    select(
      patient_id,
      n_profiles,
      smoking_conflict,
      alcohol_conflict,
      smoking,
      alcohol
    )
)


# ================================================================
# 8. Function to censor, log2-transform, and aggregate metabolites
#
# Primary:
#   method = "NA"
#   exact 1 -> NA
#
# Optional sensitivity:
#   method = "half_min"
#   exact 1 -> 0.5 * metabolite-specific minimum detected value
#
# IMPORTANT:
#   aggregation occurs AFTER log2 transformation.
#
# Mean(log2(x)) = log2(geometric mean(x))
# ================================================================

build_subject_metabolites <- function(
    data,
    metabolites,
    method = c("NA", "half_min")
) {
  
  method <- match.arg(method)
  
  xdat <- data %>%
    select(
      patient_id,
      all_of(metabolites)
    )
  
  for (m in metabolites) {
    
    x <- suppressWarnings(
      as.numeric(xdat[[m]])
    )
    
    if (method == "NA") {
      
      # Cell-level censoring
      # Do NOT delete subject / row / whole metabolite.
      x[x == 1] <- NA_real_
      
    } else if (method == "half_min") {
      
      detected <-
        x[
          !is.na(x) &
            x > 1
        ]
      
      if (any(x == 1, na.rm = TRUE)) {
        
        if (length(detected) == 0) {
          stop(
            paste(
              "No detected value >1 for",
              m
            )
          )
        }
        
        replacement <-
          min(detected) / 2
        
        x[x == 1] <-
          replacement
      }
    }
    
    # log2 requires positive values
    if (any(x <= 0, na.rm = TRUE)) {
      
      stop(
        paste(
          "Non-positive value found after censoring:",
          m
        )
      )
    }
    
    xdat[[m]] <- log2(x)
  }
  
  
  xdat %>%
    group_by(patient_id) %>%
    summarise(
      across(
        all_of(metabolites),
        mean_or_na
      ),
      .groups = "drop"
    )
}


# ================================================================
# 9. PRIMARY metabolite preprocessing
#
# exact 1 -> NA
# -> log2
# -> mean repeated Patient ID
# ================================================================

met_subj <- build_subject_metabolites(
  data = dat,
  metabolites = met_cols,
  method = "NA"
)


# Merge metadata + metabolites
dat_ind <- meta_subj %>%
  left_join(
    met_subj,
    by = "patient_id"
  ) %>%
  mutate(
    
    group =
      factor(
        group,
        levels = c("H", "P", "C")
      ),
    
    sex =
      factor(
        sex,
        levels = c("F", "M")
      ),
    
    smoking =
      factor(
        smoking,
        levels = c(
          "Non-smoker",
          "Some days",
          "Everyday"
        )
      ),
    
    alcohol =
      factor(
        alcohol,
        levels = c(
          "No alcohol",
          "Sometimes",
          "At least 1 drink/day"
        )
      )
  )


stopifnot(
  nrow(dat_ind) ==
    n_unique_id
)


# ================================================================
# 10. Subject-level QC after censoring and aggregation
# ================================================================

subject_group_counts <- dat_ind %>%
  count(
    group,
    name = "n_subjects"
  )

cat("\n========================================\n")
cat("SUBJECT-LEVEL ANALYTIC DATA\n")
cat("========================================\n")

print(subject_group_counts)

cat(
  "\nTotal subjects:",
  nrow(dat_ind),
  "\n"
)

cat(
  "Smoking conflicts:",
  sum(dat_ind$smoking_conflict),
  "\n"
)

cat(
  "Alcohol conflicts:",
  sum(dat_ind$alcohol_conflict),
  "\n"
)


qc_subject_missing <- map_dfr(
  met_cols,
  function(m) {
    
    tibble(
      metabolite = m,
      
      n_missing_subject =
        sum(is.na(dat_ind[[m]])),
      
      pct_missing_subject =
        mean(is.na(dat_ind[[m]])),
      
      missing_H =
        sum(
          is.na(dat_ind[[m]]) &
            dat_ind$group == "H"
        ),
      
      missing_P =
        sum(
          is.na(dat_ind[[m]]) &
            dat_ind$group == "P"
        ),
      
      missing_C =
        sum(
          is.na(dat_ind[[m]]) &
            dat_ind$group == "C"
        )
    )
  }
) %>%
  arrange(
    desc(pct_missing_subject)
  )

write.csv(
  qc_subject_missing,
  file.path(
    out_dir,
    "QC_subject_missing_after_censoring.csv"
  ),
  row.names = FALSE
)


write.csv(
  dat_ind,
  file.path(
    out_dir,
    "ST000284_subject_level_log2_data.csv"
  ),
  row.names = FALSE
)


# Summary QC table
dataset_qc_summary <- tibble(
  metric = c(
    "Raw serum profiles",
    "Unique Patient IDs",
    "Duplicated Patient IDs",
    "Metabolites",
    "Exact-1 cells",
    "Metabolites containing exact 1",
    "Subject-level H",
    "Subject-level P",
    "Subject-level C",
    "Smoking metadata conflicts",
    "Alcohol metadata conflicts"
  ),
  
  value = c(
    nrow(dat),
    n_distinct(dat$patient_id),
    nrow(duplicate_ids),
    length(met_cols),
    sum(qc_equal1$n_equal_1),
    sum(qc_equal1$n_equal_1 > 0),
    sum(dat_ind$group == "H"),
    sum(dat_ind$group == "P"),
    sum(dat_ind$group == "C"),
    sum(dat_ind$smoking_conflict),
    sum(dat_ind$alcohol_conflict)
  )
)

write.csv(
  dataset_qc_summary,
  file.path(
    out_dir,
    "QC_dataset_summary.csv"
  ),
  row.names = FALSE
)


# ================================================================
# 11. Generic adjusted metabolite model
#
# Main:
# log2(metabolite) =
#   group + age + sex + smoking + alcohol
#
# All three contrasts originate from ONE model:
#   C-P
#   C-H
#   P-H
# ================================================================

fit_one <- function(
    met,
    data,
    covariates,
    effect_scale = "log2"
) {
  
  rhs <-
    paste(
      c(
        "group",
        covariates
      ),
      collapse = " + "
    )
  
  f <-
    as.formula(
      paste0(
        "`",
        met,
        "` ~ ",
        rhs
      )
    )
  
  fit <-
    lm(
      f,
      data = data
    )
  
  mf <- model.frame(fit)
  
  n_H <- sum(mf$group == "H")
  n_P <- sum(mf$group == "P")
  n_C <- sum(mf$group == "C")
  
  emm <-
    emmeans(
      fit,
      ~ group
    )
  
  ctr <-
    contrast(
      emm,
      method = list(
        
        "C-P" =
          c(
            H = 0,
            P = -1,
            C = 1
          ),
        
        "C-H" =
          c(
            H = -1,
            P = 0,
            C = 1
          ),
        
        "P-H" =
          c(
            H = -1,
            P = 1,
            C = 0
          )
      )
    )
  
  out <-
    as.data.frame(
      summary(
        ctr,
        infer = c(
          TRUE,
          TRUE
        )
      )
    )
  
  out %>%
    transmute(
      metabolite = met,
      contrast   = contrast,
      
      beta = estimate,
      
      SE = SE,
      df = df,
      
      CI_low  = lower.CL,
      CI_high = upper.CL,
      
      p = p.value,
      
      effect_scale = .env$effect_scale,
      
      fold_change =
        if (identical(.env$effect_scale, "log2")) {
          2^estimate
        } else {
          rep(
            NA_real_,
            length(estimate)
          )
        },
      
      n_used = nobs(fit),
      
      n_H = n_H,
      n_P = n_P,
      n_C = n_C
    )
}


add_fdr <- function(x) {
  
  x %>%
    group_by(contrast) %>%
    mutate(
      FDR =
        p.adjust(
          p,
          method = "BH"
        )
    ) %>%
    ungroup() %>%
    mutate(
      FDR_all_tests =
        p.adjust(
          p,
          method = "BH"
        )
    )
}


# ================================================================
# 12. PRIMARY adjusted analysis
#
# DO NOT scale individual metabolites here.
#
# Because outcome = log2(CPS):
# beta = adjusted log2 difference
# fold_change = 2^beta
# ================================================================

main_covars <- c(
  "age",
  "sex",
  "smoking",
  "alcohol"
)

res_main <- map_dfr(
  met_cols,
  ~ fit_one(
    met = .x,
    data = dat_ind,
    covariates = main_covars,
    effect_scale = "log2"
  )
) %>%
  rename(
    beta_log2 = beta
  ) %>%
  add_fdr()


write.csv(
  res_main,
  file.path(
    out_dir,
    "ST000284_MAIN_adjusted_three_group_results.csv"
  ),
  row.names = FALSE
)


# Primary C vs P results
primary_CP <- res_main %>%
  filter(
    contrast == "C-P"
  ) %>%
  arrange(
    FDR,
    p
  )

write.csv(
  primary_CP,
  file.path(
    out_dir,
    "ST000284_PRIMARY_C_vs_P.csv"
  ),
  row.names = FALSE
)


# ================================================================
# 13. Descriptive CRC-enriched clinical pattern
#
# Operational pattern:
#   C-P FDR < 0.05
#   C-H same direction
#   C-H FDR < 0.05
#   P-H FDR >= 0.05
#
# This is a descriptive clinical pattern,
# NOT proof of longitudinal progression.
# ================================================================

wide <- res_main %>%
  mutate(
    contrast_code =
      recode(
        contrast,
        "C-P" = "CP",
        "C-H" = "CH",
        "P-H" = "PH"
      )
  ) %>%
  select(
    metabolite,
    contrast_code,
    beta_log2,
    p,
    FDR
  ) %>%
  pivot_wider(
    names_from =
      contrast_code,
    
    values_from =
      c(
        beta_log2,
        p,
        FDR
      )
  )


clinical_pattern <- wide %>%
  mutate(
    
    CRC_enriched_pattern =
      FDR_CP < 0.05 &
      FDR_CH < 0.05 &
      FDR_PH >= 0.05 &
      sign(beta_log2_CP) ==
      sign(beta_log2_CH)
  )

write.csv(
  clinical_pattern,
  file.path(
    out_dir,
    "ST000284_clinical_pattern_summary.csv"
  ),
  row.names = FALSE
)


# ================================================================
# 14. Sensitivity 1:
# Age + Sex only
#
# Purpose:
# recover subjects whose smoking/alcohol metadata is unresolved
# and test whether major C-P findings depend on these covariates.
# ================================================================

res_age_sex <- map_dfr(
  met_cols,
  ~ fit_one(
    met = .x,
    data = dat_ind,
    covariates = c(
      "age",
      "sex"
    ),
    effect_scale = "log2"
  )
) %>%
  rename(
    beta_log2 = beta
  ) %>%
  add_fdr()


write.csv(
  res_age_sex,
  file.path(
    out_dir,
    "ST000284_SENSITIVITY_age_sex.csv"
  ),
  row.names = FALSE
)


# ================================================================
# 15. Sensitivity 2:
# BMI-adjusted model
#
# BMI is substantially incomplete, so this should remain
# sensitivity analysis rather than the main model.
# ================================================================

res_bmi <- map_dfr(
  met_cols,
  ~ fit_one(
    met = .x,
    data = dat_ind,
    covariates = c(
      "age",
      "sex",
      "smoking",
      "alcohol",
      "bmi"
    ),
    effect_scale = "log2"
  )
) %>%
  rename(
    beta_log2 = beta
  ) %>%
  add_fdr()


write.csv(
  res_bmi,
  file.path(
    out_dir,
    "ST000284_SENSITIVITY_BMI.csv"
  ),
  row.names = FALSE
)


# ================================================================
# 16. scale()/z-score helper
#
# IMPORTANT:
# Perform z-standardization AFTER:
#   censoring
#   log2 transform
#   subject-level aggregation
#
# Otherwise repeated subjects would affect the scaling parameters.
# ================================================================

zscore <- function(x) {
  
  mu <-
    mean(
      x,
      na.rm = TRUE
    )
  
  sig <-
    sd(
      x,
      na.rm = TRUE
    )
  
  if (
    is.na(sig) ||
    sig == 0
  ) {
    return(
      rep(
        NA_real_,
        length(x)
      )
    )
  }
  
  (x - mu) / sig
}


# ================================================================
# 17. Sensitivity 3:
# Standardized metabolite effects
#
# This is NOT the main analysis.
#
# beta_SD gives adjusted group difference in SD units,
# which is useful for comparing effect magnitudes across metabolites.
# ================================================================

dat_z <- dat_ind %>%
  mutate(
    across(
      all_of(met_cols),
      zscore
    )
  )


res_z <- map_dfr(
  met_cols,
  ~ fit_one(
    met = .x,
    data = dat_z,
    covariates = main_covars,
    effect_scale = "z"
  )
) %>%
  rename(
    beta_SD = beta
  ) %>%
  add_fdr()


write.csv(
  res_z,
  file.path(
    out_dir,
    "ST000284_SENSITIVITY_standardized_effects.csv"
  ),
  row.names = FALSE
)


# ================================================================
# 18. Sensitivity 4:
# half-min replacement for exact value 1
#
# Main analysis remains 1 -> NA.
#
# This sensitivity asks whether results materially change if
# below-detection values are represented by half of the minimum
# detected value for that metabolite.
# ================================================================

met_subj_half <- build_subject_metabolites(
  data = dat,
  metabolites = met_cols,
  method = "half_min"
)


dat_half <- meta_subj %>%
  left_join(
    met_subj_half,
    by = "patient_id"
  ) %>%
  mutate(
    
    group =
      factor(
        group,
        levels = c("H", "P", "C")
      ),
    
    sex =
      factor(
        sex,
        levels = c("F", "M")
      ),
    
    smoking =
      factor(
        smoking,
        levels = c(
          "Non-smoker",
          "Some days",
          "Everyday"
        )
      ),
    
    alcohol =
      factor(
        alcohol,
        levels = c(
          "No alcohol",
          "Sometimes",
          "At least 1 drink/day"
        )
      )
  )


res_half_min <- map_dfr(
  met_cols,
  ~ fit_one(
    met = .x,
    data = dat_half,
    covariates = main_covars,
    effect_scale = "log2"
  )
) %>%
  rename(
    beta_log2 = beta
  ) %>%
  add_fdr()


write.csv(
  res_half_min,
  file.path(
    out_dir,
    "ST000284_SENSITIVITY_half_min_censoring.csv"
  ),
  row.names = FALSE
)


# ================================================================
# 19. Mechanistic module definitions
# ================================================================

fads1_vars <- c(
  "Linoleic Acid (277.1 / 259.0)",
  "Linolenic Acid (279.1 / 261.0)"
)


pat2_vars <- c(
  "Alanine (90.0 / 44.0)",
  "Glycine (76.0 / 30.2)",
  "Proline (116.1 / 70.0)",
  "Hydroxyproline/Aminolevulinate (132.1 / 86.2)"
)


gln_vars <- c(
  "Glutamine (147.1 / 84.0)",
  "Glutamic acid (148.1 / 84.0)",
  "Pyroglutamic Acid (130.0 / 83.4)",
  "Alpha-Ketoglutaric Acid (145.0 / 101.0)",
  "Carnitine (163.1 / 85.0)"
)


tca_vars <- c(
  "Alpha-Ketoglutaric Acid (145.0 / 101.0)",
  "Aconitate (173.0 / 129.0)",
  "Fumaric (115.0 / 71.0)",
  "Malate (133.0 / 115.0)",
  "Oxaloacetate (131.0 / 87.0 (2))",
  "Succinate/Methylmalonate (117.0 / 73.0)",
  "Pyruvate (87.0 / 43.0)"
)


all_module_vars <- unique(
  c(
    fads1_vars,
    pat2_vars,
    gln_vars,
    tca_vars
  )
)

missing_module_vars <-
  setdiff(
    all_module_vars,
    names(dat_ind)
  )

if (length(missing_module_vars) > 0) {
  
  stop(
    paste(
      "Missing module metabolites:",
      paste(
        missing_module_vars,
        collapse = "; "
      )
    )
  )
}


# ================================================================
# 20. Module score function
#
# Correct order:
#   log2 metabolite
#   -> subject aggregation
#   -> z-score each metabolite
#   -> row mean
#
# Do NOT sum raw CPS.
# ================================================================

zmean_score <- function(
    df,
    vars,
    min_required = NULL
) {
  
  if (is.null(min_required)) {
    min_required <-
      ceiling(
        length(vars) / 2
      )
  }
  
  z <-
    sapply(
      vars,
      function(v) {
        zscore(
          df[[v]]
        )
      }
    )
  
  if (is.vector(z)) {
    z <-
      matrix(
        z,
        ncol = 1
      )
  }
  
  n_available <-
    rowSums(
      !is.na(z)
    )
  
  score <-
    rowMeans(
      z,
      na.rm = TRUE
    )
  
  score[
    n_available <
      min_required
  ] <- NA_real_
  
  score
}


# ================================================================
# 21. Construct module scores
# ================================================================

dat_modules <- dat_ind


# Two PUFA analytes:
# treat the two individual metabolites as primary results;
# composite is descriptive.
dat_modules$FADS1_PUFA_score <-
  zmean_score(
    dat_modules,
    fads1_vars,
    min_required = 2
  )


dat_modules$PAT2_score <-
  zmean_score(
    dat_modules,
    pat2_vars,
    min_required = 2
  )


dat_modules$Gln_handling_score <-
  zmean_score(
    dat_modules,
    gln_vars,
    min_required = 3
  )


dat_modules$TCA_context_score <-
  zmean_score(
    dat_modules,
    tca_vars,
    min_required = 4
  )


module_names <- c(
  "FADS1_PUFA_score",
  "PAT2_score",
  "Gln_handling_score",
  "TCA_context_score"
)


# ================================================================
# 22. Adjusted module-score models
# ================================================================

module_res <- map_dfr(
  module_names,
  ~ fit_one(
    met = .x,
    data = dat_modules,
    covariates = main_covars,
    effect_scale = "z_score"
  )
) %>%
  rename(
    beta_score = beta
  ) %>%
  group_by(contrast) %>%
  mutate(
    FDR_module =
      p.adjust(
        p,
        method = "BH"
      )
  ) %>%
  ungroup()


write.csv(
  module_res,
  file.path(
    out_dir,
    "ST000284_module_score_results.csv"
  ),
  row.names = FALSE
)


write.csv(
  dat_modules %>%
    select(
      patient_id,
      group,
      all_of(module_names)
    ),
  file.path(
    out_dir,
    "ST000284_subject_module_scores.csv"
  ),
  row.names = FALSE
)


# ================================================================
# 23. Compare MAIN vs key sensitivity analyses
#
# Particularly useful for C-P.
# ================================================================

compare_CP <- res_main %>%
  filter(
    contrast == "C-P"
  ) %>%
  select(
    metabolite,
    beta_main = beta_log2,
    p_main = p,
    FDR_main = FDR,
    n_main = n_used
  ) %>%
  
  left_join(
    res_age_sex %>%
      filter(
        contrast == "C-P"
      ) %>%
      select(
        metabolite,
        beta_age_sex = beta_log2,
        p_age_sex = p,
        FDR_age_sex = FDR,
        n_age_sex = n_used
      ),
    by = "metabolite"
  ) %>%
  
  left_join(
    res_half_min %>%
      filter(
        contrast == "C-P"
      ) %>%
      select(
        metabolite,
        beta_half_min = beta_log2,
        p_half_min = p,
        FDR_half_min = FDR
      ),
    by = "metabolite"
  ) %>%
  
  mutate(
    same_direction_age_sex =
      sign(beta_main) ==
      sign(beta_age_sex),
    
    same_direction_half_min =
      sign(beta_main) ==
      sign(beta_half_min)
  )


write.csv(
  compare_CP,
  file.path(
    out_dir,
    "ST000284_C_vs_P_sensitivity_comparison.csv"
  ),
  row.names = FALSE
)


# ================================================================
# 24. Print key QC information
# ================================================================

cat("\n========================================\n")
cat("FINAL QC SUMMARY\n")
cat("========================================\n")

print(dataset_qc_summary)

cat("\nMetabolites containing exact value 1:\n")

print(
  qc_equal1 %>%
    filter(n_equal_1 > 0) %>%
    select(
      metabolite,
      n_equal_1,
      pct_equal_1,
      n1_H,
      n1_P,
      n1_C,
      high_censor_flag
    )
)


cat("\nSubject-level missingness after censoring:\n")

print(
  qc_subject_missing %>%
    filter(n_missing_subject > 0)
)


cat("\nMain-model metadata complete cases:\n")

main_metadata_cc <-
  dat_ind %>%
  filter(
    !is.na(age),
    !is.na(sex),
    !is.na(smoking),
    !is.na(alcohol)
  )

print(
  main_metadata_cc %>%
    count(
      group,
      name = "n"
    )
)


cat("\nAnalysis complete.\n")
cat("Results saved to:", out_dir, "\n")

