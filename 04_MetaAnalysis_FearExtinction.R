# ============================================================
# Fear extinction and recall meta-analysis
# Within-subject spectral outcomes
#
# Separate analyses by:
#   1. phase
#   2. frequency band
#
# Direction is read directly from the "direction" column:
#   positive -> +1
#   negative -> -1
#   unclear  -> 0
#
# Effects with unclear direction are retained and
# conservatively assigned Hedges' gz = 0.
# ============================================================


# ------------------------------------------------------------
# Load packages
# ------------------------------------------------------------

library(dplyr)
library(readr)
library(readxl)
library(stringr)
library(tibble)
library(metafor)
library(clubSandwich)


# ------------------------------------------------------------
# Define folder and dataset
# ------------------------------------------------------------

# Set the working directory to the downloaded GitHub repository
# before running this script.
# The input dataset should be located in the repository folder.

data_folder <- "."

file_path <- file.path(
  data_folder,
  "Data_MetaAnalysis_FearExtinction.xlsx"
)

df <- read_excel(file_path)


# ------------------------------------------------------------
# Clean imported columns
# ------------------------------------------------------------

df <- df %>%
  mutate(
    study = str_squish(as.character(study)),
    phase = str_squish(as.character(phase)),
    frequency_band = str_squish(
      as.character(frequency_band)
    ),
    specification = str_squish(
      as.character(specification)
    ),
    contrast = str_squish(as.character(contrast)),
    direction = str_to_lower(
      str_squish(as.character(direction))
    ),
    
    n = as.numeric(n),
    df_reported = as.numeric(df_reported),
    
    test_statistic = parse_number(
      as.character(test_statistic),
      locale = locale(decimal_mark = ".")
    ),
    
    test_type = str_to_lower(
      str_trim(as.character(test_type))
    )
  )


# ------------------------------------------------------------
# Convert text direction into numerical sign
# ------------------------------------------------------------
#
# The sign is determined by the "direction" column.
#
# positive -> +1
# negative -> -1
# unclear  ->  0
#
# Effects with unclear direction are retained in the
# meta-analysis and assigned an effect size of zero.
#
# Other descriptive labels (e.g., aperiodic slope/offset
# descriptions) are not automatically converted and remain NA
# unless explicitly recoded.
# ------------------------------------------------------------

df <- df %>%
  mutate(
    direction_sign = case_when(
      direction == "positive" ~  1,
      direction == "negative" ~ -1,
      direction == "unclear"  ~  0,
      TRUE ~ NA_real_
    )
  )


# ------------------------------------------------------------
# Calculate Cohen's dz and Hedges' gz
# ------------------------------------------------------------
#
# For positive/negative effects:
#   t statistic -> direction * |t|
#   F statistic -> direction * sqrt(F)
#
# For effects with unclear direction:
#   signed_t = 0
#   Cohen's dz = 0
#   Hedges' gz = 0
#
# These unclear-direction effects therefore remain in the
# meta-analysis as conservatively coded null effects.
# ------------------------------------------------------------

df_es <- df %>%
  mutate(
    
    signed_t = case_when(
      
      # Unclear direction: retain as null effect
      direction == "unclear" ~
        0,
      
      # Signed t statistic
      test_type == "t" &
        !is.na(direction_sign) ~
        direction_sign * abs(test_statistic),
      
      # F with numerator df = 1
      test_type == "f" &
        !is.na(direction_sign) ~
        direction_sign * sqrt(test_statistic),
      
      TRUE ~ NA_real_
    ),
    
    # Cohen's dz
    cohens_dz =
      signed_t / sqrt(n),
    
    # Hedges small-sample correction
    J =
      1 - 3 / (4 * df_reported - 1),
    
    # Hedges' gz
    hedges_gz =
      J * cohens_dz,
    
    # Approximate sampling variance
    variance_dz =
      1 / n +
      cohens_dz^2 / (2 * n),
    
    variance_gz =
      J^2 * variance_dz,
    
    se_gz =
      sqrt(variance_gz),
    
    ci_lower =
      hedges_gz - 1.96 * se_gz,
    
    ci_upper =
      hedges_gz + 1.96 * se_gz
  )


# ------------------------------------------------------------
# Inspect effects that still cannot be calculated
# ------------------------------------------------------------

unusable_effects <- df_es %>%
  filter(
    is.na(direction_sign) |
      is.na(signed_t) |
      is.na(hedges_gz) |
      is.na(variance_gz)
  ) %>%
  select(
    study,
    phase,
    frequency_band,
    specification,
    contrast,
    n,
    df_reported,
    test_type,
    test_statistic,
    direction
  )

print(
  unusable_effects,
  n = Inf
)


# ------------------------------------------------------------
# Dataset containing quantitatively usable effects only
# ------------------------------------------------------------

meta_dat <- df_es %>%
  filter(
    !is.na(hedges_gz),
    !is.na(variance_gz)
  )


# ------------------------------------------------------------
# Effect-size table
# ------------------------------------------------------------

effect_size_table <- meta_dat %>%
  transmute(
    study,
    phase,
    frequency_band,
    specification,
    contrast,
    n,
    df_reported,
    test_type,
    test_statistic,
    direction,
    
    effect_coding = case_when(
      direction == "unclear" ~
        "Set to zero: direction unclear",
      
      TRUE ~
        "Calculated from reported statistic"
    ),
    
    signed_t =
      round(signed_t, 3),
    
    cohens_dz =
      round(cohens_dz, 3),
    
    J =
      round(J, 4),
    
    yi =
      round(hedges_gz, 3),
    
    vi =
      round(variance_gz, 4),
    
    sei =
      round(se_gz, 3),
    
    ci_lower =
      round(ci_lower, 2),
    
    ci_upper =
      round(ci_upper, 2),
    
    ci_95 = paste0(
      "[",
      sprintf("%.2f", ci_lower),
      ", ",
      sprintf("%.2f", ci_upper),
      "]"
    )
  )

print(
  effect_size_table,
  n = Inf
)


# ------------------------------------------------------------
# Count effects and independent studies by phase × band
# ------------------------------------------------------------

analysis_overview <- meta_dat %>%
  group_by(
    phase,
    frequency_band
  ) %>%
  summarise(
    k_effects = n(),
    k_studies = n_distinct(study),
    studies = paste(
      unique(study),
      collapse = "; "
    ),
    .groups = "drop"
  ) %>%
  arrange(
    phase,
    frequency_band
  )

print(analysis_overview, n = Inf)


# ------------------------------------------------------------
# Function to calculate multilevel I-squared
# ------------------------------------------------------------

calculate_multilevel_I2 <- function(model) {
  
  V <- model$V
  X <- model$X
  
  W <- solve(V)
  
  P <- W -
    W %*% X %*%
    solve(
      t(X) %*% W %*% X
    ) %*%
    t(X) %*% W
  
  k <- nrow(V)
  p <- ncol(X)
  
  v_typical <-
    (k - p) / sum(diag(P))
  
  sigma2 <- model$sigma2
  
  total_heterogeneity <-
    sum(sigma2)
  
  I2_total <-
    100 * total_heterogeneity /
    (
      total_heterogeneity +
        v_typical
    )
  
  I2_components <-
    100 * sigma2 /
    (
      total_heterogeneity +
        v_typical
    )
  
  c(
    typical_sampling_variance =
      v_typical,
    
    I2_total =
      I2_total,
    
    I2_between_studies =
      I2_components[1],
    
    I2_within_studies =
      I2_components[2]
  )
}


# ------------------------------------------------------------
# Function for one phase × frequency-band meta-analysis
# ------------------------------------------------------------

run_extinction_meta <- function(
    data,
    phase_name,
    band_name
) {
  
  dat <- data %>%
    filter(
      str_to_lower(phase) ==
        str_to_lower(phase_name),
      
      str_to_lower(frequency_band) ==
        str_to_lower(band_name)
    ) %>%
    mutate(
      study_id = factor(study),
      effect_id = factor(seq_len(n()))
    )
  
  k_effects <- nrow(dat)
  k_studies <- n_distinct(dat$study)
  
  cat("\n")
  cat("========================================\n")
  cat("Phase:", phase_name, "\n")
  cat("Frequency:", band_name, "\n")
  cat("Effects:", k_effects, "\n")
  cat("Independent studies:", k_studies, "\n")
  cat("========================================\n\n")
  
  print(
    dat %>%
      select(
        study,
        specification,
        contrast,
        n,
        test_type,
        test_statistic,
        direction,
        hedges_gz,
        variance_gz
      ),
    n = Inf
  )
  
  
  # ----------------------------------------------------------
  # Do not fit pooled model with fewer than 2 studies
  # ----------------------------------------------------------
  
  if (k_studies < 2) {
    
    cat(
      "\nNo pooled meta-analysis fitted:",
      "fewer than two independent studies.\n"
    )
    
    return(
      list(
        data = dat,
        model = NULL,
        robust = NULL,
        robust_ci = NULL,
        I2 = NULL
      )
    )
  }
  
  
  # ----------------------------------------------------------
  # Multilevel random-effects model
  # ----------------------------------------------------------
  
  model <- rma.mv(
    yi = hedges_gz,
    V = variance_gz,
    
    random =
      ~ 1 | study_id/effect_id,
    
    method = "REML",
    data = dat
  )
  
  cat("\n--- Conventional multilevel model ---\n")
  print(summary(model))
  
  
  # ----------------------------------------------------------
  # Heterogeneity
  # ----------------------------------------------------------
  
  I2 <- calculate_multilevel_I2(
    model
  )
  
  cat("\n--- I-squared ---\n")
  print(round(I2, 2))
  
  cat("\nVariance components:\n")
  print(model$sigma2)
  
  cat("\nQ-test:\n")
  cat(
    "Q =",
    round(model$QE, 3),
    "\n"
  )
  
  cat(
    "p =",
    round(model$QEp, 4),
    "\n"
  )
  
  
  # ----------------------------------------------------------
  # CR2 robust inference
  # ----------------------------------------------------------
  #
  # With very few independent studies this may be extremely
  # imprecise. Still calculated when possible.
  # ----------------------------------------------------------
  
  robust <- tryCatch(
    
    coef_test(
      model,
      vcov = "CR2",
      cluster = dat$study_id,
      test = "Satterthwaite"
    ),
    
    error = function(e) {
      message(
        "CR2 could not be estimated: ",
        e$message
      )
      NULL
    }
  )
  
  
  robust_ci <- tryCatch(
    
    conf_int(
      model,
      vcov = "CR2",
      cluster = dat$study_id,
      test = "Satterthwaite"
    ),
    
    error = function(e) {
      message(
        "CR2 CI could not be estimated: ",
        e$message
      )
      NULL
    }
  )
  
  
  cat("\n--- CR2 inference ---\n")
  
  if (!is.null(robust)) {
    print(robust)
  }
  
  if (!is.null(robust_ci)) {
    print(robust_ci)
  }
  
  
  return(
    list(
      data = dat,
      model = model,
      robust = robust,
      robust_ci = robust_ci,
      I2 = I2,
      k_effects = k_effects,
      k_studies = k_studies
    )
  )
}


# ============================================================
# EXTINCTION LEARNING + EXTINCTION RECALL
# ============================================================
# These two phases are combined for the meta-analysis and forest plot.
# All other phases/analyses remain unchanged.

meta_dat_extinction_combined <- meta_dat %>%
  mutate(
    phase = case_when(
      str_to_lower(phase) %in% c(
        "extinction learning",
        "extinction recall"
      ) ~ "Extinction learning + recall",
      TRUE ~ phase
    )
  )


theta_extinction_combined <-
  run_extinction_meta(
    data = meta_dat_extinction_combined,
    phase_name = "Extinction learning + recall",
    band_name = "Theta"
  )


alpha_extinction_combined <-
  run_extinction_meta(
    data = meta_dat_extinction_combined,
    phase_name = "Extinction learning + recall",
    band_name = "Alpha"
  )


gamma_extinction_combined <-
  run_extinction_meta(
    data = meta_dat_extinction_combined,
    phase_name = "Extinction learning + recall",
    band_name = "Gamma"
  )

# ============================================================
# DIFFERENTIAL EXTINCTION RECALL
# (CS+N-CS-N) - (CS+E-CS-E)
# ============================================================

theta_differential_extinction_recall <-
  run_extinction_meta(
    data = meta_dat,
    phase_name = "Differential extinction recall",
    band_name = "Theta"
  )


alpha_differential_extinction_recall <-
  run_extinction_meta(
    data = meta_dat,
    phase_name = "Differential extinction recall",
    band_name = "Alpha"
  )


gamma_differential_extinction_recall <-
  run_extinction_meta(
    data = meta_dat,
    phase_name = "Differential extinction recall",
    band_name = "Gamma"
  )

# ------------------------------------------------------------
# Generic forest plot function
# ------------------------------------------------------------

create_extinction_forest <- function(
    result,
    phase_name,
    band_name,
    show_pooled = TRUE,
    x_limits = c(-4.6, 2.5),
    effect_limits = c(-1.5, 1.5),
    tick_marks = seq(-1.5, 1.5, by = 0.5),
    specification_column_x = -3.55,
    n_column_x = -1.85
) {
  
  dat <- result$data
  
  if (nrow(dat) == 0) {
    message(
      "No effects available for ",
      phase_name,
      " - ",
      band_name
    )
    return(invisible(NULL))
  }
  
  plot_data <- dat %>%
    arrange(
      str_to_lower(study),
      str_to_lower(specification)
    ) %>%
    mutate(
      specification_plot = case_when(
        is.na(specification) ~ "",
        str_to_lower(specification) == "na" ~ "",
        TRUE ~ specification
      )
    )
  
  k <- nrow(plot_data)
  
  point_sizes <-
    0.7 +
    1.5 *
    sqrt(
      plot_data$n /
        max(plot_data$n, na.rm = TRUE)
    )
  
  effect_rows <-
    seq(
      from = k,
      to = 1,
      by = -1
    )
  
  header_y <- k + 2
  pooled_row <- -1
  
  lower_ylim <- ifelse(
    show_pooled,
    -2,
    0
  )
  
  metafor::forest(
    x = plot_data$hedges_gz,
    vi = plot_data$variance_gz,
    
    slab = plot_data$study,
    rows = effect_rows,
    
    ilab = cbind(
      plot_data$specification_plot,
      plot_data$n
    ),
    
    ilab.xpos = c(
      specification_column_x,
      n_column_x
    ),
    
    ilab.pos = c(
      4,
      2
    ),
    
    xlim = x_limits,
    alim = effect_limits,
    at = tick_marks,
    
    textpos = c(
      x_limits[1] + 0.05,
      x_limits[2] - 0.05
    ),
    
    refline = 0,
    
    pch = 15,
    psize = point_sizes,
    
    header = FALSE,
    
    xlab = "Hedges' g",
    
    annotate = TRUE,
    digits = 2,
    
    ylim = c(
      lower_ylim,
      header_y + 1
    )
  )
  
  
  # Headers
  
  text(
    x = x_limits[1] + 0.05,
    y = header_y,
    labels = "Author(s) and year",
    font = 2,
    pos = 4
  )
  
  text(
    x = specification_column_x,
    y = header_y,
    labels = "Specification",
    font = 2,
    pos = 4
  )
  
  text(
    x = n_column_x,
    y = header_y,
    labels = "n",
    font = 2,
    pos = 2
  )
  
  text(
    x = x_limits[2] - 0.05,
    y = header_y,
    labels = "Hedges' g [95% CI]",
    font = 2,
    pos = 2
  )
  
  
  # Pooled effect
  
  if (
    show_pooled &&
    !is.null(result$model) &&
    !is.null(result$robust_ci)
  ) {
    
    pooled_estimate <-
      as.numeric(result$robust_ci$beta[1])
    
    pooled_lower <-
      as.numeric(result$robust_ci$CI_L[1])
    
    pooled_upper <-
      as.numeric(result$robust_ci$CI_U[1])
    
    metafor::addpoly(
      x = pooled_estimate,
      ci.lb = pooled_lower,
      ci.ub = pooled_upper,
      row = pooled_row,
      mlab = "Pooled effect (CR2)"
    )
  }
  
  
  title(
    main = paste0(
      band_name,
      " - ",
      phase_name
    )
  )
  
  invisible(plot_data)
}


# ============================================================
# FOREST PLOTS WITHOUT POOLED EFFECTS
# ============================================================


# ------------------------------------------------------------
# Theta - Extinction learning + recall
# ------------------------------------------------------------

par(mar = c(5, 4, 3, 2))

create_extinction_forest(
  result = theta_extinction_combined,
  phase_name = "Extinction learning + recall",
  band_name = "Theta",
  show_pooled = TRUE
)

# ------------------------------------------------------------
# Theta - Differential extinction recall
# ------------------------------------------------------------

par(mar = c(5, 4, 3, 2))

create_extinction_forest(
  result = theta_differential_extinction_recall,
  phase_name = "Differential extinction recall",
  band_name = "Theta",
  show_pooled = FALSE
)


# ============================================================
# FEAR RECALL - THETA
# Standard random-effects model, one effect per study
# ============================================================

theta_fear_recall_dat <- meta_dat %>%
  filter(
    str_to_lower(phase) == "fear recall",
    str_to_lower(frequency_band) == "theta"
  ) %>%
  mutate(
    study_id = factor(study)
  )


model_theta_fear_recall <- metafor::rma(
  yi = hedges_gz,
  vi = variance_gz,
  method = "REML",
  data = theta_fear_recall_dat
)


theta_fear_recall <- list(
  data = theta_fear_recall_dat,
  model = model_theta_fear_recall,
  robust = NULL,
  robust_ci = NULL,
  I2 = model_theta_fear_recall$I2,
  k_effects = nrow(theta_fear_recall_dat),
  k_studies = n_distinct(theta_fear_recall_dat$study)
)

theta_fear_recall <- list(
  data = theta_fear_recall_dat,
  model = model_theta_fear_recall,
  robust = NULL,
  robust_ci = NULL,
  I2 = model_theta_fear_recall$I2,
  k_effects = nrow(theta_fear_recall_dat),
  k_studies = n_distinct(theta_fear_recall_dat$study)
)

# Full model output
summary(model_theta_fear_recall)

# Pooled effect
model_theta_fear_recall$b

# Standard error
model_theta_fear_recall$se

# 95% CI
model_theta_fear_recall$ci.lb
model_theta_fear_recall$ci.ub

# p-value
model_theta_fear_recall$pval

# Heterogeneity
model_theta_fear_recall$QE
model_theta_fear_recall$QEp
model_theta_fear_recall$I2
model_theta_fear_recall$tau2

# ------------------------------------------------------------
# Theta - Fear recall forest plot
# ------------------------------------------------------------

par(mar = c(5, 4, 3, 2))

create_extinction_forest(
  result = theta_fear_recall,
  phase_name = "Fear recall",
  band_name = "Theta",
  show_pooled = FALSE
)
