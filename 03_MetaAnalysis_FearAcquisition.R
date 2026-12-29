# ============================================================
# Fear-acquisition meta-analysis
# Within-subject spectral outcomes
#
# Separate analyses by:
#   frequency band
#
# Direction is read directly from the "direction" column:
#   positive -> +1
#   negative -> -1
#   unclear  -> NA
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
  "Data_meta_analysis_FearAcquisition.xlsx"
)

df <- read_excel(file_path)

# ------------------------------------------------------------
# Clean imported columns
# ------------------------------------------------------------

df <- df %>%
  mutate(
    study = str_squish(
      as.character(study)
    ),
    
    phase = str_squish(
      as.character(phase)
    ),
    
    frequency_band = str_squish(
      as.character(frequency_band)
    ),
    
    specification = str_squish(
      as.character(specification)
    ),
    
    contrast = str_squish(
      as.character(contrast)
    ),
    
    direction = str_to_lower(
      str_squish(
        as.character(direction)
      )
    ),
    
    n = as.numeric(n),
    
    df_reported = as.numeric(
      df_reported
    ),
    
    test_statistic = parse_number(
      as.character(test_statistic),
      locale = locale(decimal_mark = ".")
    ),
    
    test_type = str_to_lower(
      str_trim(
        as.character(test_type)
      )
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
# The study is therefore retained as a null effect.
# ------------------------------------------------------------

df_es <- df %>%
  mutate(
    
    signed_t = case_when(
      
      direction == "unclear" ~
        0,
      
      test_type == "t" &
        !is.na(direction_sign) ~
        direction_sign * abs(test_statistic),
      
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
# Inspect rows that still cannot be calculated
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
      direction == "unclear" ~ "Set to zero: direction unclear",
      TRUE ~ "Calculated from reported statistic"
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
# Count effects and independent studies by frequency band
# ------------------------------------------------------------

analysis_overview <- meta_dat %>%
  group_by(
    frequency_band
  ) %>%
  summarise(
    k_effects = n(),
    
    k_studies =
      n_distinct(study),
    
    studies = paste(
      unique(study),
      collapse = "; "
    ),
    
    .groups = "drop"
  ) %>%
  arrange(
    frequency_band
  )

print(
  analysis_overview,
  n = Inf
)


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
    (k - p) /
    sum(diag(P))
  
  sigma2 <-
    model$sigma2
  
  total_heterogeneity <-
    sum(sigma2)
  
  I2_total <-
    100 *
    total_heterogeneity /
    (
      total_heterogeneity +
        v_typical
    )
  
  I2_components <-
    100 *
    sigma2 /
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
# Function for one frequency-band meta-analysis
# ------------------------------------------------------------

run_acquisition_meta <- function(
    data,
    band_name
) {
  
  dat <- data %>%
    filter(
      str_to_lower(frequency_band) ==
        str_to_lower(band_name)
    ) %>%
    mutate(
      study_id =
        factor(study),
      
      effect_id =
        factor(seq_len(n()))
    )
  
  k_effects <-
    nrow(dat)
  
  k_studies <-
    n_distinct(dat$study)
  
  
  cat("\n")
  cat("========================================\n")
  cat("Fear acquisition\n")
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
        I2 = NULL,
        k_effects = k_effects,
        k_studies = k_studies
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
  
  
  cat(
    "\n--- Conventional multilevel model ---\n"
  )
  
  print(
    summary(model)
  )
  
  
  # ----------------------------------------------------------
  # Heterogeneity
  # ----------------------------------------------------------
  
  I2 <- calculate_multilevel_I2(
    model
  )
  
  
  cat(
    "\n--- I-squared ---\n"
  )
  
  print(
    round(I2, 2)
  )
  
  
  cat(
    "\nVariance components:\n"
  )
  
  print(
    model$sigma2
  )
  
  
  cat(
    "\nQ-test:\n"
  )
  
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
  # CR2 cluster-robust inference
  # ----------------------------------------------------------
  #
  # Clustered by study to account for multiple dependent
  # effects contributed by the same study.
  #
  # With very few independent studies, CR2 inference may be
  # highly imprecise.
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
  
  
  cat(
    "\n--- CR2 inference ---\n"
  )
  
  
  if (!is.null(robust)) {
    
    print(
      robust
    )
  }
  
  
  if (!is.null(robust_ci)) {
    
    print(
      robust_ci
    )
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
# THETA
# ============================================================

theta_acquisition <-
  run_acquisition_meta(
    data = meta_dat,
    band_name = "Theta"
  )


# ============================================================
# ALPHA
# ============================================================

alpha_acquisition <-
  run_acquisition_meta(
    data = meta_dat,
    band_name = "Alpha"
  )


# ============================================================
# BETA
# ============================================================

beta_acquisition <-
  run_acquisition_meta(
    data = meta_dat,
    band_name = "Beta"
  )


# ============================================================
# GAMMA
# ============================================================

gamma_acquisition <-
  run_acquisition_meta(
    data = meta_dat,
    band_name = "Gamma"
  )


# ------------------------------------------------------------
# Generic forest plot for any acquisition frequency band
# ------------------------------------------------------------

create_acquisition_forest <- function(
    result,
    band_name,
    x_limits = c(-4.6, 2.5),
    effect_limits = c(-2.0, 2.0),
    tick_marks = seq(-2.0, 2.0, by = 0.5),
    specification_column_x = -3.55,
    n_column_x = -1.85
) {
  
  dat <- result$data
  
  
  if (nrow(dat) == 0) {
    
    message(
      "No effects available for ",
      band_name
    )
    
    return(
      invisible(NULL)
    )
  }
  
  
  # ----------------------------------------------------------
  # Prepare plot data
  # ----------------------------------------------------------
  
  plot_data <- dat %>%
    arrange(
      str_to_lower(study),
      str_to_lower(specification)
    ) %>%
    mutate(
      
      # Display NA specifications as blank cells
      specification_plot = case_when(
        is.na(specification) ~ "",
        str_to_lower(specification) == "na" ~ "",
        TRUE ~ specification
      )
    )
  
  
  k <- nrow(plot_data)
  
  
  # ----------------------------------------------------------
  # Point sizes based on sample size
  # ----------------------------------------------------------
  
  point_sizes <-
    0.7 +
    1.5 *
    sqrt(
      plot_data$n /
        max(
          plot_data$n,
          na.rm = TRUE
        )
    )
  
  
  # ----------------------------------------------------------
  # Row positions
  # ----------------------------------------------------------
  
  effect_rows <-
    seq(
      from = k,
      to = 1,
      by = -1
    )
  
  
  header_y <- k + 2
  pooled_row <- -1
  
  
  # ----------------------------------------------------------
  # Draw individual effects
  # ----------------------------------------------------------
  
  metafor::forest(
    x = plot_data$hedges_gz,
    vi = plot_data$variance_gz,
    
    # Author/year
    slab = plot_data$study,
    
    rows = effect_rows,
    
    # Additional columns:
    # 1. Specification
    # 2. n
    ilab = cbind(
      plot_data$specification_plot,
      plot_data$n
    ),
    
    ilab.xpos = c(
      specification_column_x,
      n_column_x
    ),
    
    ilab.pos = c(
      4,   # specification left aligned
      2    # n right aligned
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
      -2,
      header_y + 1
    )
  )
  
  
  # ----------------------------------------------------------
  # Headers
  # ----------------------------------------------------------
  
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
  
  
  # ----------------------------------------------------------
  # Add pooled CR2 effect only if available
  # ----------------------------------------------------------
  
  if (
    !is.null(result$model) &&
    !is.null(result$robust_ci)
  ) {
    
    pooled_estimate <-
      as.numeric(
        result$robust_ci$beta[1]
      )
    
    pooled_lower <-
      as.numeric(
        result$robust_ci$CI_L[1]
      )
    
    pooled_upper <-
      as.numeric(
        result$robust_ci$CI_U[1]
      )
    
    
    metafor::addpoly(
      x = pooled_estimate,
      ci.lb = pooled_lower,
      ci.ub = pooled_upper,
      row = pooled_row,
      mlab = "Pooled effect (CR2)"
    )
  }
  
  
  # ----------------------------------------------------------
  # Title
  # ----------------------------------------------------------
  
  title(
    main = paste0(
      band_name,
      " - Fear acquisition"
    )
  )
  
  
  invisible(
    plot_data
  )
}

# ============================================================
# FOREST PLOTS
# ============================================================


# ------------------------------------------------------------
# Theta
# ------------------------------------------------------------

par(mar = c(5, 4, 3, 2)
)

create_acquisition_forest(
  result = theta_acquisition,
  band_name = "Theta",
  specification_column_x = -3.55,
  n_column_x = -1.85
)

png(
  filename = "theta_acquisition_forest.png",
  width = 10,
  height = 6,
  units = "in",
  res = 300
)


# ------------------------------------------------------------
# Alpha
# ------------------------------------------------------------

par(mar = c(5, 4, 3, 2)
)

create_acquisition_forest(
  result = alpha_acquisition,
  band_name = "Alpha",
  specification_column_x = -3.55,
  n_column_x = -1.85
)

png(
  filename = "alpha_acquisition_forest.png",
  width = 10,
  height = 6,
  units = "in",
  res = 300
)

# ------------------------------------------------------------
# Beta
# ------------------------------------------------------------

par(
  mar = c(5, 4, 3, 2)
)

create_acquisition_forest(
  result = beta_acquisition,
  band_name = "Beta"
)


# ------------------------------------------------------------
# Gamma
# ------------------------------------------------------------

par(
  mar = c(5, 4, 3, 2)
)

create_acquisition_forest(
  result = gamma_acquisition,
  band_name = "Gamma"
)