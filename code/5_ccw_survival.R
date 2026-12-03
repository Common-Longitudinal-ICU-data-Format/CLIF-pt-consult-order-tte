# =============================================================================
# 5_ccw.R
# Clone-Censor Weighting (CCW) implementation
#
#   - Stabilized versus unstabilized weights. (optional)
#   - For Clone E only, apply the "pt_now" (analogous to Webster et al. "recentstart")
#     logic when assigning interval weights (also optional):
#       * pt_now == 1  & uncensored  →  weight = 1 / P(uncensored)
#       * pt_now == 0  & uncensored  →  weight = 1   (no upweighting needed)
#       * censored                   →  weight = 0
#   - For Clone N: interval weight = 1 / P(uncensored) for all uncensored rows
#     (no pt_now logic; the paper's recentstart only applies to the treatment arm)
#   - Cumulative weight = product of all interval weights up to and including
#     the current time bin.
#   - Outcome analysis done using trimmed and untrimmed weights as well as
#     uni variate and multivariate models as follows:
#       * VFD - Zero Inflated Negative Binomials
#       * ICU LOS - Poisson
#       * Mortality (hosp, 30d, 1y) - Logistic
#       * Competing hosp mortality versus discharge alive - FineGray
#           (with marginal effect incidence curves)
#       * Competing ICU mortality versus ICU discharge alive - FineGray
#           (with marginal effect incidence curves)
#       * Discharge destination - Multinomial logistic (baseline covariates only)
#   - Sensitivity analyses: worst values as the time-varying covariates, and
#     first admission per patient only.
#   - Bootstrapping with non-parametric re-sampling with replacement, run in
#     parallel on n_cores cores (taken from SLURM_CPUS_PER_TASK).
#   - Input data is cleaned and flagged for complete cases in 4_table_one.R.
#   - Fine-Gray models were built in a few different ways using the survival
#     package and the timereg package.
#   - Files for pooling across sites (aggregated only, no patient-level data)
#     are written to output/final/pooling/. See the README.
# =============================================================================

# ---- Packages ----------------------------------------------------------------
library(tidyverse); library(pscl); library(ggplot2); library(dplyr); library(glue)
library(openxlsx); library(tibble); library(cobalt); library(this.path); library(data.table)
library(scales); library(arrow); library(survival); library(timereg); library(nnet)
library(parallel); library(jsonlite)

# ---- Paths -------------------------------------------------------------------
work_dir      <- dirname(dirname(this.path()))
setwd(work_dir)
output_folder <- file.path(work_dir, "output")
if (!interactive()) pdf(NULL) #Remove automatic plots

#----- Logging -----------------------------------------------------------------
sink_log <- file(file.path(output_folder,"logs", "05_ccw_log.txt"), open="wt")
sink(sink_log, split=TRUE)
sink(sink_log, type = "message")
Sys.time()
sessionInfo()

#----- Options -----------------------------------------------------------------
#resample_N <- 5 #Effective bootstrapping resamples. (FOR TESTING)
resample_N <- 500 #Effective bootstrapping resamples.
#Cores for bootstrapping, chosen in this order:
#  1. CCW_CORES, if set (e.g. CCW_CORES=8), to cap the cores on a shared server
#  2. SLURM_CPUS_PER_TASK, i.e. the sbatch request (--cpus-per-task)
#  3. Otherwise all cores of the machine minus one
#Never more than resample_N. Always 1 on Windows, where forking is not available.
choose_cores <- function() {
  if (.Platform$OS.type == "windows") return(list(n = 1L, source = "Windows (forking not available)"))
  for (var in c("CCW_CORES", "SLURM_CPUS_PER_TASK")) {
    val <- Sys.getenv(var, "")
    if (val == "") next
    n <- suppressWarnings(as.integer(val))
    if (!is.na(n) && n >= 1) return(list(n = n, source = var))
    warning(var, " = '", val, "' is not a positive whole number and is ignored.")
  }
  detected <- parallel::detectCores()
  n <- if (is.na(detected)) 1L else max(1L, detected - 1L)
  list(n = n, source = paste0("detectCores() - 1 (", detected, " detected)"))
}
cores_choice <- choose_cores()
n_cores <- min(cores_choice$n, resample_N)
print(paste0("Bootstrap cores: ", n_cores, " (from ", cores_choice$source, ")"))
boot_seed <- 2026 #Makes the bootstrap reproducible.
set.seed(boot_seed)
run_sensitivity <- TRUE
input_file_path <- file.path(output_folder, "intermediate",
                             "block_and_time_bins_for_stats.parquet")
use_recent_start_logic <- FALSE
use_stabilized_weights <- FALSE
dc_horizon <- 90 #Time horizon censoring for Fine-Gray model.
icu_los_horizon <- 30

#Site name for the summary outputs
config    <- fromJSON(file.path(work_dir, "config", "config.json"))
site_name <- config$site_name

#Aggregated files to share for pooling across sites
pooling_folder <- file.path(output_folder, "final", "pooling")
dir.create(pooling_folder, recursive = TRUE, showWarnings = FALSE)

#Write a CSV to output/final/ and output/final/pooling/
write_final_and_pooling <- function(df, file_name) {
  for (folder in c(file.path(output_folder, "final"), pooling_folder)) {
    write.csv(df, file.path(folder, file_name), row.names = FALSE)
  }
}
run_info_analyses <- list() #Filled by run_pipeline(), written to run_info.json

#Shared variable lists (base_vars, tv_vars, tv_vars_worst, out_vars, dc_levels...)
source(file.path(work_dir, "code", "ccw_variables.R"))

# ---- Standardized output naming ------------------------------------------
# All graph and table filenames follow:
#   (label)_(name)_(trimmed|original)_(simple|MV).(ext)
# For outputs that aren't tied to a simple-vs-MV regression (e.g. diagnostic
# plots), pass model_type = NULL to drop that slot entirely.
make_filename <- function(name, label_in, trim_status = NULL,
                          model_type = NULL, ext = "png")
  {
  parts <- c(label_in, name, trim_status, model_type)
  parts <- parts[!vapply(parts, is.null, logical(1))]
  paste0(paste(parts, collapse = "_"), ".", ext)
}

# =============================================================================
# 1.  LOAD & PREP DATA
# Factors, binaries, integers and the complete-case flags are created at the
# end of 4_table_one.R.
# =============================================================================
data <- read_parquet(input_file_path)
print(table(data$discharge_category, useNA = "ifany"))

#All covars, used to determine complete case analysis.
all_covars <- c(base_vars, tv_vars)

# Combined covariates & columns needed for complete analysis of the CCW.
# Includes the sensitivity analysis variables so they are not dropped.
all_vars <- unique(c("encounter_block","patient_id","admission_index","time_bin",
                     "bin_start","bin_end","pt_order","pt_now","pt_post48_IMV",
                     "complete_case","complete_case_worst",
                     base_vars, tv_vars, tv_vars_worst, out_vars))

bin_df <- subset(data, select = all_vars)
bin_df <- bin_df[order(bin_df$encounter_block, bin_df$time_bin), ]

#Unique time bins
time_bins <- sort(unique(bin_df$time_bin))

# ---- Censor indicators -------------------------------------------------------
# Censor N: censored from the first PT bin onward (pt_order fills forward)
bin_df$PT_censor_N <- bin_df$pt_order

# Censor E: censored only at the final bin (bin_end == 48) if PT never occurred
bin_df$PT_censor_E <- ifelse((!bin_df$pt_post48_IMV) & bin_df$bin_end == 48, 1, 0)

# ---- Fine-Gray Variables --------------------------------------------
dc_fg_censor <- as.integer(bin_df$imv_to_discharge_days > dc_horizon)
#2 for alive, 1 for dead, 0 for censored.
bin_df$dc_fg_cause <-  (2 - bin_df$is_dead_hosp) * (1 - dc_fg_censor)
bin_df$dc_fg_time <-  pmin(bin_df$imv_to_discharge_days, dc_horizon)

icu_fg_censor <- as.integer(bin_df$icu_los_first_days > icu_los_horizon)
#1 for ICU DC alive, 2 for dead, 0 for censored.
bin_df$icu_fg_cause <-  (1 + bin_df$is_dead_icu) * (1- icu_fg_censor)
bin_df$icu_fg_time <-  pmin(bin_df$icu_los_first_days, icu_los_horizon)

# =============================================================================
# 2.  CLONE FRAMES
# The complete-case filter itself is applied before run_pipeline() (section 13)
# using the flags made in 4_table_one.R, so the bootstrap resamples complete
# cases only. This only checks that no incomplete rows got through.
# =============================================================================
create_clone_frames <- function(df, vars_needed = all_covars){
  
  if (!all(complete.cases(df[, vars_needed, drop = FALSE]))) {
    stop("Incomplete covariates found. Filter on the complete-case flag ",
         "from 4_table_one.R before cloning.")
  }
  good_df <- df[order(df$encounter_block, df$time_bin), ]
  
  df_N <- good_df
  df_N$clone <- factor("N", levels = c("N", "E"))
  #Keep uncensored row or rows where the censoring event happens.
  df_N <- df_N %>% filter( (PT_censor_N == 0) | (pt_now == 1))

  df_E <- good_df
  df_E$clone <- factor("E", levels = c("N", "E"))
  #All censoring occurs on the last time_bin so no need to filter.
  
  return(list(clones_N = df_N, clones_E = df_E))
  
}
# =============================================================================
# 3.  PER-TIME-BIN WEIGHTING  (Webster-Clark approach)
#
#  For each unique time_bin t:
#    a) Subset rows that are "active" at time t  (the row for that bin)
#    b) Fit:  PT_censor_* ~ base_vars + tv_vars   (binomial GLM, no time term)
#    c) P(uncensored | t) = 1 - predicted probability of censoring
#    d) Assign interval weight:
#         Clone N : 1 / P(uncensored)   for uncensored rows
#                   0                    for censored rows
#         Clone E : 1 / P(uncensored)   if pt_now == 1  AND uncensored or if not using pt_now logic.
#                   1                    if pt_now == 0  AND uncensored and using pt_now logic.
#                   0                    if censored
#    e) Collect interval weights, then compute cumulative product per encounter
#
# =============================================================================
fit_interval_weights <- function(clone_df,
                                 censor_col,   # "PT_censor_N" or "PT_censor_E"
                                 pt_now_logic = FALSE,
                                 stabilize = FALSE) {
  # pt_now_logic = TRUE  → Clone E weighting (use pt_now flag)
  # pt_now_logic = FALSE → Clone N weighting (always 1/p_uncens when uncensored)

  #Probability of censoring formula
  rhs_formula <- paste(c(base_vars, tv_vars), collapse = " + ")
  form        <- as.formula(paste(censor_col, "~", rhs_formula))
  
  # Stabilized weights formula
  rhs_stab <- paste(c(base_vars), collapse = " + ")
  form_stab <- as.formula(paste(censor_col, "~", rhs_stab))
  
  # We will collect one row per (encounter_block × time_bin) with its interval
  # weight.  Using a list then rbinding is memory-efficient.
  results_list <- vector("list", length(time_bins))

  for (i in seq_along(time_bins)) {
    tb <- time_bins[i]

    # Rows belonging to this time_bin
    bin_data <- clone_df[clone_df$time_bin == tb, ]

    # Need at least one censored AND one uncensored observation to fit the GLM.
    # If the outcome is perfectly separated (e.g., everyone uncensored at this
    # bin), skip the GLM and assign weights of 1 to uncensored, 0 to censored.
    n_cens   <- sum(bin_data[[censor_col]] == 1, na.rm = TRUE)
    n_uncens <- sum(bin_data[[censor_col]] == 0, na.rm = TRUE)

    if (n_cens == 0 || n_uncens == 0) {
      # No variation in censoring at this bin: P(uncensored) is trivially 0 or 1
      # Assign weight = 1 for uncensored, 0 for censored (no model needed)
      bin_data$p_cens   <- as.numeric(bin_data[[censor_col]])
      bin_data$p_uncens <- 1 - bin_data$p_cens
      bin_data$p_stab <- 1
    } else {
      # Fit the GLM for this time_bin
      # Response: P(censored at t)  — following Webster-Clark's formulation
      fit <- tryCatch(
        glm(form, data = bin_data, family = binomial(link = "logit")),
        error = function(e) {
          message(sprintf("GLM failed for time_bin %d (%s) probability. Defaulting to raw mean.",
                          tb, censor_col))
          NULL
        }
      )

      if (is.null(fit)) {
        # Fallback: use empirical proportion of censoring as the probability
        bin_data$p_cens   <- mean(bin_data[[censor_col]], na.rm = TRUE)
        bin_data$p_uncens <- 1 - bin_data$p_cens
      } else {
        bin_data$p_cens   <- predict(fit, newdata = bin_data, type = "response")
        bin_data$p_uncens <- 1 - bin_data$p_cens
      }
      #STABILIZATION STEP
      if (stabilize) {
        # Fit the GLM for this time_bin
        # Response: P(censored at t)  — using fix covariates only
        fit <- tryCatch(
          glm(form_stab, data = bin_data, family = binomial(link = "logit")),
          error = function(e) {
            message(sprintf("GLM failed for time_bin %d (%s) stabilization numerator. Defaulting to raw mean.",
                            tb, censor_col))
            NULL
          }
        )
        
        if (is.null(fit)) {
          # Fallback: use empirical proportion of censoring as the probability
          bin_data$p_stab   <- 1 - mean(bin_data[[censor_col]], na.rm = TRUE)
        } else {
          bin_data$p_stab   <- 1 - predict(fit, newdata = bin_data, type = "response")
        }
      } else {
        bin_data$p_stab <- 1
      }
    }

    # ---- Assign interval weight ----------------------------------------------
    if (!pt_now_logic) {
      # ---- Clone N ------------------------------------------------------------
      # Uncensored rows: weight = 1 / P(uncensored)
      # Censored rows:   weight = 0
      bin_data$interval_wt <- ifelse(
        bin_data[[censor_col]] == 0,
        bin_data$p_stab / bin_data$p_uncens,
        0
      )
    } else {
      # ---- Clone E (Webster-Clark recentstart logic) --------------------------
      # pt_now == 1 & uncensored: patient *just* started PT this bin.
      #   They could only plausibly remain in the study because they happened to
      #   start — upweight them by 1/P(uncensored).
      # pt_now == 0 & uncensored: patient did not start PT this bin.
      #   They are following the expected trajectory; weight = 1.
      # censored (regardless of pt_now): weight = 0.
      bin_data$interval_wt <- case_when(
        bin_data[[censor_col]] == 1              ~  0,                         # censored → 0
        bin_data[[censor_col]] == 0 & bin_data$pt_now == 1 ~ bin_data$p_stab / bin_data$p_uncens,  # just started PT → upweight
        bin_data[[censor_col]] == 0 & bin_data$pt_now == 0 ~ 1,               # not yet started, still in study → 1
        TRUE                                     ~  NA_real_
      )
    }

    results_list[[i]] <- bin_data[, c("encounter_block", "time_bin",
                                      "p_cens", "p_uncens", "p_stab", "interval_wt")]
  }

  # Combine all bins
  interval_weights <- do.call(rbind, results_list)
  interval_weights <- interval_weights[order(interval_weights$encounter_block,
                                             interval_weights$time_bin), ]

  # ---- Cumulative product of interval weights per encounter ------------------
  # This matches Webster-Clark's final multiplicative IPCW.
  # We use ave() with cumprod, which respects the ordering within each group.
  interval_weights$IPCW <- ave(
    interval_weights$interval_wt,
    interval_weights$encounter_block,
    FUN = cumprod
  )

  # Merge weights back onto the clone data frames for downstream use/diagnostics
  clone_df <- clone_df %>%
    left_join(interval_weights %>% dplyr::select(encounter_block, time_bin,
                                          p_cens, p_uncens, interval_wt, IPCW),
              by = c("encounter_block", "time_bin"))
  
  # Note we make this sample a global variable so we can review
  # results from outside the function.
  sample_df <<- clone_df
  
  #Make final weights for all clones by encounter block
  clone_df <- clone_df %>%
    group_by(encounter_block) %>%
    slice_tail(n = 1) %>%                        # last observed bin
    filter(!!sym(censor_col) == 0) %>%           # must be uncensored at exit
    ungroup()
  
  return(clone_df)
}

# =============================================================================
# 4.  COMBINE STEPS 2 & 3
# =============================================================================
clone_and_weight <- function(bin_data, log_summary = FALSE) {
  #Create clone data frames
  clone_frames <- create_clone_frames(bin_data)
  
  #Give them weights
  clone_frames$clones_N <- fit_interval_weights(
    clone_df     = clone_frames$clones_N,
    censor_col   = "PT_censor_N",
    pt_now_logic = FALSE,
    stabilize = use_stabilized_weights
  )
  weights_N <<- sample_df #This is for analysis later of the original data set only.
  
  clone_frames$clones_E <- fit_interval_weights(
    clone_df     = clone_frames$clones_E,
    censor_col   = "PT_censor_E",
    pt_now_logic = use_recent_start_logic,
    stabilize = use_stabilized_weights
  )
  weights_E <<- sample_df #This is for analysis later of the original data set only.
  
  #Create one large analytic cohort
  out_df <- bind_rows(clone_frames$clones_N, clone_frames$clones_E)
  
  # Trim weights at 1st / 99th percentile
  w_cut <- quantile(out_df$IPCW, probs = c(0.01, 0.99), na.rm = TRUE)
  out_df <- out_df %>%
    mutate(IPCW_trim = pmin(pmax(IPCW, w_cut[[1]]), w_cut[[2]]))
  
  out_df$eb_clone <- paste(out_df$encounter_block, out_df$clone, sep="_")
  
  #Quick weight analytics
  if (log_summary) {
    print(paste("Unique Encounter Blocks: ",length(unique(out_df$encounter_block))))
    print(paste("Unique Encounter Blocks - Clone: ",length(unique(out_df$eb_clone))))
    print(paste("Missing weights: ",sum(is.na(out_df$IPCW))))
    print(paste("Infinite weights: ",sum(!is.finite(out_df$IPCW))))
    print(paste("Zero weights: ",sum(out_df$IPCW == 0)))
    print(paste("Weight summary (untrimmed): ", summary(out_df$IPCW)))
    print(paste("Weight summary (trimmed): ", summary(out_df$IPCW_trim)))
    print(paste("Total weight (untrimmed): ",sum(out_df$IPCW)))
    print(paste("Total weight (trimmed): ",sum(out_df$IPCW_trim)))
  }
  
  out_df <- out_df %>%
    filter(!is.na(IPCW_trim), is.finite(IPCW_trim), IPCW_trim > 0)
  
  return(out_df)
}

# =============================================================================
# 5.  IPCW Summaries  (diagnostic)
# - Plots of trajectory over time. (trimmed and untrimmed)
# - Plots distributions. (trimmed and untrimmed)
# - Plot covariate balance.
# =============================================================================

analyze_ipcw <- function(block_all, tv_e, tv_n, label_in) {
  #block_df must contain IPCW and IPCW_trim
  #tv_e and tv_n are time varying and must have time_bin and IPCW
  #label_in is string
  
  # ---- Final weight summary CSV (cohort / clone E / clone N x original|trimmed)
  .g <- expand.grid(stratum = c("cohort", "E", "N"), weights = c("original", "trimmed"),
                    stringsAsFactors = FALSE)
  ipcw_summary <- do.call(rbind, Map(function(s, wt) {
    d <- if (s == "cohort") block_all else block_all[block_all$clone == s, , drop = FALSE]
    w <- if (wt == "original") d$IPCW else d$IPCW_trim
    f <- w[is.finite(w)]
    q <- quantile(f, c(0, .25, .5, .75, 1), na.rm = TRUE)
    data.frame(site = site_name, label = label_in, stratum = s, weights = wt,
               n_rows = length(w),
               n_encounter_blocks = length(unique(d$encounter_block)),
               n_eb_clone = length(unique(d$eb_clone)),
               n_missing = sum(is.na(w)),
               n_infinite = sum(!is.finite(w) & !is.na(w)),
               n_zero = sum(w == 0, na.rm = TRUE),
               min = q[[1]], q25 = q[[2]], median = q[[3]], mean = mean(f),
               q75 = q[[4]], max = q[[5]], total = sum(f),
               #Effective sample size (Kish): how many unweighted rows the
               #weighted sample is worth. Much lower than n_rows = extreme weights.
               effective_sample_size = sum(f)^2 / sum(f^2),
               row.names = NULL)
  }, .g$stratum, .g$weights))
  write_final_and_pooling(ipcw_summary,
                          make_filename("ipcw_weight_summary", label_in, ext = "csv"))
  balance_rows <- list()
  
  #Trajectory over time data
  ipcw_long <- bind_rows(
    tv_n %>% mutate(clone = "N"),
    tv_e %>% mutate(clone = "E")
  ) %>%
    filter(!is.na(IPCW), is.finite(IPCW), IPCW > 0) %>%
    mutate(
      clone      = factor(clone, levels = c("N", "E")),
      time_bin_f = factor(time_bin, levels = sort(unique(time_bin)))
    )
  
  ipcw_cut  <- quantile(ipcw_long$IPCW, probs = c(0.01, 0.99), na.rm = TRUE)
  ipcw_long <- ipcw_long %>%
    mutate(IPCW_trim = pmin(pmax(IPCW, ipcw_cut[[1]]), ipcw_cut[[2]]))
  
  #The same three plots for the original and the trimmed weights
  for (trim_text in c("original", "trimmed")) {
    wt_col   <- if (trim_text == "trimmed") "IPCW_trim" else "IPCW"
    trim_lab <- if (trim_text == "trimmed") "Trimmed " else ""
    save_graph <- function(name, plot, width, height) {
      ggsave(file.path(output_folder, "final", "graphs",
                       make_filename(name, label_in, trim_status = trim_text)),
             plot = plot, width = width, height = height)
    }
    
    #Trajectory over time
    p <- ggplot(ipcw_long, aes(x = time_bin_f, y = .data[[wt_col]], fill = clone)) +
      geom_boxplot(outlier.alpha = 0.25, outlier.size = 0.8,
                   position = position_dodge(width = 0.75)) +
      theme_bw() +
      labs(title = paste0("Trajectory of ", trim_lab, "Unstabilized IPCW Over Time"),
           x = "Time bin", y = paste0(trim_lab, "Unstabilized IPCW"), fill = "Clone")
    save_graph("weight_trajectory", p, width = 8, height = 5)
    
    #Final weights distribution
    p <- ggplot(block_all, aes(x = .data[[wt_col]], fill = clone)) +
      geom_histogram(bins = 60, alpha = 0.5, position = "identity") +
      theme_bw() +
      labs(title = paste0("Distribution of ", tolower(trim_lab), "final weights by clone"),
           x = "Final weight", y = "Count", fill = "Clone Group")
    save_graph("weight_distribution", p, width = 7, height = 5)
    
    #Covariate balance
    bal_ccw <- bal.tab(x = block_all[, base_vars], treat = block_all$clone,
                       weights = block_all[[wt_col]], method = "weighting",
                       estimand = "ATE", s.d.denom = "pooled", un = TRUE)
    p <- love.plot(bal_ccw, stats = "mean.diffs", abs = TRUE,
                   thresholds = c(m = 0.1), var.order = "unadjusted",
                   stars = "raw", sample.names = c("Unweighted", "Weighted"),
                   title = paste0("Baseline Covariate Balance Before and After IPCW (",
                                  trim_text, ")"))
    print(p)
    save_graph("balance_plot", p, width = 8, height = 6)
    
    #Balance numbers behind the plot (standardized mean differences, E vs N)
    b <- bal_ccw$Balance
    balance_rows[[trim_text]] <- data.frame(
      site = site_name, label = label_in, weights = trim_text,
      covariate = rownames(b), type = b$Type,
      smd_unweighted = b$Diff.Un, smd_weighted = b$Diff.Adj, row.names = NULL)
  }
  write_final_and_pooling(bind_rows(balance_rows),
                          make_filename("balance", label_in, ext = "csv"))
}
# =============================================================================
# 6.  OUTCOME MODELS
# =============================================================================

#Function to calculate treatment effect with model + data.
#Returns c(E = , N = ): weighted mean prediction with everyone set to each clone.
standardized_contrast <- function(fit, data, clone_var = "clone") {
  dE <- data; dN <- data
  dE[[clone_var]] <- factor("E", levels = levels(data[[clone_var]]))
  dN[[clone_var]] <- factor("N", levels = levels(data[[clone_var]]))
  pred_E <- predict(fit, newdata = dE, type = "response")
  pred_N <- predict(fit, newdata = dN, type = "response")
  c(E = weighted.mean(pred_E, w = data$IPCW, na.rm = TRUE),
    N = weighted.mean(pred_N, w = data$IPCW, na.rm = TRUE))
}

#Function to calculate treatment effect with multinomial model + data.
#Returns one column per discharge destination and clone, e.g. dc_home_E.
standardized_contrast_multinom <- function(fit, data, clone_var = "clone") {
  dE <- data; dN <- data
  dE[[clone_var]] <- factor("E", levels = levels(data[[clone_var]]))
  dN[[clone_var]] <- factor("N", levels = levels(data[[clone_var]]))
  
  mean_probs <- function(newdata) {
    p <- predict(fit, newdata = newdata, type = "probs")
    #A two level fit (a level missing in a resample) returns a vector
    if (is.null(dim(p))) p <- cbind(1 - p, p)
    colnames(p) <- fit$lev
    #Levels missing from the fit get a predicted probability of 0
    sapply(dc_levels, function(lev) {
      if (lev %in% colnames(p)) weighted.mean(p[, lev], w = data$IPCW, na.rm = TRUE) else 0
    })
  }
  prob_E <- mean_probs(dE)
  prob_N <- mean_probs(dN)
  
  pred <- as_tibble(as.list(c(setNames(prob_E, paste0("dc_", dc_keys, "_E")),
                              setNames(prob_N, paste0("dc_", dc_keys, "_N")))))
  return(pred)
}

# -----------------------------------------------------------------------------
# Fine-Gray helpers
# -----------------------------------------------------------------------------
# The Fine-Gray (using survival package) model is fitted in two steps:
#   1. finegray() expands the data into the subdistribution risk set.  Subjects
#      who had the competing event are kept in the risk set after it, carrying a
#      time-decaying weight fgwt = G(t)/G(t_i), G = Kaplan-Meier of the censoring
#      distribution.  Each subject becomes several (fgstart, fgstop] rows.
#   2. coxph() on that expanded data with weights = fgwt is then an ordinary Cox
#      model on the subdistribution hazard, so exp(coef) is a subdistribution
#      hazard ratio and coef(fit)["cloneE"] behaves exactly as it did before.

#Expand one outcome into its Fine-Gray risk set.
#  time_var / cause_var : the FG variables built at the top of this script
#                         (0 = censored, 1 = event of interest, 2 = competing)
#  rhs                  : the model RHS, used only to decide which columns have
#                         to survive into the expanded data
#The IPCW is passed to finegray() as the case weight: finegray returns
#fgwt = censoring weight * case weight, so coxph(weights = fgwt) carries both.
#(G(t) itself is estimated unweighted by finegray.)
fg_expand <- function(data, time_var, cause_var, rhs, weight_var = "IPCW") {
  df <- as.data.frame(data)

  #finegray() requires a factor whose FIRST level is censoring.
  df$fg_event   <- factor(df[[cause_var]], levels = c(0, 1, 2),
                          labels = c("censored", "cause1", "cause2"))
  df$fg_time    <- df[[time_var]]
  df$fg_case_wt <- df[[weight_var]]

  #Right hand side variables are only carried through to the expanded data
  #(only a strata() term would change the censoring model), so keep the model
  #covariates plus the subject id used for the robust variance.
  keep <- unique(c(all.vars(as.formula(paste("~", rhs))), "eb_clone"))

  finegray(as.formula(paste("Surv(fg_time, fg_event) ~",
                            paste(keep, collapse = " + "))),
           data    = df,
           etype   = "cause1",   #Per FG variables definitions above.
           weights = fg_case_wt)
  #For a censoring distribution estimated separately within each clone (the old
  #cens.model = ~strata(clone)) add strata(clone) to the right hand side above.
}

#Per-subject predicted CIF
fg_predict_cif <- function(fit, newdata, times) {
  bh <- if (!is.null(fit$fg_basehaz)) fit$fg_basehaz else basehaz(fit, centered = FALSE)

  #Step function: H0 = 0 before the first event, last value carried forward
  H0 <- c(0, bh$hazard)[findInterval(times, bh$time) + 1L]

  cf <- coef(fit)
  cf[is.na(cf)] <- 0   #aliased coefficient, e.g. an empty level in a resample
  mm <- model.matrix(delete.response(terms(fit)),
                     data          = as.data.frame(newdata),
                     contrasts.arg = fit$contrasts,
                     xlev          = fit$xlevels)
  lp <- as.vector(mm[, names(cf), drop = FALSE] %*% cf)

  1 - exp(-outer(exp(lp), H0))
}

#Per-subject predicted CIF
fg_predict_cif_timereg <- function(fit, newdata, times) {
  p <- predict(fit, newdata = as.data.frame(newdata), times = times,
               se = FALSE, uniform = FALSE, resample.iid = 0)
  cif <- p$P1
  if (is.null(dim(cif))) cif <- matrix(cif, nrow = nrow(newdata))
  
  #Before the first jump time every cumulative coefficient is 0, and the
  #cloglog link maps 0 to 1 - exp(-1) = 0.63 rather than 0.  The CIF is 0 by
  #definition there, so blank those columns out -- the plotting grids start at
  #t = 0, so without this every curve would start at ~0.6 instead of 0.
  t_first <- min(fit$cum[, 1], na.rm = TRUE)
  before  <- times < t_first
  if (any(before)) cif[, before] <- 0
  
  cif
}

#Function to calculate treatment effect with FG model + data.
#Returns c(E = , N = ): standardized cumulative incidence at time_point.  The
#prediction is delegated to get_marginal_curve() so there is a single
#standardisation implementation.
standardized_contrast_FG <- function(fit, data, time_point, clone_var = "clone") {
  curve <- get_marginal_curve(fit, data, time_point, clone_var = clone_var)
  c(E = curve$pred_E[1], N = curve$pred_N[1])
}

#Regression right hand sides: clone only ("simple") or clone + baseline ("MV").
#  main    : most models
#  icuint  : Fine-Gray models with a clone x ICU type interaction
#  timereg : timereg Fine-Gray, clone effect varies over time, the rest const()
model_rhs <- function(type_reg) {
  if (type_reg == "simple") {
    return(list(main = "clone", icuint = "clone", timereg = "clone"))
  }
  main <- paste(c("clone", base_vars), collapse = " + ")
  list(main    = main,
       icuint  = paste(main, " + clone * ICU_type"),
       timereg = paste(c("clone", paste0("const(", base_vars, ")")), collapse = " + "))
}

#Fine-Gray model (survival package) on an expanded risk set from fg_expand().
#A weighted Cox model on that data IS the Fine-Gray model: exp(coef) is a
#subdistribution hazard ratio.  robust + cluster because the expansion puts
#several correlated rows on each subject.  The baseline cumulative hazard is
#cached so the curve helpers need nothing but the fitted object.
fit_fg_coxph <- function(fg_df, rhs) {
  fit <- coxph(as.formula(paste("Surv(fgstart, fgstop, fgstatus) ~", rhs)),
               data    = fg_df,
               weights = fgwt,
               robust  = TRUE,
               cluster = eb_clone)
  fit$fg_basehaz <- basehaz(fit, centered = FALSE)
  fit
}

#Fine-Gray model (timereg package). model = "prop" is the Fine-Gray model on
#the cloglog scale:  P(T <= t, cause = 1 | X, Z) = 1 - exp(-exp(X'A(t) + Z'gamma))
#The effect of the non-const() terms (clone) is allowed to vary over time.
#n_sim drives the resampling behind the non-parametric tests.
fit_fg_timereg <- function(sample_df, time_var, cause_var, rhs, n_sim) {
  comp.risk(as.formula(paste0("Event(", time_var, ",", cause_var, ") ~ ", rhs)),
            data    = as.data.frame(sample_df),
            cause   = 1,       #Per FG variables definitions above.
            n.sim   = n_sim,
            model   = "prop",
            weights = sample_df$IPCW)
}

model_outcomes <- function(sample_df, iteration_n, type_reg = "MV", trimmed_weights = FALSE) {
  rhs <- model_rhs(type_reg)
  
  #Trimmed versus untrimmed weights
  if (trimmed_weights) sample_df$IPCW <- sample_df$IPCW_trim
  trim_text <- if (trimmed_weights) "trimmed" else "original"
  
  #Testing for non-parametric values in the Fine-Gray model should
  #only be done on the first original sample
  n_sim <- if (iteration_n == 0) resample_N else 0
  
  # ---- Fit all models --------------------------------------------------------
  f <- list()
  ##### VFD: ZINB #####
  f$vfd       <- zeroinfl(as.formula(paste("vent_free_days ~", rhs$main, "| 1")),
                          data = sample_df, dist = "negbin", weights = IPCW)
  ##### ICU LOS: Poisson #####
  f$icu_los   <- glm(as.formula(paste("icu_los_days ~", rhs$main)),
                     data = sample_df, family = poisson(),  weights = IPCW)
  ##### Hospital, 30-day and 1-year mortality: Binary #####
  f$dead_hosp <- glm(as.formula(paste("is_dead_hosp ~", rhs$main)),
                     data = sample_df, family = binomial(), weights = IPCW)
  f$dead_30   <- glm(as.formula(paste("is_dead_30 ~", rhs$main)),
                     data = sample_df, family = binomial(), weights = IPCW)
  f$dead_365  <- glm(as.formula(paste("is_dead_365 ~", rhs$main)),
                     data = sample_df, family = binomial(), weights = IPCW)
  ##### Discharge destination: Multinomial (baseline covariates only) #####
  #Hessian is only needed for the regression summary of the original sample.
  f$discharge <- multinom(as.formula(paste("discharge_category ~", rhs$main)),
                          data = sample_df, weights = IPCW,
                          Hess = (iteration_n == 0), maxit = 1000, trace = FALSE)
  
  #### Fine-Gray: hospital mortality (vs discharge alive) and ICU discharge
  #### alive (vs death), each as survival / ICU interaction / timereg models.
  #The expanded risk set only depends on the variables in the model, which are
  #the same for the main and ICU interaction formulas, so expand once per
  #outcome.  The IPCW goes in as the case weight, so fgwt = censoring weight * IPCW.
  fg_dc  <- fg_expand(sample_df, "dc_fg_time",  "dc_fg_cause",  rhs$icuint)
  f$dead_fg_surv    <- fit_fg_coxph(fg_dc, rhs$main)
  f$dead_fg_icuint  <- fit_fg_coxph(fg_dc, rhs$icuint)
  f$dead_fg_timereg <- fit_fg_timereg(sample_df, "dc_fg_time", "dc_fg_cause",
                                      rhs$timereg, n_sim)
  
  fg_icu <- fg_expand(sample_df, "icu_fg_time", "icu_fg_cause", rhs$icuint)
  f$icu_fg_surv     <- fit_fg_coxph(fg_icu, rhs$main)
  f$icu_fg_icuint   <- fit_fg_coxph(fg_icu, rhs$icuint)
  f$icu_fg_timereg  <- fit_fg_timereg(sample_df, "icu_fg_time", "icu_fg_cause",
                                      rhs$timereg, n_sim)
  
  #Saved globally so they can be reviewed (regression summary, curves).
  fits <<- f
  
  # ---- Standardized predictions, clone E versus clone N ----------------------
  preds <- list(VFD       = standardized_contrast(f$vfd,       sample_df),
                ICU_LOS   = standardized_contrast(f$icu_los,   sample_df),
                dead_hosp = standardized_contrast(f$dead_hosp, sample_df),
                dead_30   = standardized_contrast(f$dead_30,   sample_df),
                dead_365  = standardized_contrast(f$dead_365,  sample_df))
  #Fine-Gray cumulative incidence at these days, e.g. dead_FG_surv_30
  fg_days <- list(dead = c(30, 90), icu = c(10, 30))
  for (outcome in names(fg_days)) {
    for (model in c("surv", "icuint", "timereg")) {
      for (day in fg_days[[outcome]]) {
        preds[[paste0(outcome, "_FG_", model, "_", day)]] <-
          standardized_contrast_FG(f[[paste0(outcome, "_fg_", model)]], sample_df, day)
      }
    }
  }
  
  #Organize outcome into a single row of a data frame: <name>_N and <name>_E
  output_df <- data.frame(iteration = iteration_n, type = type_reg, trim = trim_text)
  for (nm in names(preds)) {
    output_df[[paste0(nm, "_N")]] <- preds[[nm]][["N"]]
    output_df[[paste0(nm, "_E")]] <- preds[[nm]][["E"]]
  }
  output_df <- cbind(output_df, standardized_contrast_multinom(f$discharge, sample_df))
  
  #Calculate differences and ratios for every outcome
  for (nm in c(names(preds), paste0("dc_", dc_keys))) {
    col_E <- paste0(nm, "_E"); col_N <- paste0(nm, "_N")
    output_df[[paste0(nm, "_diff")]] <- output_df[[col_E]] - output_df[[col_N]]
    output_df[[paste0(nm, "_RR")]]   <- output_df[[col_E]] / output_df[[col_N]]
  }
  
  #Sub-distribution hazard ratios (exp(coef), every term) from the parametric
  #and ICU interaction Fine-Gray models, e.g. dead_FG_surv_sHR_cloneE or
  #dead_FG_icuint_sHR_cloneE_x_ICU_typeMedical_ICU. Simple models only have
  #cloneE; the MV models also have the covariate terms.
  for (outcome in c("dead", "icu")) {
    for (model in c("surv", "icuint")) {
      cf <- coef(f[[paste0(outcome, "_fg_", model)]])
      terms_clean <- gsub("[^A-Za-z0-9]+", "_", gsub(":", "_x_", names(cf)))
      for (k in seq_along(cf)) {
        output_df[[paste0(outcome, "_FG_", model, "_sHR_", terms_clean[k])]] <- exp(unname(cf[k]))
      }
    }
  }
  
  return(output_df)
}

# =============================================================================
# 7. CIF Curves for clone E vs clone N
#- The marginal curves are for predictive models (ie. Fine-Gray)
#- The Aalen-Johansen curves are for weighted observed data.
# =============================================================================

time_grid_dc <- 0:dc_horizon
time_grid_icu <- 0:icu_los_horizon

#Every curve that is bootstrapped and plotted (each for original and trimmed
#weights).  Marginal Fine-Gray curves name their model in `fits`; the weighted
#Aalen-Johansen curves of the observed data name their time / cause columns.
#title has a %s for the weight type.
curve_specs <- list(
  dc_surv     = list(fit = "dead_fg_surv",    grid = "dc",  file = "mortality_curve_surv",
                     model_type = "MV", title = "Predicted Hospital Mortality CIF (%s weights)"),
  dc_icuint   = list(fit = "dead_fg_icuint",  grid = "dc",  file = "mortality_curve_icuint",
                     model_type = "MV", title = "Predicted Hospital Mortality CIF (%s weights, ICU interaction)"),
  dc_timereg  = list(fit = "dead_fg_timereg", grid = "dc",  file = "mortality_curve_timereg",
                     model_type = "MV", title = "Predicted Hospital Mortality CIF (%s weights, non-parametric effect)"),
  icu_surv    = list(fit = "icu_fg_surv",     grid = "icu", file = "icu_curve_surv",
                     model_type = "MV", title = "Predicted ICU LOS CIF (%s weights)"),
  icu_icuint  = list(fit = "icu_fg_icuint",   grid = "icu", file = "icu_curve_icuint",
                     model_type = "MV", title = "Predicted ICU LOS CIF (%s weights, ICU interaction)"),
  icu_timereg = list(fit = "icu_fg_timereg",  grid = "icu", file = "icu_curve_timereg",
                     model_type = "MV", title = "Predicted ICU LOS CIF (%s weights, non-parametric effect)"),
  aj_dc       = list(time = "dc_fg_time",  cause = "dc_fg_cause",  grid = "dc",  file = "mortality_curve",
                     model_type = "AJ", title = "Weighted Hospital Mortality CIF (%s)"),
  aj_icu      = list(time = "icu_fg_time", cause = "icu_fg_cause", grid = "icu", file = "icu_curve",
                     model_type = "AJ", title = "Weighted ICU LOS CIF (%s)")
)
curve_grid <- function(spec) if (spec$grid == "dc") time_grid_dc else time_grid_icu

#timereg fits (class "comprisk") need their own prediction function.
get_marginal_curve <- function(fit, data, times, clone_var = "clone",
                               trimmed_weights = FALSE,
                               use_timereg = inherits(fit, "comprisk")) {
  
  #Trimmed versus untrimmed weights
  if (trimmed_weights) {
    data$IPCW <- data$IPCW_trim
  }
  
  dE <- data; dN <- data
  dE[[clone_var]] <- factor("E", levels = levels(data[[clone_var]]))
  dN[[clone_var]] <- factor("N", levels = levels(data[[clone_var]]))

  # Marginal standardisation: predict every subject's CIF under
  if (use_timereg) {
    cif_E <- fg_predict_cif_timereg(fit, dE, times)
    cif_N <- fg_predict_cif_timereg(fit, dN, times)  
  } else {
    cif_E <- fg_predict_cif(fit, dE, times)
    cif_N <- fg_predict_cif(fit, dN, times)
  }
  tibble(
    time   = times,
    pred_E = apply(cif_E, 2, weighted.mean, w = data$IPCW, na.rm = TRUE),
    pred_N = apply(cif_N, 2, weighted.mean, w = data$IPCW, na.rm = TRUE)
  )
}

get_aj_curve <- function(treat, time_to, cause, weights, times) {
  #Input the arrays separately for treatment, time_to (event) and cause.
  #Assumes cause = 1 is the event of interest
  #times is the array to plot over time
  data <- data.frame(treat = treat, time = time_to, cause=cause, weight=weights)
  
  #Weighted survival fit
  fit_aj <- survfit(Surv(time, cause, type="mstate") ~ treat,
                     data = data, weights = weight, 
                     conf.type="none", robust=TRUE)
  
  # extend = TRUE carries the last estimate forward past the final event
  # time instead of dropping those rows
  s <- summary(fit_aj, times = times, extend = TRUE)
  
  est   <- s$pstate[, "1"]
  strat <- sub("^treat=", "", as.character(s$strata))
  parts <- split(est, strat)
  
  if (!all(lengths(parts) == length(times))) {
    stop("strata returned uneven lengths: ",
         paste(names(parts), lengths(parts), sep = "=", collapse = ", "))
  }
  
  tibble(
    time  = times,
    pred_E = parts[["E"]],
    pred_N = parts[["N"]]
  )
}

#All curves in curve_specs for one data set and weight type, named
#curve_<name>_<original|trimmed>.  The Fine-Gray curves use the models in
#`fits`, so call this right after the MV model_outcomes() for the same weights.
compute_curves <- function(df, trimmed_weights) {
  trim_text <- if (trimmed_weights) "trimmed" else "original"
  wt_col    <- if (trimmed_weights) "IPCW_trim" else "IPCW"
  curves <- list()
  for (nm in names(curve_specs)) {
    spec <- curve_specs[[nm]]
    curves[[paste0("curve_", nm, "_", trim_text)]] <- if (!is.null(spec$fit)) {
      get_marginal_curve(fits[[spec$fit]], df, curve_grid(spec),
                         trimmed_weights = trimmed_weights)
    } else {
      get_aj_curve(df$clone, df[[spec$time]], df[[spec$cause]], df[[wt_col]],
                   curve_grid(spec))
    }
  }
  curves
}
# =============================================================================
# 8.  RESULTS ORGANISATION
# Save the regression models for the original data set
# =============================================================================
extract_glm_table <- function(fit, model_name) {
  sm  <- summary(fit)$coefficients
  out <- as.data.frame(sm)
  out$term <- rownames(out)
  rownames(out) <- NULL
  p_col <- grep("Pr\\(", names(out), value = TRUE)
  out %>%
    transmute(model = model_name, component = "main", term = term,
              estimate = Estimate, se = `Std. Error`, p_value = .data[[p_col]])
}

extract_zeroinfl_table <- function(fit, model_name) {
  sm        <- summary(fit)
  count_tab <- as.data.frame(sm$coefficients$count)
  count_tab$term <- rownames(count_tab); rownames(count_tab) <- NULL
  zero_tab  <- as.data.frame(sm$coefficients$zero)
  zero_tab$term  <- rownames(zero_tab);  rownames(zero_tab)  <- NULL
  out_count <- count_tab %>%
    transmute(model = model_name, component = "count", term = term,
              estimate = Estimate, se = `Std. Error`, p_value = `Pr(>|z|)`)
  out_zero  <- zero_tab %>%
    transmute(model = model_name, component = "zero", term = term,
              estimate = Estimate, se = `Std. Error`, p_value = `Pr(>|z|)`)
  bind_rows(out_count, out_zero)
}

#Multinomial model: one row per (destination, term). Estimates are log relative
#risk ratios versus the reference destination (Home).
extract_multinom_table <- function(fit, model_name) {
  sm  <- summary(fit)
  est <- sm$coefficients
  se  <- sm$standard.errors
  #A two level fit returns vectors rather than matrices
  if (is.null(dim(est))) {
    est <- matrix(est, nrow = 1, dimnames = list(fit$lev[2], names(est)))
    se  <- matrix(se,  nrow = 1, dimnames = list(fit$lev[2], names(se)))
  }
  data.frame(model     = model_name,
             component = rep(rownames(est), times = ncol(est)),
             term      = rep(colnames(est), each = nrow(est)),
             estimate  = as.vector(est),
             se        = as.vector(se),
             p_value   = as.vector(2 * pnorm(-abs(est / se))),
             row.names = NULL, stringsAsFactors = FALSE)
}

# Adapted for the survival::finegray + coxph implementation.  summary.coxph
# returns a plain coefficient matrix; with robust = TRUE it carries both the
# model-based and the cluster-robust standard error and the robust one is used
# here, since the expanded data puts several correlated rows on each subject.
# cox.zph() is appended as extra rows (component = "ph_test"): it tests
# H0 "the subdistribution hazard ratio is constant over time", i.e. the coxph
# analogue of a test for a time-varying effect.  The first seven columns are
# exactly as before; `df` is new and is NA on the coefficient rows.
extract_finegray_table <- function(fit, model_name) {
  sm     <- summary(fit)$coefficients
  se_col <- if ("robust se" %in% colnames(sm)) "robust se" else "se(coef)"
  p_col  <- grep("^Pr\\(", colnames(sm), value = TRUE)[1]

  main <- data.frame(
    model     = model_name,
    component = "main",
    term      = rownames(sm),
    estimate  = sm[, "coef"],
    hr        = sm[, "exp(coef)"],   #subdistribution hazard ratio
    se        = sm[, se_col],
    p_value   = sm[, p_col],
    df        = NA_real_,
    row.names = NULL, stringsAsFactors = FALSE
  )

  #Proportional subdistribution hazards check (one row per variable + GLOBAL).
  zph <- try(cox.zph(fit), silent = TRUE)
  if (inherits(zph, "try-error")) {
    message("cox.zph failed for ", model_name, "; PH test rows omitted.")
    return(main)
  }
  z <- zph$table
  ph <- data.frame(
    model     = model_name,
    component = "ph_test",
    term      = rownames(z),
    estimate  = z[, "chisq"],
    hr        = NA_real_,
    se        = NA_real_,
    p_value   = z[, "p"],
    df        = z[, "df"],
    row.names = NULL, stringsAsFactors = FALSE
  )

  rbind(main, ph)
}

# prints and returns NULL, so the table is assembled from the fit components:
#   * fit$gamma   -> const() terms: constant log subdistribution hazard ratios
#   * fit$cum     -> non-parametric terms: cumulative coefficients B(t)
#   * fit$obs./pval.* -> the resampling-based non-parametric tests (need n.sim > 0)
# Columns are the same as before (model, component, term, estimate, hr, se,
# p_value) with one extra trailing column, `time`, holding the time point a
# time-varying estimate refers to (NA for everything else).
extract_finegray_table_timereg <- function(fit, model_name) {
  rows <- list()
  
  # ---- Parametric const() terms -------------------------------------------
  # exp(estimate) is a constant subdistribution hazard ratio.
  if (!is.null(fit$gamma)) {
    est <- as.numeric(fit$gamma)
    V   <- if (!is.null(fit$robvar.gamma)) fit$robvar.gamma else fit$var.gamma
    se  <- sqrt(diag(as.matrix(V)))
    rows$const <- data.frame(
      model     = model_name,
      component = "main",
      term      = rownames(fit$gamma),
      estimate  = est,
      hr        = exp(est),
      se        = se,
      p_value   = 2 * pnorm(-abs(est / se)),
      time      = NA_real_,
      row.names = NULL, stringsAsFactors = FALSE
    )
  }
  
  # ---- Non-parametric (time-varying) terms ---------------------------------
  # These have no single coefficient; report the cumulative coefficient B(t)
  # at the last estimated time point, so exp(estimate) is the ratio of
  # cumulative subdistribution hazards over the whole follow-up window.
  cum <- as.matrix(fit$cum)
  if (ncol(cum) > 1) {
    i_last <- nrow(cum)
    B_last <- as.numeric(cum[i_last, -1])
    se_last <- if (!is.null(fit$var.cum)) {
      sqrt(as.numeric(as.matrix(fit$var.cum)[i_last, -1]))
    } else rep(NA_real_, length(B_last))
    rows$tvar <- data.frame(
      model     = model_name,
      component = "time_varying_cum",
      term      = colnames(cum)[-1],
      estimate  = B_last,
      hr        = exp(B_last),
      se        = se_last,
      p_value   = 2 * pnorm(-abs(B_last / se_last)),
      time      = cum[i_last, 1],
      row.names = NULL, stringsAsFactors = FALSE
    )
  }
  
  # ---- Non-parametric tests ------------------------------------------------
  # Supremum / Kolmogorov-Smirnov / Cramer-von Mises statistics from the
  # n.sim resamples.  The statistic goes in `estimate`; hr and se are NA.
  add_test <- function(comp, obs, pval) {
    if (is.null(obs) || length(obs) == 0) return(NULL)
    nm <- if (!is.null(dim(obs))) rownames(obs) else names(obs)
    if (is.null(nm)) nm <- paste0("term", seq_along(as.numeric(obs)))
    data.frame(
      model     = model_name,
      component = comp,
      term      = nm,
      estimate  = as.numeric(obs),
      hr        = NA_real_,
      se        = NA_real_,
      p_value   = if (is.null(pval)) NA_real_ else as.numeric(pval),
      time      = NA_real_,
      row.names = NULL, stringsAsFactors = FALSE
    )
  }
  # H0: B(t) = 0 over the whole time span (is the effect there at all?)
  rows$sup <- add_test("np_test_significance", fit$obs.testBeq0,    fit$pval.testBeq0)
  # H0: the effect is constant in time (i.e. a plain proportional FG effect)
  rows$ks  <- add_test("np_test_constant_KS",  fit$obs.testBeqC,    fit$pval.testBeqC)
  rows$cvm <- add_test("np_test_constant_CvM", fit$obs.testBeqC.is, fit$pval.testBeqC.is)
  
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}
sumarize_regressions <- function(contrast_rows, file_name_in) {
  #Contrast rows includes the predicted contrast.
  #Note this relies on the regression models currently saved in the global `fits`.
  #One sheet per model, in this order, then the predicted contrast.
  sheets <- list(
    VFD                = extract_zeroinfl_table(fits$vfd,               "vent_free_days"),
    ICU_LOS            = extract_glm_table(fits$icu_los,                "icu_los_days"),
    Hosp               = extract_glm_table(fits$dead_hosp,              "is_dead_hosp"),
    `30Day`            = extract_glm_table(fits$dead_30,                "is_dead_30"),
    `1Year`            = extract_glm_table(fits$dead_365,               "is_dead_365"),
    Discharge          = extract_multinom_table(fits$discharge,         "discharge_category"),
    hosp_fg_survival   = extract_finegray_table(fits$dead_fg_surv,      "dead_fg_surv"),
    hosp_fg_icuint     = extract_finegray_table(fits$dead_fg_icuint,    "dead_fg_icuint"),
    hosp_fg_timereg    = extract_finegray_table_timereg(fits$dead_fg_timereg, "dead_fg_timereg"),
    ICU_fg_surv        = extract_finegray_table(fits$icu_fg_surv,       "icu_los_fg_surv"),
    ICU_fg_icuint      = extract_finegray_table(fits$icu_fg_icuint,     "icu_los_fg_icuint"),
    ICU_fg_timereg     = extract_finegray_table_timereg(fits$icu_fg_timereg, "icu_los_fg_timereg"),
    Predicted_Contrast = contrast_rows
  )
  
  #Save to excel file
  wb <- createWorkbook()
  for (nm in names(sheets)) {
    addWorksheet(wb, nm)
    writeData(wb, nm, sheets[[nm]])
  }
  saveWorkbook(wb, file = file.path(output_folder, "final", file_name_in),
               overwrite = TRUE)
}
# =============================================================================
# 9.  BOOTSTRAPPING
# =============================================================================

#Simple Sampler Function
bootstrap_sample <- function(df, block_col = "encounter_block") {
  dt <- as.data.table(df)
  unique_blocks <- unique(dt[[block_col]])
  n_blocks <- length(unique_blocks)
  
  sampled_blocks <- sample(unique_blocks, size = n_blocks, replace = TRUE)
  
  lookup <- data.table(
    original = sampled_blocks,
    new_id   = seq_along(sampled_blocks)
  )
  
  bootstrap_df <- lookup[dt, on = c(original = block_col), allow.cartesian = TRUE, nomatch = 0]
  bootstrap_df[, (block_col) := new_id]
  bootstrap_df[, c("original", "new_id") := NULL]
  
  return(as.data.frame(bootstrap_df))
}

# ---- Parallel bootstrap ------------------------------------------------------
# Each resample is independent, so they run on separate cores with
# parallel::mclapply (forked R processes, Linux/macOS only). Every forked
# process has its own copy of the global `fits`, so the <<- assignment inside
# model_outcomes() cannot collide between resamples.

#One resample: weights, the 4x regression models and all curves.
#Returns list(ok, rows, curves) and never throws, so one failure cannot stop the run.
one_resample <- function(sample_i, boot_in_df, seed_i) {
  set.seed(seed_i) #Reproducible per resample, independent of the number of cores.
  tryCatch({
    sample_df <- clone_and_weight(bootstrap_sample(boot_in_df))
    rows   <- data.frame()
    curves <- list()
    for (trim in c(FALSE, TRUE)) {
      #bind_rows: simple and MV rows have different sHR columns
      rows <- bind_rows(rows, model_outcomes(sample_df, sample_i, type_reg = "simple",
                                             trimmed_weights = trim))
      rows <- bind_rows(rows, model_outcomes(sample_df, sample_i, type_reg = "MV",
                                             trimmed_weights = trim))
      #Curves use the MV fits just made, before the next model_outcomes() refits.
      curves <- c(curves, compute_curves(sample_df, trim))
    }
    print(paste("Completed resample", sample_i))
    list(ok = TRUE, rows = rows, curves = curves)
  }, error = function(e) {
    print(paste("Bootstrap sample ", sample_i, " failed. Error:", conditionMessage(e)))
    print(conditionCall(e))
    list(ok = FALSE)
  })
}

bootstrap_all <- function(boot_in_df) {
  boot_start <- Sys.time()
  print(paste("Bootstrapping", resample_N, "resamples on", n_cores, "cores."))
  
  #Seeds are drawn up front in the main process.
  seeds <- sample.int(.Machine$integer.max, resample_N)
  
  #mc.preschedule = FALSE hands out one resample at a time to the next free
  #core, which balances the load since resamples differ in run time.
  res <- mclapply(seq_len(resample_N),
                  function(i) one_resample(i, boot_in_df, seeds[i]),
                  mc.cores = n_cores, mc.preschedule = FALSE)
  
  #A worker killed by the system (e.g. out of memory) returns an error/NULL
  #instead of our list, so check the structure rather than just $ok.
  ok <- vapply(res, function(r) is.list(r) && isTRUE(r$ok), logical(1))
  if (any(!ok)) print(paste("Failed resamples:", paste(which(!ok), collapse = ", ")))
  
  #Bootstrap curves for confidence bands: [resample, time, clone]
  #Failed resamples stay NA, as in the serial version.
  out <- list(outcome_df = bind_rows(lapply(res[ok], `[[`, "rows")))
  for (nm in names(curve_specs)) {
    for (trim_text in c("original", "trimmed")) {
      key  <- paste0("curve_", nm, "_", trim_text)
      grid <- curve_grid(curve_specs[[nm]])
      arr  <- array(NA_real_, dim = c(resample_N, length(grid), 2),
                    dimnames = list(NULL, NULL, c("E", "N")))
      for (i in which(ok)) {
        arr[i, , "E"] <- res[[i]]$curves[[key]]$pred_E
        arr[i, , "N"] <- res[[i]]$curves[[key]]$pred_N
      }
      out[[key]] <- arr
    }
  }
  out$regression_failure_count <- sum(!ok)
  
  print(paste("Bootstrapping took",
              round(as.numeric(difftime(Sys.time(), boot_start, units = "mins")), 1),
              "minutes."))
  return(out)
}
# =============================================================================
# 10.  BOOTSTRAPPING RESULTS
# =============================================================================

#Function to summarize a bootstrapped set of summary statistics.
#df holds the primary data row (iteration 0, the point estimate) and the
#bootstrap rows (iteration >= 1) for one model type and weight type.
create_boot_summary_table <- function(df, n_blocks) {
  df <- df[order(df$iteration), ]
  is_point <- df$iteration == 0
  
  # Sort columns alphabetically
  sorted_cols <- sort(setdiff(names(df), c("iteration", "type", "trim")))
  
  # Compute summary stats for all numeric columns over the bootstrap rows
  stats <- do.call(rbind, lapply(sorted_cols, function(col) {
    x <- df[[col]][!is_point]
    x_clean <- x[!is.na(x)]
    
    #Skip non-numeric columns and columns with no bootstrap values
    #(e.g. MV-only sHR terms in the simple model sheets)
    if (!is.numeric(x) || length(x_clean) == 0) return(NULL)
    data.frame(
      Site               = site_name,
      Column             = col,
      Point_Estimate     = if (any(is_point)) df[[col]][is_point][1] else NA_real_,
      Min                = min(x_clean),
      P2_5               = quantile(x_clean, 0.025),
      P5                 = quantile(x_clean, 0.05),
      P25                = quantile(x_clean, 0.25),
      Median             = median(x_clean),
      Mean               = mean(x_clean),
      SD                 = sd(x_clean),
      P75                = quantile(x_clean, 0.75),
      P95                = quantile(x_clean, 0.95),
      P97_5              = quantile(x_clean, 0.975),
      Max                = max(x_clean),
      N                  = length(x_clean),
      N_Missing          = sum(is.na(x)),
      N_Encounter_Blocks = n_blocks,
      row.names = NULL
    )
  }))
  
  return(stats)
}

#Function to save results
#boot_df includes the primary data rows as iteration 0.
#n_blocks is the number of encounter blocks (not clones) in the analysis.
save_boots_excel <- function(boot_df, label_in, n_blocks) {
  wb <- createWorkbook()
  
  #Divide into the four options and run through it for them all
  sheet_names <- c(simple = "Simple", MV = "MV", original = "Original", trimmed = "Trimmed")
  for (type_reg in c("simple", "MV")) {
    for (trim_text in c("original", "trimmed")) {
      sub_boot_df <- filter(boot_df, type == type_reg & trim == trim_text)
      sub_name <- paste(sheet_names[[type_reg]], sheet_names[[trim_text]], sep = "_")
      sub_table <- create_boot_summary_table(sub_boot_df, n_blocks)
      addWorksheet(wb, sub_name)
      writeData(wb, sub_name, sub_table, startRow = 1, startCol = 1)
      setColWidths(wb, sub_name, cols = seq_len(ncol(sub_table)), widths = "auto")
    }
  }
  
  output_path <- file.path(output_folder, "final",
                           make_filename("bootstrap_summary", label_in, ext = 'xlsx'))
  
  saveWorkbook(wb, output_path, overwrite = TRUE)
  message("Saved bootstrap summary to: ", output_path)
}

# ---- Files for pooling across sites ------------------------------------------
#Every estimate in long format: site, label, model_type, weights, estimate.
#Ratios (RR and sHR) also get their log and the bootstrap SD of the log,
#which is the scale a meta-analysis needs (ratios are skewed, so the SD of the
#ratio itself cannot be converted afterwards).
estimate_scale <- function(estimate) {
  case_when(grepl("_RR$|_sHR_", estimate) ~ "ratio",
            grepl("_diff$", estimate)      ~ "difference",
            TRUE                           ~ "level")
}

boot_long <- function(boot_df, label_in) {
  value_cols <- setdiff(names(boot_df), c("iteration", "type", "trim"))
  value_cols <- value_cols[vapply(boot_df[value_cols], is.numeric, logical(1))]
  boot_df %>%
    select(iteration, model_type = type, weights = trim, all_of(value_cols)) %>%
    pivot_longer(all_of(value_cols), names_to = "estimate", values_to = "value") %>%
    filter(!is.na(value)) %>%
    mutate(site = site_name, label = label_in, .before = 1)
}

#boot_df: point estimate rows (iteration 0) and bootstrap rows (iteration >= 1)
save_pooling_estimates <- function(boot_df, label_in, n_blocks, n_failed) {
  long <- boot_long(boot_df, label_in)
  
  #All bootstrap replicates, so any statistic can be computed later without
  #rerunning the site. Parquet because it is about 300,000 rows.
  write_parquet(long, file.path(pooling_folder,
                                make_filename("bootstrap_replicates", label_in,
                                              ext = "parquet")))
  
  log_or_na <- function(x) ifelse(x > 0, log(pmax(x, .Machine$double.xmin)), NA_real_)
  est <- long %>%
    mutate(scale = estimate_scale(estimate),
           log_value = if_else(scale == "ratio", log_or_na(value), NA_real_)) %>%
    group_by(site, label, model_type, weights, estimate, scale) %>%
    summarise(
      point_estimate     = if (any(iteration == 0)) value[iteration == 0][1] else NA_real_,
      log_point_estimate = if (any(iteration == 0)) log_value[iteration == 0][1] else NA_real_,
      boot_mean          = mean(value[iteration > 0]),
      boot_median        = median(value[iteration > 0]),
      boot_sd            = sd(value[iteration > 0]),
      boot_sd_log        = if (first(scale) == "ratio") sd(log_value[iteration > 0], na.rm = TRUE) else NA_real_,
      boot_p2_5          = quantile(value[iteration > 0], 0.025, names = FALSE),
      boot_p97_5         = quantile(value[iteration > 0], 0.975, names = FALSE),
      n_boot             = sum(iteration > 0),
      .groups = "drop") %>%
    mutate(n_boot_failed = n_failed, n_encounter_blocks = n_blocks) %>%
    arrange(model_type, weights, estimate)
  write.csv(est, file.path(pooling_folder,
                           make_filename("estimates", label_in, ext = "csv")),
            row.names = FALSE)
}

#Events and follow-up per clone, unweighted and weighted (original / trimmed).
#prime_df has one row per uncensored clone (censored clones have weight 0 and
#are dropped), so the unweighted n_clones is below the number of encounter
#blocks, while the weighted n_clones is close to it.
save_event_counts <- function(prime_df, label_in) {
  wsum <- function(x, w) sum(w * x, na.rm = TRUE)
  rows <- list()
  for (cl in c("E", "N")) {
    d <- prime_df[prime_df$clone == cl, , drop = FALSE]
    for (wt in c("none", "original", "trimmed")) {
      w <- switch(wt, none = rep(1, nrow(d)), original = d$IPCW, trimmed = d$IPCW_trim)
      m <- c(
        n_clones                  = wsum(1, w),
        dead_hosp                 = wsum(d$is_dead_hosp, w),
        dead_30                   = wsum(d$is_dead_30, w),
        dead_365                  = wsum(d$is_dead_365, w),
        dead_icu                  = wsum(d$is_dead_icu, w),
        #Hospital Fine-Gray outcome within dc_horizon days
        hosp_fg_dead              = wsum(d$dc_fg_cause == 1, w),
        hosp_fg_discharged_alive  = wsum(d$dc_fg_cause == 2, w),
        hosp_fg_censored          = wsum(d$dc_fg_cause == 0, w),
        hosp_fg_person_days       = wsum(d$dc_fg_time, w),
        #ICU Fine-Gray outcome within icu_los_horizon days
        icu_fg_discharged_alive   = wsum(d$icu_fg_cause == 1, w),
        icu_fg_dead               = wsum(d$icu_fg_cause == 2, w),
        icu_fg_censored           = wsum(d$icu_fg_cause == 0, w),
        icu_fg_person_days        = wsum(d$icu_fg_time, w),
        vent_free_days_total      = wsum(d$vent_free_days, w),
        icu_los_days_total        = wsum(d$icu_los_days, w),
        setNames(vapply(dc_levels, function(l) wsum(d$discharge_category == l, w), numeric(1)),
                 paste0("discharge_", dc_keys)))
      rows[[paste(cl, wt)]] <- data.frame(site = site_name, label = label_in, clone = cl,
                                          weights = wt, measure = names(m),
                                          value = unname(m), row.names = NULL)
    }
  }
  write.csv(bind_rows(rows), file.path(pooling_folder,
                                       make_filename("event_counts", label_in, ext = "csv")),
            row.names = FALSE)
}

#Run settings and versions, so it is clear every site ran the same analysis.
save_run_info <- function() {
  git_commit <- tryCatch(
    suppressWarnings(system2("git", c("-C", shQuote(work_dir), "rev-parse", "HEAD"),
                             stdout = TRUE, stderr = FALSE))[1],
    error = function(e) NA_character_)
  if (length(git_commit) == 0 || !grepl("^[0-9a-f]{40}$", git_commit)) git_commit <- NA_character_
  pkgs <- c("survival", "timereg", "nnet", "pscl", "cobalt", "dplyr", "tidyr",
            "data.table", "arrow")
  info <- list(
    site_name         = site_name,
    run_finished      = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"),
    git_commit        = git_commit,
    resample_N        = resample_N,
    boot_seed         = boot_seed,
    n_cores           = n_cores,
    dc_horizon        = dc_horizon,
    icu_los_horizon   = icu_los_horizon,
    use_recent_start_logic = use_recent_start_logic,
    use_stabilized_weights = use_stabilized_weights,
    time_bin_size     = config$time_bin_size,
    time_end          = config$time_end,
    base_vars         = base_vars,
    tv_vars           = tv_vars,
    tv_vars_worst     = tv_vars_worst,
    analyses          = run_info_analyses,
    r_version         = R.version.string,
    packages          = as.list(vapply(pkgs, function(p) as.character(packageVersion(p)),
                                       character(1))))
  write_json(info, file.path(pooling_folder, "run_info.json"),
             auto_unbox = TRUE, pretty = TRUE, null = "null", na = "null")
}

# =============================================================================
# 11.  BOOTSTRAPPED SURVIVAL CURVE
# =============================================================================
#Point estimate and bootstrap distribution of one curve at each time point,
#one row per time x clone. This is what gets plotted and saved for pooling.
summarize_curve <- function(prime_curve, boot_curve, time_grid_in) {
  bind_rows(lapply(c("E", "N"), function(cl) {
    b <- matrix(boot_curve[, , cl], nrow = dim(boot_curve)[1]) #resample x time
    tibble(
      time           = time_grid_in,
      clone          = cl,
      point_estimate = prime_curve[[paste0("pred_", cl)]],
      boot_mean      = colMeans(b, na.rm = TRUE),
      boot_median    = apply(b, 2, median, na.rm = TRUE),
      boot_sd        = apply(b, 2, sd, na.rm = TRUE),
      boot_p2_5      = apply(b, 2, quantile, probs = 0.025, na.rm = TRUE),
      boot_p97_5     = apply(b, 2, quantile, probs = 0.975, na.rm = TRUE),
      n_boot         = colSums(!is.na(b))
    )
  }))
}

#Point estimate with the bootstrapped 2.5 - 97.5 percentile band.
plot_marginal_curves <- function(curve_df, title_in = "", file_name = "fg_curve_unspecified")
{
  plot_df <- curve_df %>% mutate(clone = paste("Clone", clone))
  
  p_mortality_curve <- ggplot(plot_df, aes(x = time, color = clone, fill = clone)) +
    geom_ribbon(aes(ymin = boot_p2_5, ymax = boot_p97_5), alpha = 0.2, colour = NA) +
    geom_line(aes(y = point_estimate), linewidth = 1) +
    scale_y_continuous(labels = scales::percent) +
    labs(x = "Days since IMV", y = "Predicted Cumulative Incidence",
         color = "Clone", fill = "Clone",
         title = title_in) +
    theme_minimal()
  
  ggsave(file.path(output_folder, "final", "graphs",file_name),
         plot = p_mortality_curve, width = 8, height = 5)
}
# =============================================================================
# 12.  FULL PIPELINE
# Run full pipeline on a data set (or subset)
# =============================================================================

run_pipeline <- function(pipe_in_df, label_in) {
  
  #Create and analyze weights for primary data
  print(paste0(label_in,": Creating Weights"))
  prime_df <- clone_and_weight(pipe_in_df, log_summary = TRUE)
  
  cloned_weighted_path <- file.path(output_folder, "intermediate",
                                    make_filename("block_df_5_clone_weighted",label_in,
                                                  ext="parquet"))
  write_parquet(prime_df, cloned_weighted_path)
  
  #Note weights_E and weights_N get saved globally by the function above
  print(paste0(label_in,": Analyzing Weights"))
  analyze_ipcw(prime_df, weights_E, weights_N, label_in)
  
  #Run the four outcome types on the primary data: (simple|MV) x (original|trimmed).
  #Save the regression results for each, and the curves from the MV fits.
  print(paste0(label_in,": Primary Data Outcome Models"))
  prime_rows   <- data.frame() #Point estimates, kept as iteration 0
  prime_curves <- list()
  for (trim in c(FALSE, TRUE)) {
    trim_text <- if (trim) "trimmed" else "original"
    for (type_reg in c("simple", "MV")) {
      outcome_now <- model_outcomes(prime_df, 0, type_reg = type_reg,
                                    trimmed_weights = trim)
      prime_rows  <- bind_rows(prime_rows, outcome_now)
      sumarize_regressions(outcome_now,
                           make_filename("regression_results", label_in,
                                         trim_status = trim_text,
                                         model_type = type_reg,
                                         ext = "xlsx"))
    }
    prime_curves <- c(prime_curves, compute_curves(prime_df, trim))
  }
  
  #Run the bootstrapping and save results
  print(paste0(label_in,": Running Bootstrapping for ",resample_N," re-samples."))
  boots_results <- bootstrap_all(pipe_in_df)
  
  print(paste0(label_in,": Bootstrap failures = ",boots_results$regression_failure_count))
  n_blocks <- length(unique(prime_df$encounter_block)) #Encounter blocks, not clones
  all_rows <- bind_rows(prime_rows, boots_results$outcome_df)
  save_boots_excel(all_rows, label_in, n_blocks)
  
  #Files for pooling across sites
  save_pooling_estimates(all_rows, label_in, n_blocks,
                         boots_results$regression_failure_count)
  save_event_counts(prime_df, label_in)
  run_info_analyses[[label_in]] <<- list(
    n_encounter_blocks   = n_blocks,
    n_bootstrap_ok       = resample_N - boots_results$regression_failure_count,
    n_bootstrap_failures = boots_results$regression_failure_count)
  
  #Plot every curve (FG predicted and AJ weighted) with its bootstrapped CI,
  #and save the plotted numbers (point estimate + bootstrap summary per time
  #point) in one CSV so the curves can be pooled across sites.
  print(paste0(label_in,": Plotting FG and AJ Curves"))
  curve_data <- list()
  for (trim_text in c("original", "trimmed")) {
    for (nm in names(curve_specs)) {
      spec <- curve_specs[[nm]]
      key  <- paste0("curve_", nm, "_", trim_text)
      curve_df <- summarize_curve(prime_curves[[key]], boots_results[[key]], curve_grid(spec))
      plot_marginal_curves(curve_df,
                           title_in = sprintf(spec$title, trim_text),
                           file_name = make_filename(spec$file, label_in,
                                                     trim_status = trim_text,
                                                     model_type = spec$model_type,
                                                     ext = "png"))
      curve_data[[key]] <- curve_df %>%
        mutate(site = site_name, label = label_in, curve = nm, weights = trim_text,
               model_type = spec$model_type, n_encounter_blocks = n_blocks,
               .before = 1)
    }
  }
  write_final_and_pooling(bind_rows(curve_data),
                          make_filename("curve_data", label_in, ext = "csv"))
  
  print(paste0(label_in,": DONE"))
}

# =============================================================================
# 13.  PRIMARY AND SENSITIVITY ANALYSES
# Each uses its own label so the primary ("ALL") output files are not overwritten.
# Complete cases only, using the flags from 4_table_one.R.
# =============================================================================

print_kept <- function(df_in, text) {
  print(paste0(text, ": kept ", length(unique(df_in$encounter_block)), " of ",
               length(unique(bin_df$encounter_block)), " encounter blocks."))
}

bin_cc <- bin_df %>% filter(complete_case)
print_kept(bin_cc, "Complete cases")
run_pipeline(bin_cc, "ALL")

if (run_sensitivity) {
  #---- Worst values as the time-varying covariates
  #The weighting models read tv_vars / all_covars globally, so swap them for
  #this run and restore them afterwards.
  bin_worst <- bin_df %>% filter(complete_case_worst)
  print_kept(bin_worst, "Complete cases (worst values)")
  tv_vars_primary <- tv_vars
  tv_vars    <- tv_vars_worst
  all_covars <- c(base_vars, tv_vars)
  run_pipeline(bin_worst, "worst_values")
  tv_vars    <- tv_vars_primary
  all_covars <- c(base_vars, tv_vars)
  
  #---- First admission per patient only
  bin_first <- bin_cc %>% filter(admission_index == 1)
  print_kept(bin_first, "Complete cases, first admission only")
  run_pipeline(bin_first, "first_admission")
}

save_run_info()

# =============================================================================
# END
# =============================================================================
image_file_path <- file.path(output_folder, "intermediate",
                             "05_cww_image.RData")
save.image(file=image_file_path)
sink(type = "message")
sink()
close(sink_log)