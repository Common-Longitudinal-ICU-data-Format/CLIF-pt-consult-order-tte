## =============================================================================
## 4_table_one.R
## ------------------------------------------------------------------
## Calculate Elixhouser
## Table 1 (mean / SD per stratum, so it can be pooled across sites)
## CIF graph and PT per time bin graph
## Data cleaning and complete-case flags for 5_ccw_survival.R
## Complete vs incomplete case table, time bin table, complete-case Table 1
## Every table is also written to output/final/pooling/ (see README) with a
## site column, ready to combine with the other sites.
## =============================================================================

# ---- Packages ----------------------------------------------------------------
library(this.path)
library(arrow)
library(dplyr)
library(comorbidity)
library(smd)
library(jsonlite)

# ---- Paths -------------------------------------------------------------------
work_dir      <- dirname(dirname(this.path()))
setwd(work_dir)
output_folder <- file.path(work_dir, "output")
block_file_path <- file.path(output_folder, "intermediate",
                             "block_df_3_end.parquet")
diag_file_path <- file.path(output_folder, "intermediate",
                             "diag_codes.parquet")
if (!interactive()) pdf(NULL) #Remove automatic plots

#Shared variable lists (base_vars, tv_vars, tv_vars_worst, out_vars, fac_vars...)
source(file.path(work_dir, "code", "ccw_variables.R"))

#Site name for the pooled outputs
site_name      <- fromJSON(file.path(work_dir, "config", "config.json"))$site_name
pooling_folder <- file.path(output_folder, "final", "pooling")
dir.create(pooling_folder, recursive = TRUE, showWarnings = FALSE)

#Write a summary table to output/final/ and output/final/pooling/, with the
#site name as the first column.
write_table <- function(df, file_name) {
  df <- cbind(site = site_name, df)
  for (folder in c(file.path(output_folder, "final"), pooling_folder)) {
    write.csv(df, file.path(folder, file_name), row.names = FALSE)
  }
}

#----- LOGGING -----------------------------------------------------------------
sink_log <- file(file.path(output_folder,"logs", "04_table_one_log.txt"), open="wt")
sink(sink_log, split=TRUE)
sink(sink_log, type = "message")

sessionInfo()
message("getwd()      : ", getwd())
message("work_dir      : ", work_dir)
message(".libPaths()  :\n  ", paste(.libPaths(), collapse = "\n  "))

## ------------------------------------------------------------------
## 1. Read in the data
## ------------------------------------------------------------------

block_df <- read_parquet(block_file_path)          # one row per encounter_block
diag_df  <- read_parquet(diag_file_path)       # long format, one row per diagnosis code

## Sanity check what's in diagnosis_code_format -- this needs to map
## cleanly onto "9" (ICD-9-CM) vs "10" (ICD-10) for the comorbidity package
diag_df %>% count(diagnosis_code_format)


## ------------------------------------------------------------------
## 2. Clean codes
## ------------------------------------------------------------------
## The comorbidity package requires codes in upper case with NO
## punctuation (no decimal points), e.g. "E1140" not "E11.40".

diag_df <- diag_df %>%
  mutate(
    diagnosis_code_clean = toupper(gsub("[[:punct:][:space:]]", "", diagnosis_code))
  )

## Normalize the format flag -- EDIT this to match your actual values,
## e.g. if diagnosis_code_format is "ICD9"/"ICD10", "9"/"10", 9/10, etc.
diag_df <- diag_df %>%
  mutate(
    icd_version = case_when(
      grepl("ICD10CM", as.character(diagnosis_code_format)) ~ "10",
      grepl("ICD9CM",  as.character(diagnosis_code_format))  ~ "9",
      TRUE ~ NA_character_
    )
  )

if (any(is.na(diag_df$icd_version))) {
  warning(sprintf(
    "%d rows had an unrecognized diagnosis_code_format and were dropped -- check the case_when() mapping above.",
    sum(is.na(diag_df$icd_version))
  ))
}

## ------------------------------------------------------------------
## 3. Run comorbidity() separately for ICD-9 and ICD-10 subsets,
##    since the map argument is version-specific
## ------------------------------------------------------------------

diag9  <- diag_df %>% filter(icd_version == "9")
diag10 <- diag_df %>% filter(icd_version == "10")

elix9 <- if (nrow(diag9) > 0) {
  out <- comorbidity(
    x    = diag9,
    id   = "encounter_block",
    code = "diagnosis_code_clean",
    map  = "elixhauser_icd9_quan",
    assign0 = TRUE
  )
  # comorbidity() returns a data.frame with an extra "comorbidity" S3 class
  # (used internally for label-aware printing). That class has its own
  # `[.comorbidity` method which breaks dplyr's group_by()/across() column
  # resolution downstream -- strip it back to a plain data.frame/tibble.
  class(out) <- "data.frame"
  tibble::as_tibble(out)
} else NULL

elix10 <- if (nrow(diag10) > 0) {
  out <- comorbidity(
    x    = diag10,
    id   = "encounter_block",
    code = "diagnosis_code_clean",
    map  = "elixhauser_icd10_quan",
    assign0 = TRUE
  )
  class(out) <- "data.frame"
  tibble::as_tibble(out)
} else NULL

## Combine (both have the same 31 comorbidity flag columns + id)
elix_flags <- bind_rows(elix9, elix10)

## If a single encounter_block had both ICD-9 and ICD-10 coded diagnoses
## (e.g. spanning a coding transition), collapse to one row per block
## by taking the max of each flag (i.e. "present in either coding system")
elix_flags <- elix_flags %>%
  group_by(encounter_block) %>%
  summarise(across(everything(), ~ as.integer(any(. == 1))), .groups = "drop")

## ------------------------------------------------------------------
## 4. Score it
## ------------------------------------------------------------------
## weights = "vw"     -> van Walraven (2009) point system (most common single-number index)
## score() requires the "comorbidity" S3 class + a "map" attribute to know
## which weighting family applies.

elix_flags_for_scoring <- elix_flags
class(elix_flags_for_scoring) <- c("comorbidity", class(elix_flags_for_scoring))
attr(elix_flags_for_scoring, "map") <- "elixhauser_icd10_quan"

vw_score <- score(elix_flags_for_scoring, weights = "vw", assign0 = TRUE)

## Keep only encounter_block + a single summary score column -- not the
## 30 individual comorbidity flag columns
elix_score <- elix_flags %>%
  transmute(
    encounter_block,
    elixhauser = vw_score
  )

## ------------------------------------------------------------------
## 5. Join back onto block_df
## ------------------------------------------------------------------

block_df_scored <- block_df %>%
  left_join(elix_score, by = "encounter_block")

## Encounters with no diagnosis rows at all will have NA for elixhauser --
## they get assigned 0.
block_df_scored <- block_df_scored %>%
  mutate(elixhauser = tidyr::replace_na(elixhauser, 0))

## ------------------------------------------------------------------
## 6. Write out
## ------------------------------------------------------------------
out_file_path <- file.path(output_folder, "intermediate",
                             "block_df_4_end.parquet")
write_parquet(block_df_scored, out_file_path)

## ------------------------------------------------------------------
## 7. Organize Columns and Summarize
## ------------------------------------------------------------------
## Ported from 3_calculations.ipynb ("Organize Columns and Summarize"
## onward). Continues from block_df_scored (block_df + elixhauser score).

## ---- Column order / labels from config -------------------------------------
column_def_path <- file.path(work_dir, "config", "column_def.csv")
column_order    <- read.csv(column_def_path, stringsAsFactors = FALSE)
my_cols         <- column_order$name
rownames(column_order) <- column_order$name   # lookup by column name

block_df_final <- block_df_scored[, my_cols]
my_cols <- my_cols[!(my_cols %in% c("patient_id", "admission_index"))] #Remove patient id and adimission index since it will not be analyzed below.

final_path <- file.path(output_folder, "intermediate", "block_df_final.parquet")
write_parquet(block_df_final, final_path)

## ---- Safe SMD helper ---------------------------------------------------------
safe_smd <- function(x, g) {
  ok <- !is.na(x) & !is.na(g)
  # Need at least 2 distinct values and both groups present
  if (sum(ok) == 0 || length(unique(x[ok])) < 2 || length(unique(g[ok])) < 2) {
    return(NA_real_)
  }
  tryCatch(
    smd(x[ok], g[ok])$estimate[1],
    error = function(e) NA_real_
  )
}

## ---- Summary table helper ----------------------------------------------------
## One row per numeric / logical variable and one row per level of a
## categorical variable. For every stratum (prefix) the columns are:
##   <stratum>_n       non-missing values
##   <stratum>_count   rows equal to 1 (categorical levels and binaries only)
##   <stratum>_mean    mean (the proportion for logical and categorical levels)
##   <stratum>_sd      standard deviation (of the 0/1 indicator for proportions)
##   <stratum>_missing missing values
## plus the SMD between the two groups and the overall missing %. Means, SDs
## and counts in separate columns can be pooled across sites.
##
## df       : data, one row per encounter block (or per time bin, see block_id)
## vars     : columns to summarize
## group    : group of each row (e.g. "early_PT" / "no_early_PT"), NA = overall only
## groups   : the two group values, also used as column prefixes
## labels   : named vector of descriptions (variable name used when missing)
## block_id : for time-varying variables (one row per time bin) give the
##            encounter block of each row. n / mean / sd then use all time bin
##            rows, but missing counts encounter blocks with at least one
##            missing time bin, and missing_pct is that / all encounter blocks.
make_summary_table <- function(df, vars, group, groups, labels = NULL, block_id = NULL) {
  in_stratum <- c(list(overall = rep(TRUE, nrow(df))),
                  setNames(lapply(groups, function(k) !is.na(group) & group == k), groups))
  
  rows <- lapply(vars, function(v) {
    x <- df[[v]]
    if (is.character(x)) x[x == ""] <- NA
    
    #Indicator per level for categorical variables, values otherwise
    if (is.character(x) || is.factor(x)) {
      lv   <- if (is.factor(x)) levels(x) else sort(unique(x[!is.na(x)]))
      vals <- lapply(setNames(lv, lv), function(l) as.numeric(x == l))
      type <- "categorical"
    } else if (is.logical(x)) {
      vals <- list("TRUE" = as.numeric(x))
      type <- "binary"
    } else {
      vals <- list(as.numeric(x))
      type <- "continuous"
    }
    
    out <- data.frame(variable    = v,
                      description = if (!is.null(labels) && !is.na(labels[v])) labels[[v]] else v,
                      level       = if (type == "continuous") NA_character_ else names(vals),
                      type        = type,
                      stringsAsFactors = FALSE)
    for (s in names(in_stratum)) {
      m <- in_stratum[[s]]
      out[[paste0(s, "_n")]]    <- vapply(vals, function(y) sum(!is.na(y[m])), numeric(1))
      out[[paste0(s, "_count")]] <- if (type == "continuous") NA_real_ else
        vapply(vals, function(y) sum(y[m] == 1, na.rm = TRUE), numeric(1))
      out[[paste0(s, "_mean")]] <- vapply(vals, function(y) if (any(!is.na(y[m]))) mean(y[m], na.rm = TRUE) else NA_real_, numeric(1))
      out[[paste0(s, "_sd")]]   <- vapply(vals, function(y) if (sum(!is.na(y[m])) > 1) sd(y[m], na.rm = TRUE) else NA_real_, numeric(1))
      out[[paste0(s, "_missing")]] <- if (is.null(block_id)) {
        sum(is.na(x[m]))
      } else {
        length(unique(block_id[m & is.na(x)]))
      }
    }
    out$smd <- safe_smd(x, group)
    n_all   <- if (is.null(block_id)) nrow(df) else length(unique(block_id))
    out$missing_pct <- 100 * out$overall_missing / n_all
    out
  })
  do.call(rbind, rows)
}

## N per stratum (first row of each table)
make_n_row <- function(group, groups, unit = "encounter_block") {
  out <- data.frame(variable = "N", description = paste0("Number of ", unit, "s"),
                    level = NA_character_, type = "count", stringsAsFactors = FALSE)
  for (s in c("overall", groups)) {
    n <- if (s == "overall") length(group) else sum(!is.na(group) & group == s)
    out[[paste0(s, "_n")]] <- n
  }
  out
}

## Table 1: all columns from column_def.csv, by early PT
make_table1 <- function(df) {
  group  <- ifelse(df[[early_col]], "early_PT", "no_early_PT")
  groups <- c("early_PT", "no_early_PT")
  labels <- setNames(column_order$description, column_order$name)
  bind_rows(make_n_row(group, groups),
            make_summary_table(df, setdiff(my_cols, "encounter_block"), group, groups, labels))
}

## ---- Build table1.csv --------------------------------------------------------
early_col <- "pt_post48_IMV"
write_table(make_table1(block_df_final), "table1.csv")

## ------------------------------------------------------------------
## 8. CIF Graph
## ------------------------------------------------------------------

graphs_folder <- file.path(output_folder, "final", "graphs")
dir.create(graphs_folder, recursive = TRUE, showWarnings = FALSE)

yellow_list <- sort(block_df_final$yellow_time_eligibility_2h[!is.na(block_df_final$yellow_time_eligibility_2h)])
pt_list     <- sort(block_df_final$Time_first_PT[!is.na(block_df_final$Time_first_PT)])

cif_path <- file.path(graphs_folder, "CIF_Yellow_v_PT.png")
png(cif_path, width = 8, height = 6, units = "in", res = 150)
plot(yellow_list, seq_len(length(yellow_list)) - 1, type = "s", col = "orange",
     xlim = c(0, 72), ylim = c(0, max(length(yellow_list), length(pt_list)) - 1),
     xlab = "Hours from IMV Initiation", ylab = "Encounters",
     main = "Physioliogic Readiness versus PT Consult Order CIF")
lines(pt_list, seq_len(length(pt_list)) - 1, type = "s", col = "blue")
legend("bottomright", legend = c("Physiologic readiness (yellow)", "PT consult order"),
       col = c("orange", "blue"), lty = 1, bty = "n")
dev.off()

## ------------------------------------------------------------------
## 9. Time Bin Summary Graphs
## ------------------------------------------------------------------
## The closed time-bin data set was written out of 3_calculations.ipynb

time_bin_path <- file.path(output_folder, "intermediate", "time_bin_3_end.parquet")
time_bin_df   <- read_parquet(time_bin_path, stringsAsFactors = FALSE)

pt_time_bin_df <- time_bin_df %>%
  group_by(bin_start) %>%
  summarise(pt_order = sum(pt_order, na.rm = TRUE), .groups = "drop") %>%
  arrange(bin_start)

time_bin_graph_path <- file.path(graphs_folder, "Time_bin_PT.png")
png(time_bin_graph_path, width = 8, height = 6, units = "in", res = 150)
barplot(height = pt_time_bin_df$pt_order, names.arg = pt_time_bin_df$bin_start,
        col = "blue", xlab = "Hours from IMV Initiation", ylab = "Encounters",
        main = "Early PT Consult Order Prevalence Over Time")
dev.off()

## ------------------------------------------------------------------
## 10. Merging for CCW
## ------------------------------------------------------------------
## Create a merged block_df_final and time_bin_df to be used for stats.

mask_cols <- (column_order$name == "encounter_block") |
  (column_order$covariate %in% 1) |
  (column_order$outcome %in% 1) |
  !is.na(column_order$other)
stats_cols <- column_order[mask_cols, ]

stats_df <- block_df_final[, stats_cols$name]
stats_df <- inner_join(stats_df, time_bin_df, by = "encounter_block")

message(sprintf("Stats data set contains %d encounter_blocks.",
                 n_distinct(block_df_final$encounter_block)))
message(sprintf("Stats data set contains %d encounter_blocks.",
                 n_distinct(stats_df$encounter_block)))

## ------------------------------------------------------------------
## 11. Data Cleaning (used by 5_ccw_survival.R)
## ------------------------------------------------------------------

## ---- Factorise -------------------------------
stats_df[fac_vars] <- lapply(stats_df[fac_vars], function(x) {
  x[x == ""] <- NA
  factor(x)
})

## ---- Discharge destination (outcome) ---------
print(table(stats_df$discharge_category, useNA = "ifany"))
stats_df$discharge_category <- factor(stats_df$discharge_category, levels = dc_levels)

## ---- Binaries --------------------------------
to_binary <- function(x) {
  if (is.logical(x)) {
    as.integer(x)
  } else if (is.numeric(x)) {
    x
  } else {
    x_chr <- trimws(as.character(x))
    x_chr[x_chr == ""] <- NA
    lookup <- c(
      "1" = 1, "0" = 0,
      "TRUE" = 1, "FALSE" = 0,
      "True" = 1, "False" = 0,
      "true" = 1, "false" = 0,
      "T" = 1, "F" = 0,
      "Y" = 1, "N" = 0,
      "YES" = 1, "NO" = 0,
      "Yes" = 1, "No" = 0
    )
    unname(lookup[x_chr])
  }
}
for (col in binary_vars) {
  stats_df[[col]] <- to_binary(stats_df[[col]])
}

## ---- Integers -------------------------------
stats_df$vent_free_days <- as.integer(stats_df$vent_free_days)
stats_df$icu_los_days   <- as.integer(stats_df$icu_los_days)

## ------------------------------------------------------------------
## 12. Complete-Case Flags
## ------------------------------------------------------------------
## An encounter block is a complete case when no time bin is missing any of
## the covariates used in the CCW weighting models. The worst values
## sensitivity analysis uses different time-varying covariates, so it has its
## own flag.

complete_block_flag <- function(vars) {
  bad_blocks <- unique(stats_df$encounter_block[!complete.cases(stats_df[, vars, drop = FALSE])])
  !(stats_df$encounter_block %in% bad_blocks)
}
stats_df$complete_case       <- complete_block_flag(c(base_vars, tv_vars))
stats_df$complete_case_worst <- complete_block_flag(c(base_vars, tv_vars_worst))

message(sprintf("Complete cases: %d of %d encounter blocks (worst values: %d).",
                n_distinct(stats_df$encounter_block[stats_df$complete_case]),
                n_distinct(stats_df$encounter_block),
                n_distinct(stats_df$encounter_block[stats_df$complete_case_worst])))

stats_out_path <- file.path(output_folder, "intermediate", "block_and_time_bins_for_stats.parquet")
write_parquet(stats_df, stats_out_path)

## ------------------------------------------------------------------
## 13. Complete vs Incomplete Case Table
## ------------------------------------------------------------------
## Fixed covariates and outcomes are summarized per encounter block. The
## time-varying covariates are summarized over all time bin rows, and their
## missingness is the share of encounter blocks with at least one missing bin.

cc_labels <- setNames(column_order$description, column_order$name)
cc_groups <- c("complete", "incomplete")
tv_all    <- unique(c(tv_vars, tv_vars_worst))

block_level <- stats_df[!duplicated(stats_df$encounter_block), ]
block_group <- ifelse(block_level$complete_case, "complete", "incomplete")
bin_group   <- ifelse(stats_df$complete_case, "complete", "incomplete")

cc_table <- bind_rows(
  make_n_row(block_group, cc_groups),
  make_summary_table(block_level, c(base_vars, out_vars), block_group, cc_groups, cc_labels) %>%
    mutate(unit = "encounter_block"),
  make_summary_table(stats_df, tv_all, bin_group, cc_groups, cc_labels,
                     block_id = stats_df$encounter_block) %>%
    mutate(unit = "time_bin")
)
write_table(cc_table, "table_complete_vs_incomplete.csv")

## ------------------------------------------------------------------
## 14. Time-Varying Covariates per Time Bin
## ------------------------------------------------------------------
## All encounter blocks. n_blocks is the number of encounter blocks with that
## time bin (bins after death are removed in 3_calculations).

time_bin_table <- bind_rows(lapply(tv_all, function(v) {
  stats_df %>%
    group_by(time_bin, bin_start) %>%
    summarise(variable    = v,
              n_blocks    = n_distinct(encounter_block),
              n           = sum(!is.na(.data[[v]])),
              mean        = if (any(!is.na(.data[[v]]))) mean(.data[[v]], na.rm = TRUE) else NA_real_,
              sd          = sd(.data[[v]], na.rm = TRUE),
              missing     = sum(is.na(.data[[v]])),
              missing_pct = 100 * missing / n_blocks,
              .groups = "drop")
})) %>%
  arrange(variable, bin_start) %>%
  relocate(variable)
write_table(time_bin_table, "table_time_bins.csv")

## ------------------------------------------------------------------
## 15. Table 1 of Complete Cases Only
## ------------------------------------------------------------------

cc_blocks <- unique(stats_df$encounter_block[stats_df$complete_case])
write_table(make_table1(block_df_final[block_df_final$encounter_block %in% cc_blocks, ]),
            "table1_complete_cases.csv")

## ------------------------------------------------------------------
## END
## ------------------------------------------------------------------
sink()