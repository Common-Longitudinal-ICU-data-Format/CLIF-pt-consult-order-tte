# =============================================================================
# ccw_variables.R
# Variable lists shared by 4_table_one.R (cleaning, complete-case flags,
# summary tables) and 5_ccw_survival.R (CCW models). Edit them here only, so
# both steps always use the same definitions.
# =============================================================================

# Fixed (baseline) covariates
base_vars <- c("age", "sex_category", "race_category", "ethnicity_category",
               "weight_kg", "language_category","elixhauser","ICU_type")

# Time-varying covariates measured at each time_bin
tv_vars <- c("heart_rate_mean", "map_mean", "fio2_set_mean", "peep_set_mean",
             "ne_calc_mean", "paralytics_flag")

# Time-varying covariates for the worst values sensitivity analysis
tv_vars_worst <- c("heart_rate_max", "map_min", "fio2_set_max", "peep_set_max",
                   "ne_calc_max", "paralytics_flag")

# Outcome Variables
out_vars <- c("vent_free_days","icu_los_days","is_dead_hosp","is_dead_30",
              "is_dead_365","imv_to_discharge_days", "icu_los_first_days",
              "is_dead_icu", "discharge_category")

# ---- Data cleaning (applied at the end of 4_table_one.R) ---------------------
# Categorical covariates converted to factors
fac_vars <- c("sex_category", "race_category", "ethnicity_category",
              "language_category", "ICU_type")

# Discharge destination, clustered in 3_calculations.
# First level (Home) is the multinomial reference.
dc_levels <- c("Home", "Rehabilitation", "Hospice/Expired", "Other")
dc_keys   <- c("home", "rehab", "hospice_expired", "other") #Column names in outcome tables

# Converted to 0/1 integers
binary_vars <- c("pressor_flag", "paralytics_flag",
                 "is_dead", "is_dead_hosp", "is_dead_2", "is_dead_30", "is_dead_365",
                 "pt_order", "pt_now","is_dead_icu","pt_post48_IMV")
