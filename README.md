# Early PT Consult Order Target Trial Emulation Project

## CLIF VERSION
2.1.0


## Objective

- Determine the effect of early PT consults on ICU outcomes for mechanically ventilated adults. Early is defined as within 48 hours of invasive mechanical ventilation or ICU admission (if transferred already intubated).  
- Created using [MIMIC IV Database](https://physionet.org/content/mimiciv/3.1/) converted to [CLIF Format](https://github.com/Common-Longitudinal-ICU-data-Format/CLIF-MIMIC)
- With early mobilization critaria algorithm taken from [Eligibility for Mobilization Algorithm](https://github.com/Common-Longitudinal-ICU-data-Format/CLIF-eligibility-for-mobilization/tree/main)

## Required CLIF tables and fields

1. **patient**: `patient_id`, `race_category`, `ethnicity_category`, `sex_category`, `death_dttm`
2. **hospitalization**: `patient_id`, `hospitalization_id`, `admission_dttm`, `discharge_dttm`,`admission_category`,`discharge_category`, `age_at_admission`
3. **adt**:`hospitalization_id`, `in_dttm`, `out_dttm`, `location_category`, `location_type`
4. **vitals**: `hospitalization_id`, `recorded_dttm`, `vital_category`, `vital_value`
   - `vital_category` = 'heart_rate', 'resp_rate', 'sbp', 'dbp', 'map', 'spo2', 'weight_kg'
5. **labs**: `hospitalization_id`, `lab_result_dttm`, `lab_order_dttm`, `lab_category`, `lab_value`, `lab_value_numeric`
   - `lab_category` = 'lactate', 'creatinine', 'bilirubin_total', 'po2_arterial', 'platelet_count'
6. **medication_admin_continuous**: `hospitalization_id`, `admin_dttm`, `med_name`, `med_category`, `med_dose`, `med_dose_unit`, `med_group`
   - `med_category` = 'norepinephrine', 'epinephrine', 'phenylephrine', 'vasopressin','dopamine', 'angiotensin', 'nicardipine', 'nitroprusside','clevidipine','cisatracurium','vecuronium','rocuronium','metaraminol','dobutamine'
7. **respiratory_support**: `hospitalization_id`, `recorded_dttm`, `device_category`, `mode_category`, `tracheostomy`, `fio2_set`, `lpm_set`, `resp_rate_set`, `peep_set`, `resp_rate_obs`
8. **patient_assessments**: `hospitalization_id`, `recorded_dttm`, `assessment_category`, `numerical_value`, `categorical_value`
   - `assessment_category` = 'braden_mobility', 'RASS', 'cam_total', 'gcs_total',
10. **key_icu_orders**: `hospitalization_id`,'order_dttm', 'order_category'

## Cohort Identification

- Adults (age >= 18)
- On invasive mechanical ventiulation for at least 4 hours.
- Without a tracheostomy.
- Without a PT consult order in 24 hours prior to intubation.

## Detailed Instructions for running the project

### 1. Requirements
The project requires **Python 3.12** with `uv` installed and **R 4.5.3**. The Jupyter notebooks are converted to just Python so Jupyter itself is not required. Uses `UV` and `renv`, respectively, for dependencies.

### 2. Download This Repository

### 3. Update Config:

Follow the instructions in [`config/README.md`](config/README.md) to set your site name, the path to your CLIF tables, the file type, and the time zone.

### 4. Run Pipeline
Run the entire pipeline using the commands.
```
chmod +x run_pipeline.sh   # make it executable (one time only)
bash run_pipeline.sh
```
Run it with `bash` (not `source`): the script uses `set -euo pipefail`, so if you
`source` it, any failing step will exit your interactive shell/terminal.
These scripts install the required Python and R dependencies.

#### Bootstrap cores
The bootstrap in step 5 picks the number of cores itself, in this order:

1. `CCW_CORES`, if set, e.g. `CCW_CORES=8 bash run_just_r.sh`. Use it to
   leave cores free on a shared server.
2. The cores Slurm gives the job (`SLURM_CPUS_PER_TASK`). Request them in
   your sbatch script, for example:
   ```
   #SBATCH --cpus-per-task=16
   #SBATCH --mem=32G
   ```
3. Otherwise, all cores of the machine minus one.

The step 5 log shows the number used. Memory grows with the number of cores,
since each core runs its own copy of R: if the run runs out of memory, lower
`CCW_CORES` or raise `--mem`. Check a finished Slurm job with `seff <jobid>`.
Running on several cores uses forked processes, which are not available on
Windows, so there it always uses 1 core.

### Pipeline steps

| Step | Script | Language | Description |
|------|--------|----------|-------------|
| 1 | `1_cohort.py` | Python | File organization, Cohort identification, STROBE diagram |
| 2 | `2_data_gathering.py` | Python | Gathers and aggregates data from multiple CLIF tables, creates "time_bin" and "hourly" data sets. |
| 3 | `3_calculations.py` | Python | Mobilization analysis, outcomes definitions |
| 4 | `4_table_one.R` | R | Table 1, Graphs, data cleaning and complete-case flags for CCW, missingness tables |
| 5 | `5_ccw_survival.R` | R | Clone censor weight, outcomes models, bootstrapping (multi-core) |

`code/ccw_variables.R` holds the covariate and outcome lists used by steps 4 and 5.

## Output

Return the output saved to `output/final` and `output/logs`.

### Files for pooling across sites

`output/final/pooling/` holds only aggregated numbers (no patient-level data)
in long format, with a `site` column in every file, so the files from all
sites can be stacked into one table. `<label>` is `ALL`, `worst_values` or
`first_admission`.

| File | Contents |
|------|----------|
| `table1.csv`, `table1_complete_cases.csv`, `table_complete_vs_incomplete.csv`, `table_time_bins.csv` | n, count, mean, SD and missing per stratum (step 4) |
| `<label>_estimates.csv` | Every estimate (predicted values, differences, RRs, sHRs) by model type and weights: point estimate, bootstrap mean / median / SD / 2.5 and 97.5 percentiles. Ratios also have `log_point_estimate` and `boot_sd_log` for meta-analysis on the log scale. |
| `<label>_bootstrap_replicates.parquet` | Every bootstrap replicate (iteration 0 = point estimate), so other statistics can be computed later without rerunning the site |
| `<label>_curve_data.csv` | CIF curves: point estimate and bootstrap summary per time point and clone |
| `<label>_event_counts.csv` | Per clone, unweighted and weighted: number of clones, deaths, discharges, censored, person-days, discharge destinations |
| `<label>_ipcw_weight_summary.csv` | Weight distribution and effective sample size |
| `<label>_balance.csv` | Covariate SMDs before and after weighting |
| `run_info.json` | Site, run date, git commit, bootstrap settings, covariates, N per analysis, R and package versions |

## Authors

*Giulio C. Rottaro Castejon*

*Qilei Sheng*

*Jinping Liang*

*Haidong Lu*

*Fan Li*

*Snigdha Jain*

Yale University