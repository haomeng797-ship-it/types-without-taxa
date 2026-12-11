# Stored results

The outputs of the scripts in `R/`, as they were when the manuscript was written. Each file is an R object;
read it with `readRDS()`. `R/37_collect_results.R` assembled this folder from the scripts' output directory.

Raw data are not included. The files hold counts of clusters, fit statistics, and summaries; the three public
datasets are obtained as described in `data/SOURCES.md`.

| File | Written by | Contents |
|---|---|---|
| `real_grid_matched.rds`, `real_grid_all.rds` | `02_real_grid.R` | number of components selected under each of the fourteen covariance models, held-out data |
| `nulldist_all.rds`, `nullmedian_*.rds`, `neo120_domain_*.rds` | `03_copula_null.R`, `12_null_extend.R` | the same counts in the twins |
| `ccfi_*.rds` | `04_ccfi.R`, `05_ccfi_extract.R` | taxometric curves and the comparison curve fit index for each trait |
| `criteria23.rds` | `06_criteria.R` | confident-assignment and first-split shares of the preregistered rule |
| `pc_d*.rds`, `pcd_r*.rds` | `08_positive_control.R` | constructed data with known groups (Figure 2) |
| `icl_grid.rds`, `icl_calibration.rds` | `09_icl_grid.R`, `19_icl_calibration.R` | counts selected by ICL |
| `baselines.rds` | `11_baselines.R` | the gap statistic and other published references on the constructed data of `08_positive_control.R` |
| `n_sensitivity.rds`, `n_verdict_sweep.rds` | `13_n_sensitivity.R`, `23_n_verdict_sweep.R` | the comparison at several sample sizes |
| `fpr_calibration.rds`, `fpr_recal_*.rds` | `14_fpr_calibration.R`, `14b_fpr_skew.R`, `22_fpr_recalibration.R` | false alarms on data without groups |
| `agnostic_engines.rds`, `agnostic_kmeans_n8000.rds` | `15_agnostic_engines.R`, `15b_agnostic_kmeans_n8000.R` | other clustering procedures |
| `opchar_dim.rds` | `16_opchar_dim.R` | number of variables |
| `calib_tcopula.rds` | `17_calib_tcopula.R` | data with tail dependence from a t copula |
| `demo_*.rds` | `18_demo_four_types.R`, `18d_demo_gerlach_like.R`, `20_demo_skewed.R` | the simulated examples: four groups (Example 1), four overlapping groups shaped like published types, and skewed data without groups (Example 2) |
| `pilot_*.rds` | `18b_pilot_designs.R`, `18c_pilot_gerlach_like.R`, `21_pilot_ceiling.R` | pilot runs used to choose simulation settings |
| `rerun_R1.rds` | `24_revision_reruns.R` | overlapping groups and the rotated skew-normal construction, statistic of the worked example |
| `range20.rds` | `25_range_sensitivity.R` | worked example with a search range of one to twenty |
| `fpr_two_statistics_*.rds`, `fpr_pearson_*.rds`, `fpr_normal_scores_*.rds` | `26_fpr_two_statistics.R`, `28_fpr_generators.R`, `28b_fpr_dataset_with_time_limit.R` | false alarms for two statistics and two ways of generating the reference data |
| `data_starts.rds`, `twin_starts.rds`, `starts_summary*.rds` | `30_data_count_starts.R`, `31*.R`, `32_starts_summary.R` | worked example under other starting values |
| `full_start.rds`, `full_start_summary.rds` | `33_full_sample_start.R`, `34_full_start_summary.R` | worked example with every fit started from all cases |
| `calib_large_n.rds`, `calib_large_n_summary.rds` | `35_calibration_large_n.R` | false alarms at 8,000 cases |
| `overlap_full_start.rds`, `overlap_full_start_summary.rds` | `36_overlap_full_start.R` | overlapping groups with a full-sample start |

A file named after a folder (`range20.rds`, `twin_starts.rds`, and so on) is a named list with one element for
each file the script wrote, under the original file name.
