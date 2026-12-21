# Canonical, non-duplicated, typed Parquet input paths.
source_stems <- function() c(
  "final_model_calibration_inputs","pwt_growth_endpoints_2009_2023",
  "asut_input_share_summary","country_calibration_targets",
  "revised_price_process_targets","selected_consumption_observations",
  "disjoint_price_indices","conventional_priors","likelihood_preflight",
  "domestic_food_price_passthrough_panel","annual_commodity_real_prices",
  "external_balance_secondary_income_diagnostic","wdi_country_year",
  "wdi_indicator_manifest"
)

reference_stems <- function() c(
  "final_country_parameters","country_steady_state","sectoral_steady_state",
  "steady_state_residuals","target_comparison",
  "growth_calibration_comparison","external_balance_comparison",
  "estimation_sample","estimation_specifications",
  "p_cross","f_cross","pred_cross","obs_cross","fe_cross","ir_cross",
  "country_summ","country_fit","country_pred","country_data","country_fe",
  "country_ir","country_floorprob","country_import_dependence",
  "country_import_impact","country_parameter_diagnostics","country_sdg",
  "cross_country_ess_fraction","cross_country_import_dependence",
  "cross_country_mcse_fraction",
  "country_year_panel","wdi_indicator_manifest",
  "historical_foreign_only_paths","historical_price_quantity_comparison",
  "country_characteristics","country_model_data","cross_country_summary",
  "correlations_and_leave_one_out","common_support_diagnostics",
  "price_exposure_decomposition","impact_budget_decomposition",
  "consolidated_country_profiles","consolidated_cross_country_summary",
  "mechanism_cross_country_summary"
)

source_paths <- function(stems) {
  stopifnot(length(stems)>0L,all(stems %in% source_stems()),!anyDuplicated(stems))
  setNames(file.path("data","source",paste0(stems,".parquet")),stems)
}

reference_paths <- function(stems) {
  stopifnot(length(stems)>0L,all(stems %in% reference_stems()),!anyDuplicated(stems))
  setNames(file.path("data","reference",paste0(stems,".parquet")),stems)
}

required_parquet_files <- function(paths) {
  missing_paths <- paths[!file.exists(paths)]
  if (length(missing_paths)) {
    stop("Missing Parquet inputs. Obtain the public deposited files (git pull; for the author, scripts/publish-frozen-results.ps1):\n",
         paste(missing_paths,collapse="\n"))
  }
  stopifnot(all(endsWith(paths,".parquet")),all(file.info(paths)$size>0))
  unname(paths)
}

ordered_paths <- function(files,stems) {
  wanted <- paste0(stems,".parquet")
  index <- match(wanted,basename(files))
  stopifnot(!anyNA(index),!anyDuplicated(basename(files)))
  setNames(unname(files[index]),stems)
}
