# Run from the public replication repository root, with the author's
# locally checked-out, frozen research repository supplied as an argument.
# Original external CSV files are READ-ONLY. All NEW tables are Parquet.
import_local_snapshots <- function(original_repository) {
  stopifnot(length(original_repository)==1L,dir.exists(original_repository))
  required_scripts <- c("R/replication_inputs.R","R/production_parquet.R",
                        "R/exhibit_replication.R")
  stopifnot(all(file.exists(required_scripts)))
  source("R/replication_inputs.R",local=TRUE)
  source("R/production_parquet.R",local=TRUE)
  source("R/exhibit_replication.R",local=TRUE)

  local_root <- normalizePath(original_repository,winslash="/",mustWork=TRUE)
  origin_sources <- c(
    final_model_calibration_inputs="data/manual/final_model_calibration_inputs.csv",
    pwt_growth_endpoints_2009_2023="data/manual/pwt_growth_endpoints_2009_2023.csv",
    asut_input_share_summary="data/manual/asut_input_share_summary.csv",
    country_calibration_targets="data/derived/calibration_redesign/country_calibration_targets.csv",
    revised_price_process_targets="data/derived/calibration_redesign/revised_price_process_targets.csv",
    selected_consumption_observations="output/measurement_audit/selected_consumption_observations.csv",
    disjoint_price_indices="data/derived/calibration_redesign/disjoint_price_indices.csv",
    conventional_priors="data/manual/conventional_priors.csv",
    likelihood_preflight="output/redesign/final_model/likelihood_preflight.csv",
    domestic_food_price_passthrough_panel="output/production_mh/domestic_food_price_passthrough_panel.csv",
    annual_commodity_real_prices="data/derived/food_price_index_redesign/annual_commodity_real_prices.csv",
    external_balance_secondary_income_diagnostic="data/derived/calibration_final/external_balance_secondary_income_diagnostic.csv",
    wdi_country_year="data/derived/economic_interpretation/country_year_panel.csv",
    wdi_indicator_manifest="data/derived/economic_interpretation/wdi_indicator_manifest.csv"
  )
  wdi_raw <- file.path(local_root,"data/raw/economic_interpretation/wdi_api",
                       c("wdi_country_year.csv","indicator_manifest.csv"))
  if (all(file.exists(wdi_raw))) {
    origin_sources[["wdi_country_year"]] <- "data/raw/economic_interpretation/wdi_api/wdi_country_year.csv"
    origin_sources[["wdi_indicator_manifest"]] <- "data/raw/economic_interpretation/wdi_api/indicator_manifest.csv"
  } else if (any(file.exists(wdi_raw))) {
    stop("Incomplete frozen WDI API snapshot; preserve both original files")
  }
  stopifnot(setequal(names(origin_sources),source_stems()))
  calibration_reference <- c(
    final_country_parameters="data/derived/calibration_final/final_country_parameters.csv",
    country_steady_state="output/redesign/calibration_final/country_steady_state.csv",
    sectoral_steady_state="output/redesign/calibration_final/sectoral_steady_state.csv",
    steady_state_residuals="output/redesign/calibration_final/steady_state_residuals.csv",
    target_comparison="output/redesign/calibration_final/target_comparison.csv",
    growth_calibration_comparison="data/derived/calibration_final/growth_calibration_comparison.csv",
    external_balance_comparison="data/derived/calibration_final/external_balance_comparison.csv",
    estimation_sample="output/redesign/structural_estimation_conventional/estimation_sample.csv",
    estimation_specifications="output/redesign/structural_estimation_conventional/estimation_specifications.csv"
  )
  exhibit_reference_names <- c("p_cross","f_cross","pred_cross","obs_cross",
    "fe_cross","ir_cross","country_summ","country_fit","country_pred",
    "country_data","country_fe","country_ir","country_floorprob",
    "country_import_dependence","country_import_impact",
    "country_parameter_diagnostics","country_sdg","cross_country_ess_fraction",
    "cross_country_import_dependence","cross_country_mcse_fraction")
  exhibit_reference <- setNames(file.path("reporting/food_price/tables",
                                         paste0(exhibit_reference_names,".csv")),
                                exhibit_reference_names)
  interpretation_reference_names <- c("country_year_panel","wdi_indicator_manifest",
    "historical_foreign_only_paths","historical_price_quantity_comparison",
    "country_characteristics","country_model_data","cross_country_summary",
    "correlations_and_leave_one_out","common_support_diagnostics",
    "price_exposure_decomposition","impact_budget_decomposition",
    "consolidated_country_profiles","consolidated_cross_country_summary",
    "mechanism_cross_country_summary")
  interpretation_reference <- setNames(file.path("data/derived/economic_interpretation",
                                                 paste0(interpretation_reference_names,".csv")),
                                       interpretation_reference_names)
  origin_references <- c(calibration_reference,exhibit_reference,interpretation_reference)
  stopifnot(setequal(names(origin_references),reference_stems()),
            !anyDuplicated(names(origin_references)))

  production_root <- file.path(local_root,"output/redesign/replication_parquet")
  frozen_summaries <- exhibit_production_inputs(
    file.path(production_root,"ForwardDiff","production"))
  production_audits <- file.path(production_root,
    c("migration-audit-full.parquet","verified-country-fe-full.parquet"))

  originals <- c(file.path(local_root,unname(origin_sources)),
                 file.path(local_root,unname(origin_references)),
                 frozen_summaries,production_audits)
  missing_files <- originals[!file.exists(originals)]
  if (length(missing_files)) {
    stop("Original frozen inputs are incomplete; nothing was imported:\n",
         paste(missing_files,collapse="\n"))
  }
  if (length(frozen_summaries)!=310L) stop("Expected 310 frozen production summaries")

  load_original_csv <- function(origin_path) {
    snapshot <- utils::read.csv(origin_path,check.names=FALSE,
      stringsAsFactors=FALSE,na.strings=c("","NA"),comment.char="",
      blank.lines.skip=FALSE,fill=FALSE)
    stopifnot(nrow(snapshot)>0L,!anyDuplicated(names(snapshot)))
    for (column_name in intersect(
      c("pass","package_full_sample","estimated"),names(snapshot))) {
      if (!is.logical(snapshot[[column_name]])) {
        raw_values <- tolower(as.character(snapshot[[column_name]]))
        stopifnot(!anyNA(raw_values),all(raw_values %in% c("true","false")))
        snapshot[[column_name]] <- raw_values=="true"
      }
    }
    snapshot
  }

  register <- function(kind,stem,original,destination,rows,columns) {
    data.frame(
      kind=kind,stem=stem,source_relative=substring(original,nchar(local_root)+2L),
      destination=destination,rows=as.integer(rows),columns=as.integer(columns),
      source_md5=unname(tools::md5sum(original)),
      parquet_md5=unname(tools::md5sum(destination)),
      stringsAsFactors=FALSE)
  }
  import_csv <- function(kind,stems,original_paths,destinations) {
    stopifnot(identical(stems,names(original_paths)),
              identical(stems,names(destinations)))
    audit_rows <- vector("list",length(stems))
    for (source_index in seq_along(stems)) {
      stem <- stems[[source_index]]
      source_file <- file.path(local_root,original_paths[[stem]])
      parsed <- load_original_csv(source_file)
      if (stem=="wdi_country_year") {
        indicator_source <- load_original_csv(
          file.path(local_root,origin_sources[["wdi_indicator_manifest"]]))
        required_columns <- c("iso3c","year",indicator_source$variable)
        stopifnot(length(indicator_source$variable)==21L,
                  !anyDuplicated(indicator_source$variable),
                  all(required_columns %in% names(parsed)))
        parsed <- parsed[required_columns]
      }
      expected_rows <- c(
        final_model_calibration_inputs=14L,pwt_growth_endpoints_2009_2023=14L,
        asut_input_share_summary=7L,selected_consumption_observations=226L,
        disjoint_price_indices=252L,wdi_country_year=252L,
        wdi_indicator_manifest=21L,final_country_parameters=14L,
        sectoral_steady_state=56L,country_fe=1680L,
        steady_state_residuals=2058L)
      if (stem %in% names(expected_rows)) {
        stopifnot(nrow(parsed)==expected_rows[[stem]])
      }
      if (stem %in% c("selected_consumption_observations","disjoint_price_indices",
                      "wdi_country_year","country_year_panel")) {
        production_key(parsed,c("iso3c","year"))
      }
      if ("iso3c" %in% names(parsed) && stem %in%
          c("final_country_parameters","final_model_calibration_inputs",
            "pwt_growth_endpoints_2009_2023","asut_input_share_summary",
            "country_calibration_targets","revised_price_process_targets",
            "country_steady_state","target_comparison")) {
        production_key(parsed,"iso3c")
      }
      if (kind == "source" && stem == "annual_commodity_real_prices") {
        snapshot_by_year <- split(parsed, parsed$year)
        parsed <- do.call(rbind, lapply(snapshot_by_year, function(table) {
          values <- table$dlog_muv[is.finite(table$dlog_muv)]
          stopifnot(!length(values) || max(values)-min(values)<1e-10)
          data.frame(year=table$year[1],dlog_muv=if(length(values)) values[1] else NA_real_)
        }))
      }
      if (kind == "source" && stem == "domestic_food_price_passthrough_panel")
        parsed <- parsed[c("iso3c","year","food_cpi","general_cpi","dlog_food_cpi","dlog_general_cpi")]
      dest_file <- destinations[[stem]]
      if (!file.exists(dest_file)) write_validated_parquet(parsed,dest_file)
      else {
        existing <- nanoparquet::read_parquet(dest_file)
        stopifnot(identical(names(parsed),names(existing)),identical(dim(parsed),dim(existing)))
        for (col in names(parsed)) {
          a <- parsed[[col]]; b <- existing[[col]]
          stopifnot(identical(is.na(a),is.na(b)))
          keep <- !is.na(a)
          if (is.numeric(a) && is.numeric(b)) stopifnot(all(abs(a[keep]-b[keep])<=1e-10+1e-12*abs(b[keep])))
          else stopifnot(identical(as.character(a[keep]),as.character(b[keep])))
        }
      }
      audit_rows[[source_index]] <- register(
        kind,stem,source_file,dest_file,nrow(parsed),ncol(parsed))
      message("Parquet: ",kind," / ",stem)
    }
    audit_rows
  }

  source_audit <- import_csv("source",names(origin_sources),origin_sources,
                             source_paths(names(origin_sources)))
  reference_audit <- import_csv("reference",names(origin_references),origin_references,
                                reference_paths(names(origin_references)))

  production_audit_rows <- lapply(c(frozen_summaries,production_audits),function(source_file) {
    relative_path <- substring(source_file,nchar(production_root)+2L)
    dest_file <- file.path("data/production",relative_path)
    dir.create(dirname(dest_file),recursive=TRUE,showWarnings=FALSE)
    if (!file.copy(source_file,dest_file,overwrite=TRUE)) {
      stop("Failed to copy frozen Parquet result: ",relative_path)
    }
    if (!identical(unname(tools::md5sum(source_file)),
                   unname(tools::md5sum(dest_file)))) {
      stop("Frozen Parquet checksum changed: ",relative_path)
    }
    snapshot <- nanoparquet::read_parquet(dest_file)
    register("production",relative_path,source_file,dest_file,
             nrow(snapshot),ncol(snapshot))
  })
  inventory_table <- do.call(rbind,c(source_audit,reference_audit,production_audit_rows))
  stopifnot(nrow(inventory_table)==length(source_audit)+
              length(reference_audit)+length(production_audit_rows),
            length(unique(inventory_table$destination))==nrow(inventory_table))
  audit_file <- write_validated_parquet(
    inventory_table,"data/metadata/frozen-replay-inventory.parquet")
  message("Imported ",nrow(inventory_table),
          " original tables as Parquet or copied immutable frozen Parquet.")
  message("Audit: ",audit_file)
  message("No CSV files written, modified or removed.")
  invisible(audit_file)
}
