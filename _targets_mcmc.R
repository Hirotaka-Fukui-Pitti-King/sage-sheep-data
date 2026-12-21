library(targets)
source("R/replication_inputs.R")
source("R/production_parquet.R")
source("R/publication_number_format.R")
check_publication_number()
source("R/figure_reference_names.R")
source("R/exhibit_replication.R")
source("R/interpretation_replication.R")
source("R/calibration_replication.R")
source("R/run_final_model_calibration.R")
source("R/build_final_soe_paper_exhibits.R")
source("R/analyze_economic_interpretation.R")
source("R/analyze_final_economic_mechanisms.R")
source("R/mcmc_replication.R")
source("R/mfeme_display_tables.R")
source("scripts/audit-data-release.R")

tar_option_set(error="stop",memory="transient",garbage_collection=TRUE)

list(
  tar_target(environment_files,c("rv.lock","rproject.toml"),format="file"),
  tar_target(public_inventory,"data/metadata/input-inventory.parquet",format="file"),
  tar_target(public_data_files, required_parquet_files(
    nanoparquet::read_parquet(public_inventory)$destination),format="file"),
  tar_target(public_data_verified, {
    stopifnot(all(file.exists(public_data_files)))
    audit_data_release()
  }),
  tar_target(manuscript_table_layout,"data/metadata/manuscript_table_layout.parquet",format="file"),
  tar_target(calibration_input_files,required_parquet_files(calibration_sources()),format="file"),
  tar_target(calibration_reference_files,required_parquet_files(calibration_reference_paths()),format="file"),
  tar_target(interpretation_input_files,required_parquet_files(interpretation_sources()),format="file"),
  tar_target(wdi_input_files,required_parquet_files(interpretation_wdi_source()),format="file"),
  tar_target(exhibit_reference_files,required_parquet_files(exhibit_reference_tables()),format="file"),
  tar_target(interpretation_reference_files,required_parquet_files(interpretation_reference()),format="file"),
  tar_target(exhibit_root,file.path(replication_root(),"ForwardDiff","production")),
  tar_target(exhibit_out,"output/redesign/replication_exhibits"),
  tar_target(calibration_out,"output/redesign/replication_calibration"),
  tar_target(interpretation_out,"output/redesign/replication_interpretation"),
  tar_target(calibration_tables,{
    stopifnot(isTRUE(public_data_verified),all(file.exists(environment_files)))
    run_final_model_calibration(
      ordered_paths(calibration_input_files,names(calibration_sources())),calibration_out)
  },format="file"),
  tar_target(calibration_verified,verify_calibration_tables(
    calibration_tables,calibration_reference_files,calibration_out),format="file"),
  tar_target(calibration_production,stage_production_calibration(
    calibration_reference_files,calibration_out,calibration_verified),format="file"),
  tar_target(estimation_inputs,construct_production_estimation_inputs(
    ordered_paths(calibration_input_files,names(calibration_sources())),
    list(production_country_parameters=ordered_paths(calibration_production,
      "final_country_parameters")[["final_country_parameters"]]),
    calibration_verified,calibration_out),format="file"),
  tar_target(calibration_complete,verify_estimation_inputs(
    estimation_inputs,calibration_reference_files,calibration_verified,calibration_out),format="file"),
  tar_target(julia_code, replication_code_files(), format="file"),
  tar_target(julia_locks, replication_environment(), format="file"),
  tar_target(initialization_files, required_parquet_files(replication_initialization()), format="file"),
  tar_target(preflight, run_replication_preflight(julia_code, julia_locks,
      initialization_files, calibration_production, calibration_complete,
      c(calibration_input_files, estimation_inputs)), format="file"),
  tar_target(country, production_countries(), iteration="vector"),
  tar_target(map_fixed, run_replication_map(country,"S1",preflight),
      pattern=map(country), format="file"),
  tar_target(map_estimated, run_replication_map(country,"S2",c(preflight,map_fixed)),
      pattern=map(country), format="file"),
  tar_target(all_maps, c(map_fixed,map_estimated), format="file"),
  tar_target(job, production_jobs("full"), iteration="vector"),
  tar_target(ad_checks, run_replication_ad(job,all_maps),
      pattern=map(job), format="file"),
  tar_target(prior_job, as.vector(outer(c("BFA","MRT","SEN","KEN","ZAF"),c("S1","S2"),
      function(co,sp) paste(sp,co,sep="/"))), iteration="vector"),
  tar_target(prior_checks, run_replication_prior(prior_job,all_maps),
      pattern=map(prior_job), format="file"),
  tar_target(probe_checks, run_replication_probes(all_maps), format="file"),
  tar_target(pilot_checks, run_replication_pilots(ad_checks,prior_checks,probe_checks), format="file"),
  tar_target(readiness, run_replication_readiness(pilot_checks,ad_checks,prior_checks,probe_checks), format="file"),
  tar_target(production, run_replication_production(job,readiness),
      pattern=map(job), format="file"),
  tar_target(production_inventory, verify_fresh_collection(production), format="file"),
  tar_target(exhibit_tables,{
    stopifnot(file.exists(production_inventory))
    run_exhibit_builder(exhibit_root,exhibit_out,"tables",production,TRUE,environment_files)
  },format="file"),
  tar_target(exhibit_tables_verified, compare_fresh_tables(exhibit_tables,exhibit_reference_files,
    exhibit_table_keys(),file.path(exhibit_out,"fresh-comparison.parquet")),format="file"),
  tar_target(headline_comparison, compare_headlines(exhibit_tables),format="file"),
  tar_target(exhibit_figures,{
    stopifnot(file.exists(exhibit_tables_verified))
    run_exhibit_builder(exhibit_root,exhibit_out,"figures",production,TRUE,environment_files)
  },format="file"),
  tar_target(exhibit_figures_verified,verify_exhibit_figure_set(
    exhibit_figures,expected_figure_names(),exhibit_out),format="file"),
  tar_target(interpretation_external,analyze_economic_interpretation(
    ordered_paths(c(interpretation_input_files,wdi_input_files),
      c(names(interpretation_sources()),"wdi_country_year","wdi_indicator_manifest")),
    ordered_paths(exhibit_tables,c("country_fit","country_fe","country_summ","country_ir")),
    interpretation_out,environment_files,file.exists(exhibit_tables_verified)),format="file"),
  tar_target(interpretation_mechanisms,{
    stopifnot(all(file.exists(interpretation_external)))
    analyze_final_economic_mechanisms(
      ordered_paths(c(interpretation_input_files,wdi_input_files),
        c(names(interpretation_sources()),"wdi_country_year","wdi_indicator_manifest")),
      ordered_paths(exhibit_tables,c("country_fit","country_fe","country_summ","country_ir")),
      ordered_paths(interpretation_external,c("historical_foreign_only_paths","country_model_data")),
      interpretation_out,environment_files,file.exists(exhibit_tables_verified))
  },format="file"),
  tar_target(interpretation_comparison, compare_fresh_tables(
    c(interpretation_external,interpretation_mechanisms),interpretation_reference_files,
    interpretation_keys(),file.path(interpretation_out,"fresh-comparison.parquet")),format="file"),
  tar_target(display_tables,write_mfeme_display_tables(
    c(exhibit_tables,calibration_tables,interpretation_mechanisms),
    c(exhibit_tables_verified,calibration_complete,interpretation_comparison),manuscript_table_layout),format="file"),
  tar_target(replication_complete,{
    stopifnot(length(display_tables)==94L,all(file.exists(c(display_tables,headline_comparison,
      exhibit_figures_verified,interpretation_comparison))))
    figures <- c(interpretation_external,interpretation_mechanisms)
    figures <- figures[endsWith(figures,".svg")]
    stopifnot(length(figures)==13L,all(file.info(figures)$size>0L))
    mismatch_count <- sum(vapply(display_tables,function(path) sum(!nanoparquet::read_parquet(path)$display_matches),numeric(1)))
    if(mismatch_count>0L) warning("Fresh displayed cells differ from the final paper: ",mismatch_count)
    list(display_cell_mismatches=mismatch_count,production_jobs=28L,retained_draws=112000L,quantitative_draws=11200L,
      predictive_replicates=56000L,display_tables=length(display_tables),
      exhibit_figures=length(exhibit_figures),interpretation_figures=length(figures),
      headline_comparison=headline_comparison)
  })
)
