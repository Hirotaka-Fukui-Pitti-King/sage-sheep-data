# Audit exactly the local snapshots required for the publication-stage pipeline.
# No GitHub Actions, no network I/O and no data mutation.
audit_frozen_replay <- function() {
  source("R/replication_inputs.R",local=TRUE)
  source("R/production_parquet.R",local=TRUE)
  source("R/exhibit_replication.R",local=TRUE)
  source("R/figure_reference_names.R",local=TRUE)
  inventory_path <- "data/metadata/frozen-replay-inventory.parquet"
  if (!file.exists(inventory_path)) {
    stop("Missing local import inventory: ",inventory_path)
  }
  expected_sources <- source_paths(source_stems())
  expected_references <- reference_paths(reference_stems())
  expected_production <- c(
    exhibit_production_inputs("data/production/ForwardDiff/production"),
    "data/production/migration-audit-full.parquet",
    "data/production/verified-country-fe-full.parquet"
  )
  required <- c(expected_sources,expected_references,expected_production)
  stopifnot(length(required)==369L,!anyDuplicated(unname(required)))
  required_parquet_files(required)

  inventory <- nanoparquet::read_parquet(inventory_path)
  production_key(inventory,"destination")
  matching <- match(unname(required),inventory$destination)
  stopifnot(!anyNA(matching),nrow(inventory)==length(required),
            setequal(inventory$destination,unname(required)))
  current_md5 <- unname(tools::md5sum(required))
  stopifnot(!anyNA(current_md5),
            identical(current_md5,inventory$parquet_md5[matching]))
  stopifnot(length(expected_figure_names())==88L)

  production_audit <- nanoparquet::read_parquet(
    "data/production/migration-audit-full.parquet")
  production_key(production_audit,c("job","parquet"))
  summary_files <- exhibit_production_inputs(
    "data/production/ForwardDiff/production")
  production_paths <- file.path("data/production/ForwardDiff/production",
                                production_audit$job,production_audit$parquet)
  index <- match(summary_files,production_paths)
  stopifnot(!anyNA(index),!anyDuplicated(index),
            identical(unname(tools::md5sum(summary_files)),
                      production_audit$parquet_md5[index]),
            all(file.info(summary_files)$size==production_audit$parquet_bytes[index]))

  verified_fe <- nanoparquet::read_parquet(
    "data/production/verified-country-fe-full.parquet")
  production_key(verified_fe,c("iso3c","spec","variable","horizon","shock"))
  stopifnot(nrow(verified_fe)==1680L,
            all(abs(verified_fe$median-verified_fe$recomputed)<1e-8))
  message("PASS: 14 source, 43 reference, 312 production Parquet files.")
  message("PASS: all 369 inventory MD5 hashes and 310 original production MD5 hashes.")
  message("PASS: 1,680 frozen country FEVD medians; 88 expected SVG names.")
  message("No data were uploaded; review licences and the data release policy separately.")
  invisible(TRUE)
}


audit_data_release <- function() {
  path <- "data/metadata/input-inventory.parquet"
  inventory <- nanoparquet::read_parquet(path)
  stopifnot(nrow(inventory)==65L,!anyDuplicated(inventory$destination),
            all(file.exists(inventory$destination)))
  stopifnot(identical(unname(tools::md5sum(inventory$destination)),inventory$md5))
  for (i in seq_len(nrow(inventory))) {
    x <- nanoparquet::read_parquet(inventory$destination[i])
    stopifnot(nrow(x)==inventory$rows[i],ncol(x)==inventory$columns[i])
  }
  message("PASS: 65 published analysis-ready input and reference tables; all MD5, row and column checks.")
  invisible(TRUE)
}
