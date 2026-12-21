# Audit exactly the local snapshots required for the publication-stage pipeline.
# No GitHub Actions, no network I/O and no data mutation.
audit_frozen_replay <- function() {
  source("R/replication_inputs.R",local=TRUE)
  source("R/production_parquet.R",local=TRUE)
  source("R/exhibit_replication.R",local=TRUE)
  source("R/frozen_production.R",local=TRUE)
  stopifnot(isTRUE(audit_data_release()))
  root <- "data/production/ForwardDiff/production"
  verify_frozen_production(root,exhibit_production_inputs(root),
    required_parquet_files(frozen_posterior_paths(root)),
    "data/production/migration-audit-full.parquet",
    "data/production/verified-country-fe-full.parquet")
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
