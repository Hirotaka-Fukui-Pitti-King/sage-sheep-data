# Publish only the original, existing Parquets; never recompute the sampler.
import_frozen_results <- function(original_repository) {
  source("R/replication_inputs.R",local=TRUE)
  source("R/production_parquet.R",local=TRUE)
  source("R/exhibit_replication.R",local=TRUE)
  source("R/frozen_production.R",local=TRUE)
  source("scripts/audit-data-release.R",local=TRUE)
  stopifnot(isTRUE(audit_data_release()))
  original <- normalizePath(original_repository,winslash="/",mustWork=TRUE)
  source_root <- file.path(original,"output/redesign/replication_parquet")
  source_jobs <- file.path(source_root,"ForwardDiff","production")
  source_audit <- file.path(source_root,"migration-audit-full.parquet")
  source_fe <- file.path(source_root,"verified-country-fe-full.parquet")
  source_summaries <- exhibit_production_inputs(source_jobs)
  source_posteriors <- frozen_posterior_paths(source_jobs)
  stopifnot(isTRUE(verify_frozen_production(source_jobs,source_summaries,
              source_posteriors,source_audit,source_fe)))
  sources <- c(source_summaries,source_posteriors,source_audit,source_fe)
  relative <- substring(sources,nchar(source_root)+2L)
  destinations <- file.path("data/production",relative)
  stopifnot(length(destinations)==340L,!anyDuplicated(destinations))
  present <- list.files("data/production",recursive=TRUE,all.files=TRUE,full.names=TRUE,no..=TRUE)
  if(!all(present %in% destinations)) stop("Unexpected archived files; nothing will be published.")
  # Do not overwrite an existing archive, even when the source has changed.
  expected_md5 <- unname(tools::md5sum(sources))
  existing <- file.exists(destinations)
  if(any(existing)) stopifnot(identical(unname(tools::md5sum(destinations[existing])),
                                       expected_md5[existing]))
  for (i in which(!existing)) {
    dir.create(dirname(destinations[i]),recursive=TRUE,showWarnings=FALSE)
    if(!file.copy(sources[i],destinations[i],overwrite=FALSE))
      stop("Cannot copy original Parquet: ",sources[i])
  }
  stopifnot(identical(unname(tools::md5sum(destinations)),expected_md5),
            identical(unname(tools::md5sum(sources)),expected_md5))
  dest_root <- "data/production/ForwardDiff/production"
  stopifnot(isTRUE(verify_frozen_production(dest_root,exhibit_production_inputs(dest_root),
    frozen_posterior_paths(dest_root),"data/production/migration-audit-full.parquet",
    "data/production/verified-country-fe-full.parquet")))
  message("PASS: copied 340 original Parquet files without estimation.")
  invisible(destinations)
}
