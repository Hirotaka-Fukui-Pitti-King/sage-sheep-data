# Source-only audit: no target execution, API access, or network access.
audit_source <- function() {
  paths <- c("_targets.R","_targets_frozen.R","_targets_mcmc.R","_targets_import.R",
    list.files("scripts",pattern="\\.R$",full.names=TRUE),
    list.files("R",pattern="\\.R$",full.names=TRUE))
  stopifnot(length(paths)>=12L,all(file.exists(paths)))
  invisible(lapply(paths,function(path) parse(file=path,encoding="UTF-8")))
  source("R/replication_inputs.R",local=TRUE)
  source("R/figure_reference_names.R",local=TRUE)
  stopifnot(length(source_stems())==14L,length(reference_stems())==43L,
    length(expected_figure_names())==88L,
    !anyDuplicated(source_stems()),!anyDuplicated(reference_stems()),
    !anyDuplicated(expected_figure_names()))
  source("R/production_parquet.R",local=TRUE)
  stopifnot(length(production_jobs("full"))==28L,
    length(production_countries())==14L)
  source("R/exhibit_replication.R",local=TRUE)
  stopifnot(length(exhibit_table_keys())==20L)
  source("R/interpretation_replication.R",local=TRUE)
  stopifnot(length(interpretation_keys())==14L)
  source("R/calibration_replication.R",local=TRUE)
  stopifnot(length(calibration_keys())==9L,
    setequal(names(calibration_sources()),source_stems()[1:9]))
  source("R/publication_number_format.R",local=TRUE)
  check_publication_number()
  for (path in paths) {
    source_text <- paste(readLines(path,encoding="UTF-8",warn=FALSE),collapse="\n")
    if (grepl("write\\.csv\\s*\\(|CSV\\.write\\s*\\(",source_text)) {
      stop("CSV writer detected in published R scripts: ",path)
    }
  }
  message("PASS: R source parsing and replication inventories; no CSV writers.")
  invisible(TRUE)
}
