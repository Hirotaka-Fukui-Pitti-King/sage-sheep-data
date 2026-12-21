# Run only on the author's original checkout. The public estimation graph
# needs fixed initial guesses and independent baseline-solver references,
# never the private repository or an archived posterior.
import_estimation_initialization <- function(original_repository) {
  source("R/production_parquet.R", local = TRUE)
  root <- normalizePath(original_repository, winslash = "/", mustWork = TRUE)
  jobs <- production_jobs("full")
  initial_paths <- file.path(root, "output/redesign/structural_estimation_conventional/modes",
                             jobs, "initial_parameters.csv")
  old_chain <- file.path(root, "output/redesign/nuts_pilot/ForwardDiff/pilot/S1/BFA/chain_2.csv")
  names_solver <- c("diagnostics", "eigenvalues", "irfs", "moments", "fevd")
  solver_paths <- file.path(root, "research/redesign/reference_solver/results",
                            paste0(names_solver, ".csv"))
  stopifnot(all(file.exists(c(initial_paths, old_chain, solver_paths))))
  read <- function(path) utils::read.csv(path, check.names = FALSE,
      stringsAsFactors = FALSE, na.strings = c("", "NA"))
  starts <- do.call(rbind, lapply(seq_along(jobs), function(index) {
    table <- read(initial_paths[index])
    identifiers <- strsplit(jobs[index], "/", fixed = TRUE)[[1]]
    table$spec <- identifiers[1]
    table$iso3c <- identifiers[2]
    stopifnot(all(is.finite(table$value)), all(c("benchmark", "prior_median", "dispersed") %in% table$start))
    table
  }))
  starts <- starts[starts$start != "S1_mode", , drop = FALSE]
  production_key(starts, c("iso3c", "spec", "start", "parameter"))
  stopifnot(length(unique(paste(starts$spec, starts$iso3c))) == 28L)
  # A single historical validation point, not a chain or a source of retained draws.
  old <- utils::read.csv(old_chain, nrows = 1L, check.names = FALSE)
  parameters <- c("rho_A", "rho_T", "sigma_A", "sigma_T")
  point <- data.frame(parameter = parameters, value = as.numeric(unlist(old[1, parameters], use.names = FALSE)))
  stopifnot(all(is.finite(point$value)))
  files <- c(write_validated_parquet(starts, "data/initialization/map_starts.parquet"),
             write_validated_parquet(point, "data/initialization/bfa_regression_point.parquet"))
  extra <- vapply(seq_along(solver_paths), function(index) {
    table <- read(solver_paths[index])
    if ("stable" %in% names(table)) {
      values <- tolower(as.character(table$stable))
      stopifnot(all(values %in% c("true", "false")))
      table$stable <- values == "true"
    }
    write_validated_parquet(table, file.path("data/solver_reference",
                                           paste0(names_solver[index], ".parquet")))
  }, character(1))
  c(files, extra)
}
