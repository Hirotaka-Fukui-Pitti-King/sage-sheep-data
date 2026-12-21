# Original immutable posterior draws and publication-stage numerical summaries.
frozen_posterior_paths <- function(root) {
  file.path(root,production_jobs("full"),"posterior_draws.parquet")
}

frozen_git_blob <- function(path,expected) {
  git <- Sys.which("git")
  if (!nzchar(git)) stop("Git is required for the original audit-file hash checks.")
  actual <- system2(git,c("hash-object","--no-filters",shQuote(path)),
                    stdout=TRUE,stderr=TRUE)
  if (!identical(unname(actual),expected)) stop("Original Git blob mismatch: ",path)
  invisible(TRUE)
}

verify_frozen_production <- function(root,summaries,posteriors,audit,verified_fe) {
  stopifnot(length(summaries)==310L,length(posteriors)==28L,
    setequal(summaries,exhibit_production_inputs(root)),
    setequal(posteriors,frozen_posterior_paths(root)))
  # These two hashes are the original audit files at 502b132c264543eb5ee7ac04ce55bbd7bb02d762.
  frozen_git_blob(audit,"c6a88261eba9bab4fc2ea0457e4cfde7fc7f3fa6")
  frozen_git_blob(verified_fe,"9e43b41aac2530c450ecf44a1fbd82afb68f6742")
  # Match all 338 original result files to the immutable migration audit.
  stopifnot(isTRUE(verify_exhibit_production_inputs(root,c(summaries,posteriors),audit,verified_fe)))
  counts <- vapply(posteriors,function(path) {
    draws <- nanoparquet::read_parquet(path)
    production_key(draws,c("chain","iteration"))
    stopifnot(nrow(draws)==4000L,setequal(draws$chain,1:4),all(is.finite(draws$lp)))
    for (chain_id in 1:4) {
      iter <- sort(as.integer(draws$iteration[draws$chain==chain_id]))
      stopifnot(length(iter)==1000L,all(diff(iter)==1L))
    }
    nrow(draws)
  },integer(1))
  stopifnot(sum(counts)==112000L)
  message("PASS: 112,000 archived posterior draws across 28 jobs; 340 immutable Parquet files.")
  TRUE
}
