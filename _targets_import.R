# Author-only import of existing posterior snapshots; no CSV or MCMC.
library(targets)
source("scripts/import-frozen-results.R")
tar_option_set(error="stop")
list(
  tar_target(original_repository,Sys.getenv("SAGE_SHEEP_ORIGINAL_REPO",unset=""),
    cue=tar_cue(mode="always")),
  tar_target(imported_production_files,{
    if (!nzchar(original_repository) || !dir.exists(original_repository))
      stop("Set SAGE_SHEEP_ORIGINAL_REPO to the original sage-sheep checkout")
    import_frozen_results(original_repository)
  },format="file",cue=tar_cue(mode="always"))
)
