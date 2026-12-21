# Optional, isolated targets stage: convert frozen local input snapshots to Parquet.
# No sampler, network download, CSV output, or changes to original source files.
library(targets)
source("scripts/import-local-snapshots.R")

tar_option_set(error="stop")

list(
  tar_target(original_repository,
    Sys.getenv("SAGE_SHEEP_ORIGINAL_REPO",unset=""),
    cue=tar_cue(mode="always")),
  tar_target(imported_input_inventory,{
    if (!nzchar(original_repository) || !dir.exists(original_repository)) {
      stop("Set SAGE_SHEEP_ORIGINAL_REPO to the local validated sage-sheep checkout")
    }
    import_local_snapshots(original_repository)
  },format="file",cue=tar_cue(mode="always"))
)
