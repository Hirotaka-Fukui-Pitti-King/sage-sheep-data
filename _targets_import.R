# Optional author-only stage: restore snapshots for historical replay. Use a separate checkout.
# No sampler, network download, CSV output, or changes to original source files.
library(targets)
source("scripts/import-local-snapshots.R")
source("scripts/import-estimation-initialization.R")

tar_option_set(error="stop")

list(
  tar_target(original_repository,
    Sys.getenv("SAGE_SHEEP_ORIGINAL_REPO",unset=""),
    cue=tar_cue(mode="always")),
  tar_target(imported_input_inventory,{
    if (!nzchar(original_repository) || !dir.exists(original_repository)) {
      stop("Set SAGE_SHEEP_ORIGINAL_REPO to the local validated sage-sheep checkout")
    }
    c(import_local_snapshots(original_repository), import_estimation_initialization(original_repository))
  },format="file",cue=tar_cue(mode="always"))
)
