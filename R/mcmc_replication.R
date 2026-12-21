# Orchestrate the original Julia numerical stages in isolated processes.
# A clean default graph cannot read data/production (frozen MCMC results).
replication_backend <- function() "ForwardDiff"
replication_root <- function() "output/redesign/nuts_conventional"
replication_map_root <- function() "output/redesign/structural_estimation_conventional"
replication_code_files <- function() sort(c(list.files("Julia", pattern = "\\.jl$", full.names = TRUE),
    "scripts/check-julia.jl", "scripts/setup-julia.jl"))
replication_initialization <- function() c(
    "data/initialization/map_starts.parquet", "data/initialization/bfa_regression_point.parquet",
    file.path("data/solver_reference", paste0(c("diagnostics","eigenvalues","irfs","moments","fevd"), ".parquet")))
replication_environment <- function() {
  paths <- c("environment/original/Project.toml", "environment/original/Manifest.toml",
             "environment/replication/Project.toml", "environment/replication/Manifest.toml")
  if (!all(file.exists(paths))) stop("Run julia --startup-file=no scripts/setup-julia.jl first")
  paths
}
run_julia_command <- function(args, script = "Julia/replicate.jl") {
  exe <- Sys.which("julia")
  if (!nzchar(exe)) stop("Julia is not on PATH")
  project <- normalizePath("environment/replication", winslash = "/", mustWork = TRUE)
  # Protect the public snapshots, ignore any inherited private-workspace overrides.
  overrides <- c(FINAL_SOE_OUTPUT_DIR = normalizePath("output/redesign/final_model", winslash = "/", mustWork = FALSE),
                 FINAL_SOE_ESTIMATION_DIR = normalizePath("output/redesign/structural_estimation_conventional", winslash = "/", mustWork = FALSE),
                 FINAL_SOE_NUTS_DIR = normalizePath("output/redesign/nuts_conventional", winslash = "/", mustWork = FALSE),
                 FINAL_SOE_REFERENCE_DIR = normalizePath("data/solver_reference", winslash = "/", mustWork = TRUE),
                 FINAL_SOE_PREVIOUS_ESTIMATION_DIR = normalizePath("output/historical-unused", winslash = "/", mustWork = FALSE),
                 FINAL_SOE_PREVIOUS_NUTS_DIR = normalizePath("output/historical-unused", winslash = "/", mustWork = FALSE),
                 JULIA_LOAD_PATH = paste(c("@", "@stdlib"), collapse = .Platform$path.sep))
  old <- Sys.getenv(names(overrides), unset = NA_character_)
  on.exit({
    Sys.unsetenv(names(overrides))
    present <- !is.na(old)
    if (any(present)) do.call(Sys.setenv, as.list(old[present]))
  }, add = TRUE)
  do.call(Sys.setenv, as.list(overrides))
  status <- system2(exe, c(shQuote(paste0("--project=", project)), "--startup-file=no",
    "--threads=1", shQuote(script), vapply(args, shQuote, character(1))))
  if (!identical(as.integer(status), 0L)) stop("Julia action failed: ", paste(args, collapse = " "), " (", status, ")")
  invisible(TRUE)
}
parquet_dir <- function(path) {
  files <- sort(list.files(path, pattern = "\\.parquet$", full.names = TRUE, recursive = TRUE))
  stopifnot(length(files) > 0L, all(file.info(files)$size > 0L))
  files
}
run_replication_preflight <- function(code, locks, initial, calibration, verification, inputs) {
  stopifnot(all(file.exists(c(code, locks, initial, calibration, verification, inputs))))
  run_julia_command(character(), "scripts/check-julia.jl")
  run_julia_command("preflight")
  files <- c(parquet_dir("output/redesign/final_model"),
             file.path(replication_map_root(), paste0(c("prior_specification","prior_comparison",
                 "estimation_specifications","estimation_sample"), ".parquet")))
  stopifnot(all(file.exists(files)))
  # Compare newly evaluated likelihood with the archived baseline, not only itself.
  old <- nanoparquet::read_parquet(source_paths("likelihood_preflight")[[1]])
  fresh <- nanoparquet::read_parquet(file.path("output/redesign/final_model","likelihood_preflight.parquet"))
  keys <- c("iso3c", "point")
  production_key(fresh, keys); production_key(old, keys)
  index <- match(paste(fresh$iso3c, fresh$point), paste(old$iso3c, old$point))
  stopifnot(nrow(fresh) == 56L, !anyNA(index), all(fresh$pass), all(fresh$package_full_sample),
            all(abs(fresh$joint_package - old$joint_package[index]) <=
                  1e-4 + 1e-7 * abs(old$joint_package[index])))
  files
}
run_replication_map <- function(country, spec, prerequisites) {
  stopifnot(all(file.exists(prerequisites)), country %in% production_countries())
  run_julia_command(c("map", country, spec))
  files <- parquet_dir(file.path(replication_map_root(), "modes", spec, country))
  status <- nanoparquet::read_parquet(files[basename(files) == "posterior_mode_summary.parquet"])
  stopifnot(nrow(status) == 1L, status$status == "validated_multistart")
  files
}
job_parts <- function(job) {
  split <- strsplit(job, "/", fixed = TRUE)[[1]]
  stopifnot(length(split) == 2L, split[1] %in% c("S1","S2"), split[2] %in% production_countries())
  setNames(split, c("spec","country"))
}
run_replication_ad <- function(job, maps) {
  stopifnot(all(file.exists(maps)))
  p <- job_parts(job); co <- p[["country"]]; sp <- p[["spec"]]
  run_julia_command(c("isolation-check", co, sp))
  run_julia_command(c("ad-check", co, sp))
  files <- c(parquet_dir(file.path(replication_root(), "ForwardDiff","isolation",sp,co)),
             parquet_dir(file.path(replication_root(), "ForwardDiff","ad",sp,co)))
  if (co == "BFA") files <- c(files, file.path(replication_root(), "ForwardDiff","ad",sp,"cache.parquet"))
  stopifnot(all(file.exists(files)))
  files
}
run_replication_prior <- function(job, maps) {
  stopifnot(all(file.exists(maps)))
  p <- job_parts(job); co <- p[["country"]]; sp <- p[["spec"]]
  run_julia_command(c("prior", co, sp))
  files <- file.path(replication_map_root(),"prior_predictive",sp,paste0(co,c(".parquet","_status.parquet")))
  audit <- file.path(replication_map_root(),"prior_failure_audit",sp,co)
  if (dir.exists(audit)) files <- c(files, parquet_dir(audit))
  stopifnot(all(file.exists(files)))
  files
}
run_replication_probes <- function(maps) {
  stopifnot(all(file.exists(maps)))
  jobs <- as.vector(outer(c("BFA","KEN","ZAF"), c("S1","S2"), function(co, sp) paste(sp, co, sep="/")))
  for (job in jobs) {
    p <- job_parts(job)
    run_julia_command(c("probe", p[["country"]], p[["spec"]], "serial"))
  }
  # Independent simultaneous Julia processes, also on Windows (PSOCK).
  cluster <- parallel::makePSOCKcluster(2L)
  on.exit(parallel::stopCluster(cluster), add = TRUE)
  parallel::clusterExport(cluster, c("run_julia_command", "job_parts","production_countries"),
                          envir = environment())
  parallel::parLapply(cluster, jobs, function(job) {
    p <- job_parts(job)
    run_julia_command(c("probe", p[["country"]], p[["spec"]], "parallel"))
  })
  run_julia_command("compare-probes")
  files <- c(parquet_dir(file.path(replication_map_root(),"parallel_probe")),
             file.path(replication_map_root(),"parallel_validation.parquet"))
  stopifnot(all(file.exists(files)))
  files
}
run_replication_pilots <- function(ad, prior, probes) {
  stopifnot(all(file.exists(c(ad, prior, probes))))
  for (sp in c("S1","S2")) {
    run_julia_command(c("smoke", "BFA", sp))
    run_julia_command(c("pilot", "BFA", sp))
    run_julia_command(c("pilot-quantitative", "BFA", sp))
    run_julia_command(c("smoke", "ZAF", sp))
    run_julia_command(c("review-zaf", "ZAF", sp))
  }
  c(parquet_dir(file.path(replication_root(),"ForwardDiff","smoke")),
    parquet_dir(file.path(replication_root(),"ForwardDiff","pilot")))
}
run_replication_readiness <- function(pilots, ad, prior, probes) {
  stopifnot(all(file.exists(c(pilots,ad,prior,probes))))
  run_julia_command(c("readiness","BFA","S1"))
  path <- file.path(replication_root(),"production_readiness_reviewed.parquet")
  stopifnot(file.exists(path), nanoparquet::read_parquet(path)$status == "ready")
  path
}
run_replication_production <- function(job, readiness) {
  stopifnot(all(file.exists(readiness)))
  p <- job_parts(job); co <- p[["country"]]; sp <- p[["spec"]]
  run_julia_command(c("production",co,sp))
  run_julia_command(c("quantitative",co,sp))
  files <- parquet_dir(file.path(replication_root(),"ForwardDiff","production",job))
  validate_replication_job(job, files)
  files
}
validate_replication_job <- function(job, files) {
  p <- job_parts(job)
  read <- function(name) {
    file <- files[basename(files) == paste0(name, ".parquet")]
    stopifnot(length(file) == 1L)
    nanoparquet::read_parquet(file)
  }
  run <- read("run_manifest"); diag <- read("diagnostic_status"); quant <- read("quantitative_status")
  stopifnot(nrow(run) == 1L, run$iso3c == p[["country"]], run$spec == p[["spec"]],
    run$backend == "ForwardDiff", run$warmup == 1000L, run$retained == 1000L, run$chains == 4L,
    diag$status == "production_diagnostics_pass", diag$signature == run$signature,
    quant$status == "pass", quant$draws == 400L, quant$replicates == 2000L)
  draws <- read("posterior_draws")
  production_key(draws, c("chain","iteration"))
  stopifnot(nrow(draws) == 4000L, all(is.finite(draws$lp)))
  for (chain in 1:4) {
    d <- draws[draws$chain == chain, ]
    stopifnot(identical(as.integer(d$iteration), 1001:2000))
    checks <- read(paste0("chain_",chain,"_target_checks"))
    stopifnot(nrow(checks) == 5L, all(checks$pass))
  }
  param <- read("posterior_summary"); sdg <- read("sampler_diagnostics")
  stopifnot(all(param$rhat <= 1.01), all(param$bulk_ess >= 400), all(param$tail_ess >= 400),
    nrow(sdg) == 4L, all(sdg$divergences == 0), all(sdg$tree_depth_saturation <= .01), all(sdg$ebfmi >= .3))
  selected <- as.vector(outer(as.integer(round(seq(1001, 2000, length.out = 100L))),
                     1:4, function(i, chain) 10000L * chain + i))
  check_grid <- function(z, keys, repeats) {
    production_key(z, keys)
    counts <- table(z$chain * 10000L + z$iteration)
    stopifnot(setequal(as.integer(names(counts)), selected), all(counts == repeats))
  }
  check_grid(read("posterior_moments"), c("chain","iteration"), 1L)
  check_grid(read("posterior_predictive_moments"), c("chain","iteration","replicate"), 5L)
  f <- read("posterior_fevd")
  check_grid(f, c("chain","iteration","variable","horizon"), 10L)
  stopifnot(max(abs(rowSums(f[c("A","T","M_first","X_residual")]) - 1)) < 1e-7,
            max(abs(f$external_share + f$domestic_share - 1)) < 1e-7,
            max(abs(f$external_share - f$M_first - f$X_residual)) < 1e-7)
  ir <- read("posterior_irfs")
  check_grid(ir, c("chain","iteration","variable","horizon","shock"), 30L * 21L * 6L)
  stopifnot(all(is.finite(ir$response)), all(is.finite(ir$level_deviation)))
  if (p[["country"]] == "ZAF") {
    z <- read("quantitative_likelihood_checks")
    check_grid(z, c("chain","iteration"), 1L)
    stopifnot(all(z$pass), all(is.finite(z$ll)), all(is.finite(z$independent_ll)))
  }
  invisible(TRUE)
}
verify_fresh_collection <- function(files) {
  jobs <- production_jobs("full")
  root <- file.path(replication_root(),"ForwardDiff","production")
  normalized <- normalizePath(files, winslash="/", mustWork=TRUE)
  for (job in jobs) {
    job_root <- normalizePath(file.path(root,job),winslash="/",mustWork=TRUE)
    validate_replication_job(job, files[startsWith(normalized,paste0(job_root,"/"))])
  }
  inventory <- data.frame(file = files, bytes = file.info(files)$size, md5 = unname(tools::md5sum(files)))
  write_validated_parquet(inventory,"output/redesign/production-inventory.parquet")
}
# Fresh Monte Carlo runs can vary across systems despite identical seeds.
# Compare all numeric cells and record differences; no silent replacement by the frozen data.
compare_fresh_tables <- function(generated, reference, keys, path) {
  generated <- generated[endsWith(generated,".parquet")]
  reference <- reference[endsWith(reference,".parquet")]
  rows <- lapply(names(keys), function(name) {
    a <- nanoparquet::read_parquet(ordered_paths(generated, name)[[1]])
    b <- nanoparquet::read_parquet(ordered_paths(reference, name)[[1]])
    k <- keys[[name]]
    production_key(a,k); production_key(b,k)
    a <- a[do.call(order,a[k]),,drop=FALSE]; b <- b[do.call(order,b[k]),,drop=FALSE]
    stopifnot(identical(names(a),names(b)),identical(dim(a),dim(b)))
    stopifnot(all(vapply(k,function(col) identical(as.character(a[[col]]),as.character(b[[col]])),logical(1))))
    do.call(rbind,lapply(names(a),function(col) {
      x <- a[[col]]; y <- b[[col]]
      missing_changed <- sum(xor(is.na(x),is.na(y)))
      keep <- !is.na(x) & !is.na(y)
      numeric <- is.numeric(x) && is.numeric(y)
      if (numeric) {
        stopifnot(all(is.finite(x[keep])),all(is.finite(y[keep])))
        delta <- abs(x[keep]-y[keep])
        max_difference <- if(length(delta)) max(delta) else 0
        rmse <- if(length(delta)) sqrt(mean(delta^2)) else 0
        mismatches <- sum(delta > 1e-10 + 1e-12 * abs(y[keep]))
      } else {
        max_difference <- 0; rmse <- 0
        mismatches <- sum(as.character(x[keep]) != as.character(y[keep]))
      }
      data.frame(table=name,column=col,rows=nrow(a),missing_changed=missing_changed,
                 max_abs_difference=max_difference,rmse=rmse,changed_cells=mismatches)
    }))
  })
  write_validated_parquet(do.call(rbind,rows),path)
}
compare_headlines <- function(exhibit_tables) {
  fresh <- nanoparquet::read_parquet(ordered_paths(exhibit_tables,"country_fe")[[1]])
  ref <- nanoparquet::read_parquet(reference_paths("country_fe")[[1]])
  h <- function(x,sp,var) {
    y <- x[x$spec==sp & x$variable==var & x$horizon=="long_run" & x$shock=="external_share",]
    stopifnot(nrow(y)==14L,all(is.finite(y$median)))
    mean(y$median)
  }
  rows <- do.call(rbind,lapply(c("S1","S2"),function(sp)
    do.call(rbind,lapply(c("g_c","g_y"),function(variable) {
      a <- h(fresh,sp,variable); b <- h(ref,sp,variable)
      data.frame(spec=sp,variable=variable,fresh_percent=a,paper_percent=b,
        difference_pp=a-b,paper_claim_matches=if(variable=="g_c") round(a)==round(b) else a<2)
    }))))
  file <- write_validated_parquet(rows,"output/redesign/headline-comparison.parquet")
  print(rows)
  if (!all(rows$paper_claim_matches)) warning("Fresh headline results require author review; no manuscript values changed")
  file
}
