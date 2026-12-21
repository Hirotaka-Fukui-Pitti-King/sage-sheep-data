# Check the migration audit and compare independently regenerated tables.
exhibit_table_keys <- function() list(
  p_cross=c("spec","parameter"), f_cross=c("spec","quantity"),
  pred_cross=c("spec","quantity"), obs_cross=c("spec","quantity"),
  fe_cross=c("spec","variable","horizon","shock"),
  ir_cross=c("spec","variable","shock","horizon","unit"),
  country_summ=c("iso3c","spec","parameter"),
  country_fit=c("iso3c","spec","quantity"),
  country_pred=c("iso3c","spec","quantity"),
  country_data=c("iso3c","spec","quantity"),
  country_fe=c("iso3c","spec","variable","horizon","shock"),
  country_ir=c("iso3c","spec","variable","shock","horizon","unit"),
  country_sdg=c("iso3c","spec","chain"),
  country_floorprob=c("iso3c","spec"),
  country_parameter_diagnostics=c("iso3c","spec","parameter"),
  cross_country_ess_fraction=c("spec","parameter"),
  cross_country_mcse_fraction=c("spec","parameter"),
  country_import_dependence=c("iso3c","spec"),
  cross_country_import_dependence="spec",
  country_import_impact=c("iso3c","spec")
)

exhibit_reference_tables <- function() {
  reference_paths(names(exhibit_table_keys()))
}

exhibit_production_inputs <- function(root) {
  jobs <- production_jobs("full")
  common <- paste0(c("diagnostic_status","quantitative_status","posterior_summary",
                     "quantitative_summary","predictive_summary","observed_moments",
                     "irf_summary","posterior_fevd","posterior_moments",
                     "sampler_diagnostics","floor_probability"),".parquet")
  files <- unlist(lapply(jobs, function(job) {
    file.path(root,job,c(common,if(endsWith(job,"/ZAF")) "quantitative_likelihood_checks.parquet"))
  }),use.names=FALSE)
  stopifnot(length(files)==310L,all(file.exists(files)),!anyDuplicated(files))
  files
}

verify_exhibit_production_inputs <- function(root, inputs, audit, verified_fe) {
  a <- nanoparquet::read_parquet(audit)
  f <- nanoparquet::read_parquet(verified_fe)
  jobs <- production_jobs("full")
  production_key(a,c("job","parquet"))
  production_key(f,c("iso3c","spec","variable","horizon","shock"))
  stopifnot(setequal(a$job,jobs),nrow(f)==1680L,
            all(abs(f$median-f$recomputed)<1e-8),
            sum(a$rows[a$source=="posterior_draws.csv"])==112000L)
  expected <- c("S1/g_c"=34.642022423374975,"S2/g_c"=30.685236287550314,
                "S1/g_y"=1.5991720631913957,"S2/g_y"=.9528318369027726)
  z <- f[f$horizon=="long_run" & f$shock=="external_share",]
  for (k in names(expected)) {
    i <- paste(z$spec,z$variable,sep="/")==k
    stopifnot(sum(i)==14L,abs(mean(z$recomputed[i])-expected[k])<1e-8)
  }
  expected_paths <- file.path(root,a$job,a$parquet)
  ix <- match(inputs,expected_paths)
  stopifnot(!anyNA(ix),!anyDuplicated(ix),
            identical(unname(tools::md5sum(inputs)),a$parquet_md5[ix]),
            all(file.info(inputs)$size==a$parquet_bytes[ix]))
  message("PASS: ",length(inputs)," exhibit inputs match the full migration audit")
  TRUE
}

run_exhibit_builder <- function(root, out, mode, inputs, verified, locks) {
  stopifnot(isTRUE(verified),all(file.exists(inputs)),all(file.exists(locks)))
  build_final_soe_paper_exhibits(root,out,mode)
}

verify_exhibit_tables <- function(generated, reference, out) {
  keys <- exhibit_table_keys()
  stopifnot(setequal(basename(generated),paste0(names(keys),".parquet")),
            setequal(basename(reference),paste0(names(keys),".parquet")))
  get_path <- function(paths,name) {
    p <- paths[basename(paths)==name]
    stopifnot(length(p)==1L)
    p
  }
  rows <- list()
  for (nm in names(keys)) {
    x <- nanoparquet::read_parquet(get_path(generated,paste0(nm,".parquet")))
    ref <- get_path(reference,paste0(nm,".parquet"))
    # expand.grid() historically created factors even under R >= 4.0.
    # Labels, not underlying factor codes or unused levels, are the
    # semantic values of textual identifiers in the frozen CSV.
    text_columns <- c("iso3c","spec","parameter","quantity","variable","shock","unit")
    if (nm %in% c("fe_cross","country_fe")) text_columns <- c(text_columns,"horizon")
    classes <- vapply(names(x),function(v) {
      col <- x[[v]]
      if (v %in% text_columns) {
        if (!is.character(col) && !is.factor(col)) {
          stop("Unexpected identifier type: ",nm," / ",v," / ",paste(class(col),collapse="/"))
        }
        return("character")
      }
      if (is.factor(col) || is.object(col)) {
        stop("Unexpected generated class: ",nm," / ",v," / ",paste(class(col),collapse="/"))
      }
      if (is.integer(col)) "integer" else if (is.double(col)) "numeric"
      else if (is.logical(col)) "logical"
      else stop("Unexpected generated type: ",nm," / ",v," / ",typeof(col))
    },"",USE.NAMES=TRUE)
    for (v in intersect(names(x),text_columns)) {
      if (is.factor(x[[v]])) x[[v]] <- as.character(x[[v]])
    }
    y <- nanoparquet::read_parquet(ref)
    stopifnot(identical(names(x),names(y)),identical(dim(x),dim(y)))
    k <- keys[[nm]]
    production_key(x,k); production_key(y,k)
    x <- x[do.call(order,x[k]),,drop=FALSE]
    y <- y[do.call(order,y[k]),,drop=FALSE]
    for (v in names(x)) {
      a <- x[[v]]; b <- y[[v]]
      stopifnot(identical(is.na(a),is.na(b)))
      keep <- !is.na(a)
      diff <- 0
      if (is.numeric(a) && is.numeric(b)) {
        stopifnot(all(is.finite(a[keep])),all(is.finite(b[keep])))
        delta <- abs(a[keep]-b[keep])
        if (length(delta)) diff <- max(delta)
        if (any(delta > 1e-10+1e-12*abs(b[keep]))) {
          stop("Numerical mismatch: ",nm," / ",v," / max abs difference ",diff)
        }
      } else if(any(keep) && !identical(a[keep],b[keep])) {
        stop("Value mismatch: ",nm," / ",v)
      }
      rows[[length(rows)+1L]] <- data.frame(table=nm,column=v,rows=nrow(x),
        missing=sum(!keep),max_abs_difference=diff,stringsAsFactors=FALSE)
    }
    message("PASS: ",nm," (",nrow(x)," rows)")
  }
  audit <- do.call(rbind,rows)
  stopifnot(length(unique(audit$table))==20L)
  write_validated_parquet(audit,file.path(out,"table-verification.parquet"))
}

verify_exhibit_figure_set <- function(figures, reference_names, out) {
  stopifnot(length(figures)==88L,length(reference_names)==88L,
            setequal(basename(figures),reference_names),
            all(file.info(figures)$size>0))
  # A file-set audit, not a pixel/geometry or visual equivalence claim.
  stopifnot(all(vapply(figures,function(p) {
    any(grepl("<svg",readLines(p,n=10L,warn=FALSE),fixed=TRUE))
  },logical(1))))
  audit <- data.frame(figure=basename(figures),bytes=file.info(figures)$size,
                      md5=unname(tools::md5sum(figures)),stringsAsFactors=FALSE)
  write_validated_parquet(audit,file.path(out,"figure-inventory.parquet"))
}
