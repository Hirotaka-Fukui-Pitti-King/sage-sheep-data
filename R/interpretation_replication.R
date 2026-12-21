# Frozen, typed inputs and reference comparisons for the economic diagnostics.
interpretation_sources <- function() {
  c(
    selected_consumption_observations=source_paths("selected_consumption_observations")[[1L]],
    disjoint_price_indices=source_paths("disjoint_price_indices")[[1L]],
    final_country_parameters=reference_paths("final_country_parameters")[[1L]],
    domestic_food_price_passthrough_panel=source_paths("domestic_food_price_passthrough_panel")[[1L]],
    annual_commodity_real_prices=source_paths("annual_commodity_real_prices")[[1L]],
    external_balance_secondary_income_diagnostic=source_paths("external_balance_secondary_income_diagnostic")[[1L]],
    target_comparison=reference_paths("target_comparison")[[1L]],
    sectoral_steady_state=reference_paths("sectoral_steady_state")[[1L]]
  )
}

interpretation_keys <- function() list(
  country_year_panel=c("iso3c","year"), wdi_indicator_manifest="variable",
  historical_foreign_only_paths=c("iso3c","spec","year"),
  historical_price_quantity_comparison=c("iso3c","spec","outcome","start_cutoff"),
  country_characteristics="iso3c", country_model_data=c("iso3c","spec"),
  cross_country_summary=c("spec","quantity"),
  correlations_and_leave_one_out=c("spec","x","y","excluded"),
  common_support_diagnostics=c("iso3c","spec","start","support","outcome"),
  price_exposure_decomposition=c("iso3c","spec"),
  impact_budget_decomposition=c("iso3c","spec"),
  consolidated_country_profiles=c("iso3c","spec"),
  consolidated_cross_country_summary=c("spec","quantity"),
  mechanism_cross_country_summary=c("source","spec","quantity")
)

interpretation_reference <- function() {
  reference_paths(names(interpretation_keys()))
}

interpretation_output_guard <- function(out) {
  normalize <- function(x) normalizePath(x,winslash="/",mustWork=FALSE)
  stopifnot(identical(normalize(out),normalize("output/redesign/replication_interpretation")))
}

interpretation_read_csv <- function(path) {
  stopifnot(file.exists(path),endsWith(path,".parquet"))
  snapshot <- nanoparquet::read_parquet(path)
  stopifnot(nrow(snapshot)>0L,!anyDuplicated(names(snapshot)))
  snapshot
}

interpretation_wdi_source <- function() {
  source_paths(c("wdi_country_year","wdi_indicator_manifest"))
}

stage_interpretation_inputs <- function(sources,wdi,out,locks) {
  interpretation_output_guard(out)
  # File targets need not preserve names as part of their path contract.
  expected <- interpretation_sources()
  stopifnot(setequal(unname(sources),unname(expected)),
            length(sources)==length(expected),length(wdi)==2L,
            all(file.exists(c(sources,wdi,locks))))
  sources <- expected
  wdi_names <- c("wdi_country_year","country_year_panel")
  wdi_manifest_names <- c("indicator_manifest","wdi_indicator_manifest")
  stems <- tools::file_path_sans_ext(basename(wdi))
  stopifnot(sum(stems %in% wdi_names)==1L,
            sum(stems %in% wdi_manifest_names)==1L)
  wdi <- setNames(c(wdi[stems %in% wdi_names],wdi[stems %in% wdi_manifest_names]),
                  c("wdi_country_year","wdi_indicator_manifest"))
  all_sources <- c(sources,wdi)
  source_hash <- unname(tools::md5sum(all_sources))
  stopifnot(!anyNA(source_hash))
  manifest <- interpretation_read_csv(wdi[["wdi_indicator_manifest"]])
  indicators <- manifest$variable
  stopifnot(nrow(manifest)==21L,!anyNA(indicators),!anyDuplicated(indicators))
  files <- character(length(all_sources)); counts <- integer(length(all_sources))
  cols <- integer(length(all_sources))
  for(i in seq_along(all_sources)) {
    nm <- names(all_sources)[i]
    x <- interpretation_read_csv(all_sources[i])
    if(nm=="wdi_country_year") {
      required <- c("iso3c","year",indicators)
      stopifnot(all(required %in% names(x)))
      x <- x[required]
      production_key(x,c("iso3c","year"))
      stopifnot(nrow(x)==252L,setequal(x$iso3c,production_countries()),
                setequal(x$year,2007:2024),
                all(vapply(x[indicators],function(v) sum(is.finite(v)),integer(1))
                    ==manifest$finite_observations))
    }
    counts[i] <- nrow(x); cols[i] <- ncol(x)
    files[i] <- write_validated_parquet(x,file.path(out,"inputs",paste0(nm,".parquet")))
  }
  stopifnot(identical(source_hash,unname(tools::md5sum(all_sources))))
  audit <- data.frame(input=names(all_sources),source=unname(all_sources),
                      parquet=basename(files),rows=counts,columns=cols,
                      source_md5=source_hash,parquet_md5=unname(tools::md5sum(files)),
                      stringsAsFactors=FALSE)
  message("WDI source: ",if(basename(wdi[["wdi_country_year"]])=="wdi_country_year.csv")
    "original API snapshot" else "frozen panel projection")
  c(files,write_validated_parquet(audit,file.path(out,"input-audit.parquet")))
}

interpretation_named <- function(files, required, extension=".parquet") {
  index <- match(paste0(required,extension),basename(files))
  stopifnot(!anyNA(index),!anyDuplicated(basename(files)),all(file.exists(files[index])))
  setNames(unname(files[index]),required)
}

interpretation_model_files <- function() {
  required <- c("country_fit","country_fe","country_summ","country_ir")
  files <- file.path("output/redesign/replication_exhibits/tables",paste0(required,".parquet"))
  stopifnot(all(file.exists(files)))
  files
}

interpretation_model_reference <- function() {
  reference_paths(c("country_fit","country_fe","country_summ","country_ir"))
}

compare_interpretation_table <- function(path,ref,keys) {
  nm <- sub("\\.parquet$","",basename(path))
  x <- nanoparquet::read_parquet(path)
  classes <- vapply(x,function(z) {
    if(is.character(z) || is.factor(z)) "character"
    else if(is.object(z)) stop("Unexpected class: ",nm," / ",paste(class(z),collapse="/"))
    else if(is.integer(z)) "integer"
    else if(is.double(z)) "numeric"
    else if(is.logical(z)) "logical"
    else stop("Unexpected scalar type: ",nm)
  },character(1))
  for(k in names(x)) if(is.factor(x[[k]])) x[[k]] <- as.character(x[[k]])
  y <- nanoparquet::read_parquet(ref)
  if(!identical(names(x),names(y)) || !identical(dim(x),dim(y)))
    stop("Shape or column-name mismatch: ",nm)
  production_key(x,keys); production_key(y,keys)
  x <- x[do.call(order,x[keys]),,drop=FALSE]
  y <- y[do.call(order,y[keys]),,drop=FALSE]
  rows <- lapply(names(x),function(k) {
    a <- x[[k]]; b <- y[[k]]
    if(!identical(is.na(a),is.na(b))) stop("Missingness mismatch: ",nm," / ",k)
    keep <- !is.na(a); maximum <- 0
    if(is.numeric(a) && is.numeric(b)) {
      stopifnot(all(is.finite(a[keep])),all(is.finite(b[keep])))
      delta <- abs(a[keep]-b[keep])
      if(length(delta)) maximum <- max(delta)
      if(any(delta>1e-10+1e-12*abs(b[keep])))
        stop("Numeric mismatch: ",nm," / ",k," / max abs ",maximum)
    } else if(any(keep) && !identical(a[keep],b[keep])) stop("Label mismatch: ",nm," / ",k)
    data.frame(table=nm,column=k,rows=nrow(x),missing=sum(!keep),
               max_abs_difference=maximum,stringsAsFactors=FALSE)
  })
  message("PASS: ",nm," (",nrow(x)," rows)")
  do.call(rbind,rows)
}

verify_interpretation_model <- function(files,reference) {
  names <- c("country_fit","country_fe","country_summ","country_ir")
  a <- interpretation_named(files,names)
  b <- interpretation_named(reference,names,".parquet")
  keys <- exhibit_table_keys()
  for(nm in names) compare_interpretation_table(a[[nm]],b[[nm]],keys[[nm]])
  TRUE
}

publish_interpretation_stage <- function(tmp,out,stage,nt,nf) {
  interpretation_output_guard(out)
  tables <- sort(list.files(file.path(tmp,"tables"),full.names=TRUE))
  figures <- sort(list.files(file.path(tmp,"figures"),full.names=TRUE))
  stopifnot(length(tables)==nt,length(figures)==nf,
            all(endsWith(tables,".parquet")),all(endsWith(figures,".svg")),
            all(file.info(c(tables,figures))$size>0))
  dest <- file.path(out,stage)
  paths <- character()
  for(folder in c("tables","figures")) {
    src <- if(folder=="tables") tables else figures
    d <- file.path(dest,folder)
    dir.create(d,recursive=TRUE,showWarnings=FALSE)
    stopifnot(all(file.copy(src,d,overwrite=TRUE)))
    paths <- c(paths,file.path(d,basename(src)))
  }
  paths
}

verify_interpretation_stage <- function(paths,reference,out,stage) {
  keys <- interpretation_keys()
  nm <- if(stage=="external") names(keys)[1:8] else names(keys)[9:14]
  a <- interpretation_named(paths,nm)
  b <- interpretation_named(reference,nm,".parquet")
  stopifnot(sum(endsWith(paths,".parquet"))==length(nm))
  audit <- do.call(rbind,lapply(nm,function(k)
    compare_interpretation_table(a[[k]],b[[k]],keys[[k]])))
  write_validated_parquet(audit,file.path(out,stage,"table-verification.parquet"))
}

verify_interpretation_collection <- function(external,mechanisms,external_audit,mechanism_audit,out) {
  x <- rbind(nanoparquet::read_parquet(external_audit),
             nanoparquet::read_parquet(mechanism_audit))
  stopifnot(setequal(x$table,names(interpretation_keys())))
  production_key(x,c("table","column"))
  figures <- c(external,mechanisms)
  figures <- figures[endsWith(figures,".svg")]
  expected <- paste0(c("engels_law","ag_log_growth_sd_domestic","food_production_growth_sd_domestic",
    "historical_food_external","historical_headline_external","historical_observed_c_centered",
    "historical_observed_y_centered","exposure","food_share_impact","price_decomposition",
    "block_volatility","joint_support_ratios","sen_mrt_historical_s1"),".svg")
  stopifnot(length(figures)==13L,setequal(basename(figures),expected),
            all(file.info(figures)$size>0),
            all(vapply(figures,function(p)
              any(grepl("<svg",readLines(p,n=10L,warn=FALSE),fixed=TRUE)),logical(1))))
  inv <- data.frame(figure=basename(figures),bytes=file.info(figures)$size,
                    md5=unname(tools::md5sum(figures)),stringsAsFactors=FALSE)
  message("PASS: 14 reference tables and 13 generated SVGs")
  c(write_validated_parquet(x,file.path(out,"table-verification.parquet")),
    write_validated_parquet(inv,file.path(out,"figure-inventory.parquet")))
}
