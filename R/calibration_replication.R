# Input provenance and numerical gates for the final calibration.
calibration_sources <- function() {
  source_paths(c("final_model_calibration_inputs","pwt_growth_endpoints_2009_2023",
    "asut_input_share_summary","country_calibration_targets",
    "revised_price_process_targets","selected_consumption_observations",
    "disjoint_price_indices","conventional_priors","likelihood_preflight"))
}

calibration_reference_paths <- function() {
  reference_paths(c("final_country_parameters","country_steady_state",
    "sectoral_steady_state","steady_state_residuals","target_comparison",
    "growth_calibration_comparison","external_balance_comparison",
    "estimation_sample","estimation_specifications"))
}

calibration_keys <- function() list(
  final_country_parameters="iso3c",country_steady_state="iso3c",
  sectoral_steady_state=c("iso3c","sector"),
  steady_state_residuals=c("iso3c","scenario","condition"),
  target_comparison="iso3c",growth_calibration_comparison="iso3c",
  external_balance_comparison="iso3c",estimation_sample="iso3c",
  estimation_specifications=c("spec","parameter")
)

calibration_output_guard <- function(out) {
  normal <- function(p) normalizePath(p,winslash="/",mustWork=FALSE)
  stopifnot(identical(normal(out),normal("output/redesign/replication_calibration")))
}

calibration_logical <- function(x) {
  x <- tolower(as.character(x))
  stopifnot(!anyNA(x),all(x %in% c("true","false")))
  x=="true"
}

read_calibration_snapshot <- function(path) {
  stopifnot(file.exists(path),endsWith(path,".parquet"))
  snapshot <- nanoparquet::read_parquet(path)
  stopifnot(nrow(snapshot)>0L,!anyDuplicated(names(snapshot)))
  for (column_name in intersect(c("pass","package_full_sample","estimated"),names(snapshot))) {
    if (!is.logical(snapshot[[column_name]])) {
      snapshot[[column_name]] <- calibration_logical(snapshot[[column_name]])
    }
  }
  snapshot
}

stage_calibration_inputs <- function(files,out,locks) {
  calibration_output_guard(out)
  src <- calibration_sources()
  stopifnot(length(files)==length(src),setequal(unname(files),unname(src)),
            all(file.exists(c(src,locks))))
  hash <- unname(tools::md5sum(src))
  stopifnot(!anyNA(hash))
  rows <- integer(length(src)); cols <- integer(length(src))
  output <- character(length(src))
  keys <- list(final_model_calibration_inputs="iso3c",
    pwt_growth_endpoints_2009_2023="iso3c",asut_input_share_summary="iso3c",
    country_calibration_targets="iso3c",revised_price_process_targets="iso3c",
    selected_consumption_observations=c("iso3c","year"),
    disjoint_price_indices=c("iso3c","year"),conventional_priors="parameter",
    likelihood_preflight=c("iso3c","point"))
  for(i in seq_along(src)) {
    nm <- names(src)[i]
    x <- read_calibration_snapshot(src[[i]])
    production_key(x,keys[[nm]])
    rows[i] <- nrow(x); cols[i] <- ncol(x)
    output[i] <- write_validated_parquet(x,file.path(out,"inputs",paste0(nm,".parquet")))
  }
  stopifnot(identical(hash,unname(tools::md5sum(src))))
  a <- data.frame(input=names(src),source=unname(src),parquet=basename(output),
    rows=rows,columns=cols,source_md5=hash,parquet_md5=unname(tools::md5sum(output)),
    stringsAsFactors=FALSE)
  c(output,write_validated_parquet(a,file.path(out,"input-audit.parquet")))
}

calibration_named <- function(files,required,extension=".parquet") {
  ix <- match(paste0(required,extension),basename(files))
  stopifnot(!anyNA(ix),!anyDuplicated(basename(files)),all(file.exists(files[ix])))
  setNames(unname(files[ix]),required)
}

verify_calibration_tables <- function(generated,refs,out) {
  names <- names(calibration_keys())[1:7]
  a <- calibration_named(generated,names)
  b <- calibration_named(refs,names,".parquet")
  keys <- calibration_keys()
  z <- do.call(rbind,lapply(names,function(k)
    compare_interpretation_table(a[[k]],b[[k]],keys[[k]])))
  r <- nanoparquet::read_parquet(a[["steady_state_residuals"]])
  stopifnot(nrow(r)==2058L,length(unique(r$scenario))==7L,
    length(unique(r$condition))==21L,max(abs(r$residual))<1e-10)
  message("Maximum analytical equilibrium residual: ",format(max(abs(r$residual)),digits=12))
  write_validated_parquet(z,file.path(out,"calibration-verification.parquet"))
}

construct_production_estimation_inputs <- function(inputs,calibration,verified,out) {
  calibration_output_guard(out)
  stopifnot(file.exists(verified))
  read <- function(nm) nanoparquet::read_parquet(inputs[[nm]])
  # Use the exact archived calibration values as supplied to production,
  # rather than subtly different full-precision R recalculations. The
  # independent recalculation has already passed the reference comparison.
  cal <- nanoparquet::read_parquet(calibration[["production_country_parameters"]])
  macro <- read("selected_consumption_observations")
  prices <- read("disjoint_price_indices")
  pre <- read("likelihood_preflight")
  prior <- read("conventional_priors")
  targets <- read("revised_price_process_targets")
  co <- production_countries()
  pre <- pre[pre$point=="baseline",,drop=FALSE]
  production_key(cal,"iso3c"); production_key(pre,"iso3c")
  stopifnot(nrow(macro)==226L,nrow(prices)==252L,
    nrow(cal)==14L,nrow(pre)==14L,nrow(targets)==14L,
    setequal(macro$iso3c,co),setequal(prices$iso3c,co),
    setequal(cal$iso3c,co),setequal(pre$iso3c,co),setequal(targets$iso3c,co),
    all(pre$pass),all(pre$package_full_sample),all(pre$missing_price_cells==0),
    all(macro$selected_series=="g_c_from_pc_kd"))
  production_key(macro,c("iso3c","year")); production_key(prices,c("iso3c","year"))
  production_key(targets,"iso3c")
  observations <- summaries <- processes <- vector("list",length(co))
  for(i in seq_along(co)) {
    k <- co[i]
    m <- macro[macro$iso3c==k,]; m <- m[order(m$year),]
    p <- prices[prices$iso3c==k,]; p <- p[order(p$year),]
    a <- cal[cal$iso3c==k,]; chk <- pre[pre$iso3c==k,]
    q <- targets[targets$iso3c==k,]
    first <- if(k=="CIV") 2016L else if(k=="ETH") 2012L else 2008L
    stopifnot(identical(as.integer(m$year),first:2024),
      identical(as.integer(p$year),2007:2024),
      all(is.finite(m$g_y)),all(is.finite(m$g_c_direct)),
      all(is.finite(as.matrix(p[c("log_m","log_x","growth_m","growth_x")]))))
    levels <- as.matrix(p[c("log_m","log_x")])
    lag <- levels[-nrow(levels),,drop=FALSE]
    now <- levels[-1L,,drop=FALSE]
    rho <- colSums(lag*now)/colSums(lag^2)
    innovation <- now-sweep(lag,2,rho,"*")
    omega <- crossprod(innovation)/nrow(innovation)
    expected <- matrix(c(a$sigma_M^2,a$sigma_MX,a$sigma_MX,a$sigma_X^2),2L)
    stopifnot(max(abs(rho-c(a$rho_M,a$rho_X)))<1e-9,
      max(abs(omega-expected))<1e-9,all(abs(rho)<1),
      min(eigen(omega,symmetric=TRUE,only.values=TRUE)$values)>0)
    process <- data.frame(iso3c=k,n_transitions=nrow(innovation),
      rho_M=unname(rho[1]),rho_X=unname(rho[2]),
      sigma_M=sqrt(omega[1,1]),sigma_X=sqrt(omega[2,2]),sigma_MX=omega[1,2])
    for(v in c("rho_M","rho_X","sigma_M","sigma_X","sigma_MX"))
      stopifnot(abs(process[[v]]-q[[v]])<1e-9)
    stopifnot(q$n_transitions==nrow(innovation))
    processes[[i]] <- process
    j <- match(m$year,p$year)
    my <- mean(m$g_y); mc <- mean(m$g_c_direct)
    stopifnot(!anyNA(j),abs(my-chk$mean_y)<1e-12,abs(mc-chk$mean_c)<1e-12,
      abs(log(a$g)-chk$log_g)<1e-12,chk$n_macro==nrow(m),
      chk$first_year==first,chk$last_year==2024L,
      chk$package_n==nrow(m),chk$package_first_year==first,
      chk$package_last_year==2024L)
    observations[[i]] <- data.frame(iso3c=k,year=as.integer(m$year),
      g_y_raw=m$g_y,g_c_raw=m$g_c_direct,g_y=m$g_y-my,g_c=m$g_c_direct-mc,
      lp_M=p$log_m[j],lp_X=p$log_x[j],growth_m=p$growth_m[j],growth_x=p$growth_x[j])
    summaries[[i]] <- data.frame(iso3c=k,first_year=first,last_year=2024L,n=nrow(m),
      mean_y=my,mean_c=mc,price_missing=0L)
  }
  obs <- do.call(rbind,observations)
  sample <- do.call(rbind,summaries)
  process <- do.call(rbind,processes)
  production_key(obs,c("iso3c","year")); production_key(sample,"iso3c")
  production_key(process,"iso3c")
  stopifnot(nrow(obs)==226L,sum(sample$n)==226L,nrow(process)==14L,
    all(is.finite(as.matrix(obs[-1L]))))
  pars <- c("rho_A","rho_T","sigma_A","sigma_T","phi_K","phi_B")
  stopifnot(identical(prior$parameter,pars),
    identical(prior$distribution,c("Beta","Beta","InverseGamma","InverseGamma","Gamma","Gamma")),
    identical(as.numeric(prior$hyper1),c(3,3,3,3,2,2)),
    identical(as.numeric(prior$hyper2),c(1.5,1.5,.09,.09,3.3,.03)))
  specs <- do.call(rbind,lapply(c("S1","S2"),function(sp)
    data.frame(spec=sp,parameter=pars,
      estimated=pars %in% c(pars[1:4],if(sp=="S2") "phi_B"),
      stringsAsFactors=FALSE)))
  tables <- list(estimation_sample=sample,estimation_specifications=specs,
    likelihood_observations=obs,foreign_price_process=process)
  vapply(names(tables),function(k)
    write_validated_parquet(tables[[k]],file.path(out,"estimation",paste0(k,".parquet"))),
    character(1),USE.NAMES=FALSE)
}

stage_production_calibration <- function(refs,out,verified) {
  calibration_output_guard(out)
  stopifnot(file.exists(verified))
  nms <- c("final_country_parameters","sectoral_steady_state")
  src <- calibration_named(refs,nms,".parquet")
  # Keep production snapshots separate from independently recomputed values.
  # Historical Julia signatures and original CSVs remain untouched.
  hashes <- unname(tools::md5sum(src))
  files <- vapply(seq_along(src),function(i) {
    x <- read_calibration_snapshot(src[[i]])
    stopifnot(nrow(x)==c(14L,56L)[i])
    write_validated_parquet(x,file.path(out,"production",paste0(names(src)[i],".parquet")))
  },character(1))
  stopifnot(identical(hashes,unname(tools::md5sum(src))))
  a <- data.frame(source=unname(src),parquet=basename(files),
    source_md5=hashes,parquet_md5=unname(tools::md5sum(files)),stringsAsFactors=FALSE)
  c(files,write_validated_parquet(a,file.path(out,"production-audit.parquet")))
}

verify_estimation_inputs <- function(generated,refs,calibration_audit,out) {
  a <- calibration_named(generated,c("estimation_sample","estimation_specifications",
    "likelihood_observations","foreign_price_process"))
  b <- calibration_named(refs,c("estimation_sample","estimation_specifications"),".parquet")
  sample <- compare_interpretation_table(a[["estimation_sample"]],b[["estimation_sample"]],"iso3c")
  # Julia writes lowercase booleans; compare explicit decoded values.
  x <- nanoparquet::read_parquet(a[["estimation_specifications"]])
  y <- read_calibration_snapshot(b[["estimation_specifications"]])
  k <- c("spec","parameter")
  production_key(x,k); production_key(y,k)
  stopifnot(identical(names(x),names(y)),identical(dim(x),dim(y)),nrow(x)==12L)
  x <- x[do.call(order,x[k]),,drop=FALSE]; y <- y[do.call(order,y[k]),,drop=FALSE]
  stopifnot(same_parquet_data(x,y))
  specifications <- data.frame(table="estimation_specifications",column=names(x),
    rows=nrow(x),missing=0L,max_abs_difference=0,stringsAsFactors=FALSE)
  r <- rbind(nanoparquet::read_parquet(calibration_audit),sample,specifications)
  production_key(r,c("table","column"))
  stopifnot(setequal(r$table,names(calibration_keys())),
    nrow(nanoparquet::read_parquet(a[["likelihood_observations"]]))==226L,
    nrow(nanoparquet::read_parquet(a[["foreign_price_process"]]))==14L)
  message("PASS: seven calibration tables, estimation sample, specification registry")
  write_validated_parquet(r,file.path(out,"table-verification.parquet"))
}
