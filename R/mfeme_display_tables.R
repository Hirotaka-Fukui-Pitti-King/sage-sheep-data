# Restore all 94 display tables from verified Parquet, preserving the frozen
# row/column definitions and testing every cell against its earlier rounding.


mfeme_tables <- function() {
  ex <- "output/redesign/replication_exhibits/tables"
  cal <- "output/redesign/replication_calibration/calibration"
  mech <- "output/redesign/replication_interpretation/mechanisms/tables"
  check <- function(p,n) {
    x <- nanoparquet::read_parquet(p)
    stopifnot(length(unique(x$table))==n,all(is.finite(x$max_abs_difference)))
  }
  check("output/redesign/replication_exhibits/fresh-comparison.parquet",20L)
  check("output/redesign/replication_calibration/table-verification.parquet",9L)
  check("output/redesign/replication_interpretation/fresh-comparison.parquet",14L)
  read <- function(root,n) nanoparquet::read_parquet(file.path(root,paste0(n,".parquet")))
  load <- function(n) read(ex,n)
  co <- production_countries()
  specs <- c("S1","S2")
  pars <- c("rho_A","rho_T","sigma_A","sigma_T","phi_B","s_A","s_T","h_A","h_T")
  metrics <- c("y_sd","c_sd","ratio","yc_corr","y_ac1","c_ac1","c_m_corr","c_x_corr")
  shocks <- c("A","T","M_first","X_residual","external_share")
  vol <- c("external_c_sd","domestic_c_sd","floor")
  a <- read(cal,"target_comparison")
  a <- a[match(co,a$iso3c),]
  stopifnot(identical(a$iso3c,co))
  summary_rows <- function(x) {
    stopifnot(nrow(x)==14L,all(is.finite(x)))
    rbind(x,colMeans(x),apply(x,2,median),apply(x,2,sd))
  }
  one <- function(x,sp,key,v,field) {
    z <- x[x$spec==sp & x[[key]]==v,,drop=FALSE]
    stopifnot(nrow(z)==1L)
    z[[field]]
  }
  summary <- function(d,key,vals,sp) {
    z <- d[d$spec==sp,,drop=FALSE]
    z <- z[match(vals,z[[key]]),,drop=FALSE]
    stopifnot(identical(as.character(z[[key]]),as.character(vals)))
    as.matrix(z[c("mean","median","sd")])
  }
  wide <- function(d,key,vals,sp,value="median") {
    x <- vapply(vals,function(k) {
      z <- d[d$spec==sp & d[[key]]==k,,drop=FALSE]
      stopifnot(nrow(z)==14L,setequal(z$iso3c,co),!anyDuplicated(z$iso3c))
      z[[value]][match(co,z$iso3c)]
    },numeric(14))
    summary_rows(x)
  }
  pc <- load("p_cross"); fc <- load("f_cross")
  prc <- load("pred_cross"); oc <- load("obs_cross")
  fec <- load("fe_cross"); fec <- fec[fec$horizon=="long_run",]
  fe <- load("country_fe"); fe <- fe[fe$horizon=="long_run",]
  ir <- load("country_ir"); irc <- load("ir_cross")
  summ <- load("country_parameter_diagnostics")
  sdg <- load("country_sdg")
  dat <- load("country_data"); fit <- load("country_fit"); pred <- load("country_pred")
  budget <- read(mech,"impact_budget_decomposition")
  support <- read(mech,"common_support_diagnostics")
  main <- list()
  main[["tbl-food-main-assessment"]] <- rbind(
    t(vapply(metrics[1:5][c(1,2,3,4,NA_integer_)],function(k) {
      if(is.na(k)) k <- "c_m_corr"
      c(one(oc,"S1","quantity",k,"median"),
        one(fc,"S1","quantity",k,"median"),one(fc,"S2","quantity",k,"median"))
    },numeric(3))),
    c(NA_real_,one(fec[fec$variable=="g_c",],"S1","shock","external_share","median"),
      one(fec[fec$variable=="g_c",],"S2","shock","external_share","median")),
    c(NA_real_,one(fec[fec$variable=="g_y",],"S1","shock","external_share","median"),
      one(fec[fec$variable=="g_y",],"S2","shock","external_share","median")))
  main[["tbl-food-impact-budget"]] <- vapply(specs,function(sp) {
    z <- budget[budget$spec==sp,]
    stopifnot(nrow(z)==14L,setequal(z$iso3c,co))
    c(mean(z$factor_income),mean(z$investment_gdp),-mean(z$borrowing_gdp),
      mean(z$nominal_consumption_gdp))
  },numeric(4))
  out <- list()
  out[["tbl-food-calibration-exposure"]] <- summary_rows(100*as.matrix(a[c("alpha_F","d_abs","omega_M","m","x")]))
  out[["tbl-food-calibration-gaps"]] <- summary_rows(100*as.matrix(a[c("TB_data","TB_BGP","HH_gap","I_gap")]))
  for(sp in specs) {
    s <- tolower(sp)
    ks <- pars[if(sp=="S1") 1:4 else 1:5]
    out[[paste0("tbl-food-param-summary-",s)]] <- summary(pc,"parameter",ks,sp)
    for(k in c("population","predictive","data"))
      out[[paste("tbl-food-fit-summary",s,k,sep="-")]] <- summary(
        switch(k,population=fc,predictive=prc,data=oc),"quantity",metrics,sp)
    out[[paste0("tbl-food-vol-summary-",s)]] <- summary(fc,"quantity",vol,sp)
    for(v in c("g_y","g_c"))
      out[[paste("tbl-food-fevd-summary",s,v,sep="-")]] <- summary(fec[fec$variable==v,],"shock",shocks,sp)
    diag <- t(vapply(co,function(k) {
      d <- summ[summ$spec==sp & summ$iso3c==k & summ$parameter %in% ks,]
      e <- sdg[sdg$spec==sp & sdg$iso3c==k,]
      stopifnot(nrow(d)==length(ks),nrow(e)==4L)
      c(max(d$rhat),min(d$bulk_ess),min(d$tail_ess),min(d$ess_fraction),
        max(d$mcse_fraction),min(e$ebfmi))
    },numeric(6)))
    out[[paste0("tbl-food-hmc-diagnostics-",s)]] <- summary_rows(diag)
    out[[paste0("tbl-food-param-",s)]] <- wide(summ,"parameter",ks,sp)
    for(k in c("data","population","predictive")) for(g in list(metrics[1:4],metrics[5:8]))
      out[[paste("tbl-food-fit",s,k,g[1],sep="-")]] <- wide(
        switch(k,data=dat,population=fit,predictive=pred),"quantity",g,sp,
        if(k=="data") "observed" else "median")
    for(v in c("g_y","g_c"))
      out[[paste("tbl-food-fevd",s,v,sep="-")]] <- wide(fe[fe$variable==v,],"shock",shocks,sp)
    out[[paste0("tbl-food-external-",s)]] <- wide(fit,"quantity",vol,sp)
    for(k in c(shocks[1:4],"pure_M_1pct","pure_X_1pct")) {
      key <- tolower(gsub("_","-",k))
      out[[paste("tbl-food-impact",s,key,sep="-")]] <- wide(
        ir[ir$shock==k & ir$horizon==0 & ir$unit=="percent deviation",],
        "variable",c("C","GDP_real","I","N"),sp)
      for(v in c("C","GDP_real")) {
        z <- irc[irc$spec==sp & irc$shock==k & irc$variable==v &
          irc$unit=="percent deviation",]
        z <- z[match(c(0,1,2,5,10,20),z$horizon),]
        stopifnot(identical(as.integer(z$horizon),c(0L,1L,2L,5L,10L,20L)))
        out[[paste("tbl-food-irf-summary",s,key,tolower(gsub("_","-",v)),sep="-")]] <-
          as.matrix(z[c("mean","median","sd")])
      }
    }
    for(k in c(ks,pars[6:9])) {
      z <- summ[summ$spec==sp & summ$parameter==k,]
      stopifnot(nrow(z)==14L,setequal(z$iso3c,co))
      z <- z[match(co,z$iso3c),]
      out[[paste("tbl-food-param-detail",s,tolower(gsub("_","-",k)),sep="-")]] <-
        as.matrix(z[c("mean","median","sd","q05","q95")])
    }
  }
  z <- support[support$start==2008 & support$support=="joint",]
  ratios <- sapply(c("food","consumption"),function(o)
    sapply(specs,function(sp) {
      t <- z[z$outcome==o & z$spec==sp,]
      stopifnot(nrow(t)==14L,setequal(t$iso3c,co))
      t$ratio[match(co,t$iso3c)]
    }),simplify="matrix")
  ratios <- matrix(ratios,nrow=14L)
  yrs <- z[z$outcome=="food" & z$spec=="S1",]
  yrs <- yrs$n[match(co,yrs$iso3c)]
  out[["tbl-food-external-diagnostic"]] <- cbind(c(yrs,rep(NA_real_,3)),summary_rows(ratios))
  stopifnot(length(main)==2L,length(out)==92L,!anyDuplicated(names(out)))
  c(main,out)
}


write_mfeme_display_tables <- function(inputs, verification, layout_file) {
  stopifnot(all(file.exists(c(inputs, verification, layout_file))))
  tables <- mfeme_tables()
  layout <- nanoparquet::read_parquet(layout_file)
  stopifnot(nrow(layout)==4569L,setequal(layout$table_id,names(tables)))
  production_key(layout,c("table_id","row","column"))
  vapply(names(tables), function(id) {
    values <- tables[[id]]
    cells <- layout[layout$table_id==id,,drop=FALSE]
    stopifnot(nrow(cells)==length(values),max(cells$row)==nrow(values),max(cells$column)==ncol(values))
    cells$value <- values[cbind(cells$row,cells$column)]
    cells$replicated_display <- vapply(seq_len(nrow(cells)),function(i) {
      value <- cells$value[i]
      if (is.na(value)) return("--")
      if (cells$column_label[i] == "Years") return(as.character(as.integer(value)))
      formatted <- publication_number(value,"latex")
      if (value!=0 && abs(value)<0.001) paste0("$",formatted,"$") else formatted
    },character(1))
    cells$display_matches <- cells$replicated_display==cells$paper_display
    write_validated_parquet(cells,file.path("output/redesign/display_tables",paste0(id,".parquet")))
  }, character(1), USE.NAMES=FALSE)
}
