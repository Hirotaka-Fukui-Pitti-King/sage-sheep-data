# Reproduce frozen economic diagnostics; no API calls, estimation or CSV writes.
analyze_economic_interpretation <- function(inputs, model, destination, locks, verified) {
  stopifnot(isTRUE(verified),all(file.exists(locks)))
  if(!requireNamespace("ggplot2",quietly=TRUE) || !capabilities("cairo"))
    stop("The locked ggplot2 and Cairo SVG support are required")
  library(ggplot2)
  interpretation_output_guard(destination)
  tmp <- tempfile("economic-interpretation-")
  out <- file.path(tmp,"tables"); fig <- file.path(tmp,"figures")
  dir.create(out,recursive=TRUE); dir.create(fig,recursive=TRUE)
  on.exit(unlink(tmp,recursive=TRUE),add=TRUE)
  codes <- strsplit("BFA CIV CMR ETH GHA GIN GMB KEN MDG MRT SEN TZA UGA ZAF"," ")[[1]]
  rd <- function(path) nanoparquet::read_parquet(path)
  write <- function(x,n) write_validated_parquet(x,file.path(out,paste0(n,".parquet")))
  unique_key <- function(d,k) {
    stopifnot(all(k %in% names(d)),!anyNA(d[k]),!anyDuplicated(d[k]));d
  }
  join <- function(x,y,k) {
    unique_key(y,k)
    z <- merge(x,y,by=k,all.x=TRUE,sort=FALSE)
    stopifnot(nrow(z)==nrow(x));z
  }
  safe_mean <- function(x) if(any(is.finite(x))) mean(x[is.finite(x)]) else NA_real_
  safe_median <- function(x) if(any(is.finite(x))) median(x[is.finite(x)]) else NA_real_
  safe_sd <- function(x) if(sum(is.finite(x))>=2) sd(x[is.finite(x)]) else NA_real_
  safe_cor <- function(x,y,method="pearson",min_n=3L) {
    ok <- is.finite(x)&is.finite(y)
    if(sum(ok)<min_n || sd(x[ok])==0 || sd(y[ok])==0) return(NA_real_)
    cor(x[ok],y[ok],method=method)
  }
  dlog <- function(x,year) {
    v <- rep(NA_real_,length(x))
    if(length(x)<2L) return(v)
    i <- which(diff(year)==1L & is.finite(head(x,-1)) & is.finite(tail(x,-1)) &
        head(x,-1)>0 & tail(x,-1)>0)
    v[i+1L] <- 100*(log(x[i+1L])-log(x[i]))
    v
  }
  manifest <- rd(inputs[["wdi_indicator_manifest"]])
  stopifnot(nrow(manifest)==21L,!anyDuplicated(manifest$variable))
  w <- unique_key(rd(inputs[["wdi_country_year"]]),c("iso3c","year"))
  stopifnot(nrow(w)==252L,setequal(w$iso3c,codes),setequal(w$year,2007:2024))
  w <- w[order(w$iso3c,w$year),]
  w <- do.call(rbind,lapply(split(w,w$iso3c),function(d) {
    stopifnot(identical(as.integer(d$year),2007:2024))
    d$ag_log_growth <- dlog(d$ag_real,d$year)
    d$food_production_growth <- dlog(d$food_production,d$year)
    d$api_c_growth <- dlog(d$consumption_pc,d$year)
    d$cpi_growth <- dlog(d$cpi,d$year)
    d$fx_growth <- dlog(d$fx,d$year)
    d$deflator_growth <- dlog(d$gdp_deflator,d$year)
    d$trade_open <- d$exports+d$imports
    d
  }))
  # Preserve original estimation data exactly, even when the new API vintage
  # revises WDI national accounts. Growth series below are expressed in pp.
  s <- rd(inputs[["selected_consumption_observations"]])
  s <- s[s$iso3c %in% codes & s$year<=2024 & s$year>=2008 &
         (s$iso3c!="CIV"|s$year>=2016)&(s$iso3c!="ETH"|s$year>=2012),]
  s <- unique_key(s,c("iso3c","year"))
  stopifnot(nrow(s)==226L,all(is.finite(s$g_y)),all(is.finite(s$g_c_direct)),
            all(s$selected_series=="g_c_from_pc_kd"))
  s <- data.frame(iso3c=s$iso3c,year=s$year,observed_y=100*s$g_y,
                  observed_c=100*s$g_c_direct)
  p <- unique_key(rd(inputs[["disjoint_price_indices"]]),c("iso3c","year"))
  cal <- unique_key(rd(inputs[["final_country_parameters"]]),"iso3c")
  stopifnot(setequal(cal$iso3c,codes))
  p <- p[p$iso3c %in% codes & p$year %in% 2007:2024,]
  stopifnot(nrow(p)==252L,all(is.finite(p$log_m)),all(is.finite(p$log_x)))
  # The pre-existing FAOSTAT CPI panel contains annual growth constructed from
  # complete calendar years. Reuse ONLY its observed price columns; never use
  # its old model price basket, exposure, or estimated transmission.
  fao <- rd(inputs[["domestic_food_price_passthrough_panel"]])
  fao <- unique_key(fao[c("iso3c","year","food_cpi","general_cpi","dlog_food_cpi","dlog_general_cpi")],c("iso3c","year"))
  m <- rd(inputs[["annual_commodity_real_prices"]])
  m <- m[m$year %in% 2007:2024,]
  muv <- do.call(rbind,lapply(split(m,m$year),function(d) {
    x <- d$dlog_muv[is.finite(d$dlog_muv)]
    if(length(x)) stopifnot(max(x)-min(x)<1e-10)
    data.frame(year=d$year[1],muv_growth=if(length(x)) 100*x[1] else NA_real_)
  }))
  panel <- join(join(join(join(w,p,c("iso3c","year")),s,c("iso3c","year")),fao,c("iso3c","year")),muv,"year")
  panel <- panel[order(panel$iso3c,panel$year),]
  panel$estimation_window <- is.finite(panel$observed_c)
  stopifnot(sum(panel$estimation_window)==226)
  # Model prices use the international manufactures (MUV) numeraire.
  # Official exchange rates are annual averages; this conversion is approximate.
  panel$food_external <- 100*panel$dlog_food_cpi-panel$fx_growth-panel$muv_growth
  panel$headline_external <- panel$cpi_growth-panel$fx_growth-panel$muv_growth
  panel$fao_headline_external <- 100*panel$dlog_general_cpi-panel$fx_growth-panel$muv_growth
  panel$food_relative_headline <- 100*(panel$dlog_food_cpi-panel$dlog_general_cpi)
  panel$import_growth <- 100*panel$growth_m
  panel$export_growth <- 100*panel$growth_x
  panel$api_consumption_revision <- panel$api_c_growth-panel$observed_c
  write(panel,"country_year_panel")
  write(manifest,"wdi_indicator_manifest")
  # Production-only country summaries.
  fits <- rd(model[["country_fit"]])
  fe <- rd(model[["country_fe"]])
  par <- rd(model[["country_summ"]])
  ir <- rd(model[["country_ir"]])
  wide <- function(d,key,values,value="median") {
    x <- expand.grid(iso3c=codes,spec=c("S1","S2"),stringsAsFactors=FALSE)
    for(k in values) {
      z <- d[d[[key]]==k,c("iso3c","spec",value)]
      names(z)[3] <- k
      x <- join(x,z,c("iso3c","spec"))
    }
    x
  }
  cf <- wide(fits,"quantity",c("y_sd","c_sd","external_c_sd","domestic_c_sd","floor"))
  cp <- wide(par,"parameter",c("rho_A","rho_T","sigma_A","sigma_T"))
  cs <- fe[fe$variable=="g_c" & fe$horizon=="long_run" & fe$shock=="external_share",
            c("iso3c","spec","median")]
  names(cs)[3] <- "foreign_share"
  imp <- ir[ir$variable=="C" & ir$shock=="pure_M_1pct" & ir$horizon==0,
            c("iso3c","spec","median")]
  names(imp)[3] <- "consumption_impact"
  x <- join(join(join(cf,cp,c("iso3c","spec")),cs,c("iso3c","spec")),imp,c("iso3c","spec"))
  stopifnot(nrow(x)==28L,all(is.finite(as.matrix(x[-c(1,2)]))))
  # Historical foreign-only contribution: convolve posterior MEAN pure-price IRFs
  # with actual innovations reconstructed from the fixed AR(1) process.
  # Both innovations enter jointly; zero state before 2008. This is a linear
  # conditional path, not a new FEVD, fitted full-sample prediction or causal
  # estimate. Means commute with the finite linear convolution.
  hist <- list()
  for(co in codes) for(sp in c("S1","S2")) {
    a <- cal[cal$iso3c==co,]
    d <- p[p$iso3c==co,];d <- d[order(d$year),]
    stopifnot(identical(as.integer(d$year),2007:2024))
    lagged <- cbind(head(d$log_m,-1),head(d$log_x,-1))
    current <- cbind(tail(d$log_m,-1),tail(d$log_x,-1))
    rho <- colSums(lagged*current)/colSums(lagged^2)
    stopifnot(max(abs(rho-c(a$rho_M,a$rho_X)))<1e-9)
    innovations <- current-sweep(lagged,2,c(a$rho_M,a$rho_X),"*")
    omega <- crossprod(innovations)/nrow(innovations)
    target <- matrix(c(a$sigma_M^2,a$sigma_MX,a$sigma_MX,a$sigma_X^2),2,2)
    stopifnot(max(abs(omega-target))<1e-9)
    u <- innovations/.01
    z <- data.frame(iso3c=co,spec=sp,year=2008:2024)
    for(v in c("P_F","P_C","g_y","g_c")) {
      response <- numeric(nrow(u))
      for(j in 1:2) {
        shock <- c("pure_M_1pct","pure_X_1pct")[j]
        k <- ir[ir$iso3c==co & ir$spec==sp & ir$variable==v & ir$shock==shock,]
        k <- k[order(k$horizon),]
        stopifnot(identical(as.integer(k$horizon),0:20),
                  all(is.finite(k$mean)),all(k$unit==(if(v %in% c("g_y","g_c")) "percentage points" else "percent deviation")))
        for(t in seq_len(nrow(u))) response[t] <- response[t]+sum(u[seq_len(t),j]*k$mean[t:1])
      }
      z[[paste0("model_",v)]] <- if(v %in% c("P_F","P_C")) diff(c(0,response)) else response
    }
    hist[[paste(co,sp)]] <- z
  }
  hist <- join(do.call(rbind,hist),panel,c("iso3c","year"))
  hist <- hist[hist$estimation_window,]
  stopifnot(nrow(hist)==452L)
  # Observed macro growth must be centered as in the structural likelihood.
  hist$observed_c_centered <- hist$observed_c-ave(hist$observed_c,hist$iso3c,hist$spec)
  hist$observed_y_centered <- hist$observed_y-ave(hist$observed_y,hist$iso3c,hist$spec)
  write(hist,"historical_foreign_only_paths")
  # Compare only common-support observed and foreign-only model paths.
  # Report correlation and SD, not one-for-one pass-through tests.
  # Explicit mapping avoids relying on lapply preserving element names.
  pairs <- c(food_external="model_P_F",headline_external="model_P_C",
             observed_c_centered="model_g_c",observed_y_centered="model_g_y")
  comparison <- do.call(rbind,lapply(split(hist,list(hist$iso3c,hist$spec)),function(d)
    do.call(rbind,lapply(names(pairs),function(k) {
      v <- pairs[[k]]
      do.call(rbind,lapply(c(2008L,2011L),function(first) {
        ok <- d$year>=first & is.finite(d[[k]]) & is.finite(d[[v]])
        y <- d[[k]][ok];f <- d[[v]][ok]
        data.frame(iso3c=d$iso3c[1],spec=d$spec[1],outcome=k,start_cutoff=first,
            n=sum(ok),data_sd=safe_sd(y),model_sd=safe_sd(f),
            correlation=safe_cor(y,f),slope=if(length(y)>=8 && sd(f)>0) cov(y,f)/var(f) else NA_real_)
      }))
    }))))
  write(comparison,"historical_price_quantity_comparison")
  # Country structural characteristics use 2010--2023; volatility uses the
  # exact structural-estimation window and reports the available observations.
  means <- c("income","income_ppp","ag_share","ag_employment","manufacturing","urban",
             "household_share","remittances","current_account","trade_balance","trade_open","gross_external_debt_gni")
  vol <- c("ag_log_growth","food_production_growth","cpi_growth","food_external","headline_external",
           "observed_y","observed_c","import_growth","export_growth")
  chars <- do.call(rbind,lapply(split(panel,panel$iso3c),function(d) {
    a <- d[d$year %in% 2010:2023,];b <- d[d$estimation_window,]
    row <- data.frame(iso3c=d$iso3c[1])
    for(k in means) {
      row[[paste0(k,"_mean")]] <- safe_mean(a[[k]])
      row[[paste0(k,"_n")]] <- sum(is.finite(a[[k]]))
    }
    for(k in vol) {
      row[[paste0(k,"_sd")]] <- safe_sd(b[[k]])
      row[[paste0(k,"_n")]] <- sum(is.finite(b[[k]]))
    }
    row$food_import_corr <- safe_cor(b$food_external,b$import_growth)
    row$food_import_n <- sum(is.finite(b$food_external)&is.finite(b$import_growth))
    row
  }))
  chars <- join(chars,cal[c("iso3c","alpha_F","omega_M","d_abs","sigma_M","sigma_X","rho_M","rho_X","sigma_MX","TB","Bbar")],"iso3c")
  chars$direct_price_weight <- chars$alpha_F*chars$omega_M
  secondary <- rd(inputs[["external_balance_secondary_income_diagnostic"]])
  chars <- join(chars,secondary[c("iso3c","net_secondary_gdp","n_secondary","TB_data","TB_BGP")],"iso3c")
  write(chars,"country_characteristics")
  matched <- join(x,chars,"iso3c")
  write(matched,"country_model_data")
  # Equal-weight cross-country summaries, with explicit n for missingness.
  metrics <- names(chars)[sapply(chars,is.numeric)&!grepl("_n$|^n_secondary$",names(chars))]
  summary_rows <- function(d,vars,sp) do.call(rbind,lapply(vars,function(k)
    data.frame(spec=sp,quantity=k,n=sum(is.finite(d[[k]])),
      mean=safe_mean(d[[k]]),median=safe_median(d[[k]]),sd=safe_sd(d[[k]]))))
  cross <- rbind(summary_rows(chars,metrics,"data"),
    do.call(rbind,lapply(split(matched,matched$spec),function(d)
      summary_rows(d,c("foreign_share","consumption_impact","external_c_sd","domestic_c_sd",
                       "rho_A","rho_T","sigma_A","sigma_T","floor"),d$spec[1]))))
  write(cross,"cross_country_summary")
  # Focused relationships, not a data-mined battery of tests.
  rel <- data.frame(x=c("income_ppp_mean","alpha_F","d_abs","alpha_F","direct_price_weight",
    "ag_log_growth_sd","food_production_growth_sd","observed_y_sd","remittances_mean","ag_share_mean",
    "observed_c_sd"),y=c("alpha_F","consumption_impact","consumption_impact","external_c_sd",
    "consumption_impact","domestic_c_sd","sigma_A","sigma_A","floor","foreign_share","foreign_share"))
  corrows <- do.call(rbind,lapply(split(matched,matched$spec),function(d)
    do.call(rbind,lapply(seq_len(nrow(rel)),function(i) {
      k <- rel$x[i];v <- rel$y[i]
      do.call(rbind,lapply(c("none",codes),function(ex) {
        a <- if(ex=="none") d else d[d$iso3c!=ex,]
        data.frame(spec=d$spec[1],x=k,y=v,excluded=ex,n=sum(is.finite(a[[k]])&is.finite(a[[v]])),
                   pearson=safe_cor(a[[k]],a[[v]]),spearman=safe_cor(a[[k]],a[[v]],"spearman"))
      }))
    }))))
  write(corrows,"correlations_and_leave_one_out")
  # Plot-level labels never include title/subtitle/caption; these belong to QMD.
  old_theme <- theme_set(theme_classic(base_size=12,base_family="Arial")+theme(strip.background=element_blank(),
      legend.position="bottom"))
  on.exit(theme_set(old_theme),add=TRUE)
  spec_labels <- c(S1="FP",S2="EP")
  save <- function(p,name,w=9,h=5) {
    if (startsWith(name,"historical_")) {
      p <- p + scale_x_continuous(breaks=publication_integer_breaks,labels=publication_integer_labels)
    } else if (name!="engels_law") {
      p <- p + scale_x_continuous(labels=publication_axis)
    }
    p <- p + scale_y_continuous(labels=publication_axis)
    p <- p+labs(title=NULL,subtitle=NULL,caption=NULL)+
      theme(plot.title=element_blank(),plot.subtitle=element_blank(),plot.caption=element_blank())
    ggsave(file.path(fig,paste0(name,".svg")),p,width=w,height=h,device=grDevices::svg,bg="white")
  }
  save(ggplot(chars,aes(income_ppp_mean,100*alpha_F))+geom_point(colour="#0072B2")+
    geom_text(family="Arial",aes(label=iso3c),nudge_y=1,check_overlap=TRUE,size=3)+scale_x_log10(labels=publication_axis)+
    labs(x="Real GDP per capita, PPP (2010–2023 mean, log scale)",y="ICP food expenditure share (%)"),
    "engels_law",7,5)
  for(k in c("ag_log_growth_sd","food_production_growth_sd")) {
    save(ggplot(matched,aes(.data[[k]],domestic_c_sd,colour=spec))+
        geom_point()+geom_text(family="Arial",aes(label=iso3c),nudge_y=.1,check_overlap=TRUE,size=3)+
        facet_wrap(~spec,labeller=publication_panel_labeller(labeller(spec=spec_labels)))+scale_colour_manual(values=c(S1="#0072B2",S2="#D55E00"),labels=spec_labels)+
        labs(x=if(k=="ag_log_growth_sd") "Real agricultural VA growth SD (pp)" else "Food production growth SD (pp)",
             y="Domestic-only consumption growth SD (pp)",colour=NULL),paste0(k,"_domestic"))
  }
  for(v in names(pairs)) {
    k <- pairs[[v]]
    d <- do.call(rbind,lapply(c(v,k),function(j)
      data.frame(hist[c("iso3c","spec","year")],series=if(j==v) "Observed" else "Foreign-only model",value=hist[[j]])))
    # Missing observations remain explicit gaps; no interpolation.
    d <- d[order(d$iso3c,d$spec,d$series,d$year),]
    save(ggplot(d,aes(year,value,colour=series))+geom_line(linewidth=.4)+
        facet_grid(iso3c~spec,scales="free_y",labeller=labeller(spec=spec_labels))+scale_colour_manual(values=c(Observed="#222222","Foreign-only model"="#D55E00"))+
        labs(x="Year",y=if(grepl("centered$",v)) "Centered annual growth (pp)" else "Annual log change (pp)",colour=NULL),paste0("historical_",v),8,18)
  }
  publish_interpretation_stage(tmp,destination,"external",8L,7L)
}
