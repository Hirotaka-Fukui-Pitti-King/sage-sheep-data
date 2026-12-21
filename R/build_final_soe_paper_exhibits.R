# Reproduce numerical exhibits and SVGs from validated production Parquet.
# Frozen manuscript files and production outputs are read-only.
build_final_soe_paper_exhibits <- function(root, out, mode = c("tables", "figures")) {
  mode <- match.arg(mode)
  if (!dir.exists(root)) stop("Missing production Parquet root")
  # Restrict writes to the dedicated derived output tree.
  allowed <- normalizePath("output/redesign/replication_exhibits", winslash="/", mustWork=FALSE)
  requested <- normalizePath(out, winslash="/", mustWork=FALSE)
  if (!identical(requested, allowed)) stop("Use output/redesign/replication_exhibits")
  codes <- strsplit("BFA CIV CMR ETH GHA GIN GMB KEN MDG MRT SEN TZA UGA ZAF"," ")[[1]]
  specs <- c("S1","S2")
  rd <- function(path) {
    if (!file.exists(path)) stop("Missing validated production Parquet: ", path)
    nanoparquet::read_parquet(path)
  }
  jobs <- expand.grid(iso3c=codes,spec=specs,KEEP.OUT.ATTRS=FALSE,
                      stringsAsFactors=FALSE)
  for(i in seq_len(nrow(jobs))) {
    j <- jobs[i,]; d <- file.path(root,j$spec,j$iso3c)
    a <- rd(file.path(d,"diagnostic_status.parquet"))
    b <- rd(file.path(d,"quantitative_status.parquet"))
    stopifnot(nrow(a)==1L,a$status=="production_diagnostics_pass",a$chains==4L,a$retained_per_chain==1000L,
              nrow(b)==1L,b$status=="pass",b$draws==400L,b$replicates==2000L)
    if(j$iso3c=="ZAF") {
      z <- rd(file.path(d,"quantitative_likelihood_checks.parquet"))
      stopifnot(nrow(z)==400L,all(tolower(as.character(z$pass))=="true"))
    }
  }
  load_jobs <- function(file) {
    do.call(rbind,lapply(seq_len(nrow(jobs)),function(i) {
      j <- jobs[i,]
      x <- rd(file.path(root,j$spec,j$iso3c,file))
      x$iso3c <- j$iso3c; x$spec <- j$spec
      x
    }))
  }
  summ <- load_jobs("posterior_summary.parquet")
  fit <- load_jobs("quantitative_summary.parquet")
  pred <- load_jobs("predictive_summary.parquet")
  obs <- load_jobs("observed_moments.parquet")
  ir <- load_jobs("irf_summary.parquet")
  rawfe <- load_jobs("posterior_fevd.parquet")
  mm <- load_jobs("posterior_moments.parquet")
  sdg <- load_jobs("sampler_diagnostics.parquet")
  floorprob <- load_jobs("floor_probability.parquet")
  stopifnot(nrow(obs)==28L,all(is.finite(summ$median)),all(is.finite(fit$median)),
            all(is.finite(pred$median)),all(is.finite(ir$median)),all(is.finite(ir$sd)))
  stats <- function(x) {
    stopifnot(length(x)>1L,all(is.finite(x)))
    c(mean=mean(x),median=median(x),sd=sd(x),q05=unname(quantile(x,.05)),q95=unname(quantile(x,.95)))
  }
  group_stats <- function(d,keys,value,expected=NULL,country=FALSE) {
    stopifnot(all(c(keys,value) %in% names(d)))
    # Explicit group keys; no accidental averaging across horizon, unit or specification.
    groups <- split(seq_len(nrow(d)),do.call(interaction,c(d[keys],list(drop=TRUE,lex.order=TRUE))))
    ans <- lapply(groups,function(i) {
      z <- d[i,,drop=FALSE]
      if(!is.null(expected)) stopifnot(nrow(z)==expected)
      if(country) stopifnot(setequal(z$iso3c,codes),!anyDuplicated(z$iso3c))
      cbind(z[1,keys,drop=FALSE],as.data.frame(as.list(stats(z[[value]]))),n=nrow(z))
    })
    do.call(rbind,ans)
  }
  cross <- function(d,keys,value="median") group_stats(d,keys,value,14L,TRUE)
  # Primary FEVD is grouped foreign variance, invariant to recursive ordering.
  # Four orthogonalized shares are secondary, conditional on import-first ordering.
  shock_names <- c("A","T","M_first","X_residual","external_share","domestic_share")
  stopifnot(all(is.finite(as.matrix(rawfe[shock_names]))),
            max(abs(rowSums(rawfe[c("A","T","M_first","X_residual")])-1))<1e-7,
            max(abs(rawfe$external_share+rawfe$domestic_share-1))<1e-7,
            max(abs(rawfe$M_first+rawfe$X_residual-rawfe$external_share))<1e-7)
  fe_long <- do.call(rbind,lapply(shock_names,function(k)
    data.frame(rawfe[c("iso3c","spec","variable","horizon","chain","iteration")],shock=k,value=100*rawfe[[k]])))
  fe <- group_stats(fe_long,c("iso3c","spec","variable","horizon","shock"),"value",400L)
  stopifnot(all(fe$mean>=-1e-7 & fe$mean<=100+1e-7))
  params <- c("rho_A","rho_T","sigma_A","sigma_T","phi_B","s_A","s_T","h_A","h_T")
  metrics <- c("y_sd","c_sd","ratio","yc_corr","y_ac1","c_ac1","c_m_corr","c_x_corr")
  metric_labels <- c(y_sd="Output growth SD (pp)",c_sd="Consumption growth SD (pp)",
    ratio="Relative volatility",yc_corr="Output-consumption correlation",y_ac1="Output growth AR(1)",
    c_ac1="Consumption growth AR(1)",c_m_corr="Consumption-import price growth correlation",
    c_x_corr="Consumption-export price growth correlation",floor="Foreign-only SD / data SD",
    external_share="Foreign variance share (%)",external_c_sd="Foreign-only consumption SD (pp)",
    domestic_c_sd="Domestic-only consumption SD (pp)")
  convert_moments <- function(d) {
    z <- d
    m <- z$quantity %in% c("y_sd","c_sd","external_c_sd","domestic_c_sd","external_share")
    for(k in intersect(c("mean","median","sd","q025","q05","q95","q975","observed"),names(z))) z[m,k] <- 100*z[m,k]
    z
  }
  data <- do.call(rbind,lapply(metrics,function(k)
    data.frame(obs[c("iso3c","spec")],quantity=k,observed=obs[[k]])))
  data <- convert_moments(data)
  fit <- convert_moments(fit); pred <- convert_moments(pred)
  fit <- merge(fit,data,by=c("iso3c","spec","quantity"),all.x=TRUE)
  pred <- merge(pred,data,by=c("iso3c","spec","quantity"),all.x=TRUE)
  p_cross <- cross(summ,c("spec","parameter"))
  f_cross <- cross(fit,c("spec","quantity"))
  pred_cross <- cross(pred,c("spec","quantity"))
  obs_cross <- cross(data,c("spec","quantity"),"observed")
  fe_cross <- cross(fe,c("spec","variable","horizon","shock"))
  ir_cross <- cross(ir,c("spec","variable","shock","horizon","unit"))
  # Use an empty temporary directory. Replace generated results only after success.
  tmp <- tempfile("food-price-exhibits-")
  dir.create(tmp,recursive=TRUE)
  on.exit(unlink(tmp, recursive=TRUE), add=TRUE)
  dir.create(file.path(tmp,"figures")); dir.create(file.path(tmp,"tables"))
  write <- function(x,n) {
    if (mode == "tables") {
      write_validated_parquet(x, file.path(tmp,"tables",paste0(n,".parquet")))
    }
  }
  for(k in c("p_cross","f_cross","pred_cross","obs_cross","fe_cross","ir_cross")) write(get(k),k)
  for(k in c("summ","fit","pred","data","fe","ir","sdg","floorprob")) write(get(k),paste0("country_",k))
  # Two types of dispersion are reported explicitly.
  summ$ess_fraction <- summ$bulk_ess/4000
  summ$mcse_fraction <- summ$mcse/summ$sd
  write(summ,"country_parameter_diagnostics")
  write(cross(summ,c("spec","parameter"),"ess_fraction"),"cross_country_ess_fraction")
  write(cross(summ,c("spec","parameter"),"mcse_fraction"),"cross_country_mcse_fraction")
  dabs <- unique(mm[c("iso3c","spec","d_abs")])
  stopifnot(nrow(dabs)==28L,all(is.finite(dabs$d_abs)))
  write(dabs,"country_import_dependence")
  write(cross(dabs,c("spec"),"d_abs"),"cross_country_import_dependence")
  # Display-only notation. Never rename the keys used for loading, joining or
  # exporting numerical results. Plotmath is rendered by the graphics device.
  parameter_math <- c(rho_A="rho[A]",rho_T="rho[T]",sigma_A="sigma[A]",
                      sigma_T="sigma[T]",phi_B="phi[B]",s_A="s[A]",s_T="s[T]",
                      h_A="h[A]",h_T="h[T]")
  plot_names <- c(g_y="Output growth",g_c="Consumption growth",
                  A="Food-related productivity",T="Residual-tradable productivity",
                  M_first="Import-first",X_residual="Export residual",
                  external_share="Foreign block",domestic_share="Domestic block",
                  pure_M_1pct="Controlled 1% import-price innovation",
                  pure_X_1pct="Controlled 1% export-price innovation",
                  GDP_real="Real GDP",C="Consumption",I="Investment",N="Hours",
                  P_F="Food price index",P_C="Consumption price index",
                  p_D="Local food price",p_M="Import price",p_X="Export price",
                  q_M="Import-competing output",q_D="Local food output",
                  q_X="Exportable output",q_T="Residual-tradable output",
                  N_M="Hours: import-competing food",N_D="Hours: local food",
                  N_X="Hours: exportables",N_T="Hours: residual tradables",
                  K_M="Capital: import-competing food",K_D="Capital: local food",
                  K_X="Capital: exportables",K_T="Capital: residual tradables",
                  B_in="Inherited debt",B="Foreign debt",TB="Trade balance",
                  C_M="Import-competing food consumption",C_D="Local food consumption",
                  F_intermediate="Intermediate food use",s_M="Import-competing food share")
  replace_labels <- function(x, labels) {
    x <- as.character(x)
    i <- match(x,names(labels))
    ok <- !is.na(i)
    x[ok] <- unname(labels[i[ok]])
    x
  }
  plot_labels <- function(x) replace_labels(x,plot_names)

  # Plotmath symbols follow the manuscript; units remain quoted literal labels.
  irf_math <- c(P_F="P[F]",P_C="P[C]",p_D="p[D]",p_M="p[M]",p_X="p[X]",
                q_M="q[M]",q_D="q[D]",q_X="q[X]",q_T="q[T]",
                K_M="K[M]",K_D="K[D]",K_X="K[X]",K_T="K[T]",
                C_M="C[M]",C_D="C[D]",s_M="s[M]")
  irf_panel <- function(variable,unit) {
    v <- as.character(variable)
    expr <- encodeString(plot_labels(v),quote='"')
    ok <- v %in% names(irf_math)
    expr[ok] <- unname(irf_math[v[ok]])
    paste0(expr,"~",encodeString(paste0("(",unit,")"),quote='"'))
  }
  facet_labels <- function(facet) {
    if(facet=="parameter") return(as_labeller(parameter_math,default=label_parsed))
    if(facet=="variable") return(publication_panel_labeller(as_labeller(plot_labels)))
    publication_panel_labeller()
  }
  spec_labels <- c(S1="FP",S2="EP")
  if (mode == "figures") {
    if (!requireNamespace("ggplot2", quietly=TRUE)) stop("Install ggplot2 with rv first")
    if (!capabilities("cairo")) stop("Cairo SVG support is required")
    library(ggplot2)
    old_theme <- theme_set(theme_classic(base_size=12,base_family="Arial")+theme(strip.background=element_blank(),
      legend.position="bottom"))
    on.exit(theme_set(old_theme), add=TRUE)
  }
  sc <- c(S1="#0072B2",S2="#D55E00")
  cl <- c(A="#0072B2",T="#56B4E9",M_first="#D55E00",X_residual="#009E73",
          external_share="#D55E00",domestic_share="#0072B2",pure_M_1pct="#D55E00",pure_X_1pct="#009E73")
  save <- function(p,n,w=9,h=6) {
    if (mode != "figures") return(invisible(NULL))
    if (grepl("^irf_",n)) {
      p <- p + scale_x_continuous(breaks=publication_integer_breaks,labels=publication_integer_labels) +
        scale_y_continuous(labels=publication_axis)
    } else if (grepl("^fevd_(four_country|horizon)_",n)) {
      p <- p + scale_y_continuous(labels=publication_axis)
    } else if (n %in% c("dependence_fevd","dependence_impact")) {
      p <- p + scale_x_continuous(labels=publication_axis,expand=expansion(mult=.08)) +
        scale_y_continuous(labels=publication_axis,expand=expansion(mult=.08))
    } else {
      p <- p + scale_x_continuous(labels=publication_axis)
    }
    p <- p + labs(title = NULL, subtitle = NULL, caption = NULL) +
      theme(plot.title = element_blank(), plot.subtitle = element_blank(),
            plot.caption = element_blank())
    ggsave(file.path(tmp,"figures",paste0(n,".svg")),p,width=w,height=h,
           device=grDevices::svg,bg="white")
  }
  # Forests use within-country posterior intervals.
  forest <- function(d,facet,xlab,n,w=10,h=8) {
    save(ggplot(d,aes(median,iso3c,colour=spec))+
      geom_pointrange(aes(xmin=q05,xmax=q95),position=position_dodge(width=.55),size=.25)+
      facet_wrap(as.formula(paste("~",facet)),scales="free_x",ncol=2,labeller=facet_labels(facet))+
      scale_colour_manual(values=sc,labels=spec_labels)+labs(x=xlab,y=NULL,colour=NULL),n,w,h)
  }
  # Country summaries and cross-country dispersion use country posterior medians,
  # not a posterior interval or standard error of an estimated regional aggregate.
  crossplot <- function(d,facet,n,xlab) {
    x <- d
    save(ggplot(x,aes(mean,spec,colour=spec))+
      geom_errorbar(aes(xmin=mean-sd,xmax=mean+sd),orientation="y",width=.18)+
      geom_point(size=2)+geom_point(aes(x=median),shape=4,size=2.5)+
      facet_wrap(as.formula(paste("~",facet)),scales="free_x",ncol=2,labeller=facet_labels(facet))+
      scale_colour_manual(values=sc,labels=spec_labels)+scale_y_discrete(labels=spec_labels)+labs(x=xlab,y=NULL,colour=NULL),n,10,7)
  }
  for (part in 1:2) {
    keys <- if (part==1L) params[1:4] else params[5]
    forest(subset(summ,parameter %in% keys),"parameter","Posterior median and central 90% interval",
           paste0("parameters_country_part-",part),10,if(part==1L) 8 else 5)
    crossplot(subset(p_cross,parameter %in% keys),"parameter",paste0("parameters_cross_part-",part),
              "Mean +/- one country SD; cross: median")
  }
  fitplot <- function(d,n,keys) {
    z <- subset(d,quantity %in% keys)
    z$label <- unname(metric_labels[z$quantity])
    save(ggplot(z,aes(median,iso3c,colour=spec))+
      geom_pointrange(aes(xmin=q05,xmax=q95),position=position_dodge(width=.55),size=.25)+
      geom_point(aes(x=observed),colour="black",shape=4,size=1.4)+
      facet_wrap(~label,scales="free_x",ncol=2,labeller=publication_panel_labeller())+scale_colour_manual(values=sc,labels=spec_labels)+
      labs(x="Median and central 90% interval; cross: data",y=NULL,colour=NULL),n,11,11)
  }
  for (part in 1:2) {
    keys <- metrics[if (part==1L) 1:4 else 5:8]
    fitplot(fit,paste0("fit_country_part-",part),keys)
    fitplot(pred,paste0("predictive_country_part-",part),keys)
  }
  for(kind in c("population","predictive")) for (part in 1:2) {
    keys <- metrics[if (part==1L) 1:4 else 5:8]
    z <- if(kind=="population") f_cross else pred_cross
    z <- subset(z,quantity %in% keys)
    z$label <- unname(metric_labels[z$quantity])
    o <- subset(obs_cross,quantity %in% keys); o$label <- unname(metric_labels[o$quantity])
    save(ggplot(z,aes(mean,spec,colour=spec))+
      geom_errorbar(aes(xmin=mean-sd,xmax=mean+sd),orientation="y",width=.18)+
      geom_point(size=2)+geom_point(aes(x=median),shape=4,size=2.4)+
      geom_point(data=o,aes(x=median),colour="black",shape=17,size=2)+
      facet_wrap(~label,scales="free_x",ncol=2,labeller=publication_panel_labeller())+scale_colour_manual(values=sc,labels=spec_labels)+
      scale_y_discrete(labels=spec_labels)+labs(x="Mean +/- country SD; cross: median; triangle: data median",y=NULL,colour=NULL),
      paste0(kind,"_cross_part-",part),11,8)
  }
  lr <- subset(fe,horizon=="long_run")
  forest(subset(lr,shock=="external_share"),"variable","Foreign variance share (%)","fevd_country",9,6)
  crossplot(subset(fe_cross,horizon=="long_run" & shock=="external_share"),"variable","fevd_cross","Foreign share (%): mean +/- country SD; cross: median")
  for (part in 1:2) {
    v <- c("g_c","g_y")[part]
    z <- subset(lr,variable==v & shock %in% shock_names[1:4])
    z$panel <- paste(plot_labels(z$variable),plot_labels(z$shock),sep=": ")
    forest(z,"panel","Orthogonalized share (%)",paste0("fevd_component_country_part-",part),10,8)
    z <- subset(fe_cross,variable==v & horizon=="long_run" & shock %in% shock_names[1:4])
    z$panel <- paste(plot_labels(z$variable),plot_labels(z$shock),sep=": ")
    crossplot(z,"panel",paste0("fevd_component_cross_part-",part),"Mean +/- country SD; cross: median")
  }
  # Posterior means of the orthogonalized shares add to 100 within each country.
  for (sp in specs) {
    z <- subset(lr,spec==sp & shock %in% shock_names[1:4])
    save(ggplot(z,aes(iso3c,mean,fill=shock))+geom_col()+
      facet_wrap(~variable,labeller=publication_panel_labeller(labeller(variable=plot_labels)))+scale_fill_manual(values=cl,labels=plot_labels)+
      labs(x=NULL,y="Posterior mean variance share (%)",fill=NULL)+
      theme(axis.text.x=element_text(angle=45,hjust=1)),paste0("fevd_four_country_",sp),10,6)
  }
  for(v in c("g_y","g_c")) for(sp in specs) {
    z <- subset(fe_cross,variable==v & spec==sp & shock %in% shock_names[1:5])
    z$horizon <- factor(z$horizon,levels=c("1","2","5","10","long_run"))
    save(ggplot(z,aes(horizon,mean,colour=shock,group=shock,fill=shock))+
      geom_ribbon(aes(ymin=mean-sd,ymax=mean+sd),colour=NA)+
      geom_line()+geom_line(aes(y=median),linetype=2)+geom_point(size=1.5)+
      scale_colour_manual(values=cl,labels=plot_labels)+scale_fill_manual(values=publication_ribbon_colors(cl,0.1),labels=plot_labels)+
      scale_x_discrete(labels=function(x) ifelse(x=="long_run","Long run",x))+
      labs(x="Forecast horizon (years)",y="Country posterior median share (%)",colour=NULL,fill=NULL),paste("fevd_horizon",v,sp,sep="_"),9,4.5)
  }
  z <- merge(subset(lr,variable=="g_c" & shock=="external_share"),dabs,by=c("iso3c","spec"))
  # Label the country comparisons discussed in the main text.
  # All observations and intervals remain in the plot; label positions
  # are selected independently of the estimation and stored only in memory.
  if (mode=="figures") {
  label_data <- publication_interval_labels(z,"d_abs",c("ZAF","GHA","SEN","GMB"))
  save(ggplot(z,aes(d_abs,median,colour=spec))+
    geom_segment(data=label_data,aes(xend=segment_x,yend=segment_y),
                 colour="grey40",linewidth=.25,show.legend=FALSE)+
    geom_pointrange(aes(ymin=q05,ymax=q95),size=.3)+
    geom_text(data=label_data,aes(x=label_x,y=label_y,label=iso3c),
              family="Arial",size=2.5,show.legend=FALSE)+
    facet_wrap(~spec,labeller=publication_panel_labeller(labeller(spec=spec_labels)))+
    scale_colour_manual(values=sc,labels=spec_labels)+labs(x="Matched net food import dependence",y="Foreign consumption variance share (%)",colour=NULL),
    "dependence_fevd",9,5)
  }
  # Import dependence predicts the controlled consumption response, not necessarily
  # the foreign variance share. Use existing posterior summaries, without refitting.
  imp <- merge(subset(ir,variable=="C" & shock=="pure_M_1pct" & horizon==0),
               dabs,by=c("iso3c","spec"))
  stopifnot(nrow(imp)==28L,all(table(imp$spec)==14L),all(is.finite(imp$median)),
            all(imp$unit=="percent deviation"))
  write(imp[c("iso3c","spec","d_abs","mean","median","sd","q05","q95")],"country_import_impact")
  # South Africa and Madagascar are the two labeled examples discussed
  # in the household-exposure paragraph. Keep every country observation.
  if (mode=="figures") {
  impact_plot <- imp
  impact_plot$dependence_pct <- 100*impact_plot$d_abs
  impact_labels <- publication_interval_labels(impact_plot,"dependence_pct",c("ZAF","MDG"))
  save(ggplot(impact_plot,aes(dependence_pct,median,colour=spec))+
    geom_segment(data=impact_labels,aes(xend=segment_x,yend=segment_y),
                 colour="grey40",linewidth=.25,show.legend=FALSE)+
    geom_pointrange(aes(ymin=q05,ymax=q95),size=.3)+
    geom_text(data=impact_labels,aes(x=label_x,y=label_y,label=iso3c),
              family="Arial",size=2.5,show.legend=FALSE)+
    facet_wrap(~spec,labeller=publication_panel_labeller(labeller(spec=spec_labels)))+scale_colour_manual(values=sc,labels=spec_labels)+
    labs(x="Matched net food import dependence (%)",y="Consumption response (%)",colour=NULL)+
    theme(legend.position="none"),"dependence_impact",9.2,4.15)
  }
  z <- subset(fit,quantity %in% c("floor","external_c_sd","domestic_c_sd"))
  z$label <- unname(metric_labels[z$quantity])
  forest(z,"label","Posterior median and central 90% interval","external_volatility_country",10,7)
  z <- subset(f_cross,quantity %in% c("floor","external_c_sd","domestic_c_sd"))
  z$label <- unname(metric_labels[z$quantity])
  crossplot(z,"label","external_volatility_cross","Mean +/- country SD; cross: median")
  # All six shock experiments, all variables, at horizons 0--20 are retained
  # in the country/cross-country Parquet tables. Main paper emphasizes aggregates.
  ag <- c("C","GDP_real","I","N")
  for(kind in c("orthogonal","pure")) {
    kk <- if(kind=="pure") c("pure_M_1pct","pure_X_1pct") else shock_names[1:4]
    for (sp in specs) {
      z <- subset(ir_cross,spec==sp & variable %in% ag & shock %in% kk)
      z$panel <- irf_panel(z$variable,z$unit)
      save(ggplot(z,aes(horizon,mean,colour=shock,fill=shock))+
        geom_hline(yintercept=0,colour="grey65")+
        geom_ribbon(aes(ymin=mean-sd,ymax=mean+sd),colour=NA)+
        geom_line(linewidth=.6)+geom_line(aes(y=median),linetype=2,linewidth=.5)+
        facet_wrap(~panel,scales="free_y",ncol=2,labeller=publication_panel_labeller(parsed=TRUE))+scale_colour_manual(values=cl,labels=plot_labels)+scale_fill_manual(values=publication_ribbon_colors(cl,0.12),labels=plot_labels)+
        labs(x="Years after innovation",y=NULL,colour=NULL,fill=NULL),paste("irf_cross",kind,sp,sep="_"),8,6)
    }
    for(sp in specs) for(co in codes) {
      z <- subset(ir,spec==sp & iso3c==co & variable %in% ag & shock %in% kk)
      z$panel <- irf_panel(z$variable,z$unit)
      save(ggplot(z,aes(horizon,median,colour=shock,fill=shock))+
        geom_hline(yintercept=0,colour="grey65")+geom_ribbon(aes(ymin=q05,ymax=q95),colour=NA)+
        geom_line()+facet_wrap(~panel,scales="free_y",ncol=2,labeller=publication_panel_labeller(parsed=TRUE))+
        scale_colour_manual(values=cl,labels=plot_labels)+scale_fill_manual(values=publication_ribbon_colors(cl,0.15),labels=plot_labels)+
        labs(x="Years after innovation",y=NULL,colour=NULL,fill=NULL),paste("irf",sp,co,kind,sep="_"),8,6)
    }
  }

  folder <- if (mode == "tables") "tables" else "figures"
  ext <- if (mode == "tables") ".parquet" else ".svg"
  files <- sort(list.files(file.path(tmp,folder), full.names=TRUE))
  stopifnot(length(files) == if (mode=="tables") 20L else 88L,
            all(endsWith(files,ext)), all(file.info(files)$size > 0))
  dest <- file.path(out,folder)
  dir.create(dest,recursive=TRUE,showWarnings=FALSE)
  stopifnot(all(file.copy(files,dest,overwrite=TRUE)))
  file.path(dest,basename(files))
}
