# Reproduce frozen economic diagnostics; no API calls, estimation or CSV writes.
analyze_final_economic_mechanisms <- function(inputs, model, stage_b, destination, locks, verified) {
  stopifnot(isTRUE(verified),all(file.exists(locks)))
  if(!requireNamespace("ggplot2",quietly=TRUE) || !capabilities("cairo"))
    stop("The locked ggplot2 and Cairo SVG support are required")
  library(ggplot2)
  interpretation_output_guard(destination)
  tmp <- tempfile("economic-interpretation-")
  out <- file.path(tmp,"tables"); fig <- file.path(tmp,"figures")
  dir.create(out,recursive=TRUE); dir.create(fig,recursive=TRUE)
  on.exit(unlink(tmp,recursive=TRUE),add=TRUE)
  rd <- function(p) nanoparquet::read_parquet(p)
  wr <- function(x,n) write_validated_parquet(x,file.path(out,paste0(n,".parquet")))
  key <- c("iso3c","spec")
  join <- function(a,b,k=key) {
    stopifnot(!anyNA(b[k]),!anyDuplicated(b[k]))
    z <- merge(a,b,by=k,all.x=TRUE,sort=FALSE)
    stopifnot(nrow(z)==nrow(a));z
  }
  h <- rd(stage_b[["historical_foreign_only_paths"]])
  cdata <- rd(stage_b[["country_model_data"]])
  ir <- rd(model[["country_ir"]])
  cal <- rd(inputs[["target_comparison"]])
  ss <- rd(inputs[["sectoral_steady_state"]])
  stopifnot(nrow(h)==452L,!anyDuplicated(h[c(key,"year")]),nrow(cdata)==28L,!anyDuplicated(cdata[key]))
  pairs <- list(food=c("food_external","model_P_F"),consumption=c("observed_c_centered","model_g_c"))
  cols <- unlist(pairs,use.names=FALSE)
  rows <- list()
  for(g in split(h,interaction(h$iso3c,h$spec,drop=TRUE))) for(start in c(2008L,2011L))
    for(support in c("joint","outcome")) for(k in names(pairs)) {
      a <- g[g$year>=start,]
      if(support=="joint") a <- a[apply(a[cols],1,function(z) all(is.finite(z))),]
      p <- pairs[[k]]
      a <- a[is.finite(a[[p[1]]])&is.finite(a[[p[2]]]),]
      y <- a[[p[1]]];x <- a[[p[2]]]
      stopifnot(length(y)>=3L,sd(y)>0,sd(x)>0)
      rows[[length(rows)+1L]] <- data.frame(iso3c=g$iso3c[1],spec=g$spec[1],start=start,support=support,
        outcome=k,n=length(y),data_sd=sd(y),model_sd=sd(x),ratio=sd(x)/sd(y),correlation=cor(y,x),slope=cov(y,x)/var(x))
    }
  diag <- do.call(rbind,rows)
  stopifnot(nrow(diag)==224L)
  wr(diag,"common_support_diagnostics")
  common <- subset(diag,start==2008L & support=="joint")
  stopifnot(all(aggregate(n~spec+outcome,common,sum)$n==220L))
  # Posterior means, not sums/differences of marginal posterior medians.
  impact <- subset(ir,shock=="pure_M_1pct" & horizon==0)
  v <- c("C","P_C","p_D","p_M","q_M","q_D","q_X","q_T","N","GDP_real","I","B","TB")
  a <- cdata[c(key,"alpha_F","omega_M","d_abs")]
  for(k in v) {
    z <- impact[impact$variable==k,c(key,"mean","unit")]
    stopifnot(nrow(z)==28L,all(z$unit==(if(k %in% c("B","TB")) "percent of steady-state GDP" else "percent deviation")))
    z$unit <- NULL;names(z)[3] <- k;a <- join(a,z)
  }
  a$direct_price <- a$alpha_F*a$omega_M*a$p_M
  a$local_price <- a$alpha_F*(1-a$omega_M)*a$p_D
  a$expenditure <- a$C+a$P_C
  stopifnot(max(abs(a$direct_price+a$local_price-a$P_C))<1e-10)
  wr(a,"price_exposure_decomposition")
  # At impact K and inherited B are fixed, Gbar is constant and the
  # adjustment costs are second-order. B is next debt, so multiply by G.
  z <- join(a,cal[c("iso3c","G_growth","C","I")]|>setNames(c("iso3c","G_growth","C_ss","I_ss")),"iso3c")
  z$factor_income <- 0
  for(j in c("M","D","X","T")) {
    s <- ss[ss$sector==j,c("iso3c","VA")];names(s)[2] <- paste0("VA_",j);z <- join(z,s,"iso3c")
    z$factor_income <- z$factor_income+z[[paste0("VA_",j)]]*(z[[paste0("q_",j)]]+(if(j %in% c("M","D")) z[[paste0("p_",j)]] else 0))
  }
  z$nominal_consumption_gdp <- z$C_ss*z$expenditure
  z$investment_gdp <- z$I_ss*z$I
  z$borrowing_gdp <- z$G_growth*z$B
  z$budget_residual <- z$factor_income+z$borrowing_gdp-z$nominal_consumption_gdp-z$investment_gdp
  stopifnot(max(abs(z$budget_residual))<1e-10)
  wr(z[c(key,"factor_income","nominal_consumption_gdp","investment_gdp","borrowing_gdp","budget_residual")],"impact_budget_decomposition")
  f <- join(cdata,cal[c("iso3c","m","x")],"iso3c")
  f$price_innovation_corr <- f$sigma_MX/(f$sigma_M*f$sigma_X)
  f$nfa_gdp <- -f$Bbar
  for(k in names(pairs)) {
    d <- common[common$outcome==k,c(key,"ratio","correlation","slope","n")]
    names(d)[-c(1,2)] <- paste0(names(d)[-c(1,2)],"_",k);f <- join(f,d)
  }
  wr(f,"consolidated_country_profiles")
  metrics <- c("alpha_F","d_abs","m","x","income_ppp_mean","ag_share_mean","ag_employment_mean",
    "manufacturing_mean","urban_mean","trade_open_mean","remittances_mean","net_secondary_gdp","nfa_gdp",
    "ag_log_growth_sd","food_production_growth_sd","observed_y_sd","observed_c_sd","sigma_M","sigma_X","rho_M",
    "rho_X","price_innovation_corr","consumption_impact","external_c_sd","domestic_c_sd","foreign_share",
    "rho_A","rho_T","sigma_A","sigma_T","ratio_food","ratio_consumption","correlation_food","correlation_consumption",
    "slope_food","slope_consumption")
  cross <- do.call(rbind,lapply(split(f,f$spec),function(g) do.call(rbind,lapply(metrics,function(k) {
    x <- g[[k]][is.finite(g[[k]])];data.frame(spec=g$spec[1],quantity=k,mean=mean(x),median=median(x),std=sd(x),count=length(x))
  }))))
  wr(cross,"consolidated_cross_country_summary")
  mechanism_summary <- function(d,vars,source) do.call(rbind,lapply(split(d,d$spec),function(g)
    do.call(rbind,lapply(vars,function(k) {
      x <- g[[k]];stopifnot(length(x)==14L,all(is.finite(x)))
      data.frame(source=source,spec=g$spec[1],quantity=k,mean=mean(x),median=median(x),std=sd(x),count=length(x))
    }))))
  wr(rbind(mechanism_summary(a,c("direct_price","local_price","P_C","expenditure","C","q_M","q_D","q_X","q_T","N","GDP_real"),"posterior_mean_impact"),
    mechanism_summary(z,c("factor_income","nominal_consumption_gdp","investment_gdp","borrowing_gdp"),"posterior_mean_impact_budget")),
    "mechanism_cross_country_summary")
  # The compact primary exhibits; all results remain in Parquet.
  old_theme <- theme_set(theme_classic(base_size=12,base_family="Arial")+theme(strip.background=element_blank(),
      legend.position="bottom"))
  on.exit(theme_set(old_theme),add=TRUE)
  spec_labels <- c(S1="FP",S2="EP")
  pal <- c(S1="#0072B2",S2="#D55E00")
  save <- function(p,n,w=7,h=4.5) {
    if (n %in% c("block_volatility","joint_support_ratios")) {
      p <- p + scale_x_continuous(labels=publication_axis)
    } else if (n=="price_decomposition") {
      p <- p + scale_y_continuous(labels=publication_axis)
    } else if (n=="sen_mrt_historical_s1") {
      p <- p + scale_x_continuous(breaks=publication_integer_breaks,labels=publication_integer_labels) +
        scale_y_continuous(labels=publication_axis)
    } else {
      p <- p + scale_x_continuous(labels=publication_axis) + scale_y_continuous(labels=publication_axis)
    }
    p <- p+labs(title=NULL,subtitle=NULL,caption=NULL)+theme(plot.title=element_blank(),plot.subtitle=element_blank(),plot.caption=element_blank())
    ggsave(file.path(fig,paste0(n,".svg")),p,width=w,height=h,device=grDevices::svg,bg="white")
  }
  save(ggplot(subset(f,spec=="S1"),aes(100*d_abs,100*alpha_F))+geom_point(colour=pal[1])+
    geom_text(family="Arial",aes(label=iso3c),size=3,nudge_y=1,check_overlap=TRUE)+
    labs(x="Matched net food import dependence (%)",y="Food expenditure share (%)"),"exposure")
  save(ggplot(f,aes(100*alpha_F,consumption_impact,colour=spec))+geom_point()+
    geom_text(family="Arial",data=subset(f,spec=="S1"),aes(label=iso3c),size=3,nudge_y=.005,check_overlap=TRUE)+
    scale_colour_manual(values=pal,labels=spec_labels)+labs(x="Food expenditure share (%)",y="Consumption impact response (%)",colour=NULL),"food_share_impact")
  names4 <- c(direct_price="Import-price term",local_price="Local-price term",expenditure="Nominal expenditure",C="Real consumption")
  m <- do.call(rbind,lapply(names(names4),function(k) data.frame(spec=a$spec,component=names4[k],value=a[[k]])))
  m <- aggregate(value~spec+component,m,mean);m$component <- factor(m$component,levels=unname(names4))
  save(ggplot(m,aes(component,value,fill=spec))+geom_col(position="dodge")+geom_hline(yintercept=0,linewidth=.3)+
    scale_fill_manual(values=pal,labels=spec_labels)+labs(x=NULL,y="Impact response (%)",fill=NULL),"price_decomposition")
  b <- do.call(rbind,lapply(c("external_c_sd","domestic_c_sd"),function(k) data.frame(f[key],
    block=if(k=="external_c_sd") "Foreign" else "Domestic",value=f[[k]])))
  order <- with(subset(f,spec=="S1"),iso3c[order(foreign_share)])
  b$iso3c <- factor(b$iso3c,levels=order)
  save(ggplot(b,aes(value,iso3c,fill=block))+geom_col(position="dodge")+facet_wrap(~spec,labeller=publication_panel_labeller(labeller(spec=spec_labels)))+
    scale_fill_manual(values=c(Foreign="#D55E00",Domestic="#0072B2"))+
    labs(x="Consumption growth SD (pp)",y=NULL,fill=NULL),"block_volatility",9,6)
  common$iso3c <- factor(common$iso3c,levels=order)
  save(ggplot(common,aes(ratio,iso3c,fill=outcome))+geom_col(position="dodge")+facet_wrap(~spec,labeller=publication_panel_labeller(labeller(spec=spec_labels)))+
    geom_vline(xintercept=1,linetype="dashed")+scale_fill_manual(values=c(food="#E69F00",consumption="#0072B2"),labels=c(consumption="Consumption",food="Food prices"))+
    labs(x="Foreign-only SD / observed SD",y=NULL,fill=NULL),"joint_support_ratios",9,6)
  d <- subset(h,iso3c %in% c("SEN","MRT") & spec=="S1")
  ok <- apply(d[cols],1,function(x) all(is.finite(x)))
  d[!ok,cols] <- NA_real_
  long <- do.call(rbind,lapply(names(pairs),function(k) do.call(rbind,lapply(1:2,function(j)
    data.frame(iso3c=d$iso3c,year=d$year,outcome=k,series=c("Observed","Foreign-only model")[j],value=d[[pairs[[k]][j]]])))))
  save(ggplot(long,aes(year,value,colour=series))+geom_line(linewidth=.5)+facet_grid(iso3c~outcome,scales="free_y")+
    scale_colour_manual(values=c(Observed="#333333","Foreign-only model"="#D55E00"))+
    labs(x="Year",y="Annual log change or centered growth (pp)",colour=NULL),"sen_mrt_historical_s1",9,6)
  publish_interpretation_stage(tmp,destination,"mechanisms",6L,6L)
}
