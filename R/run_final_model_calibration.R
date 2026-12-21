# Reproduce the original analytical calibration from frozen Parquet snapshots.
# The steady-state equations and seven scenario definitions are unchanged.
calibration_parameters <- function(inputs) {
    a <- nanoparquet::read_parquet(inputs[["final_model_calibration_inputs"]])
    g <- nanoparquet::read_parquet(inputs[["pwt_growth_endpoints_2009_2023"]])
    s <- nanoparquet::read_parquet(inputs[["asut_input_share_summary"]])
    stopifnot(nrow(a)==14L,nrow(g)==14L,!anyDuplicated(a$iso3c),
              !anyDuplicated(g$iso3c),setequal(a$iso3c,g$iso3c),
              all(is.finite(as.matrix(g[-1]))),all(as.matrix(g[-1])>0),
              nrow(s)==7L,!anyDuplicated(s$iso3c),
              max(abs(s$food_input_share+s$other_input_share-s$total_ic_share))<1e-12)
    a <- merge(a,g,by="iso3c",sort=TRUE)
    a$n <- (a$pop_2023/a$pop_2009)^(1/14)
    a$G_growth <- (a$rgdpna_2023/a$rgdpna_2009)^(1/14)
    a$g <- a$G_growth/a$n
    a$mu <- round(median(s$total_ic_share),2)
    a$eta <- round(median(s$food_input_share/s$total_ic_share),2)
    stopifnot(all(a$mu==.41),all(a$eta==.56))
    a
}
calibration_steady <- function(a,mu=a$mu,eta=a$eta,theta=.5,R=1.11,
                   zero_growth=FALSE,zero_debt=FALSE,zero_government=FALSE) {
    if(zero_growth) { n <- 1; g <- 1; G <- 1 } else {
        n <- a$n; g <- a$g; G <- a$G_growth
    }
    beta <- g/R; delta <- a$delta; ky <- a$K_Y
    B <- if(zero_debt) 0 else a$Bbar
    gov <- if(zero_government) 0 else a$Gbar
    m <- a$m; x <- a$x; af <- a$alpha_F
    rk <- R-1+delta; alpha <- rk*ky
    I <- (G-1+delta)*ky; TB <- (R-G)*B
    C <- 1-I-gov-TB; F <- af*C
    QA <- (F+x-m)/(1-eta*mu)
    Q <- c(M=theta*(QA-x),D=(1-theta)*(QA-x),X=x,T=1-(1-mu)*QA)
    mus <- c(M=mu,D=mu,X=mu,T=0)
    VA <- (1-mus)*Q; H <- mus*Q; HF <- eta*H
    omega <- (Q[["M"]]+m)/(F+sum(HF))
    stopifnot(all(is.finite(c(n,g,G,R,beta,delta,ky,B,gov,m,x,af,C,Q,VA,omega))),
              G<R,beta>0,beta<1,beta*n<1,alpha>0,alpha<1,af>0,af<1,
              mu>=0,mu<1,eta>0,eta<1,theta>0,theta<1,gov>=0,
              C>0,all(Q>0),all(VA>0),omega>0,omega<1,m>0,x>0)
    HM <- omega*HF; HD <- (1-omega)*HF; HT <- (1-eta)*H
    cm <- omega*F; cd <- (1-omega)*F; ct <- (1-af)*C
    K <- alpha*VA/rk; z <- sqrt((1-alpha)*VA)
    N <- .2*z/sum(z); chi <- (sum(z)/.2)^2/C
    w <- (1-alpha)*VA/N; r <- alpha*VA/K
    scale <- rep(1,4); active <- mus>0
    scale[active] <- mus[active]^(mus[active]/(1-mus[active]))
    A <- Q/(K^alpha*N^(1-alpha)*scale)
    Q_check <- (A*K^alpha*N^(1-alpha))^(1-mus)
    Q_check[active] <- Q_check[active]*H[active]^mus[active]
    NX <- c(M=Q[["M"]]-cm-sum(HM),D=Q[["D"]]-cd-sum(HD),
            X=Q[["X"]],T=Q[["T"]]-ct-I-gov-sum(HT))
    rr <- c(production=max(abs(Q_check-Q)),gross_output_foc=max(abs(H-mus*Q)),
        input_split=max(abs(H-HM-HD-HT)),VA=sum(VA)-1,
        GDP_double_deflated=sum(Q)-sum(H)-1,capital=sum(K)-ky,
        hours=sum(N)-.2,labor_foc=max(abs(w-chi*C*N)),
        capital_foc=max(abs(r-rk)),capital_euler=max(abs(1-beta/g*(r+1-delta))),
        bond_euler=1-beta/g*R,capital_accumulation=sum((G-1+delta)*K)-I,
        consumption=cm+cd+ct-C,M_market=NX[["M"]]+m,D_market=NX[["D"]],
        X_market=NX[["X"]]-x,TB=sum(NX)-TB,budget=C+I+gov+R*B-1-G*B,
        zero_profit=max(abs(Q-w*N-r*K-H)),
        food_absorption=F+sum(HF)-Q[["M"]]-Q[["D"]]-m,
        stationary_discount=beta*n-G/R)
    stopifnot(max(abs(rr))<1e-10,all(K>0),all(N>0),sum(N)<1)
    Omega <- matrix(c(a$sigma_M^2,a$sigma_MX,a$sigma_MX,a$sigma_X^2),2)
    stopifnot(all(abs(c(a$rho_M,a$rho_X))<1),
              min(eigen(Omega,symmetric=TRUE,only.values=TRUE)$values)>0)
    L <- t(chol(Omega)); stopifnot(max(abs(L%*%t(L)-Omega))<1e-12)
    summary <- data.frame(iso3c=a$iso3c,R=R,g=g,n=n,G_growth=G,beta=beta,
        alpha=alpha,mu=mu,eta=eta,theta=theta,alpha_F=af,delta=delta,
        Bbar=B,Gbar=gov,K_Y=ky,I=I,TB=TB,C=C,F=F,F_intermediate=sum(HF),
        d_abs=m/(F+sum(HF)),d_HH=m/F,omega_M=omega,omega_D=1-omega,
        chi=chi,VA_food=sum(VA[1:3]),VA_T=VA[4],rental=rk,
        sigma_F=.43,gamma=1,varphi=1,phi_K=2,phi_B=.01,
        rho_A=.85,rho_T=.85,sigma_A=.02,sigma_T=.02,
        rho_M=a$rho_M,rho_X=a$rho_X,sigma_M=a$sigma_M,sigma_X=a$sigma_X,
        sigma_MX=a$sigma_MX,L11=L[1,1],L21=L[2,1],L22=L[2,2],
        A_M=A[["M"]],A_D=A[["D"]],A_X=A[["X"]],A_T=A[["T"]],
        residual_max=max(abs(rr)))
    sectors <- data.frame(iso3c=a$iso3c,sector=names(Q),Q=as.numeric(Q),
        VA=as.numeric(VA),H=as.numeric(H),HF=as.numeric(HF),HM=as.numeric(HM),
        HD=as.numeric(HD),HT=as.numeric(HT),K=as.numeric(K),N=as.numeric(N),
        A=as.numeric(A),w=as.numeric(w),r=as.numeric(r),NX=as.numeric(NX))
    list(summary=summary,sectors=sectors,residuals=rr)
}
run_final_model_calibration <- function(inputs, out) {
    calibration_output_guard(out)
    a <- calibration_parameters(inputs)
    stopifnot(setequal(a$iso3c,production_countries()))
    # Require both original upstream target tables in the reproduction.
    {
        x <- nanoparquet::read_parquet(inputs[["country_calibration_targets"]])
        stopifnot(nrow(x)==14L,!anyDuplicated(x$iso3c),setequal(x$iso3c,a$iso3c))
        x <- x[match(a$iso3c,x$iso3c),]
        pairs <- c(alpha_F="selected_food_share",delta="delta",K_Y="capital_output_ratio",
                   Bbar="B_target",Gbar="gov_mean",m="m",x="x",hh_data="hh_mean",
                   I_data="fixed_invest_mean",TB_data="trade_balance_mean")
        for(k in names(pairs)) stopifnot(max(abs(a[[k]]-x[[pairs[[k]]]]))<1e-10)
    }
    {
        x <- nanoparquet::read_parquet(inputs[["revised_price_process_targets"]])
        stopifnot(nrow(x)==14L,!anyDuplicated(x$iso3c),setequal(x$iso3c,a$iso3c))
        x <- x[match(a$iso3c,x$iso3c),]
        for(k in c("rho_M","rho_X","sigma_M","sigma_X","sigma_MX"))
            stopifnot(max(abs(a[[k]]-x[[k]]))<1e-10)
    }
    summaries <- list(); sectors <- list(); checks <- list()
    for(j in seq_len(nrow(a))) {
        x <- a[j,]
        variants <- list(baseline=list(),zero_growth=list(zero_growth=TRUE),
            zero_intermediate=list(mu=0),zero_debt=list(zero_debt=TRUE),
            zero_government=list(zero_government=TRUE),theta_low=list(theta=.25),
            theta_high=list(theta=.75))
        for(nm in names(variants)) {
            v <- do.call(calibration_steady,c(list(a=x),variants[[nm]]))
            checks[[paste(x$iso3c,nm)]] <- data.frame(iso3c=x$iso3c,
                scenario=nm,condition=names(v$residuals),residual=as.numeric(v$residuals))
            if(nm=="baseline") {
                summaries[[x$iso3c]] <- v$summary; sectors[[x$iso3c]] <- v$sectors
            }
        }
    }
    s <- do.call(rbind,summaries); sec <- do.call(rbind,sectors); check <- do.call(rbind,checks)
    stopifnot(nrow(s)==14L,nrow(sec)==56L,nrow(check)==14L*7L*21L)
    # Off-steady-state cost derivatives; not a dynamic solution.
    f <- function(k,kp,G,phi=2) phi/2*(kp/k-G)^2*k
    k <- 1.3; kp <- 1.7; G <- 1.05; h <- 1e-6
    stopifnot(abs((f(k+h,kp,G)-f(k-h,kp,G))/(2*h)-(G^2-(kp/k)^2))<1e-8,
              abs((f(k,kp+h,G)-f(k,kp-h,G))/(2*h)-2*(kp/k-G))<1e-8)
    cat("14 baseline and 84 limiting/sensitivity cases; maximum residual ",
        max(abs(check$residual)),"\n",sep="")
    comp <- merge(s,a,by="iso3c",suffixes=c("","_input"),sort=TRUE)
    comp$I_stationary <- comp$delta*comp$K_Y
    comp$TB_stationary_old_R <- (1/.96-1)*comp$Bbar
    comp$TB_stationary_same_R <- (comp$R-1)*comp$Bbar
    comp$TB_BGP <- comp$TB
    comp$I_gap <- comp$I-comp$I_data
    comp$TB_gap <- comp$TB-comp$TB_data
    comp$HH_gap <- comp$C-comp$hh_data
    comp$alpha_if_fixed_I <- (comp$R-1+comp$delta)*comp$I_data/(comp$G_growth-1+comp$delta)
    comp$old_R_BGP_admissible <- comp$G_growth<1/.96
    tables <- list(
        final_country_parameters=s,
        country_steady_state=s,
        sectoral_steady_state=sec,
        steady_state_residuals=check,
        target_comparison=comp,
        growth_calibration_comparison=comp[c("iso3c","n","g","G_growth","I_data","I_stationary","I","I_gap",
                      "alpha","alpha_labsh","alpha_if_fixed_I","old_R_BGP_admissible")],
        external_balance_comparison=comp[c("iso3c","TB_data","TB_stationary_old_R","TB_stationary_same_R",
                     "TB_BGP","TB_gap","HH_gap")])
    paths <- vapply(names(tables),function(nm)
        write_validated_parquet(tables[[nm]],file.path(out,"calibration",paste0(nm,".parquet"))),
        character(1),USE.NAMES=FALSE)
    paths
}

if(sys.nframe()==0L) stop("Use _targets_calibration.R from the repository root")
