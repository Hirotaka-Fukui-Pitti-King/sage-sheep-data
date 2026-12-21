# Task IV-A. Conventional country-level posterior modes, not MCMC.
# Reuse the exact model, sample, and validated likelihood from Task III-B.
include(joinpath(@__DIR__,"final_soe_likelihood.jl"))
import Optim
import Distributions
using Random, SHA
BLAS.set_num_threads(1)

const IV_OUT = get(ENV,"FINAL_SOE_ESTIMATION_DIR",joinpath(ROOT_SOE,"output","redesign","structural_estimation_conventional"))
const IV_OLD_OUT = get(ENV,"FINAL_SOE_PREVIOUS_ESTIMATION_DIR",joinpath(ROOT_SOE,"output","redesign","structural_estimation"))
const IV_PRIOR_FILE = joinpath(ROOT_SOE,"data","source","conventional_priors.parquet")
const IV_START_FILE = joinpath(ROOT_SOE,"data","initialization","map_starts.parquet")
const IV_ISOLATION_FILE = joinpath(ROOT_SOE,"data","initialization","bfa_regression_point.parquet")
const IV_INITIAL_TEMPLATE = deepcopy(FinalSOE)
abspath(IV_OUT) != abspath(IV_OLD_OUT) || error("Preserve historical estimation output")
const IV_DOM = [:rho_A,:rho_T,:sigma_A,:sigma_T]
const IV_SPECS = Dict("S1"=>IV_DOM,"S2"=>vcat(IV_DOM,[:phi_B]))
const IV_ALL = vcat(IV_DOM,[:phi_K,:phi_B])
const IV_PRIOR_ROWS = soe_read(IV_PRIOR_FILE)
allunique(IV_PRIOR_ROWS.parameter) && Set(Symbol.(IV_PRIOR_ROWS.parameter))==Set(IV_ALL) ||
    error("Prior parameter inventory")
function iv_distribution(r)
    r.distribution=="Beta" && return Distributions.Beta(r.hyper1,r.hyper2)
    r.distribution=="Gamma" && return Distributions.Gamma(r.hyper1,r.hyper2)
    r.distribution=="InverseGamma" && return Distributions.InverseGamma(r.hyper1,r.hyper2)
    error("Unsupported conventional prior family ",r.distribution)
end
const IV_PRIORS = Dict(Symbol(r.parameter)=>iv_distribution(r) for r in eachrow(IV_PRIOR_ROWS))
const IV_OLD_PRIORS = Dict(
    :rho_A=>Distributions.Beta(3,1.5), :rho_T=>Distributions.Beta(3,1.5),
    :sigma_A=>Distributions.LogNormal(log(.03),1.0),
    :sigma_T=>Distributions.LogNormal(log(.03),1.0),
    :phi_K=>Distributions.LogNormal(log(3.3),1.2),
    :phi_B=>Distributions.LogNormal(log(.03),2.0))
# Fixed country/specification/stage/chain seed mapping.
function iv_seed(code,spec,stage,chain=0)
    ci=findfirst(==(code),SOE_CODES)
    si=findfirst(==(spec),["S1","S2"])
    ti=findfirst(==(stage),["prior","smoke","pilot","production","predictive","isolation"])
    any(isnothing,(ci,si,ti)) && error("Unknown RNG job")
    20261208+100000*ci+10000*si+100*ti+chain
end
iv_rho(k)=k in (:rho_A,:rho_T)
iv_admissible(k,x)=isfinite(x) && x>0 && (!iv_rho(k) || x<1)
function iv_to_u(k,x)
    iv_admissible(k,x) || error("Invalid inverse transform: ",k," ",x)
    iv_rho(k) ? log(x)-log1p(-x) : log(x)
end
function iv_from_u(k,u)
    if iv_rho(k)
        return u>=0 ? 1/(1+exp(-u)) : exp(u)/(1+exp(u))
    end
    exp(u)
end
# Original economic-coordinate density, NO transformation Jacobian for MAP.
# Future transformed-coordinate MCMC must add this log absolute Jacobian.
iv_logjac(k,x)=iv_rho(k) ? log(x)+log1p(-x) : log(x)
function iv_logprior(ks,x)
    length(ks)==length(x) || error("Parameter length mismatch")
    all(iv_admissible(k,v) for (k,v) in zip(ks,x)) || return -Inf
    sum(Distributions.logpdf(IV_PRIORS[k],v) for (k,v) in zip(ks,x))
end

iv_write(path,df) = soe_write_parquet(path,df)

function iv_prior_table()
    rows=NamedTuple[]
    for k in IV_ALL
        d=IV_PRIORS[k]
        family=String(only(IV_PRIOR_ROWS[IV_PRIOR_ROWS.parameter .== String(k),:distribution]))
        push!(rows,(parameter=String(k),distribution=family,
            hyper1=Distributions.params(d)[1],hyper2=Distributions.params(d)[2],
            mean=Statistics.mean(d),median=Statistics.median(d),mode=Distributions.mode(d),sd=Statistics.std(d),
            q25=Distributions.quantile(d,.25),q75=Distributions.quantile(d,.75),
            q05=Distributions.quantile(d,.05),q95=Distributions.quantile(d,.95),
            q025=Distributions.quantile(d,.025),q975=Distributions.quantile(d,.975),
            support=iv_rho(k) ? "(0,1)" : "(0,Inf)"))
    end
    iv_write(joinpath(IV_OUT,"prior_specification.parquet"),DataFrame(rows))
    comparison=NamedTuple[]
    for (version,pri) in (("historical",IV_OLD_PRIORS),("conventional_v1",IV_PRIORS)), k in IV_ALL
        d=pri[k]
        push!(comparison,(version=version,parameter=String(k),distribution=string(nameof(typeof(d))),
            hyper1=Distributions.params(d)[1],hyper2=Distributions.params(d)[2],
            mean=Statistics.mean(d),median=Statistics.median(d),mode=Distributions.mode(d),sd=Statistics.std(d),
            q025=Distributions.quantile(d,.025),q05=Distributions.quantile(d,.05),
            q25=Distributions.quantile(d,.25),q75=Distributions.quantile(d,.75),
            q95=Distributions.quantile(d,.95),q975=Distributions.quantile(d,.975)))
    end
    iv_write(joinpath(IV_OUT,"prior_comparison.parquet"),DataFrame(comparison))
    iv_write(joinpath(IV_OUT,"estimation_specifications.parquet"),DataFrame([
        (spec=sp,parameter=String(k),estimated=k in ks) for (sp,ks) in sort!(collect(IV_SPECS);by=first) for k in IV_ALL]))
end

function iv_contexts(;write_sample=true)
    df=soe_calibration(); macrodata=soe_read(SOE_S3); prices=soe_read(SOE_PRICES)
    allunique(zip(macrodata.iso3c,macrodata.year)) || error("Duplicate macro observations")
    allunique(zip(prices.iso3c,prices.year)) || error("Duplicate prices")
    pre=soe_read(joinpath(SOE_OUT,"likelihood_preflight.parquet"))
    pre=pre[pre.point .== "baseline",:]
    sort(String.(pre.iso3c))==sort(SOE_CODES) || error("Need completed Task III-B all-country likelihood file")
    all(pre.pass) && all(pre.package_full_sample) && all(pre.missing_price_cells .== 0) || error("Task III-B preflight incomplete")
    ctxs=Dict()
    sample=NamedTuple[]
    for code0 in SOE_CODES
        code=String(code0)
        row=only(eachrow(df[df.iso3c .== code,:]))
        p=soe_parameters(row); s=soe_analytical_ss(p)
        obs=soe_observations(code,row,macrodata,prices)
        startyear=code=="CIV" ? 2016 : code=="ETH" ? 2012 : 2008
        obs.years==collect(startyear:2024) || error("Changed S3 window ",code)
        obs.price_missing==0 || error("Unexpected missing prices ",code)
        chk=only(eachrow(pre[pre.iso3c .== code,:]))
        isapprox(obs.mean_y,chk.mean_y;atol=1e-12) &&
            isapprox(obs.mean_c,chk.mean_c;atol=1e-12) || error("Changed mean constants ",code)
        data=MacroModelling.KeyedArray(Matrix{Float64}(obs.data);Variables=SOE_OBS,Time=obs.years)
        price=sort(prices[prices.iso3c .== code,:],:year)
        ids=[only(findall(==(t),price.year)) for t in obs.years]
        pm=Float64.(price.growth_m[ids]); px=Float64.(price.growth_x[ids])
        all(isfinite,pm) && all(isfinite,px) || error("Nonfinite price growth")
        ctxs[code]=(code=code,p=p,s=s,obs=obs,data=data,pm=pm,px=px,refll=Float64(chk.joint_package),
            refprice=Float64(chk.price_marginal))
        push!(sample,(iso3c=code,first_year=first(obs.years),last_year=last(obs.years),
            n=length(obs.years),mean_y=obs.mean_y,mean_c=obs.mean_c,price_missing=0))
    end
    sum(r.n for r in sample)==226 || error("Changed total sample")
    write_sample && iv_write(joinpath(IV_OUT,"estimation_sample.parquet"),DataFrame(sample))
    ctxs
end

function iv_parameters(ctx,ks,x)
    p=copy(ctx.p)
    for (k,v) in zip(ks,x)
        p[k]=v
    end
    p
end

# Same likelihood route for MAP and NUTS; no proposal history in model state.
function iv_model_ll(model,ctx,par)
    ll=MacroModelling.get_loglikelihood(model,ctx.data,par;
        algorithm=:first_order,filter=:kalman,initial_covariance=:theoretical,
        sylvester_algorithm=:bartels_stewart,on_failure_loglikelihood=-Inf,verbose=false)
    (isnan(ll) || ll==Inf) && error("Unexpected nonfinite likelihood")
    ll
end
function iv_prepare(ctx)
    Base.pkgversion(MacroModelling)==v"0.1.46" || error("Use the previously verified MacroModelling 0.1.46")
    hasproperty(ctx,:template) && return ctx
    template=deepcopy(IV_INITIAL_TEMPLATE)
    ll=iv_model_ll(template,ctx,soe_vector(ctx.p))
    isfinite(ll) && isapprox(ll,ctx.refll;atol=1e-4,rtol=1e-7) ||
        error("Country baseline template likelihood mismatch ",ctx.code," ",ll," vs ",ctx.refll)
    merge(ctx,(template=template,))
end
function iv_ll(ctx,p)
    ctx=iv_prepare(ctx)
    Float64(iv_model_ll(deepcopy(ctx.template),ctx,soe_vector(p)))
end
iv_solution(ctx,p)=soe_solution(p,ctx.s;model=deepcopy(iv_prepare(ctx).template))
iv_residual(ctx,p)=soe_bridge(p,ctx.s;model=deepcopy(iv_prepare(ctx).template))

function iv_signature(ctx,spec,stage)
    parts=[string(VERSION),string(Base.active_project()),ctx.code,spec,stage,
        repr(soe_vector(ctx.p)),repr(ctx.obs.years),repr(ctx.obs.data),
        string(BLAS.get_num_threads()),string(Threads.nthreads())]
    append!(parts,[string(nameof(m),":",Base.pkgversion(m)) for m in (MacroModelling,Optim,Distributions,Parquet2,DataFrames)])
    for file in ("final_soe_model.jl","run_final_soe_model.jl","final_soe_likelihood.jl","run_final_soe_estimation.jl","parquet_interface.jl")
        push!(parts,bytes2hex(sha256(read(joinpath(@__DIR__,file)))))
    end
    for input in (IV_PRIOR_FILE, IV_START_FILE, IV_ISOLATION_FILE)
        push!(parts,bytes2hex(sha256(read(input))))
    end
    project=Base.active_project()
    if !isnothing(project)
        for file in (project,joinpath(dirname(project),"Manifest.toml"),joinpath(dirname(project),"Manifest-v"*string(VERSION.major)*"."*string(VERSION.minor)*".toml"))
            isfile(file) && push!(parts,bytes2hex(sha256(read(file))))
        end
    end
    bytes2hex(sha256(join(parts,"\n")))
end

function iv_score(ctx,ks,x)
    lp=iv_logprior(ks,x)
    isfinite(lp) || return (ll=-Inf,lp=lp,post=-Inf,status="outside_support_or_nonfinite_prior")
    ll=iv_ll(ctx,iv_parameters(ctx,ks,x))
    (ll=ll,lp=lp,post=ll+lp,status=isfinite(ll) ? "finite" : "package_failure")
end

function iv_check_base(ctx)
    ll=iv_ll(ctx,ctx.p)
    isapprox(ll,ctx.refll;atol=1e-4,rtol=1e-7) || error("Baseline likelihood mismatch ",ctx.code)
    ll
end

function iv_selftest(ctxs)
    for k in IV_ALL
        x=Statistics.median(IV_PRIORS[k])
        u=iv_to_u(k,x)
        isapprox(iv_from_u(k,u),x;rtol=1e-12) || error("Transform round trip ",k)
        fd=(iv_from_u(k,u+1e-5)-iv_from_u(k,u-1e-5))/(2e-5)
        isapprox(log(fd),iv_logjac(k,x);atol=1e-8) || error("Jacobian mismatch ",k)
        isfinite(iv_logprior([k],[x])) || error("Prior not finite ",k)
        iv_logprior([k],[-1.0])==-Inf || error("Negative support check ",k)
        iv_rho(k) && iv_logprior([k],[1.0]) != -Inf && error("Persistence support")
    end
    a=iv_check_base(ctxs["BFA"])
    iv_check_base(ctxs["ZAF"])
    b=iv_check_base(ctxs["BFA"])
    isapprox(a,b;atol=1e-6,rtol=1e-8) || error("Cross-country cache mismatch")
    ctx=ctxs["BFA"]
    x=[ctx.p[k] for k in IV_DOM]
    v=iv_score(ctx,IV_DOM,x)
    isapprox(v.post,v.ll+v.lp;atol=1e-12) || error("Original density mismatch")
    x[3]*=1.1
    v2=iv_score(ctx,IV_DOM,x)
    abs(v2.ll-v.ll)>1e-8 || error("Parameter update failed")
    println("Prior, transform, posterior and BFA-ZAF-BFA likelihood smoke test passed.")
end

function iv_metrics(ctx,p,sol)
    gr=[sol.ix[v] for v in SOE_GROWTH]
    V,AC=soe_cov(sol,gr,1:4); dom,domac=soe_cov(sol,gr,1:2); ext,extac=soe_cov(sol,gr,3:4)
    maximum(abs,V-dom-ext)<1e-9 || error("Variance additivity")
    m=soe_moment_row(ctx.code,"all",V,AC)
    sy=Statistics.std(ctx.obs.y); sc=Statistics.std(ctx.obs.c)
    merge(m,(data_y_sd=sy,data_c_sd=sc,data_ratio=sc/sy,
        data_yc_corr=Statistics.cor(ctx.obs.y,ctx.obs.c),
        data_y_ac1=Statistics.cor(ctx.obs.y[2:end],ctx.obs.y[1:end-1]),
        data_c_ac1=Statistics.cor(ctx.obs.c[2:end],ctx.obs.c[1:end-1]),
        data_y_m_corr=Statistics.cor(ctx.obs.y,ctx.pm),data_c_m_corr=Statistics.cor(ctx.obs.c,ctx.pm),
        data_y_x_corr=Statistics.cor(ctx.obs.y,ctx.px),data_c_x_corr=Statistics.cor(ctx.obs.c,ctx.px),
        external_y_sd=sqrt(ext[1,1]),external_c_sd=sqrt(ext[2,2]),domestic_c_sd=sqrt(dom[2,2]),
        floor=sqrt(ext[2,2])/sc,external_share=ext[2,2]/V[2,2],
        domestic_yc_cov=dom[1,2],external_yc_cov=ext[1,2],radius=sol.radius,d_abs=ctx.s[:d_abs]))
end

function iv_dynamic_outputs(ctx,p,sol)
    X=soe_irf(sol,21)
    L=[p[:L11] 0.;p[:L21] p[:L22]]
    pure=L\(0.01*Matrix{Float64}(I,2,2))
    irf=NamedTuple[]; fevd=NamedTuple[]
    gr=[sol.ix[v] for v in SOE_GROWTH]
    vars=[:C,:GDP_real,:I,:N,:B_in,:B,:TB,:P_F,:P_C,:p_D,:p_M,:p_X,
        :g_y,:g_c,:q_M,:q_D,:q_X,:q_T,:K_M,:K_D,:K_X,:K_T,:N_M,:N_D,:N_X,:N_T,
        :C_M,:C_D,:F_intermediate,:s_M]
    for v in vars,h in 1:21
        for (j,label) in enumerate(SOE_REF_SHOCKS)
            push!(irf,(variable=String(v),horizon=h-1,shock=label,level_deviation=X[sol.ix[v],h,j]))
        end
        for (j,label) in enumerate(("pure_M_1pct","pure_X_1pct"))
            response=sum(X[sol.ix[v],h,k+2]*pure[k,j] for k in 1:2)
            push!(irf,(variable=String(v),horizon=h-1,shock=label,level_deviation=response))
        end
    end
    for (j,v) in enumerate(SOE_GROWTH[1:2])
        for h in (1,2,5,10)
            w=[sum(abs2,X[gr[j],1:h,k]) for k in 1:4]
            sum(w)>0 || error("Zero FEVD denominator")
            w ./= sum(w)
            push!(fevd,(variable=String(v),horizon=string(h),domestic_share=sum(w[1:2]),
                external_share=sum(w[3:4]),A=w[1],T=w[2],M_first=w[3],X_residual=w[4]))
        end
        total=soe_cov(sol,[gr[j]],1:4)[1][1,1]
        w=[soe_cov(sol,[gr[j]],k:k)[1][1,1]/total for k in 1:4]
        isapprox(sum(w),1;atol=1e-8) || error("Long-run FEVD sum")
        push!(fevd,(variable=String(v),horizon="long_run",domestic_share=sum(w[1:2]),
            external_share=sum(w[3:4]),A=w[1],T=w[2],M_first=w[3],X_residual=w[4]))
    end
    DataFrame(irf),DataFrame(fevd)
end

function iv_resultdir(spec,code)
    joinpath(IV_OUT,"modes",spec,code)
end

function iv_starts(ctx,spec,ks)
    starts=[("benchmark",[ctx.p[k] for k in ks]),
        ("prior_median",[Statistics.median(IV_PRIORS[k]) for k in ks]),
        ("dispersed",[Distributions.quantile(IV_PRIORS[k],iv_rho(k) ? .25 : .75) for k in ks])]
    # The original historical MAP values are fixed initialization points only.
    # No old MAP output, chain or likelihood is reused as a production result.
    registry = soe_read(IV_START_FILE)
    old = registry[(registry.iso3c .== ctx.code) .& (registry.spec .== spec) .& 
                   (registry.start .== "historical_MAP"), :]
    if nrow(old) > 0
        length(unique(old.parameter)) == length(ks) == nrow(old) ||
            error("Invalid historical initialization inventory")
        historical = Dict(Symbol(r.parameter) => Float64(r.value) for r in eachrow(old))
        push!(starts, ("historical_MAP", [historical[k] for k in ks]))
    end
    if spec != "S1"
        file=joinpath(iv_resultdir("S1",ctx.code),"posterior_mode_parameters.parquet")
        if isfile(file) && isfile(joinpath(dirname(file),"posterior_mode_summary.parquet")) &&
            only(soe_read(joinpath(dirname(file),"posterior_mode_summary.parquet")).status)=="validated_multistart"
            tbl=soe_read(file)
            common=Dict(Symbol(r.parameter)=>Float64(r.value) for r in eachrow(tbl))
            push!(starts,("S1_mode",[get(common,k,ctx.p[k]) for k in ks]))
        end
    end
    starts
end

function iv_mode(ctx,spec;maxiter=1500)
    ctx=iv_prepare(ctx)
    ks=IV_SPECS[spec]; out=iv_resultdir(spec,ctx.code)
    starts=iv_starts(ctx,spec,ks)
    registry = soe_read(IV_START_FILE)
    original = registry[(registry.iso3c .== ctx.code) .& (registry.spec .== spec), :]
    # The S1 mode is re-estimated; other initial points must match archived inputs.
    for (label, values) in starts
        label == "S1_mode" && continue
        rows = original[original.start .== label, :]
        nrow(rows) == length(ks) || error("Missing original start ",label)
        expected = [Float64(only(rows[rows.parameter .== String(k), :value])) for k in ks]
        all(isapprox.(values, expected; atol=1e-12, rtol=1e-12)) ||
            error("Initial point differs ",ctx.code," ",spec," ",label)
    end
    signature=iv_signature(ctx,spec,"mode:"*string(maxiter)*":"*repr(starts))
    marker=joinpath(out,"posterior_mode_summary.parquet")
    manifest=joinpath(out,"mode_manifest.parquet")
    files=("posterior_mode_parameters.parquet","posterior_mode_moments.parquet","posterior_mode_irfs.parquet",
        "posterior_mode_fevd.parquet","posterior_mode_candidates.parquet","posterior_mode_candidate_parameters.parquet",
        "mode_rank_diagnostics.parquet","mode_prediction_error_diagnostics.parquet","initial_parameters.parquet")
    if isfile(manifest)
        only(soe_read(manifest).signature)==signature || error("Stale MAP job fingerprint; archive job directory explicitly")
        if isfile(marker) && only(soe_read(marker).status)=="validated_multistart"
            all(file->isfile(joinpath(out,file)),files) || error("Incomplete saved MAP")
            println("Reuse validated MAP ",ctx.code," ",spec)
            return "validated_multistart"
        end
    elseif isdir(out) && !isempty(readdir(out))
        error("Unrecognized MAP outputs; archive first")
    end
    isfile(marker) && rm(marker)
    iv_write(manifest,DataFrame([(iso3c=ctx.code,spec=spec,signature=signature,maxiter=maxiter)]))
    iv_write(joinpath(out,"initial_parameters.parquet"),DataFrame([
        (start=label,parameter=String(k),value=v) for (label,x) in starts for (k,v) in zip(ks,x)]))
    iv_check_base(ctx)
    candidates=NamedTuple[]; candidate_params=NamedTuple[]
    best_x=nothing; best=-Inf; best_converged=false
    for (label,x0) in starts
        v0=iv_score(ctx,ks,x0)
        if !isfinite(v0.post)
            push!(candidates,(iso3c=ctx.code,spec=spec,start=label,status="invalid_start",
                converged=false,evaluations=0,package_failures=0,seconds=0.0,start_ll=v0.ll,
                start_lp=v0.lp,start_post=v0.post,final_ll=missing,final_lp=missing,final_post=missing))
            iv_write(joinpath(out,"posterior_mode_candidates.parquet"),DataFrame(candidates))
            continue
        end
        u0=[iv_to_u(k,v) for (k,v) in zip(ks,x0)]
        calls=Ref(0); failures=Ref(0)
        objective(u)=begin
            calls[]+=1
            v=iv_score(ctx,ks,[iv_from_u(k,w) for (k,w) in zip(ks,u)])
            v.status=="package_failure" && (failures[]+=1)
            isfinite(v.post) ? -v.post : Inf
        end
        t0=time()
        opt=Optim.optimize(objective,u0,Optim.NelderMead(),Optim.Options(iterations=maxiter,show_trace=false))
        x=[iv_from_u(k,u) for (k,u) in zip(ks,Optim.minimizer(opt))]
        v=iv_score(ctx,ks,x); ok=Optim.converged(opt)
        push!(candidates,(iso3c=ctx.code,spec=spec,start=label,status=v.status,
            converged=ok,evaluations=calls[],package_failures=failures[],seconds=time()-t0,
            start_ll=v0.ll,start_lp=v0.lp,start_post=v0.post,final_ll=v.ll,final_lp=v.lp,final_post=v.post))
        append!(candidate_params,[(iso3c=ctx.code,spec=spec,start=label,parameter=String(k),value=w) for (k,w) in zip(ks,x)])
        iv_write(joinpath(out,"posterior_mode_candidates.parquet"),DataFrame(candidates))
        iv_write(joinpath(out,"posterior_mode_candidate_parameters.parquet"),DataFrame(candidate_params))
        if v.post>best
            best=v.post; best_x=copy(x); best_converged=ok
        end
        println(ctx.code," ",spec," ",label,": log posterior=",v.post," converged=",ok)
    end
    isnothing(best_x) && error("No finite mode candidate ",ctx.code," ",spec)
    p=iv_parameters(ctx,ks,best_x); sol=iv_solution(ctx,p)
    residual=maximum(abs,iv_residual(ctx,p))
    v=iv_score(ctx,ks,best_x)
    independent=soe_kalman(sol,ctx.obs,SOE_OBS)
    priceobs=merge(ctx.obs,(data=ctx.obs.data[3:4,:],))
    price_ll=soe_kalman(sol,priceobs,SOE_OBS[3:4]).ll
    isapprox(v.ll,independent.ll;atol=1e-4,rtol=1e-6) || error("Mode likelihood mismatch")
    isapprox(price_ll,ctx.refprice;atol=1e-6,rtol=1e-7) || error("Foreign marginal likelihood changed")
    ranks=soe_rank(sol)
    minimum(ranks.joint_rank)==4 && minimum(ranks.conditional_rank)==2 || error("Mode rank check failed")
    ranks.iso3c=fill(ctx.code,nrow(ranks));ranks.spec=fill(spec,nrow(ranks))
    pd=independent.diagnostics
    pd.iso3c=fill(ctx.code,nrow(pd));pd.spec=fill(spec,nrow(pd))
    iv_write(joinpath(out,"mode_rank_diagnostics.parquet"),ranks)
    iv_write(joinpath(out,"mode_prediction_error_diagnostics.parquet"),pd)
    m=iv_metrics(ctx,p,sol)
    if spec=="S1"
        base=iv_metrics(ctx,ctx.p,iv_solution(ctx,ctx.p))
        isapprox(m.external_c_sd,base.external_c_sd;atol=1e-8,rtol=1e-6) ||
            error("S1 external volatility changed")
    end
    irf,fevd=iv_dynamic_outputs(ctx,p,sol)
    for tbl in (irf,fevd)
        tbl.iso3c=fill(ctx.code,nrow(tbl)); tbl.spec=fill(spec,nrow(tbl))
    end
    pars=DataFrame([(iso3c=ctx.code,spec=spec,parameter=String(k),value=p[k],
        estimated=k in ks,prior_percentile=k in ks ? Distributions.cdf(IV_PRIORS[k],p[k]) : missing)
        for k in IV_ALL])
    near=[r for r in candidates if r.converged && !ismissing(r.final_post) && isfinite(r.final_post) && abs(r.final_post-v.post)<=1e-3]
    ready=best_converged && length(near)>=2
    status=ready ? "validated_multistart" : "review_optimization"
    summary=DataFrame([(iso3c=ctx.code,spec=spec,status=status,converged=best_converged,
        n_near_converged=length(near),ll=v.ll,lp=v.lp,post=v.post,
        baseline_ll=ctx.refll,ll_gain=v.ll-ctx.refll,independent_ll=independent.ll,
        conditional_ll=v.ll-price_ll,price_marginal=price_ll,
        ll_abs_diff=abs(v.ll-independent.ll),residual=residual,radius=sol.radius,
        min_innovation_eigen=minimum(independent.diagnostics.min_eigen),
        max_innovation_condition=maximum(independent.diagnostics.condition))])
    iv_write(joinpath(out,"posterior_mode_parameters.parquet"),pars)
    iv_write(joinpath(out,"posterior_mode_moments.parquet"),DataFrame([merge(m,(spec=spec,status=status))]))
    iv_write(joinpath(out,"posterior_mode_irfs.parquet"),irf)
    iv_write(joinpath(out,"posterior_mode_fevd.parquet"),fevd)
    # Summary is the completion marker and is written last.
    iv_write(joinpath(out,"posterior_mode_summary.parquet"),summary)
    println(ctx.code," ",spec,": ",status,", floor=",m.floor)
    status
end

function iv_propagation(ctx)
    rows=NamedTuple[]
    for (k,vals) in ((:phi_B,[.0001,.001,.005,.01,.02,.1,1.]),
        (:phi_K,[.5,1.,2.,4.,8.,20.,80.]),(:sigma_F,[.2,.43,.7,1.5,2.]))
        for v in vals
            p=copy(ctx.p);p[k]=v
            ll=iv_ll(ctx,p)
            if !isfinite(ll)
                push!(rows,(iso3c=ctx.code,parameter=String(k),value=v,status="package_failure",ll=ll))
                continue
            end
            sol=iv_solution(ctx,p); m=iv_metrics(ctx,p,sol)
            push!(rows,merge(m,(parameter=String(k),value=v,status="pass",ll=ll)))
        end
    end
    # cols=:union retains failed rows with missing diagnostics.
    df=vcat([DataFrame([r]) for r in rows]...;cols=:union)
    iv_write(joinpath(IV_OUT,"propagation",ctx.code*".parquet"),df)
end

function iv_prior_predictive(ctx,spec;draws=200,allow_review=false)
    ctx=iv_prepare(ctx)
    ks=IV_SPECS[spec]; seed=iv_seed(ctx.code,spec,"prior")
    rng=MersenneTwister(seed)
    out=joinpath(IV_OUT,"prior_predictive",spec,ctx.code*".parquet")
    marker=joinpath(IV_OUT,"prior_predictive",spec,ctx.code*"_status.parquet")
    signature=iv_signature(ctx,spec,"prior:"*string(draws)*":"*string(seed))
    if isfile(marker)
        row=only(eachrow(soe_read(marker)))
        row.signature==signature || error("Stale prior predictive job; archive separately")
        if row.status=="pass"
            t=soe_read(out)
            nrow(t)==draws && all(t.status .== "pass") || error("Incomplete prior predictive results")
            println("Reuse prior predictive ",ctx.code," ",spec);return
        end
    end
    isfile(marker) && rm(marker)
    rows=NamedTuple[]
    for d in 1:draws
        vals=Dict(k=>rand(rng,IV_PRIORS[k]) for k in IV_ALL)
        p=iv_parameters(ctx,ks,[vals[k] for k in ks])
        tag=merge((iso3c=ctx.code,spec=spec,draw=d,seed=seed,
            s_A=p[:sigma_A]/sqrt((1-p[:rho_A])*(1+p[:rho_A])),s_T=p[:sigma_T]/sqrt((1-p[:rho_T])*(1+p[:rho_T])),
            h_A=log(.5)/log(p[:rho_A]),h_T=log(.5)/log(p[:rho_T])),
            NamedTuple{Tuple(IV_ALL)}(Tuple(p[k] for k in IV_ALL)))
        ll=missing
        try
            ll=iv_ll(ctx,p)
            # Existence of the solution and population moments do not depend
            # on whether the package likelihood happens to return -Inf.
            sol=iv_solution(ctx,p)
            push!(rows,merge(iv_metrics(ctx,p,sol),tag,(status=isfinite(ll) ? "pass" : "package_likelihood_failure",ll=ll,message="")))
        catch exc
            exc isa InterruptException && rethrow()
            push!(rows,merge(tag,(status="exception",ll=ll,message=sprint(showerror,exc))))
        end
        if d%20==0 || d==draws
            iv_write(out,vcat([DataFrame([r]) for r in rows]...;cols=:union))
        end
    end
    ok=all(r.status=="pass" for r in rows)
    iv_write(marker,DataFrame([(status=ok ? "pass" : "review",draws=draws,seed=seed,signature=signature)]))
    ok || (allow_review && ctx.code == "ZAF") || error("Prior predictive numerical review required ",ctx.code," ",spec)
end

function iv_collect()
    root=joinpath(IV_OUT,"modes")
    isdir(root) || error("No saved mode results")
    files=("posterior_mode_summary.parquet","posterior_mode_parameters.parquet","posterior_mode_candidates.parquet",
        "posterior_mode_candidate_parameters.parquet","posterior_mode_moments.parquet","posterior_mode_fevd.parquet")
    for file in files
        paths=String[]
        for (dir,dirs,fs) in walkdir(root)
            file in fs && push!(paths,joinpath(dir,file))
        end
        isempty(paths) || iv_write(joinpath(IV_OUT,file),vcat([soe_read(p) for p in sort(paths)]...;cols=:union))
    end
    # Missing country/spec pairs are explicitly pending; no automatic model selection.
    rows=NamedTuple[]
    for spec in sort!(collect(keys(IV_SPECS))),code in SOE_CODES
        f=joinpath(iv_resultdir(spec,code),"posterior_mode_summary.parquet")
        status=isfile(f) ? String(only(soe_read(f).status)) : "pending"
        push!(rows,(iso3c=String(code),spec=spec,status=status))
    end
    iv_write(joinpath(IV_OUT,"production_estimation_readiness.parquet"),DataFrame(rows))
end


# Read-only serial/parallel numerical regression at the same validated MAP.
function iv_probe_signature(ctx,spec)
    dir=iv_resultdir(spec,ctx.code)
    parts=[iv_signature(ctx,spec,"parallel_probe")]
    for name in ("posterior_mode_parameters.parquet","posterior_mode_summary.parquet","mode_manifest.parquet")
        push!(parts,bytes2hex(sha256(read(joinpath(dir,name)))))
    end
    bytes2hex(sha256(join(parts,":")))
end

function iv_probe(ctx,spec,label)
    label in ("serial","parallel") || error("Probe label")
    ctx=iv_prepare(ctx)
    ks=IV_SPECS[spec]
    dir=iv_resultdir(spec,ctx.code)
    t=soe_read(joinpath(dir,"posterior_mode_parameters.parquet"))
    m=only(eachrow(soe_read(joinpath(dir,"posterior_mode_summary.parquet"))))
    man=only(eachrow(soe_read(joinpath(dir,"mode_manifest.parquet"))))
    expected=iv_signature(ctx,spec,"mode:"*string(man.maxiter)*":"*repr(iv_starts(ctx,spec,ks)))
    m.status=="validated_multistart" && man.signature==expected || error("Probe needs current validated MAP")
    x=[Float64(only(t[t.parameter .== String(k),:value])) for k in ks]
    p=iv_parameters(ctx,ks,x); v=iv_score(ctx,ks,x)
    isfinite(v.post) && isapprox(v.post,m.post;atol=1e-4,rtol=1e-7) || error("Probe MAP mismatch")
    sol=iv_solution(ctx,p)
    ir,fe=iv_dynamic_outputs(ctx,p,sol)
    seed=iv_seed(ctx.code,spec,"predictive",1)
    rng=MersenneTwister(seed)
    out=joinpath(IV_OUT,"parallel_probe",label,spec,ctx.code)
    metrics=iv_metrics(ctx,p,sol)
    row=merge(metrics,(spec=spec,baseline_ll=iv_check_base(ctx),ll=v.ll,post=v.post,
        rng_check=rand(rng),seed=seed,signature=iv_probe_signature(ctx,spec)))
    iv_write(joinpath(out,"metrics.parquet"),DataFrame([row]))
    iv_write(joinpath(out,"parameters.parquet"),DataFrame([(parameter=String(k),value=w) for (k,w) in zip(ks,x)]))
    iv_write(joinpath(out,"transition.parquet"),DataFrame(sol.A,:auto))
    iv_write(joinpath(out,"shock_loading.parquet"),DataFrame(sol.B,:auto))
    iv_write(joinpath(out,"irf.parquet"),ir)
    iv_write(joinpath(out,"fevd.parquet"),fe)
    iv_write(joinpath(out,"status.parquet"),DataFrame([(status="pass",signature=row.signature)]))
end

function iv_compare_probes(ctxs)
    rows=NamedTuple[]
    for spec in ("S1","S2"),code in ("BFA","KEN","ZAF")
        signature=iv_probe_signature(ctxs[code],spec)
        a=joinpath(IV_OUT,"parallel_probe","serial",spec,code)
        b=joinpath(IV_OUT,"parallel_probe","parallel",spec,code)
        for d in (a,b)
            st=only(eachrow(soe_read(joinpath(d,"status.parquet"))))
            st.status=="pass" && st.signature==signature || error("Stale probe ",d)
        end
        for file in ("metrics.parquet","parameters.parquet","transition.parquet","shock_loading.parquet","irf.parquet","fevd.parquet")
            x=soe_read(joinpath(a,file)); y=soe_read(joinpath(b,file))
            size(x)==size(y) && names(x)==names(y) || error("Probe shape mismatch")
            maxdiff=0.; pass=true
            for col in propertynames(x),i in 1:nrow(x)
                u=x[i,col]; v=y[i,col]
                if u isa Real && v isa Real
                    pass &= isfinite(u) && isfinite(v) && isapprox(u,v;atol=1e-8,rtol=1e-6)
                    maxdiff=max(maxdiff,abs(Float64(u)-Float64(v)))
                else
                    pass &= isequal(u,v)
                end
            end
            push!(rows,(iso3c=code,spec=spec,file=file,signature=signature,max_abs_difference=maxdiff,pass=pass))
        end
    end
    iv_write(joinpath(IV_OUT,"parallel_validation.parquet"),DataFrame(rows))
    all(r.pass for r in rows) || error("Serial/parallel numerical regression failed")
    println("Serial/parallel MAP evaluation, moments, IRF and FEVD regression passed")
end

function iv_main(args)
    println("Julia ",VERSION," MacroModelling ",Base.pkgversion(MacroModelling),
        " Optim ",Base.pkgversion(Optim)," Distributions ",Base.pkgversion(Distributions))
    if args==["--collect"]
        iv_collect();return
    elseif args==["--prepare"]
        iv_prior_table()
        iv_contexts(write_sample=true)
        return
    end
    ctxs=iv_contexts(write_sample=false)
    if args==["--self-test"]
        iv_selftest(ctxs)
    elseif args==["--compare-probes"]
        iv_compare_probes(ctxs)
    elseif length(args)==5 && args[1]=="--probe" && args[3]=="--spec"
        iv_probe(ctxs[args[2]],args[4],args[5])
    elseif length(args)==4 && args[1]=="--prior-predictive" && args[3]=="--spec"
        iv_prior_predictive(ctxs[args[2]],args[4];draws=200)
    elseif length(args)==4 && args[1]=="--mode" && args[3]=="--spec"
        status=iv_mode(ctxs[args[2]],args[4])
        status=="validated_multistart" || error("MAP requires optimization review")
    else
        error("Usage: --prepare | --self-test | --probe ISO --spec S1 serial|parallel | --compare-probes | --prior-predictive ISO --spec S1 | --mode ISO --spec S1 | --collect")
    end
end
if abspath(PROGRAM_FILE)==@__FILE__
    iv_main(ARGS)
end
