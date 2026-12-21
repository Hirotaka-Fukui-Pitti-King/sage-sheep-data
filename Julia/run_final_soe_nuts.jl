# Task IV-B1: preserve the validated first-order likelihood and priors.
include(joinpath(@__DIR__,"run_final_soe_estimation.jl"))
import Turing
import ForwardDiff
import DifferentiationInterface as DI
import MCMCDiagnosticTools as MD
using SHA
if "--backend" in ARGS && last(ARGS)=="Mooncake"
    import Mooncake
end

const DP = Turing.DynamicPPL
const LDP = Turing.LogDensityProblems
const MC = Turing.MCMCChains
const NUTS_OUT = get(ENV,"FINAL_SOE_NUTS_DIR",joinpath(ROOT_SOE,"output","redesign","nuts_conventional"))
for old in ("nuts_pilot","nuts_pilot_isolated","nuts_pilot_context_repair")
    abspath(NUTS_OUT) != abspath(joinpath(ROOT_SOE,"output","redesign",old)) || error("Preserve historical NUTS results")
end
const NV_CODES = ["BFA","MRT","SEN","KEN","ZAF"]

function nv_environment(backend;job="standalone")
    Base.pkgversion(MacroModelling)==v"0.1.46" || error("Use verified MacroModelling 0.1.46")
    # The linked VarInfo and sampler interfaces below follow these tagged sources.
    v"0.39.0"<=Base.pkgversion(Turing)<v"0.40.0" ||
        error("This adapter targets Turing 0.39.x; inspect installed version before changing environment")
    v"0.36.3"<=Base.pkgversion(DP)<v"0.37.0" ||
        error("This adapter targets DynamicPPL 0.36.3+ within 0.36.x")
    if backend=="ForwardDiff"
        ad=Turing.AutoForwardDiff()
    elseif backend=="Mooncake"
        isdefined(@__MODULE__,:Mooncake) || error("Load Mooncake before selecting it")
        ad=Turing.AutoMooncake()
    else
        error("Backend must be ForwardDiff or Mooncake")
    end
    mods=[MacroModelling,Turing,DP,ForwardDiff,DI,MD,MC,Optim,Distributions]
    backend=="Mooncake" && push!(mods,Mooncake)
    iv_write(joinpath(NUTS_OUT,backend,"environment",job,"environment_versions.parquet"),DataFrame([
        (package="Julia",version=string(VERSION),active_project=string(Base.active_project()));
        [(package=string(nameof(m)),version=string(Base.pkgversion(m)),active_project=string(Base.active_project())) for m in mods]
    ]))
    ad
end

function nv_context(ctx,spec;write_checks=true)
    ctx=iv_prepare(ctx)
    spec in ("S1","S2") || error("Only S1 and S2 are authorized")
    ks=IV_SPECS[spec]
    names=Symbol.(MacroModelling.get_parameters(FinalSOE))
    length(names)==30 && allunique(names) || error("Parameter inventory")
    base=soe_vector(ctx.p)
    idx=[something(findfirst(==(k),ks),0) for k in names]
    count(!iszero,idx)==length(ks) || error("Missing estimated parameters")
    dir=iv_resultdir(spec,ctx.code)
    t=soe_read(joinpath(dir,"posterior_mode_parameters.parquet"))
    s=only(eachrow(soe_read(joinpath(dir,"posterior_mode_summary.parquet"))))
    s.status=="validated_multistart" || error("Need validated conventional MAP")
    manifest=only(eachrow(soe_read(joinpath(dir,"mode_manifest.parquet"))))
    expected=iv_signature(ctx,spec,"mode:"*string(manifest.maxiter)*":"*repr(iv_starts(ctx,spec,ks)))
    manifest.signature==expected || error("Stale conventional MAP fingerprint")
    x=[Float64(only(t[t.parameter .== String(k),:value])) for k in ks]
    template=ctx.template
    result=(ctx=ctx,spec=spec,ks=ks,names=names,base=base,idx=idx,map=x,map_ll=Float64(s.ll),map_post=Float64(s.post),template=template)
    checkdir=joinpath(NUTS_OUT,"context_checks",spec,ctx.code)
    baseline_ll=nv_ll(result,[ctx.p[k] for k in ks])
    baseline_ok=isfinite(baseline_ll) && isapprox(baseline_ll,ctx.refll;atol=1e-4,rtol=1e-7)
    write_checks && iv_write(joinpath(checkdir,"baseline.parquet"),DataFrame([(iso3c=ctx.code,spec=spec,
        actual=baseline_ll,reference=ctx.refll,pass=baseline_ok)]))
    baseline_ok || error("Isolated template baseline mismatch: ",ctx.code," ",spec)
    map_ll=nv_ll(result,x)
    map_prior=iv_logprior(ks,x)
    map_post=map_ll+map_prior
    map_ok=all(isfinite,(map_ll,map_prior,map_post)) &&
        isapprox(map_ll,s.ll;atol=1e-4,rtol=1e-7) &&
        isapprox(map_post,s.post;atol=1e-4,rtol=1e-7)
    write_checks && iv_write(joinpath(checkdir,"map.parquet"),DataFrame([(iso3c=ctx.code,spec=spec,
        actual_ll=map_ll,reference_ll=Float64(s.ll),actual_prior=map_prior,
        reference_prior=Float64(s.post-s.ll),actual_post=map_post,reference_post=Float64(s.post),pass=map_ok)]))
    map_ok || error("Isolated MAP density mismatch: ",ctx.code," ",spec,
        " actual_ll=",map_ll," reference_ll=",s.ll," actual_post=",map_post,
        " reference_post=",s.post)
    write_checks && iv_write(joinpath(NUTS_OUT,"parameter_ordering",spec,ctx.code*".parquet"),DataFrame([
        (index=i,parameter=String(k),estimated_index=idx[i],baseline=base[i]) for (i,k) in enumerate(names)]))
    result
end

# Only the four/five estimated coordinates are differentiated.
# Comprehension has no mutation of the calibrated dictionary or typed Float64 assignment.
function nv_vector(n,x)
    length(x)==length(n.ks) || error("Parameter dimension")
    [j==0 ? n.base[i]+zero(x[1]) : x[j] for (i,j) in enumerate(n.idx)]
end

function nv_ll(n,x)
    all(iv_admissible(k,v) for (k,v) in zip(n.ks,x)) || return oftype(x[1],-Inf)
    ll=nv_model_ll(deepcopy(n.template),n,x)
    (isnan(ll) || ll==Inf) && error("Unexpected nonfinite likelihood")
    ll
end

nv_model_ll(model,n,x)=iv_model_ll(model,n.ctx,nv_vector(n,x))

nv_x(n,u)=[iv_from_u(k,v) for (k,v) in zip(n.ks,u)]
nv_u(n,x)=[iv_to_u(k,v) for (k,v) in zip(n.ks,x)]
nv_prior(n,u)=iv_logprior(n.ks,nv_x(n,u))
nv_jac(n,u)=sum(iv_logjac(k,x) for (k,x) in zip(n.ks,nv_x(n,u)))
nv_llu(n,u)=nv_ll(n,nv_x(n,u))
nv_target(n,u)=nv_llu(n,u)+nv_prior(n,u)+nv_jac(n,u)

# Turing does the bijectors and Jacobian. No manual Jacobian in these models.
Turing.@model function nv_s1(n)
    rho_A ~ IV_PRIORS[:rho_A]
    rho_T ~ IV_PRIORS[:rho_T]
    sigma_A ~ IV_PRIORS[:sigma_A]
    sigma_T ~ IV_PRIORS[:sigma_T]
    Turing.@addlogprob! nv_ll(n,[rho_A,rho_T,sigma_A,sigma_T])
end
Turing.@model function nv_s2(n)
    rho_A ~ IV_PRIORS[:rho_A]
    rho_T ~ IV_PRIORS[:rho_T]
    sigma_A ~ IV_PRIORS[:sigma_A]
    sigma_T ~ IV_PRIORS[:sigma_T]
    phi_B ~ IV_PRIORS[:phi_B]
    Turing.@addlogprob! nv_ll(n,[rho_A,rho_T,sigma_A,sigma_T,phi_B])
end
nv_model(n)=n.spec=="S1" ? nv_s1(n) : nv_s2(n)

function nv_varinfo(n,model,x)
    vi=DP.VarInfo(MersenneTwister(1729),model)
    string.(collect(keys(vi)))==String.(n.ks) || error("Turing variable order differs")
    vi=DP.unflatten(vi,x)
    isapprox(vi[:],x;atol=1e-12,rtol=1e-12) || error("VarInfo insertion failed")
    vi
end

function nv_linked(n,model,x,ad)
    vi=nv_varinfo(n,model,x)
    raw=LDP.logdensity(DP.LogDensityFunction(model,vi),x)
    target=nv_ll(n,x)+iv_logprior(n.ks,x)
    isapprox(raw,target;atol=1e-7,rtol=1e-9) || error("Unlinked Turing density mismatch")
    vi=DP.link!!(DP.DynamicTransformation(),vi,model)
    u=Float64.(vi[:])
    isapprox(u,nv_u(n,x);atol=1e-9,rtol=1e-9) || error("Unexpected bijector coordinates")
    ldf=DP.LogDensityFunction(model,vi;adtype=ad)
    LDP.dimension(ldf)==length(x) || error("Linked density dimension")
    (ldf=ldf,u=u,raw=raw)
end

# Central FD reference: select a stable adjacent pair independently of AD.
# Preserve all tested steps for inspection, including finite-difference failures.
function nv_fd(f,u,direction)
    steps=[1e-3,1e-4,1e-5,1e-6]
    vals=[(f(u+h*direction)-f(u-h*direction))/(2*h) for h in steps]
    all(isfinite,vals) || error("Nonfinite central difference; inspect point")
    j=argmin(abs.(diff(vals)))
    (value=vals[j+1],step=steps[j+1],stability=abs(vals[j+1]-vals[j]),all=vals)
end
nv_tol(a,b)=1e-5+1e-4*max(abs(a),abs(b))

function nv_points(n)
    x0=[n.ctx.p[k] for k in n.ks]
    xp=[Statistics.median(IV_PRIORS[k]) for k in n.ks]
    u=nv_u(n,n.map)
    near=nv_x(n,u .+ [isodd(i) ? -.2 : .15 for i in eachindex(u)])
    [("benchmark",x0),("MAP",n.map),("prior_median",xp),("near_MAP",near),("dispersed",nv_initial(n,3))]
end

function nv_check(n,ad,backend)
    dir=joinpath(NUTS_OUT,backend,"ad",n.spec,n.ctx.code)
    rows=NamedTuple[]; scalars=NamedTuple[]; bench=NamedTuple[]
    for (label,x) in nv_points(n)
        p=iv_parameters(n.ctx,n.ks,x)
        base=iv_ll(n.ctx,p); new=nv_ll(n,x)
        sol=iv_solution(n.ctx,p)
        independent=soe_kalman(sol,n.ctx.obs,SOE_OBS).ll
        all(isfinite,(new,base,independent)) && all(isapprox(new,v;atol=1e-4,rtol=1e-7) for v in (base,independent)) || error("Scalar likelihood mismatch")
        all(nv_vector(n,x)[i]==(j==0 ? n.base[i] : x[j]) for (i,j) in enumerate(n.idx)) || error("Parameter assembly")
        label=="MAP" && !isapprox(base,n.map_ll;atol=1e-4,rtol=1e-7) && error("Saved MAP likelihood differs")
        m=nv_model(n)
        ldf_run=@timed nv_linked(n,m,x,ad)
        linked=ldf_run.value; u=linked.u
        push!(bench,(point=label,kind="linked_density_prepare",rep=0,seconds=ldf_run.time,bytes=ldf_run.bytes))
        f=v->nv_llu(n,v)
        ref=v->nv_target(n,v)
        actual=v->LDP.logdensity(linked.ldf,v)
        prior=v->nv_prior(n,v); jac=v->nv_jac(n,v)
        prep_run=@timed DI.prepare_gradient(f,ad,u)
        prep=prep_run.value
        push!(bench,(point=label,kind="likelihood_gradient_prepare",rep=0,seconds=prep_run.time,bytes=prep_run.bytes))
        llrun=@timed DI.value_and_gradient(f,prep,ad,u)
        trun=@timed LDP.logdensity_and_gradient(linked.ldf,u)
        llval,lg=llrun.value; lg=copy(lg)
        tv,tg=trun.value; tg=copy(tg)
        pg=ForwardDiff.gradient(prior,u); jg=ForwardDiff.gradient(jac,u)
        expected=ref(u)
        density_ok=all(isfinite,(tv,expected,llval,new)) && isapprox(tv,expected;atol=1e-7,rtol=1e-9) &&
            isapprox(llval,new;atol=1e-7,rtol=1e-9) &&
            isapprox(actual(u),expected;atol=1e-7,rtol=1e-9)
        add_ok=all(abs(a-b)<=nv_tol(a,b) for (a,b) in zip(tg,lg+pg+jg))
        push!(scalars,(point=label,old_ll=base,new_ll=new,independent_ll=independent,ad_ll=llval,
            turing_unlinked=linked.raw,original_target=new+iv_logprior(n.ks,x),turing_linked=tv,
            transformed_target=expected,density_pass=density_ok,component_additivity_pass=add_ok))
        for (target,fun,g) in (("likelihood",f,lg),("prior",prior,pg),("jacobian",jac,jg),
                               ("linked_turing",ref,tg),("linked_turing_own_density",actual,tg))
            directions=[(String(k),[Float64(i==j) for i in eachindex(u)]) for (j,k) in enumerate(n.ks)]
            push!(directions,("directional",normalize([Float64(isodd(i) ? i : -i) for i in eachindex(u)])))
            for (coord,d) in directions
                fd=nv_fd(fun,u,d); a=dot(g,d); b=fd.value
                pass=isfinite(a) && abs(a-b)<=nv_tol(a,b) && fd.stability<=nv_tol(a,b)
                push!(rows,(point=label,target=target,coordinate=coord,ad=a,fd=b,step=fd.step,
                    fd_stability=fd.stability,fd_h1e3=fd.all[1],fd_h1e4=fd.all[2],
                    fd_h1e5=fd.all[3],fd_h1e6=fd.all[4],abs_error=abs(a-b),tolerance=nv_tol(a,b),pass=pass))
            end
        end
        # First calls include compilation/AD preparation effects; warm repeated runs recorded separately.
        for (kind,elapsed) in (("likelihood_gradient_first",llrun),("linked_gradient_first",trun))
            push!(bench,(point=label,kind=kind,rep=0,seconds=elapsed.time,bytes=elapsed.bytes))
        end
        for rep in 1:5
            for (kind,thunk) in (("likelihood",()->f(u)),("likelihood_gradient",()->DI.value_and_gradient(f,prep,ad,u)),
                                 ("linked_gradient",()->LDP.logdensity_and_gradient(linked.ldf,u)))
                elapsed=@timed thunk()
                if kind=="likelihood"
                    isapprox(elapsed.value,new;atol=1e-7,rtol=1e-9) || error("Repeated LL changed")
                else
                    val,grad=elapsed.value
                    g=kind=="likelihood_gradient" ? lg : tg
                    v=kind=="likelihood_gradient" ? new : expected
                    isapprox(val,v;atol=1e-7,rtol=1e-9) && isapprox(grad,g;atol=1e-7,rtol=1e-7) || error("Repeated gradient changed")
                end
                push!(bench,(point=label,kind=kind,rep=rep,seconds=elapsed.time,bytes=elapsed.bytes))
            end
        end
        iv_write(joinpath(dir,"scalar_density.parquet"),DataFrame(scalars))
        iv_write(joinpath(dir,"gradients.parquet"),DataFrame(rows))
        iv_write(joinpath(dir,"benchmark.parquet"),DataFrame(bench))
        density_ok && add_ok && all(r.pass for r in rows) || error("Gradient/density validation failed; inspect Parquet")
        println(n.ctx.code," ",n.spec," ",backend," ",label,": passed")
    end
end

function nv_signature(n,backend; nuts_source_hash=nothing)
    mods=[MacroModelling,Turing,DP,ForwardDiff,DI,MD,MC,Optim,Distributions]
    backend=="Mooncake" && push!(mods,Mooncake)
    parts=[iv_signature(n.ctx,n.spec,"nuts"),string(VERSION),string(Base.active_project()),backend,n.ctx.code,n.spec,
        repr(n.names),repr(n.base),repr(n.map),repr(n.ctx.obs.years),repr(n.ctx.obs.data),
        repr([Distributions.params(IV_PRIORS[k]) for k in n.ks])]
    append!(parts,[string(nameof(m),":",Base.pkgversion(m)) for m in mods])
    for file in ("final_soe_model.jl","run_final_soe_model.jl","final_soe_likelihood.jl",
                 "run_final_soe_estimation.jl","run_final_soe_nuts.jl")
        h=bytes2hex(sha256(read(joinpath(@__DIR__,file))))
        push!(parts,file=="run_final_soe_nuts.jl" && !isnothing(nuts_source_hash) ? nuts_source_hash : h)
    end
    # Include resolved environment if available. No silent resume after changing packages.
    manifest=joinpath(dirname(Base.active_project()),"Manifest.toml")
    isfile(manifest) && push!(parts,bytes2hex(sha256(read(manifest))))
    bytes2hex(sha256(join(parts,"\n")))
end

function nv_gate(n,backend)
    dir=joinpath(NUTS_OUT,backend,"ad",n.spec,n.ctx.code)
    file=joinpath(dir,"status.parquet")
    isfile(file) || error("Run successful AD check first for ",n.ctx.code," ",n.spec," ",backend)
    s=only(eachrow(soe_read(file)))
    s.status=="pass" && s.signature==nv_signature(n,backend) || error("AD evidence stale; rerun for identical inputs")
    sc=soe_read(joinpath(dir,"scalar_density.parquet"))
    gr=soe_read(joinpath(dir,"gradients.parquet"))
    nrow(sc)==5 && all(sc.density_pass) && all(sc.component_additivity_pass) &&
        nrow(gr)==5*5*(length(n.ks)+1) && all(gr.pass) || error("Incomplete AD evidence")
end

# Each chain has independent initialization and RNG. Model and caches are used serially.
function nv_initial(n,c)
    u=nv_u(n,n.map)
    if c==2
        u[1]-=.7;u[3]+=.1
    elseif c==3
        u[1]-=1.5;u[2]-=.4
        length(u)==5 && (u[5]+=1.5)
    elseif c==4
        u[1]-=2.;u[3]-=.3
        length(u)==5 && (u[5]+=3.)
    end
    # Validate the original dispersed starts, shrinking the displacement
    # only when the proposed initial point has an invalid target/gradient.
    anchor=nv_u(n,n.map)
    for a in (1.,.5,.25,.125)
        v=anchor+a*(u-anchor)
        x=nv_x(n,v)
        target=nv_target(n,v)
        if isfinite(target)
            linked=nv_linked(n,nv_model(n),x,Turing.AutoForwardDiff())
            val,g=LDP.logdensity_and_gradient(linked.ldf,linked.u)
            if isfinite(val) && all(isfinite,g) && isapprox(val,target;atol=1e-7,rtol=1e-9)
                return x
            end
        end
    end
    error("No valid finite-gradient dispersed initialization for chain ",c)
end

function nv_chain_valid(t,ks)
    all(k in propertynames(t) for k in vcat(ks,[:lp])) || return false
    all(k->all(v->v isa Real && isfinite(v),t[!,k]),vcat(ks,[:lp])) || return false
    all(k->all(v->iv_admissible(k,v),t[!,k]),ks) || return false
    nrow(unique(t[:,ks]))>1 || return false
    for k in (:acceptance_rate,:hamiltonian_energy,:step_size)
        if k in propertynames(t)
            all(v->v isa Real && isfinite(v),t[!,k]) || return false
        end
    end
    true
end

function nv_run_signature(n,backend,stage)
    nw,nd,nc=stage=="smoke" ? (100,100,1) : (1000,1000,4)
    bytes2hex(sha256(join([nv_signature(n,backend),stage,string(nw),string(nd),string(nc),string(.90),string(10)],":")))
end

function nv_sample(n,ad,backend,stage)
    nv_gate(n,backend)
    stage in ("smoke","pilot","production") || error("Unknown sampling stage")
    stage=="pilot" && n.ctx.code != "BFA" && error("BFA pilot only")
    nw,nd,nc=stage=="smoke" ? (100,100,1) : (1000,1000,4)
    target=.90; depth=10
    dir=joinpath(NUTS_OUT,backend,stage,n.spec,n.ctx.code)
    mkpath(dir)
    manifest=joinpath(dir,"run_manifest.parquet")
    signature=nv_run_signature(n,backend,stage)
    if isfile(manifest)
        only(soe_read(manifest).signature)==signature || error("Run fingerprint differs; use fresh output directory")
    else
        isempty(readdir(dir)) || error("Unrecognized existing run files; archive first")
        iv_write(manifest,DataFrame([(signature=signature,iso3c=n.ctx.code,spec=n.spec,backend=backend,stage=stage,warmup=nw,retained=nd,chains=nc,target_accept=target,max_depth=depth)]))
    end
    model=nv_model(n)
    for c in 1:nc
        seed=iv_seed(n.ctx.code,n.spec,stage,c)
        chainfile=joinpath(dir,"chain_"*string(c)*".parquet")
        settingsfile=joinpath(dir,"chain_"*string(c)*"_settings.parquet")
        if isfile(settingsfile)
            s=only(eachrow(soe_read(settingsfile)))
            t=soe_read(chainfile)
            s.signature==signature && s.seed==seed && s.status=="complete" &&
                nrow(t)==nd && all(t.chain .== c) && t.iteration==collect(nw+1:nw+nd) ||
                error("Invalid saved completed chain")
            nv_chain_valid(t,n.ks) || error("Saved completed chain has nonfinite fields or no movement")
            checks=soe_read(joinpath(dir,"chain_"*string(c)*"_target_checks.parquet"))
            nrow(checks)==5 && all(checks.pass) && all(isfinite,checks.sampler_lp) && all(isfinite,checks.reference) || error("Saved target checks invalid")
            println("Reuse completed chain ",c);continue
        end
        x=nv_initial(n,c)
        iv_write(joinpath(dir,"chain_"*string(c)*"_initial.parquet"),DataFrame([
            (chain=c,seed=seed,parameter=String(k),value=v,unconstrained=iv_to_u(k,v)) for (k,v) in zip(n.ks,x)]))
        sampler=Turing.NUTS(nw,target;max_depth=depth,adtype=ad)
        # Turing 0.39.10 sample N is the retained count when discard_adapt=true.
        elapsed=@timed Turing.sample(MersenneTwister(seed),model,sampler,nd;
            initial_params=x,discard_adapt=true,discard_initial=nw,chain_type=MC.Chains,progress=true)
        ch=elapsed.value
        size(ch,1)==nd && size(ch,3)==1 || error("Unexpected retained draw count")
        # MCMCChains includes explicit iteration indices. Confirm discarded warmup.
        iters=collect(range(ch))
        iters==collect(nw+1:nw+nd) || error("Unexpected iteration indices; inspect warmup semantics")
        namesall=Symbol.(MC.names(ch))
        vals=Array(ch.value)
        size(vals)==(nd,length(namesall),1) || error("Chain array shape")
        all(k in namesall for k in n.ks) || error("Missing estimated parameter in chain")
        tab=DataFrame(vals[:,:,1],namesall)
        tab.chain=fill(c,nd);tab.iteration=iters
        # Compare the actual retained sampler log target against the independently
        # assembled transformed posterior. Turing 0.39 HMC stores linked lp.
        if !nv_chain_valid(tab,n.ks)
            iv_write(joinpath(dir,"chain_"*string(c)*"_rejected.parquet"),tab)
            error("Invalid retained chain: nonfinite fields or zero movement; raw failure saved")
        end
        target_checks=NamedTuple[]
        :lp in propertynames(tab) || error("Turing chain has no lp diagnostic")
        for i in unique(round.(Int,range(1,nd;length=5)))
            v=[Float64(tab[i,k]) for k in n.ks]
            check=nv_target(n,nv_u(n,v))
            ok=isfinite(tab.lp[i]) && isfinite(check) && isapprox(tab.lp[i],check;atol=1e-6,rtol=1e-8)
            push!(target_checks,(iteration=iters[i],sampler_lp=tab.lp[i],reference=check,pass=ok))
        end
        iv_write(joinpath(dir,"chain_"*string(c)*"_target_checks.parquet"),DataFrame(target_checks))
        if !all(r.pass for r in target_checks)
            iv_write(joinpath(dir,"chain_"*string(c)*"_rejected.parquet"),tab)
            error("Retained sampler target mismatch; raw failure saved")
        end
        iv_write(chainfile,tab)
        iv_write(settingsfile,DataFrame([(signature=signature,chain=c,seed=seed,
            backend=backend,warmup=nw,retained=nd,target_accept=target,max_depth=depth,
            first_iteration=first(iters),last_iteration=last(iters),seconds=elapsed.time,status="complete")]))
        println(n.spec," ",stage," chain ",c,": complete")
    end
end

function nv_stat(x)
    (mean=Statistics.mean(x),median=Statistics.median(x),sd=Statistics.std(x),
        q025=Statistics.quantile(x,.025),q05=Statistics.quantile(x,.05),
        q95=Statistics.quantile(x,.95),q975=Statistics.quantile(x,.975))
end
nv_scalar(x::Number)=Float64(x)
nv_scalar(x)=Float64(only(x))

function nv_diagnostics(n,backend,stage)
    dir=joinpath(NUTS_OUT,backend,stage,n.spec,n.ctx.code)
    nc=stage=="smoke" ? 1 : 4; nd=stage=="smoke" ? 100 : 1000
    nw=nd
    manifest=only(eachrow(soe_read(joinpath(dir,"run_manifest.parquet"))))
    signature=nv_run_signature(n,backend,stage)
    manifest.signature==signature || error("Diagnostic inputs differ from chain run")
    tables=[soe_read(joinpath(dir,"chain_"*string(c)*".parquet")) for c in 1:nc]
    for (c,t) in enumerate(tables)
        nrow(t)==nd && all(t.chain .== c) && t.iteration==collect(nw+1:nw+nd) || error("Saved chain invalid")
        checks=soe_read(joinpath(dir,"chain_"*string(c)*"_target_checks.parquet"))
        nrow(checks)==5 && all(checks.pass) && all(isfinite,checks.sampler_lp) && all(isfinite,checks.reference) || error("Saved target checks invalid")
        nv_chain_valid(t,n.ks) || error("Invalid saved chain: nonfinite fields or no movement")
        s=only(eachrow(soe_read(joinpath(dir,"chain_"*string(c)*"_settings.parquet"))))
        s.signature==signature && s.status=="complete" && s.backend==backend && s.retained==nd && s.warmup==nw || error("Chain settings mismatch")
    end
    draws=vcat(tables...;cols=:setequal)
    draws.s_A=draws.sigma_A ./ sqrt.((1 .- draws.rho_A) .* (1 .+ draws.rho_A))
    draws.s_T=draws.sigma_T ./ sqrt.((1 .- draws.rho_T) .* (1 .+ draws.rho_T))
    draws.h_A=log(.5) ./ log.(draws.rho_A);draws.h_T=log(.5) ./ log.(draws.rho_T)
    rows=NamedTuple[]
    for k in vcat(n.ks,[:s_A,:s_T,:h_A,:h_T])
        x=reshape(Float64.(draws[!,k]),nd,nc)
        rankr=nc>1 ? nv_scalar(MD.rhat(x;kind=:rank)) : missing
        bulk=nc>1 ? nv_scalar(MD.ess(x;kind=:bulk)) : missing
        tail=nc>1 ? nv_scalar(MD.ess(x;kind=:tail)) : missing
        mcse=nc>1 ? nv_scalar(MD.mcse(x)) : missing
        j=findfirst(==(k),n.ks)
        d=isnothing(j) ? nothing : IV_PRIORS[k]
        push!(rows,merge((parameter=String(k),map=isnothing(j) ? missing : n.map[j],
            prior_mean=isnothing(d) ? missing : Statistics.mean(d),
            prior_median=isnothing(d) ? missing : Statistics.median(d),
            prior_sd=isnothing(d) ? missing : Statistics.std(d),
            rhat=rankr,bulk_ess=bulk,tail_ess=tail,mcse=mcse),nv_stat(vec(x))))
    end
    sdiag=NamedTuple[]
    for (c,t) in enumerate(tables)
        # AdvancedHMC numerical_error denotes divergent/numerically unstable trajectories.
        # Save the raw fields; absent diagnostics remain missing, never zero.
        div=if :numerical_error in propertynames(t)
            all(v->v in (0,1,false,true),t.numerical_error) || error("Unexpected numerical_error coding")
            count(v->v==1,t.numerical_error)
        else
            missing
        end
        saturation=:tree_depth in propertynames(t) ? Statistics.mean(t.tree_depth .>= 10) : missing
        energy=:hamiltonian_energy in propertynames(t) ? Float64.(t.hamiltonian_energy) : Float64[]
        ebfmi=length(energy)>1 && Statistics.var(energy;corrected=false)>0 ?
            Statistics.mean(abs2,diff(energy))/Statistics.var(energy;corrected=false) : missing
        push!(sdiag,(chain=c,divergences=div,tree_depth_saturation=saturation,
            unique_vectors=nrow(unique(t[:,n.ks])),nonfinite_lp=count(v->!isfinite(v),t.lp),
            acceptance=:acceptance_rate in propertynames(t) ? Statistics.mean(t.acceptance_rate) : missing,
            step_size=:step_size in propertynames(t) ? last(t.step_size) : missing,
            ebfmi=ebfmi))
    end
    probs=NamedTuple[(quantity="rho_A",threshold=v,direction="above",posterior=Statistics.mean(draws.rho_A .> v),
        prior=Distributions.ccdf(IV_PRIORS[:rho_A],v)) for v in (.95,.99,.995)]
    append!(probs,[(quantity="s_A",threshold=v,direction="above",posterior=Statistics.mean(draws.s_A .> v),prior=missing) for v in (.5,1.)])
    if n.spec=="S2"
        append!(probs,[(quantity="phi_B",threshold=v,direction="below",posterior=Statistics.mean(draws.phi_B .< v),
            prior=Distributions.cdf(IV_PRIORS[:phi_B],v)) for v in (.01,.001)])
    end
    summary=DataFrame(rows); sampler=DataFrame(sdiag)
    iv_write(joinpath(dir,"posterior_draws.parquet"),draws)
    iv_write(joinpath(dir,"posterior_summary.parquet"),summary)
    iv_write(joinpath(dir,"sampler_diagnostics.parquet"),sampler)
    iv_write(joinpath(dir,"posterior_probabilities.parquet"),DataFrame(probs))
    iv_write(joinpath(dir,"posterior_correlation.parquet"),DataFrame(Statistics.cor(Matrix(draws[:,n.ks])),n.ks))
    # Conservative gate: any unknown divergence diagnostic requires review.
    pass=nc==4 && all(r->!ismissing(r.rhat) && r.rhat<=1.01 && r.bulk_ess>=400 && r.tail_ess>=400,rows) &&
        all(r->!ismissing(r.divergences) && r.divergences==0 && !ismissing(r.tree_depth_saturation) && r.tree_depth_saturation<=.01 &&
            !ismissing(r.ebfmi) && isfinite(r.ebfmi) && r.ebfmi>=.3,sdiag)
    status=stage=="smoke" ? "execution_only" : pass ? stage*"_diagnostics_pass" : "review"
    iv_write(joinpath(dir,"diagnostic_status.parquet"),DataFrame([(status=status,chains=nc,retained_per_chain=nd,signature=signature)]))
    println(n.spec," ",stage,": ",status)
    status
end


const NV_FIT_VARS=[:y_sd,:c_sd,:ratio,:yc_corr,:y_ac1,:c_ac1,:c_m_corr,:c_x_corr]
function nv_sample_moments(y,c,m,x)
    sy=Statistics.std(y); sc=Statistics.std(c)
    (y_sd=sy,c_sd=sc,ratio=sc/sy,yc_corr=Statistics.cor(y,c),
     y_ac1=Statistics.cor(y[2:end],y[1:end-1]),c_ac1=Statistics.cor(c[2:end],c[1:end-1]),
     c_m_corr=Statistics.cor(c,m),c_x_corr=Statistics.cor(c,x))
end

# Full joint predictive sample with stationary initial state, actual sample
# length and the same growth definitions; fixed external price process.
function nv_predictive_moments(n,sol,rng)
    P=soe_lyapunov(sol.A,sol.B*sol.B')
    ev=eigen(Symmetric(P))
    minimum(ev.values)>=-1e-10*max(1.,maximum(abs,ev.values)) || error("Non-PSD predictive covariance")
    x=ev.vectors*(sqrt.(max.(ev.values,0.))*randn(rng,length(ev.values)))
    ix=[sol.ix[v] for v in SOE_GROWTH]
    T=length(n.ctx.obs.years); out=zeros(4,T)
    for t in 1:T
        eps=randn(rng,4)
        out[:,t]=sol.H[ix,:]*x+sol.J[ix,:]*eps
        x=sol.A*x+sol.B*eps
    end
    y=vec(out[1,:]); c=vec(out[2,:])
    y .-= Statistics.mean(y);c .-= Statistics.mean(c)
    m=nv_sample_moments(y,c,vec(out[3,:]),vec(out[4,:]))
    all(isfinite,values(m)) || error("Nonfinite predictive moments")
    m
end

function nv_normalize_irf!(t,ss)
    response=Float64[]; units=String[]
    for r in eachrow(t)
        v=Symbol(r.variable)
        if v in (:B_in,:B,:TB)
            push!(response,100*r.level_deviation/ss[:GDP_nom])
            push!(units,"percent of steady-state GDP")
        elseif v in (:g_y,:g_c,:s_M)
            push!(response,100*r.level_deviation)
            push!(units,"percentage points")
        else
            ss[v]>0 || error("IRF positive-level normalization ",v)
            push!(response,100*r.level_deviation/ss[v])
            push!(units,"percent deviation")
        end
    end
    t.response=response;t.unit=units
    for (shock,v,other) in (("pure_M_1pct","p_M","p_X"),("pure_X_1pct","p_X","p_M"))
        a=only(t[(t.shock .== shock) .& (t.variable .== v) .& (t.horizon .== 0),:response])
        b=only(t[(t.shock .== shock) .& (t.variable .== other) .& (t.horizon .== 0),:response])
        isapprox(a,1.;atol=1e-8) && abs(b)<=1e-8 || error("Pure price shock normalization")
    end
    t
end

function nv_quantitative(n,backend;stage="production")
    nv_gate(n,backend)
    stage in ("pilot","production") || error("Quantitative stage")
    nv_diagnostics(n,backend,stage)==stage*"_diagnostics_pass" ||
        error("Quantitative diagnostic gate not passed")
    dir=joinpath(NUTS_OUT,backend,stage,n.spec,n.ctx.code)
    data=soe_read(joinpath(dir,"posterior_draws.parquet"))
    signature=bytes2hex(sha256(nv_run_signature(n,backend,stage)*":"*bytes2hex(sha256(read(joinpath(dir,"posterior_draws.parquet"))))))
    marker=joinpath(dir,"quantitative_status.parquet")
    if isfile(marker)
        row=only(eachrow(soe_read(marker)))
        row.signature==signature || error("Quantitative inputs changed; archive old outputs")
        files=("posterior_moments.parquet","posterior_fevd.parquet","posterior_irfs.parquet","irf_summary.parquet",
            "posterior_predictive_moments.parquet","predictive_summary.parquet","observed_moments.parquet",
            "quantitative_summary.parquet","floor_probability.parquet","point_metrics.parquet","point_fevd.parquet","point_irfs.parquet","fevd_summary.parquet")
        row.status=="pass" && all(file->isfile(joinpath(dir,file)),files) || error("Incomplete quantitative results")
        println("Reuse completed quantitative outputs ",n.ctx.code," ",n.spec)
        return
    end
    # Deterministic equally spaced 100 draws per chain, irrespective of parameter values.
    moments=NamedTuple[]; shares=DataFrame[]; responses=DataFrame[]; predictive=NamedTuple[]
    rng=MersenneTwister(iv_seed(n.ctx.code,n.spec,"predictive"))
    for c in 1:4
        t=data[data.chain .== c,:]
        indices=round.(Int,range(1,nrow(t);length=100))
        allunique(indices) || error("Insufficient retained draws")
        for i in indices
            r=t[i,:]; x=[Float64(r[k]) for k in n.ks]
            p=iv_parameters(n.ctx,n.ks,x)
            sol=iv_solution(n.ctx,p)
            m=iv_metrics(n.ctx,p,sol)
            push!(moments,merge(m,(chain=c,iteration=r.iteration)))
            ir,f=iv_dynamic_outputs(n.ctx,p,sol)
            for t0 in (ir,f)
                t0.chain=fill(c,nrow(t0));t0.iteration=fill(r.iteration,nrow(t0))
            end
            nv_normalize_irf!(ir,sol.package_ss)
            push!(responses,ir);push!(shares,f)
            for replicate in 1:5
                pm=nv_predictive_moments(n,sol,rng)
                push!(predictive,merge(pm,(chain=c,iteration=r.iteration,replicate=replicate)))
            end
        end
    end
    mm=DataFrame(moments)
    if n.spec=="S1"
        b=iv_metrics(n.ctx,n.ctx.p,iv_solution(n.ctx,n.ctx.p))
        all(isapprox(v,b.floor;atol=1e-8,rtol=1e-6) for v in mm.floor) || error("S1 floor changed")
    end
    ff=vcat(shares...)
    iv_write(joinpath(dir,"posterior_moments.parquet"),mm)
    iv_write(joinpath(dir,"posterior_fevd.parquet"),ff)
    irfs=vcat(responses...)
    iv_write(joinpath(dir,"posterior_irfs.parquet"),irfs)
    iv_write(joinpath(dir,"irf_summary.parquet"),DataFrame([
        merge((variable=String(first(t.variable)),shock=String(first(t.shock)),horizon=first(t.horizon),unit=String(first(t.unit))),nv_stat(t.response))
        for t in groupby(irfs,[:variable,:shock,:horizon,:unit])]))
    pred=DataFrame(predictive)
    iv_write(joinpath(dir,"posterior_predictive_moments.parquet"),pred)
    iv_write(joinpath(dir,"predictive_summary.parquet"),DataFrame([
        merge((quantity=String(k),),nv_stat(Float64.(pred[!,k]))) for k in NV_FIT_VARS]))
    iv_write(joinpath(dir,"observed_moments.parquet"),DataFrame([merge((iso3c=n.ctx.code,spec=n.spec),nv_sample_moments(n.ctx.obs.y,n.ctx.obs.c,n.ctx.pm,n.ctx.px))]))
    vars=vcat(NV_FIT_VARS,[:floor,:external_share,:external_c_sd,:domestic_c_sd])
    iv_write(joinpath(dir,"quantitative_summary.parquet"),DataFrame([merge((quantity=String(k),),nv_stat(Float64.(mm[!,k]))) for k in vars]))
    iv_write(joinpath(dir,"floor_probability.parquet"),DataFrame([(draws=nrow(mm),probability_above_one=Statistics.mean(mm.floor .> 1))]))
    # MAP, posterior mean parameter plug-in and posterior expectation are distinct.
    plug=NamedTuple[]
    plugfevd=DataFrame[]; plugirf=DataFrame[]
    for (label,x) in (("MAP",n.map),("posterior_mean_parameters",[Statistics.mean(data[!,k]) for k in n.ks]))
        p=iv_parameters(n.ctx,n.ks,x); sol=iv_solution(n.ctx,p)
        push!(plug,merge(iv_metrics(n.ctx,p,sol),(point=label,)))
        pi,pf=iv_dynamic_outputs(n.ctx,p,sol)
        nv_normalize_irf!(pi,sol.package_ss)
        for t0 in (pi,pf)
            t0.point=fill(label,nrow(t0))
        end
        push!(plugfevd,pf);push!(plugirf,pi)
    end
    iv_write(joinpath(dir,"point_metrics.parquet"),DataFrame(plug))
    iv_write(joinpath(dir,"point_fevd.parquet"),vcat(plugfevd...))
    iv_write(joinpath(dir,"point_irfs.parquet"),vcat(plugirf...))
    iv_write(joinpath(dir,"fevd_summary.parquet"),DataFrame([
        merge((variable=String(first(t.variable)),horizon=String(first(t.horizon))),nv_stat(t.external_share))
        for t in groupby(ff,[:variable,:horizon])]))
    iv_write(joinpath(dir,"quantitative_status.parquet"),DataFrame([(status="pass",signature=signature,draws=nrow(mm),replicates=nrow(pred))]))
end


# Compare repeated scalar and gradient evaluations on the isolated route.
# Does not assume that a successfully copied model is actually independent:
# a repeated interleaved sequence explicitly checks the numerical target.
function nv_isolation_check(n)
    # Every country can validate its own isolated target.
    oldroot=get(ENV,"FINAL_SOE_PREVIOUS_NUTS_DIR",joinpath(ROOT_SOE,"output","redesign","nuts_pilot"))
    abspath(NUTS_OUT) != abspath(oldroot) || error("Use a separate output root; preserve old pilot")
    # Regression tests for the original false completion gate.
    test=DataFrame([k=>[.2,.3] for k in n.ks])
    test.lp=[-Inf,-Inf]
    !nv_chain_valid(test,n.ks) || error("Nonfinite lp regression")
    test.lp=[1.,2.]
    nv_chain_valid(test,n.ks) || error("Valid moving-chain regression")
    for k in n.ks
        test[!,k] .= .2
    end
    !nv_chain_valid(test,n.ks) || error("Frozen-chain regression")
    pts=NamedTuple[]
    for (label,x) in nv_points(n)
        push!(pts,(label=label,x=x))
    end
    if n.ctx.code=="BFA" && n.spec=="S1"
        old_point = soe_read(IV_ISOLATION_FILE)
        push!(pts, (label="old_frozen_chain2",
            x=[Float64(only(old_point[old_point.parameter .== String(k), :value])) for k in n.ks]))
        registry = soe_read(IV_START_FILE)
        oldmap = registry[(registry.iso3c .== "BFA") .& (registry.spec .== "S1") .& 
                          (registry.start .== "historical_MAP"), :]
        xold = [Float64(only(oldmap[oldmap.parameter .== String(k), :value])) for k in n.ks]
        uold=nv_u(n,xold)
        push!(pts,(label="old_start_3",x=nv_x(n,uold+[-1.5,-.4,0.,0.])))
        push!(pts,(label="old_start_4",x=nv_x(n,uold+[-2.,0.,-.3,0.])))
    end
    for c in 1:4
        u=nv_u(n,n.map)
        if c==2
            u[1]-=.7;u[3]+=.1
        elseif c==3
            u[1]-=1.5;u[2]-=.4
            length(u)==5 && (u[5]+=1.5)
        elseif c==4
            u[1]-=2.;u[3]-=.3
            length(u)==5 && (u[5]+=3.)
        end
        push!(pts,(label="revised_start_"*string(c),x=nv_initial(n,c)))
    end
    out=joinpath(NUTS_OUT,"ForwardDiff","isolation",n.spec,n.ctx.code)
    marker=joinpath(out,"status.parquet")
    if isfile(marker)
        row=only(eachrow(soe_read(marker)))
        if row.status=="pass" && row.signature==nv_signature(n,"ForwardDiff")
            t=soe_read(joinpath(out,"isolation_checks.parquet"))
            nrow(t)==3*length(pts) && all(t.pass) || error("Incomplete isolation evidence")
            println("Reuse current isolation evidence ",n.ctx.code," ",n.spec);return
        end
        rm(marker)
    end
    # Obtain independently evaluated scalar/AD references at each point.
    rows=NamedTuple[]; refs=Dict{String,Tuple{Float64,Vector{Float64}}}()
    for (rep,order) in enumerate((collect(eachindex(pts)),reverse(collect(eachindex(pts))),
                                  randperm(MersenneTwister(iv_seed(n.ctx.code,n.spec,"isolation")),length(pts))))
        for i in order
            p=pts[i]; u=nv_u(n,p.x)
            f=v->nv_llu(n,v)
            # Measure cold-copy allocation separately from AD evaluation.
            copytime=@timed deepcopy(n.template)
            llrun=@timed f(u)
            adrun=@timed ForwardDiff.gradient(f,u)
            ll=llrun.value; g=adrun.value
            old=nv_model_ll(deepcopy(n.template),n,p.x)
            finite=isfinite(ll) && isfinite(old) && all(isfinite,g)
            scalar_ok=finite && isapprox(ll,old;atol=1e-7,rtol=1e-9)
            if n.ctx.code=="BFA" && n.spec=="S1"
                expected=Dict("old_frozen_chain2"=>98.543849,
                    "old_start_3"=>104.790675,"old_start_4"=>98.421895)
                if haskey(expected,p.label)
                    scalar_ok=scalar_ok && isapprox(ll,expected[p.label];atol=1e-5,rtol=1e-7)
                end
            end
            if p.label=="MAP"
                scalar_ok=scalar_ok && isapprox(ll,n.map_ll;atol=1e-4,rtol=1e-7)
            end
            repeat_ok=false
            if finite
                if !haskey(refs,p.label)
                    refs[p.label]=(Float64(ll),copy(g))
                end
                v0,g0=refs[p.label]
                repeat_ok=isapprox(ll,v0;atol=1e-7,rtol=1e-9) &&
                    isapprox(g,g0;atol=1e-7,rtol=1e-7)
            end
            # Independent central differences for first visit at every point.
            fd_ok=missing; err=missing
            if rep==1 && finite
                fd=[nv_fd(f,u,[Float64(j==k) for j in eachindex(u)]) for k in eachindex(u)]
                err=maximum(abs(g[k]-fd[k].value)/nv_tol(g[k],fd[k].value) for k in eachindex(u))
                fd_ok=err<=1 && all(fd[k].stability<=nv_tol(g[k],fd[k].value) for k in eachindex(u))
            end
            pass=finite && scalar_ok && repeat_ok && (rep != 1 || fd_ok===true)
            push!(rows,(point=p.label,rep=rep,ll=ll,finite=finite,scalar_pass=scalar_ok,
                repeat_pass=repeat_ok,fd_pass=fd_ok,gradient_scaled_error=err,
                copy_seconds=copytime.time,copy_bytes=copytime.bytes,
                likelihood_seconds=llrun.time,likelihood_bytes=llrun.bytes,
                gradient_seconds=adrun.time,gradient_bytes=adrun.bytes,pass=pass))
            iv_write(joinpath(out,"isolation_checks.parquet"),DataFrame(rows))
            println(p.label," repetition ",rep," pass=",pass)
        end
    end
    all(r.pass for r in rows) || error("Isolation test failed; do not sample")
    iv_write(marker,DataFrame([(status="pass",signature=nv_signature(n,"ForwardDiff"))]))
end

# Read-only production gate, also recomputed by workers.
function nv_production_gate(ctxs,backend)
    parts=String[]
    for sp in ("S1","S2"),co in SOE_CODES
        ctx=ctxs[String(co)]
        n=nv_context(ctx,sp;write_checks=false)
        if co in NV_CODES
            dir=joinpath(IV_OUT,"prior_predictive",sp)
            prior=only(eachrow(soe_read(joinpath(dir,co*"_status.parquet"))))
            seed=iv_seed(String(co),sp,"prior")
            prior.status=="pass" && prior.draws==200 && prior.seed==seed &&
                prior.signature==iv_signature(ctx,sp,"prior:200:"*string(seed)) ||
                error("Prior predictive review pending ",co," ",sp)
            t=soe_read(joinpath(dir,co*".parquet"))
            nrow(t)==200 && all(t.status .== "pass") || error("Prior predictive output invalid")
        end
        nv_gate(n,backend)
        iso=only(eachrow(soe_read(joinpath(NUTS_OUT,backend,"isolation",sp,co,"status.parquet"))))
        sig=nv_signature(n,backend)
        iso.status=="pass" && iso.signature==sig || error("Current isolation check required ",co," ",sp)
        it=soe_read(joinpath(NUTS_OUT,backend,"isolation",sp,co,"isolation_checks.parquet"))
        nrow(it)==(co=="BFA" && sp=="S1" ? 36 : 27) && all(it.pass) || error("Incomplete isolation checks")
        push!(parts,sig)
        if co=="BFA"
            for stage in ("smoke","pilot")
                dir=joinpath(NUTS_OUT,backend,stage,sp,co)
                row=only(eachrow(soe_read(joinpath(dir,"diagnostic_status.parquet"))))
                expected=stage=="smoke" ? "execution_only" : "pilot_diagnostics_pass"
                sig2=nv_run_signature(n,backend,stage)
                row.status==expected && row.signature==sig2 || error("Current BFA ",stage," required ",sp)
                for c in 1:(stage=="smoke" ? 1 : 4)
                    tab=soe_read(joinpath(dir,"chain_"*string(c)*".parquet"))
                    cs=only(eachrow(soe_read(joinpath(dir,"chain_"*string(c)*"_settings.parquet"))))
                    cs.signature==sig2 && cs.status=="complete" && nv_chain_valid(tab,n.ks) &&
                        nrow(tab)==(stage=="smoke" ? 100 : 1000) || error("Invalid BFA chain")
                    push!(parts,bytes2hex(sha256(read(joinpath(dir,"chain_"*string(c)*".parquet")))))
                end
            end
        end
    end
    file=joinpath(IV_OUT,"parallel_validation.parquet")
    parallel=soe_read(file)
    nrow(parallel)==36 && all(parallel.pass) || error("Parallel validation pending")
    for sp in ("S1","S2"),co in ("BFA","KEN","ZAF")
        rows=parallel[(parallel.iso3c .== co) .& (parallel.spec .== sp),:]
        nrow(rows)==6 && all(rows.signature .== iv_probe_signature(ctxs[co],sp)) ||
            error("Stale parallel validation")
    end
    push!(parts,bytes2hex(sha256(read(file))))
    bytes2hex(sha256(join(parts,":")))
end

function nv_main(args)
    length(args) in (4,6) && args[3]=="--spec" || error("Usage: --context-check|--isolation-check|--ad-check|--smoke|--pilot|--readiness|--production|--diagnostics|--quantitative|--pilot-quantitative ISO --spec S1 [--backend ForwardDiff]")
    backend=length(args)==6 ? args[6] : "ForwardDiff"
    backend=="ForwardDiff" || error("Isolated likelihood adapter is validated only through ForwardDiff checks")
    length(args)==6 && args[5] != "--backend" && error("Expected --backend")
    action,code,spec=args[1],args[2],args[4]
    ad=nv_environment(backend;job=joinpath(spec,code))
    ctxs=iv_contexts(write_sample=false)
    n=nv_context(ctxs[code],spec)
    if action in ("--smoke","--pilot","--production")
        iso=joinpath(NUTS_OUT,backend,"isolation",spec,code,"status.parquet")
        isfile(iso) || error("Run isolation check first")
        row=only(eachrow(soe_read(iso)))
        row.status=="pass" && row.signature==nv_signature(n,backend) ||
            error("Isolation evidence stale")
    end
    if action=="--context-check"
        println(code," ",spec," isolated baseline and MAP context: passed")
    elseif action=="--isolation-check"
        nv_isolation_check(n)
    elseif action=="--ad-check"
        marker=joinpath(NUTS_OUT,backend,"ad",spec,code,"status.parquet")
        if isfile(marker)
            row=only(eachrow(soe_read(marker)))
            if row.status=="pass" && row.signature==nv_signature(n,backend)
                dir=dirname(marker)
                scalar=soe_read(joinpath(dir,"scalar_density.parquet"))
                gr=soe_read(joinpath(dir,"gradients.parquet"))
                nrow(scalar)==5 && all(scalar.density_pass) && all(scalar.component_additivity_pass) &&
                    nrow(gr)==5*5*(length(n.ks)+1) && all(gr.pass) || error("Incomplete AD evidence")
                if code=="BFA"
                    all(soe_read(joinpath(NUTS_OUT,backend,"ad",spec,"cache.parquet")).pass) ||
                        error("Missing cache checks")
                end
                println("Reuse current AD evidence ",code," ",spec);return
            end
            rm(marker)
        end
        nv_check(n,ad,backend)
        # Repeat the first-country likelihood AND gradient after switching country.
        if code=="BFA"
            other=nv_context(ctxs["ZAF"],spec;write_checks=false)
            u=nv_u(n,n.map); z=nv_u(other,other.map)
            f=v->nv_llu(n,v); g=v->nv_llu(other,v)
            a=copy(last(DI.value_and_gradient(f,DI.prepare_gradient(f,ad,u),ad,u))); l=f(u)
            DI.value_and_gradient(g,DI.prepare_gradient(g,ad,z),ad,z); g(z)
            b=copy(last(DI.value_and_gradient(f,DI.prepare_gradient(f,ad,u),ad,u))); l2=f(u)
            ok=isapprox(a,b;atol=1e-7,rtol=1e-7) && isapprox(l,l2;atol=1e-7,rtol=1e-9)
            iv_write(joinpath(NUTS_OUT,backend,"ad",spec,"cache.parquet"),
                DataFrame([(ll_error=abs(l-l2),gradient_max_error=maximum(abs,a-b),pass=ok)]))
            if !ok
                error("BFA-ZAF-BFA AD cache failure")
            end
        end
        iv_write(marker,DataFrame([(iso3c=code,spec=spec,backend=backend,status="pass",signature=nv_signature(n,backend))]))
    elseif action=="--smoke"
        nv_sample(n,ad,backend,"smoke");nv_diagnostics(n,backend,"smoke")
    elseif action=="--pilot"
        smoke=joinpath(NUTS_OUT,backend,"smoke",spec,code,"diagnostic_status.parquet")
        sr=only(eachrow(soe_read(smoke)))
        sr.status=="execution_only" && sr.signature==nv_run_signature(n,backend,"smoke") || error("Run current smoke first")
        for testcode in NV_CODES
            nv_gate(nv_context(ctxs[testcode],spec;write_checks=false),backend)
        end
        nv_sample(n,ad,backend,"pilot")
        nv_diagnostics(n,backend,"pilot")=="pilot_diagnostics_pass" || error("Pilot diagnostics require review")
    elseif action=="--readiness"
        code=="BFA" || error("Coordinator readiness uses BFA")
        sig=nv_production_gate(ctxs,backend)
        iv_write(joinpath(NUTS_OUT,"production_readiness.parquet"),DataFrame([(status="ready",signature=sig)]))
        println("All-country production gates passed")
    elseif action=="--production"
        ready=only(eachrow(soe_read(joinpath(NUTS_OUT,"production_readiness.parquet"))))
        ready.status=="ready" && ready.signature==nv_production_gate(ctxs,backend) ||
            error("Production readiness missing or stale")
        nv_sample(n,ad,backend,"production")
        nv_diagnostics(n,backend,"production")=="production_diagnostics_pass" || error("Production diagnostics require review")
    elseif action=="--diagnostics"
        nv_diagnostics(n,backend,"pilot")
    elseif action=="--quantitative"
        nv_quantitative(n,backend)
    elseif action=="--pilot-quantitative"
        nv_quantitative(n,backend;stage="pilot")
    else
        error("Unknown command")
    end
end

if abspath(PROGRAM_FILE)==@__FILE__
    nv_main(ARGS)
end
