# Readiness and downstream quantitative analysis only.
# Leave the validated sampler and its evidence fingerprints unchanged.
include(joinpath(@__DIR__,"run_final_soe_nuts.jl"))

nvr_source_hash()=bytes2hex(sha256(read(@__FILE__)))
nvr_hash(path)=bytes2hex(sha256(read(path)))

# Explicit disposition of exactly the two audited ZAF prior-tail failures.
# Original review markers and -Inf package values are retained.
const NVR_ZAF_REVIEW = Dict(
    "S1" => (draw=11, values=[0.6739081891093917, 0.9150598511573703,
        0.0326681258973379, 0.012316288128790574]),
    "S2" => (draw=110, values=[0.8634952489600961, 0.9811223142117342,
        0.016689573143665665, 0.012046104032478494, 0.04811225855166967]))

function nvr_prior_review(n)
    co = n.ctx.code; sp = n.spec
    dir = joinpath(IV_OUT, "prior_predictive", sp)
    file = joinpath(dir, co * ".parquet")
    marker = joinpath(dir, co * "_status.parquet")
    prior = only(eachrow(soe_read(marker))); t = soe_read(file)
    seed = iv_seed(co, sp, "prior")
    prior.draws == 200 && prior.seed == seed &&
        prior.signature == iv_signature(n.ctx, sp, "prior:200:" * string(seed)) ||
        error("Stale prior predictive inputs ", co, " ", sp)
    nrow(t) == 200 && t.draw == collect(1:200) || error("Prior predictive draw count/order")
    if prior.status == "pass" && all(t.status .== "pass") && all(isfinite, t.ll)
        return join([nvr_hash(file), nvr_hash(marker)], ":")
    end
    co == "ZAF" && prior.status == "review" || error("Unreviewed prior failure ", co, " ", sp)
    expected = NVR_ZAF_REVIEW[sp]
    bad = t[t.status .!= "pass", :]
    good = t[t.status .== "pass", :]
    nrow(bad) == 1 && only(bad.draw) == expected.draw &&
        only(bad.status) == "package_likelihood_failure" && only(bad.ll) == -Inf &&
        nrow(good) == 199 && all(isfinite, good.ll) || error("Unexpected prior failure")
    values = [Float64(only(bad[!, k])) for k in n.ks]
    all(isapprox.(values, expected.values; atol=1e-12, rtol=1e-12)) ||
        error("ZAF failure is not the previously reviewed numerical point")
    par = iv_parameters(n.ctx, n.ks, values)
    sol = iv_solution(n.ctx, par)
    independent = soe_kalman(sol, n.ctx.obs, SOE_OBS)
    ranks = soe_rank(sol)
    residual = maximum(abs, iv_residual(n.ctx, par))
    min_eigen = minimum(independent.diagnostics.min_eigen)
    joint_rank = minimum(ranks.joint_rank)
    conditional_rank = minimum(ranks.conditional_rank)
    pass = isfinite(independent.ll) && sol.radius < 1 && residual < 1e-8 &&
        min_eigen > 0 && joint_rank == 4 && conditional_rank == 2 &&
        independent.ll < n.map_ll - 1000
    audit = DataFrame([(iso3c=co, spec=sp, draw=expected.draw, ll=independent.ll,
        radius=sol.radius, residual=residual, min_innovation_eigen=min_eigen,
        joint_rank_min=joint_rank, conditional_rank_min=conditional_rank, pass=pass)])
    audit_file = joinpath(IV_OUT, "prior_failure_audit", sp, co, "independent_summary.parquet")
    if isfile(audit_file)
        parquet_compare_tables(audit, soe_read(audit_file); atol=1e-10, rtol=1e-10)
    else
        iv_write(audit_file, audit)
        iv_write(joinpath(dirname(audit_file), "kalman_diagnostics.parquet"), independent.diagnostics)
        iv_write(joinpath(dirname(audit_file), "rank_diagnostics.parquet"), ranks)
    end
    pass || error("Known ZAF point failed fresh independent review")
    # This exception applies only to the exact two previously documented points.
    join([nvr_hash(file), nvr_hash(marker), nvr_hash(audit_file)], ":")
end

function nvr_zaf_smoke_evidence(n,backend)
    dir=joinpath(NUTS_OUT,backend,"smoke",n.spec,"ZAF")
    r=only(eachrow(soe_read(joinpath(dir,"diagnostic_status.parquet"))))
    sig=nv_run_signature(n,backend,"smoke")
    r.status=="execution_only" && r.signature==sig || error("Current ZAF smoke required")
    t=soe_read(joinpath(dir,"chain_1.parquet"))
    settings=only(eachrow(soe_read(joinpath(dir,"chain_1_settings.parquet"))))
    settings.signature==sig && settings.status=="complete" && nrow(t)==100 &&
        nv_chain_valid(t,n.ks) && all(t.numerical_error .== 0) || error("ZAF smoke chain review")
    checks=soe_read(joinpath(dir,"chain_1_target_checks.parquet"))
    nrow(checks)==5 && all(checks.pass) && all(isfinite,checks.sampler_lp) &&
        all(isfinite,checks.reference) || error("ZAF smoke target review")
    sd=only(eachrow(soe_read(joinpath(dir,"sampler_diagnostics.parquet"))))
    sd.divergences==0 && sd.tree_depth_saturation<=.01 && sd.ebfmi>=.3 ||
        error("ZAF smoke diagnostics review")
    file=joinpath(dir,"independent_likelihood_checks.parquet")
    manifest=only(eachrow(soe_read(joinpath(dir,"independent_likelihood_status.parquet"))))
    sig2=bytes2hex(sha256(join([sig,nvr_hash(joinpath(dir,"chain_1.parquet")),nvr_source_hash()],":")))
    v=soe_read(file)
    manifest.status=="pass" && manifest.signature==sig2 && nrow(v)==100 &&
        v.iteration==t.iteration && all(v.pass) && all(isfinite,v.ll) &&
        all(isfinite,v.independent_ll) || error("ZAF independent smoke audit required")
    join([sig2,nvr_hash(file),nvr_hash(joinpath(dir,"diagnostic_status.parquet"))],":")
end

function nvr_review_smoke(n,backend)
    n.ctx.code=="ZAF" || error("ZAF only")
    nv_gate(n,backend)
    nv_diagnostics(n,backend,"smoke")=="execution_only" || error("Smoke required")
    dir=joinpath(NUTS_OUT,backend,"smoke",n.spec,"ZAF")
    t=soe_read(joinpath(dir,"chain_1.parquet"))
    rows=NamedTuple[]
    for r in eachrow(t)
        p=iv_parameters(n.ctx,n.ks,[Float64(r[k]) for k in n.ks])
        sol=iv_solution(n.ctx,p)
        ll=iv_ll(n.ctx,p); ref=soe_kalman(sol,n.ctx.obs,SOE_OBS).ll
        ok=isfinite(ll) && isapprox(ll,ref;atol=1e-4,rtol=1e-7)
        push!(rows,(iteration=r.iteration,ll=ll,independent_ll=ref,pass=ok))
    end
    iv_write(joinpath(dir,"independent_likelihood_checks.parquet"),DataFrame(rows))
    sig=bytes2hex(sha256(join([nv_run_signature(n,backend,"smoke"),nvr_hash(joinpath(dir,"chain_1.parquet")),nvr_source_hash()],":")))
    ok=length(rows)==100 && all(r.pass for r in rows)
    iv_write(joinpath(dir,"independent_likelihood_status.parquet"),DataFrame([(status=ok ? "pass" : "review",signature=sig)]))
    ok || error("ZAF independent smoke audit failed")
    println(n.spec," ZAF independent smoke likelihood: 100/100 pass")
end

function nvr_predictive_moments(n,sol,rng)
    P=soe_lyapunov(sol.A,sol.B*sol.B')
    ev=eigen(Symmetric(P))
    minimum(ev.values)>=-1e-10*max(1.,maximum(abs,ev.values)) || error("Non-PSD predictive covariance")
    x=ev.vectors*(sqrt.(max.(ev.values,0.)) .* randn(rng,length(ev.values)))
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

function nvr_quantitative(n,backend;stage="production")
    nv_gate(n,backend)
    stage in ("pilot","production") || error("Quantitative stage")
    nv_diagnostics(n,backend,stage)==stage*"_diagnostics_pass" ||
        error("Quantitative diagnostic gate not passed")
    dir=joinpath(NUTS_OUT,backend,stage,n.spec,n.ctx.code)
    data=soe_read(joinpath(dir,"posterior_draws.parquet"))
    signature=bytes2hex(sha256(nv_run_signature(n,backend,stage)*":"*nvr_source_hash()*":"*bytes2hex(sha256(read(joinpath(dir,"posterior_draws.parquet"))))))
    marker=joinpath(dir,"quantitative_status.parquet")
    if isfile(marker)
        row=only(eachrow(soe_read(marker)))
        row.signature==signature || error("Quantitative inputs changed; archive old outputs")
        files=("posterior_moments.parquet","posterior_fevd.parquet","posterior_irfs.parquet","irf_summary.parquet",
            "posterior_predictive_moments.parquet","predictive_summary.parquet","observed_moments.parquet",
            "quantitative_summary.parquet","floor_probability.parquet","point_metrics.parquet","point_fevd.parquet","point_irfs.parquet","fevd_summary.parquet")
        row.status=="pass" && all(file->isfile(joinpath(dir,file)),files) || error("Incomplete quantitative results")
        if n.ctx.code=="ZAF"
            checks0=soe_read(joinpath(dir,"quantitative_likelihood_checks.parquet"))
            nrow(checks0)==400 && all(checks0.pass) || error("Missing ZAF quantitative likelihood checks")
        end
        println("Reuse completed quantitative outputs ",n.ctx.code," ",n.spec)
        return
    end
    # Deterministic equally spaced 100 draws per chain, irrespective of parameter values.
    moments=NamedTuple[]; shares=DataFrame[]; responses=DataFrame[]; predictive=NamedTuple[]; checks=NamedTuple[]
    rng=MersenneTwister(iv_seed(n.ctx.code,n.spec,"predictive"))
    for c in 1:4
        t=data[data.chain .== c,:]
        indices=round.(Int,range(1,nrow(t);length=100))
        allunique(indices) || error("Insufficient retained draws")
        for i in indices
            r=t[i,:]; x=[Float64(r[k]) for k in n.ks]
            p=iv_parameters(n.ctx,n.ks,x)
            sol=iv_solution(n.ctx,p)
            if n.ctx.code=="ZAF"
                ll=iv_ll(n.ctx,p); reference=soe_kalman(sol,n.ctx.obs,SOE_OBS).ll
                ok=isfinite(ll) && isapprox(ll,reference;atol=1e-4,rtol=1e-7)
                push!(checks,(chain=c,iteration=r.iteration,ll=ll,independent_ll=reference,pass=ok))
                iv_write(joinpath(dir,"quantitative_likelihood_checks.parquet"),DataFrame(checks))
                ok || error("ZAF posterior likelihood discrepancy; review required")
            end
            m=iv_metrics(n.ctx,p,sol)
            push!(moments,merge(m,(chain=c,iteration=r.iteration)))
            ir,f=iv_dynamic_outputs(n.ctx,p,sol)
            for t0 in (ir,f)
                t0.chain=fill(c,nrow(t0));t0.iteration=fill(r.iteration,nrow(t0))
            end
            nv_normalize_irf!(ir,sol.package_ss)
            push!(responses,ir);push!(shares,f)
            for replicate in 1:5
                pm=nvr_predictive_moments(n,sol,rng)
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

function nvr_production_gate(ctxs,backend)
    parts=String[nvr_source_hash()]
    for sp in ("S1","S2"),co in SOE_CODES
        ctx=ctxs[String(co)]
        n=nv_context(ctx,sp;write_checks=false)
        if co in NV_CODES
            push!(parts,nvr_prior_review(n))
        end
        nv_gate(n,backend)
        iso=only(eachrow(soe_read(joinpath(NUTS_OUT,backend,"isolation",sp,co,"status.parquet"))))
        sig=nv_signature(n,backend)
        iso.status=="pass" && iso.signature==sig || error("Current isolation check required ",co," ",sp)
        it=soe_read(joinpath(NUTS_OUT,backend,"isolation",sp,co,"isolation_checks.parquet"))
        nrow(it)==(co=="BFA" && sp=="S1" ? 36 : 27) && all(it.pass) || error("Incomplete isolation checks")
        push!(parts,sig)
        if co=="ZAF"
            push!(parts,nvr_zaf_smoke_evidence(n,backend))
        end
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


function nvr_main(args)
    length(args) in (4,6) && args[3]=="--spec" || error("Usage: --review-zaf|--pilot-quantitative|--readiness|--production|--quantitative ISO --spec S1 [--backend ForwardDiff]")
    backend=length(args)==6 ? args[6] : "ForwardDiff"
    backend=="ForwardDiff" || error("ForwardDiff only")
    length(args)==6 && args[5]!="--backend" && error("Expected --backend")
    action,code,spec=args[1],args[2],args[4]
    action in ("--review-zaf","--pilot-quantitative","--readiness","--production","--quantitative") || error("Unknown reviewed action")
    ad=nv_environment(backend;job=joinpath(spec,code))
    ctxs=iv_contexts(write_sample=false)
    n=nv_context(ctxs[code],spec)
    if action=="--review-zaf"
        nvr_review_smoke(n,backend)
    elseif action=="--pilot-quantitative"
        nvr_quantitative(n,backend;stage="pilot")
    elseif action=="--readiness"
        code=="BFA" || error("Coordinator readiness uses BFA")
        sig=nvr_production_gate(ctxs,backend)
        iv_write(joinpath(NUTS_OUT,"production_readiness_reviewed.parquet"),DataFrame([(status="ready",signature=sig,source=nvr_source_hash(),prior_disposition="only_exact_documented_ZAF_points_if_encountered")]))
        println("Reviewed production gates passed; unexpected prior failures are never accepted")
    elseif action=="--production"
        ready=only(eachrow(soe_read(joinpath(NUTS_OUT,"production_readiness_reviewed.parquet"))))
        ready.status=="ready" && ready.source==nvr_source_hash() && ready.signature==nvr_production_gate(ctxs,backend) ||
            error("Reviewed production readiness missing or stale")
        nv_sample(n,ad,backend,"production")
        nv_diagnostics(n,backend,"production")=="production_diagnostics_pass" || error("Production diagnostics require review")
    else
        nvr_quantitative(n,backend)
    end
end

if abspath(PROGRAM_FILE)==@__FILE__
    nvr_main(ARGS)
end

