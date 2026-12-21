# Task III-B: standard joint Kalman preflight using fixed external price processes.
# No estimation, measurement error, jitter, or changes to the economic model.
include(joinpath(@__DIR__,"run_final_soe_model.jl"))

const SOE_S3 = joinpath(ROOT_SOE,"data","source","selected_consumption_observations.parquet")
const SOE_PRICES = joinpath(ROOT_SOE,"data","source","disjoint_price_indices.parquet")
const SOE_OLD_FLOORS = Dict(zip(SOE_CODES,
    [1.0050,.8962,1.1327,.8197,.2334,.8641,1.0700,1.7108,.9780,3.9048,4.3841,.5611,.5779,.7478]))
# Rounded legacy floor ratios from research/audit/TASK-I-C-ALL-COUNTRY-FINAL-RESULTS.md.
# Not independent measurements. Original price basket differs from new disjoint M/X.

function soe_observations(code,row,s3,prices)
    m=sort(s3[s3.iso3c .== code,:],:year)
    p=sort(prices[prices.iso3c .== code,:],:year)
    nrow(m)>1 && nrow(p)>1 || error("Missing country observations ",code)
    all(x=="g_c_from_pc_kd" for x in m.selected_series) ||
        error("Not direct per-capita WDI consumption: ",code)
    y=Float64.(m.g_y); c=Float64.(m.g_c_direct)
    all(isfinite,y) && all(isfinite,c) || error("Incomplete S3 macro sample ",code)
    years=Int.(m.year)
    years==collect(first(years):last(years)) || error("Nonconsecutive macro sample ",code)
    Int.(p.year)==collect(2007:2024) || error("Unexpected Task II-C price window ",code)
    all(isfinite,Float64.(p.log_m)) && all(isfinite,Float64.(p.log_x)) ||
        error("Incomplete price history ",code)
    # Reproduce the exact Task II-C zero-intercept AR(1) estimates and covariance.
    levels=hcat(Float64.(p.log_m),Float64.(p.log_x))
    lag=levels[1:end-1,:]; now=levels[2:end,:]
    rho=vec(sum(lag .* now;dims=1) ./ sum(lag .^ 2;dims=1))
    u=now .- lag .* reshape(rho,1,2)
    omega=u'*u/size(u,1)
    isapprox(rho,[row.rho_M,row.rho_X];atol=1e-10,rtol=1e-9) ||
        error("Disjoint price AR mismatch ",code)
    isapprox(omega,[row.sigma_M^2 row.sigma_MX;row.sigma_MX row.sigma_X^2];atol=1e-10,rtol=1e-9) ||
        error("Disjoint price covariance mismatch ",code)
    # Retain fixed S3 window; use zero-mean log border-price levels from the
    # exact disjoint baskets used in calibration, not legacy or CPI prices.
    # Demean only GDP/consumption growth exactly as the old S3 audit did.
    # Treat sample-mean constants as fixed in this conventional likelihood.
    data=Matrix{Union{Missing,Float64}}(missing,4,length(years))
    my=Statistics.mean(y); mc=Statistics.mean(c)
    data[1,:]=y .- my; data[2,:]=c .- mc
    for (i,t) in enumerate(years)
        j=findfirst(==(t),Int.(p.year))
        if !isnothing(j)
            data[3,i]=Float64(p.log_m[j]); data[4,i]=Float64(p.log_x[j])
        end
    end
    (data=data,years=years,y=y,c=c,mean_y=my,mean_c=mc,trend=log(row.g),
        price_missing=count(ismissing,data[3:4,:]))
end

# State at the end of period t: x_t=A*x_(t-1)+B*eps_t.
# Current observation: y_t=H*x_(t-1)+J*eps_t.
# Measurement and transition use the SAME innovations; cross term B*J' matters.
function soe_kalman(sol,obs,vars)
    A=sol.A; B=sol.B
    ix=[sol.ix[v] for v in vars]; H=sol.H[ix,:]; J=sol.J[ix,:]
    P=soe_lyapunov(A,B*B'); x=zeros(size(A,1))
    ll=0.0; diagnostics=NamedTuple[]
    for t in axes(obs.data,2)
        observed=findall(v->!ismissing(v),obs.data[:,t])
        pred=A*x; PP=A*P*A'+B*B'
        if isempty(observed)
            x=pred; P=Matrix(Symmetric((PP+PP')/2)); continue
        end
        Z=H[observed,:]; D=J[observed,:]
        F=Matrix(Symmetric(Z*P*Z'+D*D'))
        eig=eigvals(Symmetric(F))
        minimum(eig)>0 && rank(F)==length(observed) ||
            error("Nonpositive/rank-deficient prediction covariance in ",obs.years[t],
                " eigenvalues=",eig)
        U=cholesky(Symmetric(F))
        e=Float64.(obs.data[observed,t])-Z*x
        cross=A*P*Z'+B*D'
        x=pred+cross*(U\e)
        updated=PP-cross*(U\cross')
        P=Matrix(Symmetric((updated+updated')/2))
        minimum(eigvals(Symmetric(P))) >= -1e-10*max(maximum(abs,P),1e-12) ||
            error("Invalid filtered state covariance")
        ll+=-0.5*(length(e)*log(2*pi)+2*sum(log,diag(U.L))+dot(e,U\e))
        push!(diagnostics,(year=obs.years[t],n_observed=length(observed),
            observed=join(string.(vars[observed]),";"),rank=rank(F),
            min_eigen=minimum(eig),max_eigen=maximum(eig),condition=maximum(eig)/minimum(eig)))
    end
    isfinite(ll) || error("Nonfinite independent Kalman likelihood")
    (ll=ll,diagnostics=DataFrame(diagnostics))
end

function soe_rank(sol)
    ix=[sol.ix[v] for v in SOE_OBS]; H=sol.H[ix,:]; J=sol.J[ix,:]
    maximum(abs,J[3:4,1:2])<1e-9 || error("Domestic shocks move external prices on impact")
    rows=NamedTuple[]
    for f in (0.1,0.5,1.0,2.0,pi)
        T=J+H*((exp(im*f)*I-sol.A)\sol.B)
        maximum(abs,T[3:4,1:2])<1e-8 || error("Domestic shocks move external price history")
        allsv=svdvals(T); domsv=svdvals(T[1:2,1:2])
        push!(rows,(frequency=f,joint_smin=minimum(allsv),joint_smax=maximum(allsv),
            conditional_smin=minimum(domsv),conditional_smax=maximum(domsv),
            joint_rank=rank(T),conditional_rank=rank(T[1:2,1:2])))
    end
    DataFrame(rows)
end

function soe_package_ll(sol,obs,vars)
    # All chosen model observables have deterministic steady state zero;
    # centered growth and zero-mean log price levels are already in model units.
    any(ismissing,obs.data) && error("MacroModelling 0.1.46 requires complete Float64 observations")
    values=Matrix{Float64}(obs.data)
    all(isfinite,values) || error("Nonfinite package observations")
    data=MacroModelling.KeyedArray(values;Variables=vars,Time=obs.years)
    Float64(MacroModelling.get_loglikelihood(FinalSOE,data,sol.par;
        algorithm=:first_order,filter=:kalman,initial_covariance=:theoretical,
        on_failure_loglikelihood=-Inf,verbose=false))
end

# Package v0.1.46 has no missing-data likelihood method. Retain the full
# observation schedule in soe_kalman. For package validation only, compare
# the longest contiguous complete four-series block with the same independent
# filter restarted at the stationary distribution. Do not demean again.
function soe_complete_block(obs)
    complete=[all(x->!ismissing(x),view(obs.data,:,t)) for t in axes(obs.data,2)]
    best=1:0
    start=1
    while start<=length(complete)
        if !complete[start]
            start+=1
            continue
        end
        stop=start
        while stop<length(complete) && complete[stop+1]
            stop+=1
        end
        if stop-start+1>length(best)
            best=start:stop
        end
        start=stop+1
    end
    length(best)>=2 || error("Fewer than two contiguous complete observations for package validation")
    merge(obs,(data=Matrix{Float64}(obs.data[:,best]),years=obs.years[best]))
end

function soe_preflight(;codes=SOE_CODES)
    # Require an executed local cross-solver check for every requested country.
    cross=soe_read(joinpath(SOE_OUT,"cross_solver_diagnostics.parquet"))
    all(code in cross.iso3c for code in codes) || error("Run dynamic cross-solver validation before likelihood")
    df=soe_calibration(); s3=soe_read(SOE_S3); prices=soe_read(SOE_PRICES)
    allunique(zip(s3.iso3c,s3.year)) || error("Duplicate S3 keys")
    allunique(zip(prices.iso3c,prices.year)) || error("Duplicate disjoint price keys")
    out=NamedTuple[]; ranks=DataFrame[]; filterdiag=DataFrame[]; floors=NamedTuple[]; empirical=NamedTuple[]
    for code0 in codes
        code=String(code0)
        row=only(eachrow(df[df.iso3c .== code,:]))
        p=soe_parameters(row); s=soe_analytical_ss(p)
        obs=soe_observations(code,row,s3,prices)
        base_ll=NaN
        base_pkg=NaN
        block=soe_complete_block(obs)
        full_package_sample=length(block.years)==length(obs.years)
        println(code,": full macro window ",first(obs.years),"-",last(obs.years),
            "; missing price cells ",obs.price_missing,"; package comparison ",
            first(block.years),"-",last(block.years))
        # Base + three nearby valid points. No optimization or MCMC.
        for (name,mult,rhoadd) in (("baseline",1.0,0.0),("sigma_A_up",1.1,0.0),
            ("rho_T_up",1.0,0.02),("baseline_repeat",1.0,0.0))
            pp=copy(p); pp[:sigma_A]*=mult; pp[:rho_T]+=rhoadd
            sol=soe_solution(pp,s)
            ranktable=soe_rank(sol)
            ranktable.iso3c=fill(code,nrow(ranktable)); ranktable.point=fill(name,nrow(ranktable))
            push!(ranks,ranktable)
            minimum(ranktable.joint_rank)==4 && minimum(ranktable.conditional_rank)==2 ||
                error("Transfer matrix rank failure ",code)
            ll=soe_kalman(sol,obs,SOE_OBS)
            priceobs=merge(obs,(data=obs.data[3:4,:],))
            price_ll=soe_kalman(sol,priceobs,SOE_OBS[3:4])
            pd=ll.diagnostics; pd.iso3c=fill(code,nrow(pd)); pd.point=fill(name,nrow(pd))
            push!(filterdiag,pd)
            block_ll=full_package_sample ? ll.ll : soe_kalman(sol,block,SOE_OBS).ll
            pkg=soe_package_ll(sol,block,SOE_OBS)
            isfinite(pkg) || error("Package likelihood nonfinite ",code," ",name)
            delta=abs(pkg-block_ll)
            pass=isapprox(pkg,block_ll;atol=1e-4,rtol=1e-6)
            # If there are missing price observations, also validate the full
            # macro-only sample. Neither check replaces the full joint likelihood.
            macro_pkg=missing; macro_ind=missing; macro_diff=missing
            if !full_package_sample
                macro_obs=merge(obs,(data=Matrix{Float64}(obs.data[1:2,:]),))
                macro_ind=soe_kalman(sol,macro_obs,SOE_OBS[1:2]).ll
                macro_pkg=soe_package_ll(sol,macro_obs,SOE_OBS[1:2])
                macro_diff=abs(macro_pkg-macro_ind)
                pass &= isfinite(macro_pkg) && isapprox(macro_pkg,macro_ind;atol=1e-4,rtol=1e-6)
            end
            push!(out,(iso3c=code,point=name,n_macro=length(obs.years),first_year=first(obs.years),
                last_year=last(obs.years),missing_price_cells=obs.price_missing,
                mean_y=obs.mean_y,mean_c=obs.mean_c,log_g=obs.trend,
                joint_package=full_package_sample ? pkg : missing,joint_independent=ll.ll,price_marginal=price_ll.ll,
                package_full_sample=full_package_sample,package_first_year=first(block.years),
                package_last_year=last(block.years),package_n=length(block.years),
                comparison_package=pkg,comparison_independent=block_ll,
                macro_only_package=macro_pkg,macro_only_independent=macro_ind,macro_only_abs_diff=macro_diff,
                conditional_independent=ll.ll-price_ll.ll,ll_abs_diff=delta,
                min_innovation_eigen=minimum(pd.min_eigen),max_innovation_condition=maximum(pd.condition),pass=pass))
            if name=="baseline"
                base_ll=ll.ll; base_pkg=pkg
                gr=[sol.ix[v] for v in SOE_GROWTH]
                V,AC=soe_cov(sol,gr,1:4); ext,extac=soe_cov(sol,gr,3:4)
                data_y=Statistics.std(obs.y); data_c=Statistics.std(obs.c)
                data_y>0 && data_c>0 || error("Zero empirical variance ",code)
                new_floor=sqrt(ext[2,2])/data_c
                old_floor=SOE_OLD_FLOORS[code]
                push!(floors,(iso3c=code,empirical_c_sd=data_c,old_floor_rounded=old_floor,
                    old_c_sd_approx=old_floor*data_c,new_external_c_sd=sqrt(ext[2,2]),
                    new_floor=new_floor,change=new_floor-old_floor,exceeds_one=new_floor>1))
                mom=soe_moment_row(code,"all",V,AC)
                push!(empirical,(iso3c=code,n=length(obs.years),data_y_sd=data_y,
                    data_c_sd=data_c,data_ratio=data_c/data_y,data_yc_corr=Statistics.cor(obs.y,obs.c),
                    data_y_ac1=Statistics.cor(obs.y[2:end],obs.y[1:end-1]),
                    data_c_ac1=Statistics.cor(obs.c[2:end],obs.c[1:end-1]),
                    model_y_sd=mom.y_sd,model_c_sd=mom.c_sd,model_ratio=mom.ratio,
                    model_yc_corr=mom.yc_corr,model_y_ac1=mom.y_ac1,model_c_ac1=mom.c_ac1,
                    external_y_sd=sqrt(ext[1,1]),external_c_sd=sqrt(ext[2,2])))
            elseif name=="baseline_repeat"
                isapprox(ll.ll,base_ll;atol=1e-6,rtol=1e-8) &&
                    isapprox(pkg,base_pkg;atol=1e-6,rtol=1e-8) || error("Parameter cache failed baseline repeat")
            else
                abs(ll.ll-base_ll)>1e-8 && abs(pkg-base_pkg)>1e-8 ||
                    error("Likelihood unchanged under valid parameter perturbation")
            end
            # Save partial diagnostics before rejecting a mismatch.
            soe_save("likelihood_preflight",DataFrame(out))
            soe_save("likelihood_rank_diagnostics",vcat(ranks...))
            soe_save("kalman_prediction_error_diagnostics",vcat(filterdiag...))
            soe_save("external_price_volatility_floor",DataFrame(floors))
            soe_save("empirical_moment_comparison",DataFrame(empirical))
            pass || error("Package versus independent Kalman discrepancy ",code," ",name,
                ": joint comparison ",delta,", full macro-only comparison ",macro_diff)
        end
        println(code,": joint and conditional likelihood preflight passed.")
    end
    DataFrame(out)
end

if abspath(PROGRAM_FILE)==@__FILE__
    if ARGS==["BFA"]
        soe_preflight(codes=["BFA"])
    elseif ARGS==["--all-countries"]
        soe_preflight()
    else
        error("Usage: julia Julia/final_soe_likelihood.jl BFA | --all-countries")
    end
end
