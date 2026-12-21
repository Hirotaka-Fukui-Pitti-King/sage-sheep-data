# Task III-B: country calibration, independent analytical BGP, package solution.
# All computations are local; no GitHub Actions. See the execution guide.
using DataFrames, LinearAlgebra, Statistics
include(joinpath(@__DIR__, "parquet_interface.jl"))
include(joinpath(@__DIR__, "final_soe_model.jl"))

const ROOT_SOE = dirname(@__DIR__)
const SOE_OUT = get(ENV,"FINAL_SOE_OUTPUT_DIR",joinpath(ROOT_SOE,"output","redesign","final_model"))
const SOE_CAL = joinpath(ROOT_SOE,"output","redesign","replication_calibration","production","final_country_parameters.parquet")
const SOE_RSS = joinpath(ROOT_SOE,"output","redesign","replication_calibration","production","sectoral_steady_state.parquet")
const SOE_CODES = split("BFA CIV CMR ETH GHA GIN GMB KEN MDG MRT SEN TZA UGA ZAF")
const SOE_SECTORS = (:M,:D,:X,:T)
const SOE_SHOCKS = [:eps_A,:eps_T,:eps_M,:eps_X]
const SOE_REF_SHOCKS = ["A","T","M_first","X_residual"]
const SOE_REF_VARS = [:GDP_real,:C,:I,:N,:B_in,:TB,:p_D,:P_F,:P_C,:M_net,:X_net,
                      :GDP_nom,:q_M,:q_D,:q_X,:q_T,:p_M,:p_X]
const SOE_ECON_STATES = [:K_M,:K_D,:K_X,:K_T,:B,:z_A,:z_T,:lp_M,:lp_X]
const SOE_OBS = [:g_y,:g_c,:lp_M,:lp_X]
const SOE_GROWTH = [:g_y,:g_c,:g_M,:g_X]
const SOE_REF_DIR = get(ENV,"FINAL_SOE_REFERENCE_DIR",
    joinpath(ROOT_SOE,"data","solver_reference"))

soe_read(path) = soe_read_parquet(path)

function soe_calibration()
    df=soe_read(SOE_CAL)
    sort(String.(df.iso3c))==sort(SOE_CODES) || error("Expected exactly 14 country rows")
    for row in eachrow(df)
        p=soe_parameters(row)
        isapprox(row.G_growth,row.g*row.n;rtol=1e-12) || error("Growth mismatch")
        isapprox(row.beta,row.g/row.R;rtol=1e-12) || error("Discount mismatch")
        row.G_growth<row.R && 0<row.beta<1 && row.beta*row.n<1 || error("BGP inadmissible")
        0<row.alpha<1 && 0<row.alpha_F<1 && 0<row.omega_M<1 || error("Share out of range")
        0<row.mu<1 && 0<row.eta<1 && 0<row.delta<1 || error("Baseline technology out of range")
        row.varphi==1 && row.sigma_F>0 && row.sigma_F!=1 || error("Analytical baseline requires varphi=1, sigma_F != 1")
        row.Gbar>=0 && row.phi_B>0 && row.phi_K>0 && row.chi>0 || error("Invalid calibration")
        all(abs(x)<1 for x in (row.rho_A,row.rho_T,row.rho_M,row.rho_X)) || error("Nonstationary shock")
        row.sigma_A>0 && row.sigma_T>0 && row.L11>0 && row.L22>0 || error("Invalid shock scale")
        L=[row.L11 0.0;row.L21 row.L22]
        Omega=[row.sigma_M^2 row.sigma_MX;row.sigma_MX row.sigma_X^2]
        isposdef(Symmetric(Omega)) && isapprox(L*L',Omega;atol=1e-12,rtol=1e-10) || error("Foreign covariance mismatch")
    end
    df
end

function soe_parameters(row)
    names_model=Symbol.(MacroModelling.get_parameters(FinalSOE))
    expected=Set([:R,:g,:G_growth,:beta,:alpha,:mu,:eta,:alpha_F,:delta,:Bbar,:Gbar,:omega_M,:chi,:sigma_F,:varphi,:phi_K,:phi_B,:rho_A,:rho_T,:sigma_A,:sigma_T,:rho_M,:rho_X,:L11,:L21,:L22,:A_M,:A_D,:A_X,:A_T])
    Set(names_model)==expected || error("Unexpected free parameter inventory: ",names_model)
    all(k in propertynames(row) for k in names_model) || error("Missing model parameter in country Parquet")
    p=Dict{Symbol,Float64}(k=>Float64(row[k]) for k in names_model)
    all(isfinite,values(p)) || error("Nonfinite parameters")
    p
end
soe_vector(p)=Float64[p[k] for k in Symbol.(MacroModelling.get_parameters(FinalSOE))]

# Independent reconstruction using only primitives, not R's C/K/N/Q columns.
# At unit reference prices rental r=R-1+delta pins k/N; wage is then fixed.
# With varphi=1, each hour and all quantities scale as 1/C.
# The budget gives C^2 + [Gbar+(R-G)Bbar] C - resource_coefficient=0.
function soe_analytical_ss(p)
    r=p[:R]-1+p[:delta]; G=p[:G_growth]; a=p[:alpha]; mu=p[:mu]
    mus=[mu,mu,mu,0.0]
    A=[p[Symbol("A_",j)] for j in SOE_SECTORS]
    tech=A .* [mu^(mu/(1-mu)),mu^(mu/(1-mu)),mu^(mu/(1-mu)),1.0]
    kappa=(a .* (1 .- mus) .* tech ./ r) .^ (1/(1-a))
    qper=tech .* kappa .^ a
    w=(1-a) .* (1 .- mus) .* qper
    ncoeff=w ./ p[:chi]
    resource=sum(((1 .- mus) .* qper .- (G-1+p[:delta]) .* kappa) .* ncoeff)
    fixed=p[:Gbar]+(p[:R]-G)*p[:Bbar]
    resource>0 || error("Nonpositive BGP resource coefficient")
    c=2*resource/(sqrt(fixed^2+4*resource)+fixed)
    n=ncoeff ./ c; k=kappa .* n; q=qper .* n; va=(1 .- mus) .* q
    i=(G-1+p[:delta]) .* k
    h=mus .* q; hf=p[:eta] .* h
    hm=p[:omega_M] .* hf; hd=(1-p[:omega_M]) .* hf; ht=(1-p[:eta]) .* h
    f=p[:alpha_F]*c; cm=p[:omega_M]*f; cd=(1-p[:omega_M])*f; ct=(1-p[:alpha_F])*c
    m=cm+sum(hm)-q[1]; nx=q[4]-ct-sum(i)-sum(ht)-p[:Gbar]
    tb=q[3]-m+nx
    s=Dict{Symbol,Float64}(
        :z_A=>0,:z_T=>0,:lp_M=>0,:lp_X=>0,:p_M=>1,:p_X=>1,:p_D=>1,
        :P_F=>1,:P_C=>1,:P_H=>1,:s_M=>p[:omega_M],:s_D=>1-p[:omega_M],
        :lambda=>1/c,:C=>c,:C_F=>f,:C_M=>cm,:C_D=>cd,:C_T=>ct,
        :B=>p[:Bbar],:B_in=>p[:Bbar],:adj_B=>0,:adj_K=>0,
        :I=>sum(i),:N=>sum(n),:K_total=>sum(k),:GDP_nom=>sum(va),
        :GDP_real=>sum(q)-sum(hm+hd+ht),:M_net=>m,:X_net=>q[3],:NX_T=>nx,
        :TB=>tb,:F_intermediate=>sum(hf),:d_abs=>m/(f+sum(hf)),:TOT=>1,
        :g_y=>0,:g_c=>0,:g_M=>0,:g_X=>0,:g_y_raw=>log(p[:g]),:g_c_raw=>log(p[:g]))
    for (idx,j) in enumerate(SOE_SECTORS)
        for (name,val) in ((:q,q[idx]),(:V,va[idx]),(:w,w[idx]),(:r,r),
            (:K,k[idx]),(:N,n[idx]),(:a,G),(:I,i[idx]),(:adj,0.0))
            s[Symbol(name,"_",j)]=val
        end
        if j != :T
            for (name,val) in ((:H,h[idx]),(:HF,hf[idx]),(:HM,hm[idx]),(:HD,hd[idx]),(:HT,ht[idx]))
                s[Symbol(name,"_",j)]=val
            end
        end
    end
    all(isfinite,values(s)) && c>0 && all(k .> 0) && all(n .> 0) &&
        all(q .> 0) && sum(n)<1 || error("Inadmissible BGP")
    abs(q[2]-cd-sum(hd))<1e-8 || error("D clearing fails")
    abs(tb-(p[:R]-G)*p[:Bbar])<1e-8 || error("TB identity fails")
    s
end

function soe_ss_compare(row,p,s,rsector)
    code=String(row.iso3c)
    checks=NamedTuple[]
    for (v,col) in ((:C,:C),(:I,:I),(:TB,:TB),(:C_F,:F),(:F_intermediate,:F_intermediate),
        (:d_abs,:d_abs),(:K_total,:K_Y),(:B,:Bbar))
        push!(checks,(iso3c=code,variable=String(v),julia=s[v],r=Float64(row[col])))
    end
    for v in (:GDP_nom,:GDP_real,:p_D,:P_F,:P_C)
        push!(checks,(iso3c=code,variable=String(v),julia=s[v],r=1.0))
    end
    for rrow in eachrow(rsector[rsector.iso3c .== code,:])
        j=Symbol(rrow.sector)
        for (v,col) in ((:q,:Q),(:V,:VA),(:K,:K),(:N,:N),(:w,:w),(:r,:r),
            (:H,:H),(:HF,:HF),(:HM,:HM),(:HD,:HD),(:HT,:HT))
            key=Symbol(v,"_",j)
            actual=get(s,key,0.0)
            push!(checks,(iso3c=code,variable=String(key),julia=actual,r=Float64(rrow[col])))
        end
    end
    count(rsector.iso3c .== code)==4 || error("Expected 4 R sector rows")
    result=DataFrame(checks)
    result.abs_error=abs.(result.julia-result.r)
    result.scaled_error=result.abs_error ./ max.(1e-8,abs.(result.r),abs.(result.julia))
    all(isapprox(x,y;atol=1e-9,rtol=1e-7) for (x,y) in zip(result.julia,result.r)) ||
        error("R–analytical SS discrepancy in ",code)
    result
end

function soe_bridge(p,s;model=FinalSOE)
    par=soe_vector(p)
    params=Tuple(Symbol.(MacroModelling.get_parameters(model)) .=> par)
    raw=MacroModelling.get_non_stochastic_steady_state_residuals(
        model,s;parameters=params,verbose=false)
    residual=Float64.(vec(collect(raw)))
    !isempty(residual) && all(isfinite,residual) && maximum(abs,residual)<1e-8 ||
        error("Actual model residual failed: ",maximum(abs,residual))
    residual
end

# get_solution is a keyed matrix: columns are current variables; rows are
# Steady_state, lagged states (suffix ₍₋₁₎), and shocks (suffix ₍ₓ₎).
# Use explicit names, never table column order or assumed package-internal ordering.
function soe_solution(p,s;model=FinalSOE)
    par=soe_vector(p)
    mmss=MacroModelling.get_steady_state(model;parameters=par,derivatives=false,verbose=false)
    vars=sort!(collect(keys(s));by=string)
    package_ss=Dict(v=>Float64(ndims(mmss)==1 ? mmss(v) : mmss(v,:Steady_state)) for v in vars)
    ss_error=maximum(abs(package_ss[v]-s[v]) for v in vars)
    all(isapprox(package_ss[v],s[v];atol=1e-8,rtol=1e-6) for v in vars) ||
        error("Package NSSS differs from independent analytical BGP: ",ss_error)
    solution=MacroModelling.get_solution(model;parameters=par,algorithm=:first_order,verbose=false)
    states=Symbol.(MacroModelling.get_state_variables(model))
    all(v in states for v in SOE_ECON_STATES) || error("Missing economic states")
    all(v in vars for v in states) || error("Unmapped auxiliary state; inspect get_solution")
    sr=[Symbol(string(v),"₍₋₁₎") for v in states]
    er=[Symbol(string(v),"₍ₓ₎") for v in SOE_SHOCKS]
    H=[Float64(solution(k,v)) for v in vars,k in sr]
    J=[Float64(solution(k,v)) for v in vars,k in er]
    ix=Dict(v=>i for (i,v) in enumerate(vars))
    stix=[ix[v] for v in states]
    A=H[stix,:]; B=J[stix,:]
    all(isfinite,A) && all(isfinite,B) && all(isfinite,H) && all(isfinite,J) ||
        error("Nonfinite first-order solution")
    ev=eigvals(A); radius=maximum(abs,ev)
    radius<1 || error("Stationary solution failed: ",radius)
    (A=A,B=B,H=H,J=J,vars=vars,states=states,ix=ix,ev=ev,radius=radius,
        ss_error=ss_error,package_ss=package_ss,par=par)
end

# Doubling sum P=sum_{h>=0} A^h Q (A^h)'.
function soe_lyapunov(A,Q)
    P=copy(Q); T=copy(A)
    for step in 1:100
        inc=T*P*T'
        Pnew=P+inc
        if maximum(abs,inc)<=1e-13*max(maximum(abs,Pnew),1e-15)
            err=maximum(abs,Pnew-A*Pnew*A'-Q)
            err<=1e-10*max(maximum(abs,Pnew),1e-15) || error("Lyapunov residual ",err)
            return Matrix(Symmetric((Pnew+Pnew')/2))
        end
        P=Pnew; T=T*T
    end
    error("Lyapunov doubling did not converge")
end

function soe_irf(sol,horizon)
    X=zeros(length(sol.vars),horizon,4)
    X[:,1,:]=sol.J
    state=copy(sol.B)
    for h in 2:horizon
        X[:,h,:]=sol.H*state
        state=sol.A*state
    end
    X
end

function soe_package_irf_check(sol,X)
    err=0.0
    for v in (:GDP_real,:C,:g_y,:g_c,:lp_M,:lp_X,:B_in)
        for (j,shock) in enumerate(SOE_SHOCKS)
            z=MacroModelling.get_irf(FinalSOE;parameters=sol.par,
                periods=21,variables=v,shocks=shock,levels=false,verbose=false)
            x=Float64.(vec(Array(z)))
            y=X[sol.ix[v],1:21,j]
            length(x)==21 && all(isfinite,x) || error("Invalid package IRF")
            err=max(err,maximum(abs,x-y))
            isapprox(x,y;atol=1e-8,rtol=1e-6) || error("Package IRF/solution mismatch ",v," ",shock)
        end
    end
    err
end

function soe_cov(sol,rows,cols)
    H=sol.H[rows,:]; J=sol.J[rows,cols]; B=sol.B[:,cols]; A=sol.A
    P=soe_lyapunov(A,B*B')
    V=H*P*H'+J*J'
    AC=H*(A*P*H'+B*J')
    V,AC
end

function soe_moment_row(code,group,V,AC)
    sd=sqrt.(max.(diag(V),0.0))
    cc(i,j)=(group=="domestic" && (i>=3 || j>=3)) ? missing :
        (sd[i]>0 && sd[j]>0 ? V[i,j]/(sd[i]*sd[j]) : missing)
    ac(i)=V[i,i]>0 ? AC[i,i]/V[i,i] : missing
    (iso3c=code,group=group,y_sd=sd[1],c_sd=sd[2],ratio=sd[2]/sd[1],
     yc_corr=cc(1,2),yc_cov=V[1,2],y_ac1=ac(1),c_ac1=ac(2),
     y_m_corr=cc(1,3),c_m_corr=cc(2,3),y_x_corr=cc(1,4),c_x_corr=cc(2,4),
     m_sd=sd[3],x_sd=sd[4],mx_corr=cc(3,4))
end

function soe_dynamics(code,row,p,s,sol)
    X=soe_irf(sol,41); package_irf_error=soe_package_irf_check(sol,X)
    rows=[sol.ix[v] for v in SOE_GROWTH]
    allcov,allac=soe_cov(sol,rows,1:4)
    dom,domac=soe_cov(sol,rows,1:2); ext,extac=soe_cov(sol,rows,3:4)
    maximum(abs,allcov-dom-ext)<1e-10 || error("Covariance additivity")
    # Query individually to avoid relying on undocumented output order.
    vv=[Float64(only(MacroModelling.get_statistics(FinalSOE,sol.par;
        variance=[v],verbose=false)[:variance])) for v in SOE_GROWTH]
    maximum(abs,dom[3:4,:])<1e-12 && maximum(abs,dom[:,3:4])<1e-12 ||
        error("Domestic shocks affect external price moments")
    isapprox(vv,diag(allcov);atol=1e-9,rtol=1e-5) || error("Package variance mismatch")
    L=[p[:L11] 0.0;p[:L21] p[:L22]]
    isapprox(X[[sol.ix[:lp_M],sol.ix[:lp_X]],1,3:4],L;atol=1e-9,rtol=1e-7) ||
        error("Shock loading mismatch")
    # Reverse Cholesky convention, retaining original covariance.
    Omega=L*L'; reverseL=[sqrt(Omega[1,1]-Omega[1,2]^2/Omega[2,2]) Omega[1,2]/sqrt(Omega[2,2]);
        0.0 sqrt(Omega[2,2])]
    Q=L\reverseL
    isapprox(Q*Q',Matrix{Float64}(I,2,2);atol=1e-10) || error("Price rotation not orthogonal")
    order_error=maximum(abs,ext-soe_cov(merge(sol,(B=sol.B[:,3:4]*Q,J=sol.J[:,3:4]*Q)),rows,1:2)[1])
    order_error<1e-10 || error("Foreign block changed under rotation")
    tb_error=maximum(abs,X[sol.ix[:TB],:,:]-p[:R]*X[sol.ix[:B_in],:,:]+p[:G_growth]*X[sol.ix[:B],:,:])
    tb_error<1e-8 || error("Linearized trade balance identity")
    # Price-only experiment at fixed other innovation: 1% log-price impact.
    pure=L\(0.01*Matrix{Float64}(I,2,2))
    controlled=NamedTuple[]; decomposition=NamedTuple[]
    for (j,shock) in enumerate(("pure_M_1pct","pure_X_1pct"))
        H=sum(X[:,:,k+2]*pure[k,j] for k in 1:2)
        for (iv,v) in enumerate(sol.vars), h in 1:size(H,2)
            push!(controlled,(iso3c=code,variable=String(v),shock=shock,horizon=h-1,level_deviation=H[iv,h]))
        end
        for h in 1:size(H,2)
            accum=0.0
            for sector in SOE_SECTORS
                gross=H[sol.ix[Symbol("q_",sector)],h]
                input=sector==:T ? 0.0 : sum(H[sol.ix[Symbol(v,"_",sector)],h] for v in (:HM,:HD,:HT))
                accum+=gross-input
                push!(decomposition,(iso3c=code,shock=shock,horizon=h-1,sector=String(sector),gross=gross,inputs=input,net=gross-input))
            end
            isapprox(accum,H[sol.ix[:GDP_real],h];atol=1e-9,rtol=1e-6) || error("GDP double-deflation decomposition")
        end
    end
    irf=NamedTuple[]
    for (iv,v) in enumerate(sol.vars), (j,shock) in enumerate(SOE_REF_SHOCKS),h in 1:size(X,2)
        push!(irf,(iso3c=code,variable=String(v),shock=shock,horizon=h-1,level_deviation=X[iv,h,j]))
    end
    moments=[soe_moment_row(code,g,V,AC) for (g,V,AC) in
        (("all",allcov,allac),("domestic",dom,domac),("external",ext,extac))]
    scale=[merge(soe_moment_row(code,"scaled",ext+f^2*dom,extac+f^2*domac),(scale=f,)) for f in (0.5,1.0,2.0)]
    fevd=NamedTuple[]
    for h in (1,2,5,10), (j,v) in enumerate(SOE_GROWTH[1:2])
        energies=[sum(abs2,X[rows[j],1:h,k]) for k in 1:4]
        total=sum(energies); total>0 || error("Zero FEVD denominator")
        sh=energies ./ total
        push!(fevd,(iso3c=code,variable=String(v),horizon=string(h),domestic_share=sum(sh[1:2]),external_share=sum(sh[3:4]),A=sh[1],T=sh[2],M_first=sh[3],X_residual=sh[4]))
    end
    for (j,v) in enumerate(SOE_GROWTH[1:2])
        shares=[soe_cov(sol,[rows[j]],k:k)[1][1,1]/allcov[j,j] for k in 1:4]
        push!(fevd,(iso3c=code,variable=String(v),horizon="long_run",domestic_share=sum(shares[1:2]),external_share=sum(shares[3:4]),A=shares[1],T=shares[2],M_first=shares[3],X_residual=shares[4]))
    end
    all(isapprox(r.domestic_share+r.external_share,1.0;atol=1e-9) for r in fevd) || error("FEVD sum")
    diagrow=(iso3c=code,package_irf_error=package_irf_error,ordering_invariance_error=order_error,
        tb_irf_error=tb_error,variance_additivity_error=maximum(abs,allcov-dom-ext),
        package_variance_error=maximum(abs,vv-diag(allcov)))
    (irf=DataFrame(irf),controlled=DataFrame(controlled),decomposition=DataFrame(decomposition),
        moments=DataFrame(moments),scale=DataFrame(scale),fevd=DataFrame(fevd),diag=diagrow)
end

# Cross-solver reference files must originate from previous independent Python run.
function soe_reference_check(code,sol,dyn)
    diag=soe_read(joinpath(SOE_REF_DIR,"diagnostics.parquet"))
    d=only(eachrow(diag[diag.iso3c .== code,:]))
    isapprox(sol.radius,d.spectral_radius;atol=1e-7,rtol=1e-6) || error("Spectral radius mismatch")
    ref_e=soe_read(joinpath(SOE_REF_DIR,"eigenvalues.parquet"))
    ref_e=ref_e[(ref_e.iso3c .== code) .& ref_e.stable,:]
    target=ComplexF64.(ref_e.real,ref_e.imag)
    actual=ComplexF64[v for v in sol.ev if abs(v)>1e-7]
    target=target[abs.(target) .> 1e-7]
    length(actual)==length(target) || error("Nonzero eigenvalue count mismatch")
    for e in target
        j=argmin(abs.(actual .- e))
        abs(actual[j]-e)<1e-6 || error("Eigenvalue mismatch")
        deleteat!(actual,j)
    end
    irf=copy(dyn.irf)
    irf=irf[in.(Symbol.(irf.variable),Ref(SOE_REF_VARS)),:]
    irf.variable=replace(irf.variable,"B_in"=>"B")
    rr=soe_read(joinpath(SOE_REF_DIR,"irfs.parquet"))
    rr=rr[(rr.iso3c .== code) .& (rr.horizon .<= 40),:]
    ix=[:iso3c,:variable,:shock,:horizon]
    cmp=innerjoin(irf,rr;on=ix,makeunique=true)
    nrow(cmp)==nrow(rr)==nrow(irf) || error("IRF reference keys mismatch")
    x=cmp.level_deviation; y=cmp.level_deviation_1
    cmp.abs_error=abs.(x-y)
    all(isapprox(u,v;atol=1e-8,rtol=1e-5) for (u,v) in zip(x,y)) || error("Independent IRF mismatch")
    mr=soe_read(joinpath(SOE_REF_DIR,"moments.parquet"))
    mr=mr[mr.iso3c .== code,:]
    mc=innerjoin(dyn.moments,mr;on=[:iso3c,:group],makeunique=true)
    nrow(mc)==3 || error("Reference moments missing")
    mrows=NamedTuple[]
    for k in (:y_sd,:c_sd,:ratio,:yc_corr,:yc_cov,:y_ac1,:c_ac1,:y_m_corr,:c_m_corr)
        for r in eachrow(mc)
            u=r[k]; v=r[Symbol(k,"_1")]
            if ismissing(u) || ismissing(v)
                ismissing(u) && ismissing(v) || error("Missing moment discrepancy")
                continue
            end
            isapprox(u,v;atol=1e-7,rtol=1e-5) || error("Reference moment mismatch: ",code," ",k)
            push!(mrows,(iso3c=code,group=r.group,variable=String(k),julia=u,reference=v,abs_error=abs(u-v)))
        end
    end
    fr=soe_read(joinpath(SOE_REF_DIR,"fevd.parquet"))
    fr=fr[fr.iso3c .== code,:]
    fr.horizon=string.(fr.horizon)
    fc=innerjoin(dyn.fevd,fr;on=[:iso3c,:variable,:horizon],makeunique=true)
    nrow(fc)==10 || error("Reference FEVD missing")
    fc.abs_error=abs.(fc.external_share-fc.external_share_1)
    maximum(fc.abs_error)<1e-6 || error("Independent FEVD mismatch")
    (irf=cmp,moments=DataFrame(mrows),fevd=fc,
     diagnostic=(iso3c=code,reference_stable_roots=d.stable_roots,reference_radius=d.spectral_radius,
        package_radius=sol.radius,irf_max_error=maximum(cmp.abs_error),fevd_max_error=maximum(fc.abs_error)))
end

function soe_save(name,df)
    mkpath(SOE_OUT)
    soe_write_parquet(joinpath(SOE_OUT,name*".parquet"),df)
end

function soe_country(row,rsector;dynamic=true,reference=true)
    code=String(row.iso3c)
    p=soe_parameters(row); s=soe_analytical_ss(p)
    comparison=soe_ss_compare(row,p,s,rsector); residual=soe_bridge(p,s)
    println(code,": analytical/actual model residual ",maximum(abs,residual))
    result=(ss=DataFrame([(iso3c=code,variable=String(k),value=v) for (k,v) in sort!(collect(s);by=x->string(first(x)))]),
        comparison=comparison,residuals=DataFrame(iso3c=fill(code,length(residual)),equation=collect(eachindex(residual)),residual=residual))
    dynamic || return result
    sol=soe_solution(p,s); dyn=soe_dynamics(code,row,p,s,sol)
    ref=reference ? soe_reference_check(code,sol,dyn) : nothing
    println(code,": first-order radius ",sol.radius," NSSS discrepancy ",sol.ss_error)
    package_comparison=DataFrame([(iso3c=code,variable=String(v),analytical=s[v],
        package=sol.package_ss[v],abs_error=abs(s[v]-sol.package_ss[v])) for v in sol.vars])
    merge(result,(solution=sol,dynamic=dyn,reference=ref,package_comparison=package_comparison,
        diagnostics=(iso3c=code,radius=sol.radius,package_nsss_error=sol.ss_error,
            residual_max=maximum(abs,residual),n_economic_states=length(SOE_ECON_STATES),
            n_package_states=length(sol.states),n_shocks=4,reference_compared=reference),
        eigenvalues=DataFrame([(iso3c=code,index=i,real=real(e),imag=imag(e)) for (i,e) in enumerate(sol.ev)])))
end

function soe_write_results(result;dynamic,reference)
    isempty(result) && return result
    for (name,key) in (("country_steady_state_julia",:ss),("r_julia_steady_state_comparison",:comparison),
        ("equilibrium_residuals",:residuals))
        soe_save(name,vcat([r[key] for r in result]...))
    end
    dynamic || return result
    soe_save("first_order_solution_diagnostics",DataFrame([r.diagnostics for r in result]))
    soe_save("eigenvalue_diagnostics",vcat([r.eigenvalues for r in result]...))
    soe_save("package_steady_state_comparison",vcat([r.package_comparison for r in result]...))
    soe_save("dynamic_identity_diagnostics",DataFrame([r.dynamic.diag for r in result]))
    for (name,key) in (("impulse_responses",:irf),("controlled_price_irfs",:controlled),
        ("gdp_decomposition",:decomposition),("unconditional_moments",:moments),
        ("domestic_shock_scale_diagnostic",:scale),("forecast_error_variance_decomposition",:fevd))
        soe_save(name,vcat([r.dynamic[key] for r in result]...))
    end
    reference || return result
    soe_save("cross_solver_diagnostics",DataFrame([r.reference.diagnostic for r in result]))
    for (name,key) in (("reference_irf_comparison",:irf),("reference_moment_comparison",:moments),
        ("reference_fevd_comparison",:fevd))
        soe_save(name,vcat([r.reference[key] for r in result]...))
    end
    result
end

function soe_run(codes;dynamic=true,reference=true)
    df=soe_calibration(); rsector=soe_read(SOE_RSS)
    println("Julia ",VERSION," MacroModelling ",Base.pkgversion(MacroModelling))
    result=NamedTuple[]; status=NamedTuple[]
    for code in codes
        try
            row=only(eachrow(df[df.iso3c .== code,:]))
            push!(result,soe_country(row,rsector;dynamic=dynamic,reference=reference))
            push!(status,(iso3c=String(code),status="pass",message=""))
            soe_save("run_status",DataFrame(status))
        catch exc
            push!(status,(iso3c=String(code),status="failed",message=sprint(showerror,exc)))
            soe_save("run_status",DataFrame(status))
            soe_write_results(result;dynamic=dynamic,reference=reference)
            rethrow()
        end
    end
    soe_write_results(result;dynamic=dynamic,reference=reference)
end

if abspath(PROGRAM_FILE)==@__FILE__
    if ARGS==["--steady-state","BFA"]
        soe_run(["BFA"];dynamic=false,reference=false)
    elseif ARGS==["--self-test"]
        soe_run(["BFA"])
    elseif ARGS==["--all-countries"]
        # Gate the batch on BFA; no production likelihood before successful validation.
        soe_run(SOE_CODES)
    else
        error("Usage: --steady-state BFA | --self-test | --all-countries")
    end
end
