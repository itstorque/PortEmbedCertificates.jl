using Test, LinearAlgebra, IntervalArithmetic
using PortEmbedCertificates
const PEC = PortEmbedCertificates
isdefined(PEC,:NonlinearClosureModel) ||
    Base.include(PEC,joinpath(@__DIR__,"..","src","nonlinear_closure.jl"))

const NC=PEC.NonlinearClosureModel
const NF=PEC.NonlinearForcingAssumptions
const LC=PEC.certify_nonlinear_closure

function measured_residual(eta=0.02)
    nominal=RationalScattering(zeros(0,0),zeros(0,1),zeros(1,0),zeros(1,1))
    data=ScatteringData([0.0,0.01],fill(complex(eta),1,1,2);radius=0.0)
    assumptions=ScatteringAssumptions(sigma=1.0,shifted_bound=max(eta,0.001),
        feedthrough_radius=eta,tail=ResidualTail(0.0,1.0,1.0;starts_at=0.0),
        passive=false,provenance="test exact constant feedthrough residual")
    certificate=certify_scattering(data,nominal,assumptions)
    @test certificate.status==:bounded
    nominal,certificate
end

function scalar_model(nominal;A=-1.0,Bw=1.0,Bn=-1.0,Ca=1.0,Daw=0.0,
        Dan=0.0,Cz=1.0,Dzw=0.0,Dzn=0.0,kwargs...)
    NC(fill(A,1,1),fill(Bw,1,1),fill(Bn,1,1),
       fill(Ca,1,1),fill(Daw,1,1),fill(Dan,1,1),
       fill(Cz,1,1),fill(Dzw,1,1),fill(Dzn,1,1);
       nominal,Cy=ones(1,1),kwargs...)
end

@testset "genuinely nonlinear measured embedding and centering" begin
    nominal,certificate=measured_residual()
    model=scalar_model(nominal)
    law=PEC.CubicConductance(4.0,0.1)
    sector=PEC.verified_scalar_sector([law],[interval(-1.0,1.0)])
    @test all(isguaranteed,sector.slopes)
    forcing=NF(ahat2=0.1,ahat_inf=0.1,initial_error=0.01,
        provenance="constant nonzero nonlinear nominal equilibrium and initial enclosure")
    centered=LC(model,certificate,sector,forcing;horizon=1.0,tube_radius=0.1,
        nominal_z=[interval(0.2)],cells=8)
    @test centered.status==:bounded
    @test centered.values.qinf>=0.01
    @test centered.values.qinf<0.1
    @test centered.values.ainf>=forcing.ahat_inf
    @test centered.values.yinf==centered.values.einf
    for (M,b,witness) in ((centered.values.M2,centered.values.b2,
                           centered.values.energy_witness),
                          (centered.values.M_infinity,centered.values.b_infinity,
                           centered.values.peak_witness))
        rhs=M*reshape(interval.(witness.bound),2,1)+reshape(b,2,1)
        @test all(i->sup(rhs[i])<=witness.bound[i],1:2)
        product=M*reshape(interval.(witness.weight),2,1)
        @test all(i->sup(product[i])<witness.weight[i],1:2)
        @test witness.margin>0
    end
    @test PEC.verify_certificate(centered)
    @test PEC.verify_certificate(centered.gains)
    @test all(X->all(isguaranteed,X),values(centered.gains.transform.matrices))
    @test all(isguaranteed,centered.gains.channels.aw.kyp.P)
    @test all(isguaranteed,centered.gains.channels.aw.gramian)
    @test all(isguaranteed,centered.gains.initial.e.lyapunov)
    uncentered=LC(model,certificate,sector,forcing;horizon=1.0,tube_radius=0.1,
        nominal_z=[interval(0.2)],cells=8,center=false)
    @test uncentered.status==:inconclusive
    @test uncentered.values===nothing
    @test centered.gains.transform.residual_lipschitz<0.151
    @test uncentered.gains.transform.residual_lipschitz>=4.3
    # Actual admissible Delta=.02, nonzero full nonlinear nominal zhat=.2:
    # e'=-e+.02(.1+e)-[4e+.1((.2+e)^3-.2^3)].
    # The interval [0,.01] is invariant by its strict inward endpoint signs.
    vf(e)=-e+0.02*(0.1+e)-(4*e+0.1*((0.2+e)^3-0.2^3))
    @test vf(0.0)>0
    @test vf(0.01)<0
    @test law.c != interval(0.0)
    bad_domain=LC(model,certificate,sector,forcing;horizon=1.0,tube_radius=0.9,
        nominal_z=[interval(0.2)],cells=4)
    @test bad_domain.status==:inconclusive
    @test occursin("derivative domain",bad_domain.reason)
end

@testset "all loop transformed paths, including free terms" begin
    nominal,certificate=measured_residual()
    model=scalar_model(nominal;A=-3,Bw=2,Bn=3,Ca=5,Daw=7,Dan=11,
        Cz=13,Dzw=17,Dzn=1//4,Bf=fill(19,1,1),Daf=fill(23,1,1),
        Dzf=fill(29,1,1),Dyw=fill(31,1,1),Dyn=fill(37,1,1),Dyf=fill(41,1,1))
    sector=PEC.ScalarSectorAssumption(1,1;radius=1,provenance="exact linear scalar slope")
    witness=PEC.verify_nonlinear_gains(model,sector;horizon=0.001,cells=2)
    @test witness.status==:bounded
    X=witness.transform.matrices
    F=4//3
    expected=(A=-3+3*F*13,Bw=2+3*F*17,Bn=3*F,Bf=19+3*F*29,
        Ca=5+11*F*13,Daw=7+11*F*17,Dan=11*F,Daf=23+11*F*29,
        Cz=13+(1//4)*F*13,Dzw=17+(1//4)*F*17,Dzn=(1//4)*F,
        Dzf=29+(1//4)*F*29,Cy=1+37*F*13,Dyw=31+37*F*17,
        Dyn=37*F,Dyf=41+37*F*29)
    for (name,value) in pairs(expected)
        @test inf(getfield(X,name)[1])<=value<=sup(getfield(X,name)[1])
    end
    @test PEC.verify_certificate(witness)
    singular=scalar_model(nominal;Dzn=1)
    refused=PEC.verify_nonlinear_gains(singular,sector;horizon=0.1,cells=2)
    @test refused.status==:inconclusive
    @test occursin("inverse",refused.reason)
    forcing=NF(ahat2=0,ahat_inf=0,provenance="zero forcing")
    result=LC(singular,certificate,sector,forcing;horizon=0.1,tube_radius=0.5,cells=2)
    @test result.status==:inconclusive
    @test result.values===nothing
end

@testset "physical history, numerical defects, and initial error stay separate" begin
    nominal,certificate=measured_residual()
    model=scalar_model(nominal)
    sector=PEC.ScalarSectorAssumption(0,0;radius=2,provenance="zero constitutive remainder")
    zero=NF(ahat2=0,ahat_inf=0,provenance="zero")
    base=LC(model,certificate,sector,zero;horizon=0.5,tube_radius=1,cells=4)
    @test base.status==:bounded
    @test base.values.yinf==0
    @test base.values.ainf==0
    history=NF(ahat2=0,ahat_inf=0,history2=0.02,history_inf=0.04,
        provenance="separately enclosed nonzero residual storage")
    hr=LC(model,certificate,sector,history;horizon=0.5,tube_radius=1,cells=4)
    @test hr.status==:bounded
    @test hr.values.w2>=0.02
    @test hr.values.winf>=0.04
    @test hr.values.yinf>0
    @test hr.values.numerical_forcing2==0
    @test hr.values.physical_history2==0.02
    defect=NF(ahat2=0,ahat_inf=0,forcing2=0.01,forcing_inf=0.02,
        initial_error=0.03,provenance="actual full vector reconstruction residual")
    nr=LC(model,certificate,sector,defect;horizon=0.5,tube_radius=1,cells=4)
    @test nr.status==:bounded
    @test nr.values.yinf>=0.03
    @test nr.values.numerical_forcing2==0.01
    @test nr.values.physical_history2==0
    @test nr.values.physical_discrepancy2==0
    @test nr.scattering.snapshot==certificate.snapshot
    @test PEC.verify_certificate(hr)
    exact_numerics=NF(ahat2=0.1,ahat_inf=0.1,
        provenance="zero numerical defect does not remove measured physical uncertainty")
    physical=LC(model,certificate,sector,exact_numerics;
        horizon=0.5,tube_radius=1,cells=4)
    @test physical.status==:bounded
    @test physical.values.numerical_forcing2==0
    @test physical.values.initial_error==0
    @test physical.values.yinf>0
    constitutive=NF(ahat2=0,ahat_inf=0,discrepancy2=0.01,discrepancy_inf=0.02,
        provenance="fixed model discrepancy along nominal, not state-dependent arbitrary noise")
    cr=LC(model,certificate,sector,constitutive;horizon=0.5,tube_radius=1,cells=4)
    @test cr.status==:bounded
    @test cr.values.yinf>0
    @test cr.values.physical_discrepancy2==0.01
end

@testset "sector centering does not promise final radius halving" begin
    nominal,certificate=measured_residual()
    model=scalar_model(nominal;A=-3,Bn=1)
    sector=PEC.verified_scalar_sector([PEC.CubicConductance(0,2//3)],
        [interval(-1.0,1.0)])
    forcing=NF(ahat2=0.1,ahat_inf=0.1,initial_error=0.01,
        provenance="large scalar sector, positive feedback")
    args=(;horizon=1.0,tube_radius=0.2,nominal_z=[interval(0.0)],cells=8)
    centered=LC(model,certificate,sector,forcing;args...,center=true)
    original=LC(model,certificate,sector,forcing;args...,center=false)
    @test centered.status==original.status==:bounded
    @test centered.gains.transform.residual_lipschitz<
          original.gains.transform.residual_lipschitz
    @test centered.values.qinf>0.5*original.values.qinf
end

@testset "sharp slopes, sectors, identity, and analytical failures" begin
    nominal,certificate=measured_residual()
    diode=PEC.DiodeConductance(1e-6,0.025)
    sector=PEC.verified_scalar_sector([diode],[interval(-0.02,0.02)])
    @test all(isguaranteed,sector.slopes)
    @test inf(sector.slopes[1])<=1e-6/0.025*exp(-0.8)
    @test sup(sector.slopes[1])>=1e-6/0.025*exp(0.8)
    @test_throws ArgumentError PEC.DiodeConductance(1.0,0)
    @test !isguaranteed(interval(1.0)*0.1)
    @test_throws ArgumentError PEC.CubicConductance(interval(1.0)*0.1,0.1)
    @test_throws ArgumentError PEC.DiodeConductance(interval(1.0)*0.1,0.025)
    @test_throws ArgumentError PEC.verified_scalar_sector(
        [PEC.CubicConductance(1.0,0.1)],[interval(-1.0,1.0)*0.1])
    lipschitz=PEC.LipschitzAssumption(10,2;radius=1,
        provenance="skew monotone J=[0 -10;10 0] has norm 10, not zero")
    K,L=PEC._nl_center(lipschitz,true)
    @test all(iszero,K)
    @test L==10
    @test opnorm([0.0 -10;10 0])==10
    # A finite horizon can certify an unstable scaffold, without an all-time claim.
    unstable=scalar_model(nominal;A=1.0,Bn=0.0,Ca=0.0)
    zero_sector=PEC.ScalarSectorAssumption(0,0;radius=1,provenance="zero")
    f=NF(ahat2=0,ahat_inf=0,initial_error=0.01,provenance="finite horizon")
    finite=LC(unstable,certificate,zero_sector,f;horizon=0.1,tube_radius=0.2,cells=4)
    @test finite.status==:bounded
    @test finite.values.einf>=0.01*exp(0.1)
    too_small=LC(unstable,certificate,zero_sector,f;horizon=0.1,
        tube_radius=0.001,cells=4)
    @test too_small.status==:inconclusive
    @test occursin("self-consistency",too_small.reason)
    wrong=deepcopy(finite)
    wrong.gains.transform.matrices.A[1]=interval(100.0)
    @test !PEC.verify_certificate(wrong)
    forged=deepcopy(unstable)
    forged.matrices.A[1]=interval(-100.0)
    @test_throws VerificationError PEC.verify_nonlinear_gains(forged,zero_sector;
        horizon=0.1,cells=2)
    @test_throws ArgumentError PEC.verify_nonlinear_gains(unstable,zero_sector;
        horizon=1//3,cells=2)
    adjacent=PEC.ScalarSectorAssumption(1.0,nextfloat(1.0);radius=1.0,
        provenance="binary midpoint is not representable")
    centered_K,centered_L=PEC._nl_center(adjacent,true)
    @test centered_L>=eps(1.0)
    @test sup(abs(adjacent.slopes[1]-centered_K[1]))<=centered_L
end

@testset "rectangular generic Lipschitz map and positive closure witnesses" begin
    nominal,certificate=measured_residual()
    model=NC(fill(-2.0,1,1),ones(1,1),ones(1,2),ones(1,1),zeros(1,1),
        zeros(1,2),ones(1,1),zeros(1,1),zeros(1,2);nominal,Cy=ones(1,1))
    slope=PEC.LipschitzAssumption(0.1,1;radius=1.0,
        provenance="generic phi: R -> R^2, not componentwise scalar evidence")
    forcing=NF(ahat2=0.1,ahat_inf=0.1,provenance="bounded nominal drive")
    result=LC(model,certificate,slope,forcing;horizon=0.2,tube_radius=0.5,cells=4)
    @test result.status==:bounded
    @test size(result.gains.transform.K)==(2,1)
    @test all(iszero,result.gains.transform.K)
    for (M,bound) in ((result.values.M2,[result.values.w2,result.values.v2]),
                     (result.values.M_infinity,[result.values.winf,result.values.vinf]))
        @test all(isfinite,M)
        @test all(bound .>= 0)
    end

    @test PEC.verify_certificate(result)
    @test_throws VerificationError PEC._nl_supersolution(
        PEC.ivmatrix([1.0 0;0 0.0]),[interval(1.0),interval(0.0)])
    @test_throws VerificationError PEC._nl_supersolution(
        PEC.ivmatrix([0.0 2.0;1.0 0.0]),[interval(1.0),interval(1.0)])
end

@testset "verified stable witnesses survive stiff exponential wrapping" begin
    nominal,certificate=measured_residual()
    model=scalar_model(nominal;A=-1e12,Bn=0.0)
    slope=PEC.ScalarSectorAssumption(0,0;radius=1.0,provenance="zero remainder")
    forcing=NF(ahat2=0.1,ahat_inf=0.1,initial_error=0.01,
        provenance="stiff stable model; no silent midpoint exponential fallback")
    result=LC(model,certificate,slope,forcing;horizon=1.0,tube_radius=0.2,cells=2)
    @test result.status==:bounded
    @test result.values.einf>=0.01
    @test result.values.einf<0.02
    @test result.gains.channels.aw.kyp!==nothing
    @test result.gains.channels.aw.gramian!==nothing
    @test result.gains.initial.e.lyapunov!==nothing
    @test PEC.verify_certificate(result)
end

@testset "analytical gain and instantaneous peak checks" begin
    nominal,certificate=measured_residual()
    model=scalar_model(nominal;A=-2,Bn=0)
    slope=PEC.ScalarSectorAssumption(0,0;radius=1.0,provenance="zero remainder")
    gains=PEC.verify_nonlinear_gains(model,slope;horizon=0.5,cells=8)
    @test gains.status==:bounded
    T=interval(0.5)
    exact_k=sqrt((1-exp(-4*T))/4)
    @test gains.channels.zw.k>=inf(exact_k)
    # Unit input gives y=(1-exp(-2t))/2, integrated exactly.
    output_energy=(T-(1-exp(-2*T))+(1-exp(-4*T))/4)/4
    @test gains.channels.zw.g>=inf(sqrt(output_energy/T))
    direct=PEC._nl_channel(PEC.ivmatrix(zeros(0,0)),PEC.ivmatrix(zeros(0,1)),
        PEC.ivmatrix(zeros(1,0)),PEC.ivmatrix(ones(1,1)),0.5,2)
    @test direct.g==1
    @test direct.k==0
    @test direct.d==1
    # Fully instantaneous closed loop, solved independently over exact rationals.
    static=NC(zeros(0,0),zeros(0,1),zeros(0,1),zeros(1,0),
        fill(0.1,1,1),fill(0.05,1,1),zeros(1,0),fill(0.2,1,1),
        fill(0.1,1,1);nominal,Cy=zeros(1,0),Dyw=ones(1,1),Dyn=ones(1,1))
    linear=PEC.ScalarSectorAssumption(1,1;radius=1.0,provenance="exact n=q+r")
    forcing=NF(ahat2=0.1,ahat_inf=0.1,discrepancy2=0.01,discrepancy_inf=0.01,
        history2=0.02,history_inf=0.02,provenance="constant forcing on horizon one")
    result=LC(static,certificate,linear,forcing;horizon=1.0,tube_radius=0.5,cells=2)
    @test result.status==:bounded
    eta=1//50
    w=(eta/10+eta/20*(1//100)/(9//10)+1//50)/
      (1-eta/10-eta/20*(1//5)/(9//10))
    n=((1//5)*w+1//100)/(9//10)
    @test result.values.winf>=w
    @test result.values.ninf>=n
    @test result.values.qinf>=n-1//100
    @test result.values.yinf>=w+n
    @test result.values.ainf>=1//10+(1//10)*w+(1//20)*n
    C=result.gains.channels
    f=result.forcing
    free=PEC._nl_free(result.gains,f,:a)
    Q=Rational{BigInt}
    peak_formula=Q(f.ahat_inf)+Q(free.peak)+Q(C.aw.k)*Q(result.values.w2)+
        Q(C.an.k)*Q(result.values.v2)+Q(C.aw.d)*Q(result.values.winf)+
        Q(C.an.d)*Q(result.values.vinf)
    @test result.values.ainf>=peak_formula
    @test result.values.M_infinity[1,1]>0
    @test PEC.verify_certificate(result)
end

@testset "noncommuting multichannel sector and affine path transformation" begin
    nominal,_=measured_residual()
    Q=Rational{BigInt}
    A=Q[-4 1//5; -1//7 -5]
    Bw=reshape(Q[1//11,-2//13],2,1)
    Bn=Q[1//3 -2//5;3//7 1//2]
    Bf=Q[-1 1//17;2//19 -1]
    Ca=reshape(Q[2//3,-3//5],1,2)
    Daw=reshape(Q[1//7],1,1)
    Dan=reshape(Q[4//9,-5//11],1,2)
    Daf=reshape(Q[1//13,2//17],1,2)
    Cz=Q[1 1//3;-2//7 1]
    Dzw=reshape(Q[1//5,-1//9],2,1)
    Dzn=Q[1//10 1//5;-1//4 1//10]
    Dzf=Q[1//2 -1//3;2//5 3//7]
    Cy=Q[1//2 -1//4;2//5 3//7]
    Dyw=reshape(Q[-1//3,2//9],2,1)
    Dyn=Q[1//5 2//7;-3//11 4//13]
    Dyf=Q[1//17 -1//19;2//23 3//29]
    model=NC(A,Bw,Bn,Ca,Daw,Dan,Cz,Dzw,Dzn;
        nominal,Cy,Dyw,Dyn,Bf,Daf,Dzf,Dyf)
    sector=PEC.ScalarSectorAssumption([1,2],[1,2];radius=1.0,
        provenance="distinct constant independent scalar slopes")
    gains=PEC.verify_nonlinear_gains(model,sector;horizon=1//512,cells=2)
    @test gains.status==:bounded
    K=Q[1 0;0 2]
    identity=Matrix{Q}(I,2,2)
    J=inv(identity-Dzn*K)
    F=K*J
    Pn=identity+F*Dzn
    @test K*Dzn!=Dzn*K
    @test F!=J*K
    @test Pn==inv(identity-K*Dzn)
    @test J*Dzn==Dzn*Pn
    @test gains.transform.residual_lipschitz==0
    expected=(A=A+Bn*F*Cz,Bw=Bw+Bn*F*Dzw,Bn=Bn*Pn,
        Bf=Bf+Bn*F*Dzf,
        Ca=Ca+Dan*F*Cz,Daw=Daw+Dan*F*Dzw,Dan=Dan*Pn,Daf=Daf+Dan*F*Dzf,
        Cz=Cz+Dzn*F*Cz,Dzw=Dzw+Dzn*F*Dzw,Dzn=Dzn*Pn,Dzf=Dzf+Dzn*F*Dzf,
        Cy=Cy+Dyn*F*Cz,Dyw=Dyw+Dyn*F*Dzw,Dyn=Dyn*Pn,Dyf=Dyf+Dyn*F*Dzf)
    transformed=gains.transform.matrices
    for (name,exact) in pairs(expected)
        enclosure=getfield(transformed,name)
        @test size(enclosure)==size(exact)
        for i in eachindex(exact)
            @test inf(enclosure[i])<=exact[i]<=sup(enclosure[i])
        end
    end
    for i in eachindex(Pn)
        @test inf(gains.transform.inverse[i])<=Pn[i]<=sup(gains.transform.inverse[i])
        @test inf(gains.transform.K[i])<=K[i]<=sup(gains.transform.K[i])
    end
    # Independent graph substitution, including nonzero affine/free forcing.
    e=Q[1//7,-2//9]
    w=Q[1//11]
    nu=Q[1//13,-1//17]
    f=Q[2//19,-3//23]
    q=J*(Cz*e+Dzw*w+Dzn*nu+Dzf*f)
    n=K*q+nu
    @test q==Cz*e+Dzw*w+Dzn*n+Dzf*f
    originals=(A*e+Bw*w+Bn*n+Bf*f,
        Ca*e+Daw*w+Dan*n+Daf*f,
        q,Cy*e+Dyw*w+Dyn*n+Dyf*f)
    for (rows,exact) in zip(((:A,:Bw,:Bn,:Bf),(:Ca,:Daw,:Dan,:Daf),
                             (:Cz,:Dzw,:Dzn,:Dzf),(:Cy,:Dyw,:Dyn,:Dyf)),originals)
        enclosure=getfield(transformed,rows[1])*PEC._ivreal.(e)+
            getfield(transformed,rows[2])*PEC._ivreal.(w)+
            getfield(transformed,rows[3])*PEC._ivreal.(nu)+
            getfield(transformed,rows[4])*PEC._ivreal.(f)
        for i in eachindex(exact)
            @test inf(enclosure[i])<=exact[i]<=sup(enclosure[i])
        end
    end
    @test PEC.verify_certificate(gains)
end
