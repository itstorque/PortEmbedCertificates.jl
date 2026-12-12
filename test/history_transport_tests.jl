using Test, LinearAlgebra, IntervalArithmetic, PortEmbedCertificates
import CircuitDynamics
const HT = PortEmbedCertificates

htcontains(x,y) = inf(x)<=y<=sup(x)
htzero(n=1,T=1.) = HT.HermiteTrace([0.,T],zeros(n,2),zeros(n,2))
htfield(f,j;n=1,domain=fill((-1e150,1e150),n)) =
    HT.DeclaredHermiteField(f,j;domain,
        provenance="explicit analytic history-transport test family")

struct HeatingOnsetField{S} <: HT.AbstractHermiteField
    source::S
    beta::Interval{Float64}
end
HT.hermite_field_domain(::HeatingOnsetField) = (interval(-1.,1.),interval(-1.,1.))
HT.hermite_field_provenance(::HeatingOnsetField) = "declared fixed-delay ramp and quadratic heating family"
function HT.hermite_field_value(f::HeatingOnsetField,T,X)
    [HT.waveform_enclosure(f.source,T),f.beta*X[1]^2-X[2]]
end
function HT.hermite_field_jacobian(f::HeatingOnsetField,T,X)
    [interval(0.) interval(0.);interval(2.)*f.beta*X[1] interval(-1.)]
end

@testset "Quadratic heating onset only enlarges failing coordinates" begin
    old=[interval(-1.,1.),interval(-1e-12,1e-12)]
    image=[interval(-.5,.5),interval(0.,1e-6)]
    expanded=HT._tube_enlarge_failed(old,image)
    @test expanded[1]===old[1]
    @test inf(expanded[2])<inf(image[2]) && sup(image[2])<sup(expanded[2])
    source=CircuitDynamics.UncertainPWL([0.,1.],[0.,1.];
        delay=(0.,.125),nominal_delay=.0625,prehistory=0.)
    field=HeatingOnsetField(source,interval(4.,4.25))
    h=htzero(2,.25)
    v=HT.validate_reachable_trace(h,field;subdivisions=32,transport=:history)
    @test v.status===:trusted
    @test first(v.cells).attempts<=4
    @test all(HT._tube_strict_inside(c.error_whole,c.candidate) for c in v.cells)
    @test sup(HT.state_enclosure(v,.25)[2])<.002
    @test HT.verify_certificate(v)
    for t in range(0.,.25;length=21),delay in (0.,.03125,.125),beta in (4.,4.25)
        u=max(big(0),big(t)-big(delay))
        exact_x=u^2/2
        exact_theta=big(beta)/4*(u^4-4u^3+12u^2-24u+24-24exp(-u))
        X=HT.state_enclosure(v,t)
        @test htcontains(X[1],exact_x)
        @test htcontains(X[2],exact_theta)
    end
    # Reproduce the old search pathology without accepting it: the electrical
    # coordinate is already strict, but blanket inflation drives its square
    # faster than the newly seeded heating coordinate can catch up.
    c=first(v.cells)
    a,b=c.segment
    H=collect(c.reconstruction)
    D=collect(c.derivative)
    R=collect(c.residual)
    context=HT._tube_history_context(v.backbone,(interval(0.),interval(0.)),a,2,20)
    kernel=HT._tube_history_kernel(context,zero(a),b-a)
    tau=interval(0.,sup(HT._hermite_interval(b-a)))
    candidate=HT._tube_inflate(HT._tube_scale(tau,kernel*R))
    accepted=false
    for _ in 1:32
        H,D,R,J=HT._tube_operator(h,field,HT.hermite_field_domain(field),1,a,b,candidate)
        Q=HT._tube_history_forcing(h,field,HT.hermite_field_domain(field),1,a,b,
            H,candidate,R,J,context.A)
        image=HT._tube_scale(tau,kernel*Q)
        if HT._tube_strict_inside(image,candidate)
            accepted=true
            break
        end
        candidate=HT._tube_inflate(HT._tube_hull(candidate,image))
    end
    @test !accepted
end

@testset "Stable rotator: bounded history, exponentially wrapping step boxes" begin
    alpha,omega,T = .125,4.,32.
    A = [-alpha -omega;omega -alpha]
    AI = HT.ivmatrix(A)
    forcing = [interval(.001,.002),interval(-.0005,0.)]
    f = htfield((t,x)->AI*x+forcing,(t,x)->AI;n=2)
    h = htzero(2,T)
    history_seconds = @elapsed history = HT.validate_reachable_trace(h,f;
        initial_box=[1.,0.],subdivisions=512,transport=:history)
    @test history.status===:trusted
    @test history.assurance===:assumed
    @test history.backbone==Tuple(A)
    @test all(c.proof===:history && length(c.forcing)==2 for c in history.cells)
    # For every t>=0 the true Euclidean norm is at most
    # exp(-alpha*t)+(1-exp(-alpha*t))*maximum(norm(u))/alpha <= 1.
    # The *proved continuous-time coordinate boxes*, not sampled widths,
    # must stay near that actual scale over more than twenty revolutions.
    history_bound = maximum(sup(abs(x)) for c in history.cells for x in c.error_whole)
    @test history_bound<1.4
    @test maximum(sup(abs(x)) for x in last(history.cells).error_end)<.1
    step = HT.validate_reachable_trace(h,f;initial_box=[1.,0.],
        subdivisions=512,transport=:step)
    @test step.status===:trusted
    step_bound = maximum(sup(abs(x)) for c in step.cells for x in c.error_whole)
    @test step_bound>1e6
    @test step_bound>1e6history_bound
    @test isempty(step.backbone)
    for t in (0.,.03125,.0625,.3,1.,3.75,8.,16.,31.875,32.)
        box = HT.state_enclosure(history,t)
        for u1 in (.001,.002),u2 in (-.0005,0.)
            lambda = complex(-big(alpha),big(omega))
            e = exp(lambda*big(t))
            z = e+(e-1)/lambda*complex(big(u1),big(u2))
            @test htcontains(box[1],real(z))
            @test htcontains(box[2],imag(z))
        end
    end
    window=(.1,3.7)
    box = HT.state_enclosure(history,window)
    for t in range(window...;length=101)
        lambda=complex(-big(alpha),big(omega))
        e=exp(lambda*big(t))
        z=e+(e-1)/lambda*complex(big(.002),big(-.0005))
        @test htcontains(box[1],real(z)) && htcontains(box[2],imag(z))
    end
    replay_seconds = @elapsed replay = HT.verify_certificate(history)
    @test replay
    println((;test="stable rotator",history_seconds,replay_seconds,history_bound,step_bound))
end

@testset "One-sided forcing, nonlinear flow and time-varying input" begin
    one_sided = htfield((t,x)->[interval(1.,2.)],(t,x)->fill(interval(0.),1,1))
    v = HT.validate_reachable_trace(htzero(),one_sided;subdivisions=16,transport=:history)
    @test v.status===:trusted
    @test all(c.proof===:history for c in v.cells)
    for t in (0.,.125,.3,.75,1.)
        x = only(HT.state_enclosure(v,t))
        @test htcontains(x,big(t)) && htcontains(x,2big(t))
        @test inf(x)>=t-1e-12 && sup(x)<=2t+1e-12
    end
    @test inf(only(HT.state_enclosure(v,(.25,.5))))>=.25-1e-12
    @test HT.verify_certificate(v)
    nonlinear = htfield((t,x)->[x[1]^2],
        (t,x)->reshape([interval(2.)*x[1]],1,1);domain=[(-4.,4.)])
    n = HT.validate_reachable_trace(htzero(1,.25),nonlinear;
        initial_box=[1.],subdivisions=64,transport=:history,max_iterations=32)
    @test n.status===:trusted
    for t in range(0.,.25;length=31)
        @test htcontains(only(HT.state_enclosure(n,t)),1/(1-big(t)))
    end
    @test HT.verify_certificate(n)
    varying = htfield((t,x)->[-x[1]+t],(t,x)->fill(interval(-1.),1,1);
        domain=[(-10.,10.)])
    timefamily = HT.validate_reachable_trace(htzero(1,2.),varying;
        subdivisions=64,transport=:history)
    @test timefamily.status===:trusted
    for t in range(0.,2.;length=41)
        @test htcontains(only(HT.state_enclosure(timefamily,t)),big(t)-1+exp(-big(t)))
    end
    @test HT.verify_certificate(timefamily)
    @test_throws ArgumentError HT.validate_reachable_trace(htzero(),one_sided;transport=:recenter)
end

struct HistoryMutableField <: HT.AbstractHermiteField
    forcing::Vector{Float64}
end
HT.hermite_field_domain(::HistoryMutableField) = (interval(-10.,10.),)
HT.hermite_field_provenance(::HistoryMutableField) = "owned mutable test forcing"
HT.hermite_field_value(f::HistoryMutableField,T,X) = [interval(f.forcing[1])]
HT.hermite_field_jacobian(::HistoryMutableField,T,X) = fill(interval(0.),1,1)
struct HistoryDelayedRampField <: HT.AbstractHermiteField end
HT.hermite_field_domain(::HistoryDelayedRampField) = (interval(-2.,2.),)
HT.hermite_field_provenance(::HistoryDelayedRampField) = "exact delayed continuous ramp"
HT.hermite_field_breakpoints(::HistoryDelayedRampField) = (1024.,)
HT.hermite_field_jacobian(::HistoryDelayedRampField,T,X) = fill(interval(-1.),1,1)
function HT.hermite_field_value(::HistoryDelayedRampField,T,X)
    U=T-interval(1024.)
    ramp=interval(max(0.,inf(U)),max(0.,sup(U)))
    [-X[1]+ramp]
end

@testset "History refusal/prefix, mutation and exact long equilibrium" begin
    field = HistoryMutableField([1.])
    p = HT.validate_reachable_trace(htzero(),field;
        subdivisions=32,transport=:history,max_cells=3)
    @test p.status===:partial && length(p.cells)==3
    @test p.valid_until_exact==3//32
    @test htcontains(only(HT.state_enclosure(p,p.valid_until_exact)),3//32)
    @test_throws HT.UntrustedTimeError HT.state_enclosure(p,1.)
    @test HT.verify_certificate(p)
    field.forcing[1]=2.
    @test HT.verify_certificate(p)
    p.field.forcing[1]=2.
    @test !HT.verify_certificate(p)
    @test_throws HT.VerificationError HT.state_enclosure(p,.01)
    tight = htfield((t,x)->[interval(1.)],(t,x)->fill(interval(0.),1,1);
        domain=[(-.1,.1)])
    partial = HT.validate_reachable_trace(htzero(),tight;subdivisions=64,transport=:history)
    @test partial.status===:partial
    @test 0<partial.valid_until_exact<1
    @test all(c.proof===:history for c in partial.cells)
    @test HT.verify_certificate(partial)
    J = HT.ivmatrix([-.125 -1e6;1e6 -.125])
    quiescent = htfield((t,x)->J*x,(t,x)->J;n=2,domain=fill((-1.,1.),2))
    eq = HT.validate_reachable_trace(htzero(2,4096.),quiescent;
        transport=:history,max_iterations=1)
    @test eq.status===:trusted
    @test only(eq.cells).proof===:equilibrium
    @test all(HT._iv_exact_zero,only(eq.cells).forcing)
    @test all(HT._iv_exact_zero,HT.state_enclosure(eq,(0.,4096.)))
    @test HT.verify_certificate(eq)
    delayed_h=HT.HermiteTrace([0.,1024.,1025.],zeros(1,3),zeros(1,3))
    delayed=HT.validate_reachable_trace(delayed_h,HistoryDelayedRampField();
        subdivisions=16,transport=:history)
    @test delayed.status===:trusted
    @test all(c.proof===:equilibrium for c in delayed.cells[1:16])
    @test all(HT._iv_exact_zero,HT.state_enclosure(delayed,(0.,1024.)))
    for t in (1024.,1024.125,1024.5,1025.)
        u=big(t)-1024
        @test htcontains(only(HT.state_enclosure(delayed,t)),u-1+exp(-u))
    end
    @test HT.verify_certificate(delayed)
end

@testset "Verified kernel cache uses lag keys, not endpoint history wrapping" begin
    backbone=Tuple([-.125 -4.;4. -.125])
    context=HT._tube_history_context(backbone,(interval(0.),interval(0.)),
        big(0)//big(1),2,20)
    N=64
    h=big(1)//big(16)
    for i in 1:N,j in 1:i-1
        HT._tube_history_kernel(context,(i-j-1)*h,(i-j+1)*h)
        HT._tube_history_kernel(context,(i-j)*h,(i-j+1)*h)
    end
    @test length(context.widths)==2
    @test length(context.points)<=N
    @test length(context.ranges)<=2N
    a,b=big(2)//big(1),big(17)//big(8)
    first=HT._tube_history_kernel(context,a,b)
    @test first===HT._tube_history_kernel(context,a,b)
    for t in range(Float64(a),Float64(b);length=33)
        e=exp(complex(-big(.125),big(4.))*big(t))
        exact=[real(e) -imag(e);imag(e) real(e)]
        @test all(htcontains(first[k],exact[k]) for k in eachindex(first))
    end
end

if get(ENV,"HISTORY_NATIVE","true")=="true"
    using CircuitDynamics
    include(joinpath(@__DIR__,"..","examples","standard_certification.jl"))
    selected=get(ENV,"HISTORY_NATIVE_CASE","all")
    selected in ("all","normalized","si","thermal") || error("unknown HISTORY_NATIVE_CASE")
    for (case_name,time_scale,impedance_scale) in
            (("normalized",1.,1.),("si",1e-9,50.),("thermal",1.,1.))
        selected in ("all",case_name) || continue
        @testset "Actual native physical residual closure: $case_name" begin
        scattering=nonlinear_measured_rlc(;samples=4001,time_scale,impedance_scale)
        fixture_name=case_name=="thermal" ? "electrothermal_hotspot" : "quintic_ringing"
        fixture=only(filter(f->f.name==fixture_name,
            standard_circuit_fixtures(scattering;time_scale,impedance_scale)))
        network=circuitdynamics_ir_network(fixture.family;
            blocks=fixture.blocks,outputs=fixture.outputs,
            hardware_regime=STANDARD_CIRCUIT_HARDWARE_REGIME,
            provenance=fixture.description,allow_unstable_blocks=true)
        simulation=circuitdynamics_ir_transient(network,fixture.times;
            sources=[fixture.sources[name] for name in network.source_names],
            solver_options=fixture.solver_options)
        reconstruction=simulation.reconstruction
        if case_name=="thermal"
            full=certify_ir_reconstruction(network,reconstruction;
                sources=fixture.sources,max_subdivisions=8)
            @test !isempty(full.tube.cells)
            @test full.tube.valid_until_exact>.5
            if full.status!==:trusted
                @test_throws UntrustedTimeError output_interval(full,.01)
            end
            println((;test="full hotspot retained scope",status=full.status,reason=full.reason,
                valid=Float64(full.tube.valid_until_exact)))
            stop=findlast(t->t<=.5,reconstruction.times)
            reconstruction=HermiteTrace(reconstruction.times[1:stop],
                reconstruction.states[:,1:stop];
                left_rates=reconstruction.left_rates[:,1:stop],
                right_rates=reconstruction.right_rates[:,1:stop],
                provenance="explicit native onset window [0,0.5], not the full hotspot horizon")
        end
        seconds=@elapsed certificate=certify_ir_reconstruction(network,reconstruction;
            sources=fixture.sources,tube_options=(;transport=:history),max_subdivisions=8)
        @test certificate.status===:trusted
        println((;test="native history physical proof",fixture=fixture.name,case_name,
            seconds,status=certificate.status,
            reason=certificate.reason,errors=certificate.error_bounds,
            cells=certificate.tube===nothing ? 0 : length(certificate.tube.cells),
            residual=certificate.residual))
        @test certificate.residual.proved
        @test certificate.tube.assurance===:audited
        replay_seconds=@elapsed replay=verify_certificate(certificate)
        @test replay
        @test all(isfinite,certificate.error_bounds)
        if case_name=="thermal"
            @test first(certificate.tube.cells).attempts<=4
            @test all(HT._tube_strict_inside(c.error_whole,c.candidate)
                for c in certificate.tube.cells)
            theta=output_interval(certificate,.03125)[1]
            @test inf(theta)<=0<sup(theta)
            @test waveform_bounds(certificate,.03125).nominal[1]==0
        else
            @test certificate.error_bounds[1]<.3
            @test certificate.error_bounds[2]<.04/impedance_scale
        end
        if case_name=="si"
            @test maximum(abs,certificate.tube.backbone)>1e17
        end
        # This local reference solve avoids depending on the runner's timing
        # and CSV machinery; it is a numerical diagnostic, not proof input.
        function native_reference(assembly;sources=fixture.reference_sources)
            circuit=compile_nonlinear(assembly)
            initial=Dict(name=>0. for name in circuit.storage_names)
            waveforms=Dict(name=>(let source=source
                t->waveform_nominal(source,t)
            end) for (name,source) in sources)
            breakpoints=sort!(unique!([Float64(t) for source in Base.values(sources)
                for t in waveform_breakpoints(source) if 0<t<last(fixture.times)]))
            result=solve_transient(circuit,fixture.times;initial,waveforms,breakpoints,
                save=:all,optimize=:none,projection=:all,fixture.solver_options...)
            indices=[searchsortedfirst(result.time,t) for t in fixture.times]
            @test result.time[indices]==fixture.times
            observed=reduce(vcat,map(fixture.outputs) do output
                value=if output isa CircuitVoltage
                    positive=output.positive=="0" ? zeros(length(result.time)) :
                        node_voltage(result,output.positive)
                    negative=output.negative=="0" ? zeros(length(result.time)) :
                        node_voltage(result,output.negative)
                    positive-negative
                elseif output isa CircuitState
                    model_state(result,output.coordinate)
                else
                    branch_current(result,output.element)
                end
                reshape(value[indices],1,:)
            end)
            (;values=observed)
        end
        references=[native_reference(fixture.reference_builder())]
        for upper in (false,true)
            assembly=_standard_parameter_corner(fixture.reference_builder(),
                fixture.family.parameter_bounds,upper)
            if case_name=="thermal"
                for late in (false,true)
                    sources=_standard_source_corner(fixture.reference_sources,late)
                    push!(references,native_reference(assembly;sources))
                end
            else
                push!(references,native_reference(assembly))
            end
        end
        for time in fixture.times
            time>last(reconstruction.times) && continue
            j=searchsortedfirst(fixture.times,time)
            output=output_interval(certificate,time)
            for reference in references,i in eachindex(output)
                @test htcontains(output[i],reference.values[i,j])
            end
        end
        println((;test="native history replay",fixture=fixture.name,case_name,replay_seconds))
        end
    end
end
