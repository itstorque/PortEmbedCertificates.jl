using Test
using LinearAlgebra
using IntervalArithmetic
using PortEmbedCertificates

const MSTEP = PortEmbedCertificates

multi_static(D;z0=50.) = RationalScattering(zeros(0,0),zeros(0,size(D,1)),
    zeros(size(D,1),0),D;z0)

multi_contains(values,boxes) =
    all(i -> inf(boxes[i])<=values[i]<=sup(boxes[i]),eachindex(values))

function multi_exact_certificate(model;uniform=false)
    f = [0.,1e-4,2e-4]
    samples = cat((response(model,2pi*x) for x in f)...;dims=3)
    data = ScatteringData(f,samples;radius=1e-13,z0=model.z0)
    assumptions = ScatteringAssumptions(;sigma=.25,shifted_bound=1.,
        tail=ResidualTail(0.,1.,1.;starts_at=0.),
        shifted_residual=uniform ? ShiftedResidualBound(.125,0.;
            provenance="exact synthetic physical realization equals nominal") : nothing,
        provenance="exact synthetic physical realization; residual identically zero")
    certificate = certify_scattering(data,model,assumptions)
    @test certificate.status==:bounded
    certificate
end

# Independent voltage/current nodal equations, without a wave reduction or
# any package embedding. A nonsymmetric Y also covers nonreciprocal cores.
function multi_nodal_values(model,r,c,sources,amplitudes,times)
    z = Diagonal(1 ./ sqrt.(model.z0))
    Y = z*((I-model.D)/(I+model.D))*z
    G = Y+Diagonal(1 ./ r)
    forcing = zeros(length(r))
    forcing[sources] = amplitudes ./ r[sources]
    dynamic,algebraic = findall(>(0),c),findall(iszero,c)
    isempty(dynamic) && return repeat(G\forcing,1,length(times))
    reduced = G[dynamic,dynamic] -
        G[dynamic,algebraic]*(G[algebraic,algebraic]\G[algebraic,dynamic])
    rhs = forcing[dynamic] -
        G[dynamic,algebraic]*(G[algebraic,algebraic]\forcing[algebraic])
    A = -Diagonal(1 ./ c[dynamic])*reduced
    steady = reduced\rhs
    reduce(hcat,map(times) do time
        voltage = zeros(length(r))
        voltage[dynamic] = steady-exp(A*time)*steady
        voltage[algebraic] = G[algebraic,algebraic]\
            (forcing[algebraic]-G[algebraic,dynamic]*voltage[dynamic])
        voltage
    end)
end

function multi_environment_values(embedding,amplitudes,times)
    reduce(vcat,map(axes(embedding.L_y,1)) do row
        scalar = MSTEP._multi_projection(embedding,amplitudes,row)
        A,B,C,D = mid.(scalar.A),mid.(scalar.Bu),mid.(scalar.Ly),mid.(scalar.Jy)
        n = size(A,1)
        flow = [A B;zeros(1,n+1)]
        reshape([(C*(exp(flow*t)*[zeros(n);1.])[1:n])[1]+D[1] for t in times],1,:)
    end)
end

@testset "Simultaneous vector forcing and shared-residual output boxes" begin
    model = multi_static([.1 .3;.2 -.1];z0=[25.,75.])
    r,c = [30.,90.],[0.,0.]
    times = collect(range(0.,1e-6;length=17))
    sources,amplitudes = [1,2],[.2,-.1]
    raw = MSTEP.multi_terminal_environment(model;source_ports=sources,resistances=r,capacitances=c)
    embedding = MSTEP.embed_multi_environment(model;raw...)
    expected = multi_nodal_values(model,r,c,sources,amplitudes,times)
    @test embedding isa MSTEP.MultiEmbedding
    @test size(embedding.B_u)==(0,2)
    @test size(embedding.D_u)==(2,2)
    @test size(embedding.J_y)==(2,2)
    @test size(embedding.K_b)==(2,2)
    @test maximum(abs,multi_environment_values(embedding,amplitudes,times)-expected)<1e-14
    certificate = multi_exact_certificate(model)
    trace = MSTEP.certify_multi_step(embedding,certificate,times;
        source_amplitudes=amplitudes,tolerances=[1e-4,2e-4],centers=expected)
    @test trace.status==:trusted
    @test trace.valid_until==last(times)
    @test size(trace.centers)==(2,length(times))
    @test size(trace.segment_radii)==(2,length(times)-1)
    @test trace.tolerances==[1e-4,2e-4]
    @test MSTEP.verify_certificate(trace)
    for time in (0.,times[5]/2,last(times))
        box = MSTEP.output_ball(trace,time)
        @test box isa MSTEP.VectorOutputBall
        @test box.units==["V","V"]
        @test all(0 .<= box.radius .<= trace.tolerances)
        @test all(abs.(box.center-expected[:,1]) .<= box.radius)
        @test multi_contains(expected[:,1],MSTEP.output_interval(trace,time))
    end
    @test_throws UntrustedTimeError MSTEP.output_ball(trace,nextfloat(last(times)))

    @testset "Common prefix and failed component are not hidden" begin
        biased = copy(expected)
        biased[2,10:end] .+= .1
        partial = MSTEP.certify_multi_step(embedding,certificate,times;
            source_amplitudes=amplitudes,tolerances=[1e-4,2e-4],centers=biased)
        @test partial.status==:partial
        @test 0<partial.valid_until<last(times)
        @test partial.valid_until==minimum(c.valid_until for c in partial.components)
        @test partial.components[1].status==:trusted
        @test partial.components[2].status==:partial
        @test MSTEP.verify_certificate(partial)
        @test_throws UntrustedTimeError MSTEP.output_interval(partial,last(times))
        @test MSTEP.output_ball(partial,partial.valid_until).radius[2]<=2e-4
        biased[2,:] .+= .1
        failed = MSTEP.certify_multi_step(embedding,certificate,times;
            source_amplitudes=amplitudes,tolerances=[1e-4,2e-4],centers=biased)
        @test failed.status==:inconclusive
        @test failed.valid_until==0.
        @test failed.components[1].status==:trusted
        @test occursin("V(p2)",failed.reason)
        @test !MSTEP.verify_certificate(failed)
        @test_throws UntrustedTimeError MSTEP.output_ball(failed,0.)
    end

    @testset "Raw differential output and explicit mixed physical units" begin
        # Voltage difference and port-1 current, not a dimensionless aggregate.
        roots = Diagonal(sqrt.(model.z0))
        inverse_roots = Diagonal(1 ./ sqrt.(model.z0))
        voltage_row = reshape([1.,-1.],1,:)*roots
        current_row = reshape([1.,0.],1,:)*inverse_roots
        custom = MSTEP.embed_multi_environment(model;A_le=raw.A_le,B_b=raw.B_b,
            B_u=raw.B_u,C_a=raw.C_a,D_b=raw.D_b,D_u=raw.D_u,
            L_y=zeros(2,0),J_y=zeros(2,2),K_a=vcat(voltage_row,current_row),
            K_b=vcat(voltage_row,-current_row),source_units=["V","V"],
            output_units=["V","A"],output_labels=["V(p1)-V(p2)","I(p1)"])
        physical = vcat(reshape(expected[1,:]-expected[2,:],1,:),
            reshape((amplitudes[1].-expected[1,:])/r[1],1,:))
        custom_trace = MSTEP.certify_multi_step(custom,certificate,times;
            source_amplitudes=amplitudes,tolerances=[1e-4,1e-6],centers=physical)
        @test custom_trace.status==:trusted
        @test MSTEP.verify_certificate(custom_trace)
        box = MSTEP.output_ball(custom_trace,last(times)/2)
        @test box.units==["V","A"]
        @test box.labels==["V(p1)-V(p2)","I(p1)"]
        @test all(abs.(box.center-physical[:,1]) .<= box.radius)
        @test maximum(abs,multi_environment_values(custom,amplitudes,times)-physical)<1e-14
    end

    @testset "Dimensions, metadata and unsupported source families" begin
        @test_throws DimensionMismatch MSTEP.embed_multi_environment(model;raw...,D_u=zeros(2,1))
        @test_throws DimensionMismatch MSTEP.embed_multi_environment(model;raw...,J_y=zeros(1,2))
        @test_throws DimensionMismatch MSTEP.embed_multi_environment(model;raw...,source_units=["V"])
        @test_throws ArgumentError MSTEP.embed_multi_environment(model;raw...,output_units=["V"," "])
        @test_throws ArgumentError MSTEP.embed_multi_environment(model;raw...,output_units=["V",:A])
        @test_throws ArgumentError MSTEP.embed_multi_environment(model;raw...,source_labels=["u","u"])
        @test_throws ArgumentError MSTEP.embed_multi_environment(model;raw...,K_b=fill(Inf,2,2))
        @test_throws ArgumentError MSTEP.multi_terminal_environment(model;source_ports=[1,1])
        @test_throws ArgumentError MSTEP.multi_terminal_environment(model;source_ports=[0,2])
        @test_throws ArgumentError MSTEP.multi_terminal_environment(model;output_ports=Int[])
        @test_throws DimensionMismatch MSTEP.certify_multi_step(embedding,certificate,times;
            source_amplitudes=[.2],tolerances=[.01,.01])
        @test_throws ArgumentError MSTEP.certify_multi_step(embedding,certificate,times;
            source_amplitudes=amplitudes,tolerances=.01)
        @test_throws ArgumentError MSTEP.certify_multi_step(embedding,certificate,times;
            source_amplitudes=[(_ -> .2),-.1],tolerances=[.01,.01])
        @test_throws ArgumentError MSTEP.certify_multi_step(embedding,certificate,times;
            source_amplitudes=amplitudes,tolerances=[.01,-.01])
        @test_throws DimensionMismatch MSTEP.certify_multi_step(embedding,certificate,times;
            source_amplitudes=amplitudes,tolerances=[.01,.01],output_limits=[1.])
        @test_throws ArgumentError MSTEP.certify_multi_step(embedding,certificate,times;
            source_amplitudes=amplitudes,tolerances=[.01,.01],output_limits=[1.,-1.])
        @test_throws ArgumentError MSTEP.certify_multi_step(embedding,certificate,times;
            source_amplitudes=Any[true,-.1],tolerances=[.01,.01])
        @test_throws DimensionMismatch MSTEP.certify_multi_step(embedding,certificate,times;
            source_amplitudes=amplitudes,tolerances=[.01,.01],centers=permutedims(expected))
        @test_throws ArgumentError MSTEP.certify_multi_step(embedding,certificate,[0.,0.];
            source_amplitudes=amplitudes,tolerances=[.01,.01])
        @test_throws ArgumentError MSTEP.certify_multi_step(embedding,certificate,times;
            source_amplitudes=amplitudes,tolerances=[.01,.01],bound_method=:other)
        @test_throws MethodError MSTEP.certify_multi_step(embedding,certificate,times;
            source_amplitudes=amplitudes,tolerances=[.01,.01],delays=[0.,1e-9])
    end

    @testset "Nominal binding, defensive copies, mutation guards and replay" begin
        changed = multi_static([.1 .3;.21 -.1];z0=model.z0)
        wrong_reference = multi_static(model.D;z0=[25.,50.])
        for other in (changed,wrong_reference)
            mismatch = MSTEP.embed_multi_environment(other;
                MSTEP.multi_terminal_environment(other;source_ports=sources)...)
            @test_throws VerificationError MSTEP.certify_multi_step(mismatch,certificate,times;
                source_amplitudes=amplitudes,tolerances=[.01,.01])
        end
        units,bu,v,center = ["V","V"],copy(raw.D_u),copy(amplitudes),copy(expected)
        copied = MSTEP.embed_multi_environment(model;raw...,D_u=bu,output_units=units)
        stable = MSTEP.certify_multi_step(copied,certificate,times;
            source_amplitudes=v,tolerances=[1e-4,2e-4],centers=center)
        units[1]="A"; bu[1,1]+=interval(1.); v[1]=5.; center[1,1]=5.
        @test MSTEP.verify_certificate(stable)
        @test stable.source_amplitudes==amplitudes
        for mutate in (
                t -> (t.source_amplitudes[1]=5.),
                t -> (t.centers[1,1]+=1.),
                t -> (t.tolerances[1]+=1.),
                t -> (t.embedding.D_u[1,1]+=interval(1.)),
                t -> (t.embedding.output_units[1]="A"),
                t -> (t.embedding.model.z0[1]=26.),
                t -> (t.components[1].centers[1]+=1.),
                t -> (t.components[1].numeric_radii[1]+=1.),
                t -> (t.components[1].embedding.Jy[1,1]+=interval(1.)),
                t -> (t.scattering.model.D[1,1]+=.01))
            fresh = deepcopy(trace)
            mutate(fresh)
            @test !MSTEP.verify_certificate(fresh)
            @test_throws UntrustedTimeError MSTEP.output_ball(fresh,last(times)/2)
        end
        incomplete = ScatteringAssumptions(;sigma=.25,shifted_bound=1.,provenance="missing tail")
        no_evidence = certify_scattering(certificate.data,model,incomplete)
        failed_witness = MSTEP.certify_multi_step(embedding,no_evidence,times;
            source_amplitudes=amplitudes,tolerances=[.01,.01])
        @test failed_witness.status==:inconclusive
        @test size(failed_witness.centers)==(2,length(times))
        @test all(isnan,failed_witness.segment_radii)
        @test_throws UntrustedTimeError MSTEP.output_ball(failed_witness,0.)
    end
end

@testset "Reactive and nonreciprocal multi-source environments" begin
    rotation = [0. 0. 1.;1. 0. 0.;0. 1. 0.]
    model = multi_static(.25rotation;z0=[25.,50.,100.])
    r,amplitudes,sources = [35.,65.,120.],[.3,-.17],[3,1]
    times = collect(range(0.,2e-6;length=513))
    for c in ([1e-9,2e-9,3e-9],[0.,2e-9,0.])
        environment = MSTEP.multi_terminal_environment(model;source_ports=sources,
            output_ports=[3,1,2],resistances=r,capacitances=c)
        e = MSTEP.embed_multi_environment(model;environment...)
        expected = multi_nodal_values(model,r,c,sources,amplitudes,times)[[3,1,2],:]
        @test maximum(abs,multi_environment_values(e,amplitudes,times)-expected)<2e-14
        trace = MSTEP.certify_multi_step(e,multi_exact_certificate(model),times;
            source_amplitudes=amplitudes,tolerances=fill(.01,3),centers=expected)
        @test trace.status==:trusted
        @test MSTEP.verify_certificate(trace)
        for index in (1,9,length(times))
            @test multi_contains(expected[:,index],MSTEP.output_interval(trace,times[index]))
        end
    end
    # A dynamic rational core, independently evaluated in its original
    # matched-wave coordinates, not through an embedding.
    dynamic = RationalScattering([-2. 0.;0. -3.],Matrix{Float64}(I,2,2),
        [.2 .1;-.1 .3],[.05 .02;.03 -.04];z0=[25.,75.])
    t = collect(0.:.01:.2)
    v = [.2,-.15]
    forcing = v ./ (2sqrt.(dynamic.z0))
    truth = reduce(hcat,map(t) do time
        state = dynamic.A\((exp(dynamic.A*time)-I)*dynamic.B*forcing)
        sqrt.(dynamic.z0).*(forcing+dynamic.C*state+dynamic.D*forcing)
    end)
    e = MSTEP.embed_multi_environment(dynamic;
        MSTEP.multi_terminal_environment(dynamic;source_ports=[1,2])...)
    @test maximum(abs,multi_environment_values(e,v,t)-truth)<2e-14
    uniform = MSTEP.certify_multi_step(e,multi_exact_certificate(dynamic;uniform=true),t;
        source_amplitudes=v,tolerances=fill(.01,2),centers=truth,bound_method=:uniform)
    @test uniform.status==:trusted
    @test all(c -> c.bound_method==:uniform,uniform.components)
    @test MSTEP.verify_certificate(uniform)
    for time in (.013,.087,.199)
        state = dynamic.A\((exp(dynamic.A*time)-I)*dynamic.B*forcing)
        value = sqrt.(dynamic.z0).*(forcing+dynamic.C*state+dynamic.D*forcing)
        @test multi_contains(value,MSTEP.output_interval(uniform,time))
    end
    no_shifted = MSTEP.certify_multi_step(e,multi_exact_certificate(dynamic),t;
        source_amplitudes=v,tolerances=fill(.01,2),bound_method=:uniform)
    @test no_shifted.status==:inconclusive
end

@testset "Directed forcing combinations and cancellation before uncertainty" begin
    model = multi_static(fill(.2,1,1))
    common = (;A_le=zeros(0,0),B_b=zeros(0,1),B_u=zeros(0,2),
        C_a=zeros(1,0),D_b=zeros(1,1),L_y=zeros(1,0),J_y=zeros(1,2),
        K_a=fill(sqrt(50.),1,1),K_b=fill(sqrt(50.),1,1),
        source_units=["V","V"],output_units=["V"])
    e = MSTEP.embed_multi_environment(model;common...,D_u=fill(.125,1,2))
    trace = MSTEP.certify_multi_step(e,multi_exact_certificate(model),[0.,1.];
        source_amplitudes=[1.,-1.],tolerances=[0.])
    @test trace.status==:trusted
    @test trace.centers==zeros(1,2)
    @test trace.segment_radii==zeros(1,1)
    @test MSTEP.output_ball(trace,.5).radius==[0.]
    @test MSTEP.verify_certificate(trace)
    rational = MSTEP.embed_multi_environment(model;common...,D_u=reshape([1//3,1//5],1,2))
    projected = MSTEP._multi_projection(rational,[.1,-.3],1)
    expected = BigFloat(.1)/3-BigFloat(.3)/5
    @test BigFloat(inf(projected.Dau[1]))<=expected<=BigFloat(sup(projected.Dau[1]))
    @test_throws DimensionMismatch embed_environment(model;A_le=common.A_le,
        B_b=common.B_b,B_u=common.B_u,C_a=common.C_a,D_b=common.D_b,D_u=e.D_u,
        L_y=common.L_y,J_y=common.J_y,K_a=common.K_a,K_b=common.K_b)
end

if Base.find_package("CircuitDynamics") !== nothing
    @eval using CircuitDynamics
    @testset "One actual native multi-source CircuitDynamics solve" begin
        @test Base.get_extension(MSTEP,:PortEmbedCertificatesCircuitDynamicsExt)!==nothing
        models = [multi_static([.1 .3;.2 -.1];z0=[25.,75.]),
            multi_static(.25*[0. 0. 1.;1. 0. 0.;0. 1. 0.];z0=[25.,50.,100.])]
        times = collect(range(0.,2e-6;length=65))
        for model in models
            m = length(model.z0)
            sources,amplitudes,outputs = [m,1],[.3,-.17],reverse(collect(1:m))
            r = model.z0.*1.2
            for c in (zeros(m),[1e-9j for j in 1:m],
                    [j==m ? 2e-9 : 0. for j in 1:m])
                expected = multi_nodal_values(model,r,c,sources,amplitudes,times)[outputs,:]
                run = MSTEP.circuitdynamics_multi_step(model,times;source_voltages=amplitudes,
                    source_ports=sources,output_ports=outputs,resistances=r,capacitances=c)
                @test run.backend===:CircuitDynamics
                @test run.result isa CircuitDynamics.NonlinearTransientResult
                @test run.times==times
                @test run.result.time==times
                @test size(run.values)==(m,length(times))
                @test run.clock_offset==0.
                @test maximum(abs,run.values-expected)<3e-5
                @test all(j -> run.values[j,:]==CircuitDynamics.node_voltage(run.result,
                    "p$(outputs[j])"),eachindex(outputs))
                elements = run.result.circuit.netlist.elements
                @test count(e -> e.kind===:V,elements)==2
                @test count(e -> e.kind===:R,elements)==m
                @test count(e -> e.kind===:C,elements)==count(>(0),c)
                @test !any(e -> e.name in ["rload$s" for s in sources],elements)
                @test length(run.result.circuit.devices)==1
                @test only(run.result.circuit.devices).instance.name=="xfit"
                @test only(run.result.circuit.devices).instance.implementation isa CircuitDynamics.TerminalDevice
            end
        end
        model = first(models)
        certificate = multi_exact_certificate(model;uniform=true)
        certificate_times = collect(range(0.,2e-6;length=257))
        wrapped = MSTEP.certify_circuitdynamics_multi_step(certificate,certificate_times;
            source_voltages=[.2,-.1],source_ports=[1,2],tolerances=[.01,.02],
            capacitances=[1e-9,2e-9],solver_options=(;reltol=1e-7))
        @test wrapped.certificate.status==:trusted
        @test wrapped.certificate.centers==wrapped.simulation.values
        @test MSTEP.verify_certificate(wrapped.certificate)
        for index in (1,5,21,length(certificate_times))
            expected = multi_nodal_values(model,model.z0,[1e-9,2e-9],[1,2],
                [.2,-.1],certificate_times)[:,index]
            @test multi_contains(expected,MSTEP.output_interval(wrapped.certificate,certificate_times[index]))
        end
        dynamic = RationalScattering([-2. 0.;0. -3.],Matrix{Float64}(I,2,2),
            [.2 .1;-.1 .3],[.05 .02;.03 -.04];z0=[25.,75.])
        dynamic_times = collect(0.:.01:.2)
        dynamic_voltages = [.2,-.15]
        incident = dynamic_voltages ./ (2sqrt.(dynamic.z0))
        dynamic_truth = reduce(hcat,map(dynamic_times) do time
            state = dynamic.A\((exp(dynamic.A*time)-I)*dynamic.B*incident)
            sqrt.(dynamic.z0).*(incident+dynamic.C*state+dynamic.D*incident)
        end)
        dynamic_run = MSTEP.certify_circuitdynamics_multi_step(
            multi_exact_certificate(dynamic;uniform=true),dynamic_times;
            source_voltages=dynamic_voltages,tolerances=[.001,.002])
        @test dynamic_run.simulation.result isa CircuitDynamics.NonlinearTransientResult
        @test maximum(abs,dynamic_run.simulation.values-dynamic_truth)<1e-6
        @test dynamic_run.certificate.status==:trusted
        @test MSTEP.verify_certificate(dynamic_run.certificate)
        @test multi_contains(dynamic_truth[:,1],MSTEP.output_interval(dynamic_run.certificate,0.))
        @test multi_contains(dynamic_truth[:,end],MSTEP.output_interval(dynamic_run.certificate,last(dynamic_times)))
        for keywords in ((;delays=[0.,1e-9]),(;breakpoints=[1e-7]),
                         (;solver_options=(;initial=nothing)),(;solver_options=(;waveforms=Dict())),
                         (;solver_options=(;breakpoints=[])),(;source_ports=[1,1]),
                         (;source_voltages=[Inf,-.1]),(;allow_unstable_block=1))
            options = merge((;source_voltages=[.2,-.1]),keywords)
            @test_throws ArgumentError MSTEP.circuitdynamics_multi_step(model,times;options...)
        end
        @test_throws MethodError MSTEP.circuitdynamics_multi_step(model,times;
            source_voltages=[.2,-.1],solver_options=(;nonexistent_solver_option=true))
        changed = deepcopy(certificate)
        changed.model.z0[1]=51.
        @test_throws VerificationError MSTEP.certify_circuitdynamics_multi_step(changed,times;
            source_voltages=[.2,-.1],tolerances=[.01,.01])
    end
end
