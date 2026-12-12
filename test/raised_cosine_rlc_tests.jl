using Test, PortEmbedCertificates
include(joinpath(@__DIR__,"..","examples","raised_cosine_rlc.jl"))

@testset "Multi-resonant physical and fitted RLC raised-cosine pulse" begin
    case = RaisedCosineRLC.main()
    trace = case.trace
    @test trace.status==:trusted
    @test trace.valid_until==12.
    @test trace.tolerance==.003
    @test maximum(trace.segment_radii)<.003
    @test length(case.modal_frequencies)==6
    @test length(case.peaks)>=3
    @test maximum(real,case.eigenvalues)<0
    @test length(trace.times)==3073
    @test length(case.reference_times)==6145
    @test length(case.source.knots)==65
    @test PortEmbedCertificates.source_value(case.source,0.)==0.
    @test PortEmbedCertificates.source_value(case.source,1.)==.2
    @test PortEmbedCertificates.source_value(case.source,2.)==0.
    @test PortEmbedCertificates.source_value(case.source,3.)==0.
    @test trace.left_centers==trace.right_centers
    @test .0299<last(trace.source_energy)<.0301
    @test maximum(abs,case.error_values)<1e-4
    @test maximum(abs,case.error_values)>100case.solver_error
    @test case.refined_solver_error<case.solver_error/2
    @test sort(collect(keys(case.measured)))==[1,3,5]
    @test all(m->m.certificate.status==:bounded,values(case.measured))
    @test all(m->length(m.data.frequency_hz)==4097,values(case.measured))
    @test all(m->all(r->isapprox(r,.00042),m.data.radius),values(case.measured))

    tight = certify_waveform(trace.embedding,trace.scattering,case.source,trace.times;
        left_centers=trace.left_centers,right_centers=trace.right_centers,
        tolerance=.0005,center_provenance=trace.center_provenance,
        right_reconstructed=trace.right_reconstructed)
    @test tight.status==:partial
    @test 0<tight.valid_until<12
    @test verify_certificate(tight)
    @test_throws UntrustedTimeError output_ball(tight,12.)
    @test isfile(joinpath(@__DIR__,"..","docs","src","assets","raised-cosine-rlc.svg"))
end
