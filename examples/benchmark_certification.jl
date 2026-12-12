using SHA
include("standard_certification.jl")

function benchmark_certification(output; repetitions=3,
        cases=("normalized_rcsj_phase", "two_block_feedback", "quintic_ringing"),
        time_scale=1., impedance_scale=1.)
    repetitions > 0 || throw(ArgumentError("repetitions must be positive"))
    measured = nonlinear_measured_rlc(; samples=4001, time_scale, impedance_scale)
    fixtures = standard_circuit_fixtures(measured; time_scale, impedance_scale)
    requested = Set(cases)
    issubset(requested, Set(f.name for f in fixtures)) ||
        throw(ArgumentError("unknown benchmark scenario"))
    rows = NamedTuple[]
    for fixture in filter(f -> f.name in requested, fixtures)
        network = circuitdynamics_ir_network(fixture.family;
            blocks=fixture.blocks, outputs=fixture.outputs,
            hardware_regime=STANDARD_CIRCUIT_HARDWARE_REGIME,
            provenance="certificate bookkeeping performance benchmark",
            allow_unstable_blocks=true)
        retained = () -> circuitdynamics_ir_transient(network, fixture.times;
            sources=[fixture.sources[name] for name in network.source_names],
            solver_options=fixture.solver_options)
        simulation = retained()
        proof = () -> certify_ir_reconstruction(network, simulation.reconstruction;
            sources=fixture.sources, subdivisions=1, max_subdivisions=16)
        certificate = proof()
        certificate.status === :trusted || error(certificate.reason)
        query_times = fixture.times[unique(round.(Int,
            range(1, length(fixture.times); length=17)))]
        queries = waveform_bounds(certificate, query_times)
        signature = PortEmbedCertificates._tube_digest((
            certificate.snapshot, certificate.tube.snapshot,
            certificate.error_bounds, certificate.residual,
            certificate.attempts, queries))
        stages = (
            retained=retained,
            proof=proof,
            replay=() -> (verify_certificate(certificate) ||
                error("certificate replay failed")),
            batch_query=() -> waveform_bounds(certificate, query_times))
        for (stage, operation) in pairs(stages)
            operation()
            samples = [@timed(operation()) for _ in 1:repetitions]
            row = (; scenario=fixture.name, time_scale, impedance_scale, stage,
                repetitions, seconds=_standard_median([s.time for s in samples]),
                bytes=_standard_median([s.bytes for s in samples]),
                gc_seconds=_standard_median([s.gctime for s in samples]),
                states=size(network.channels.A, 1),
                cells=length(certificate.tube.cells), signature,
                error_bounds=join(certificate.error_bounds, ";"))
            push!(rows, row)
            println(row)
            flush(stdout)
        end
        fresh = proof()
        fresh.snapshot == certificate.snapshot ||
            error("proof is not deterministic")
    end
    _standard_csv(output, rows)
    rows
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) >= 1 ||
        error("usage: benchmark_certification.jl OUTPUT.csv [TIME_SCALE IMPEDANCE_SCALE [CASES...]]")
    time_scale = length(ARGS) >= 2 ? parse(Float64, ARGS[2]) : 1.
    impedance_scale = length(ARGS) >= 3 ? parse(Float64, ARGS[3]) : 1.
    cases = length(ARGS) >= 4 ? Tuple(ARGS[4:end]) :
        ("normalized_rcsj_phase", "two_block_feedback", "quintic_ringing")
    benchmark_certification(ARGS[1]; time_scale, impedance_scale, cases)
end
