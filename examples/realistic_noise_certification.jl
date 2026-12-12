include("standard_certification.jl")

function _noise_transport_rows(c)
    m=c.tube.field.network.channels
    all(PortEmbedCertificates._iv_exact_zero,m.Dyn) &&
        all(PortEmbedCertificates._iv_exact_zero,m.Dyu) &&
        all(PortEmbedCertificates._iv_exact_zero,m.Dyw) ||
        error("transport comparison requires a linear state-only observation")
    rows=NamedTuple[]
    metadata=NamedTuple[]
    subdivisions=length(c.tube.cells)÷(length(c.reconstruction.times)-1)
    for mode in (:history,:step)
        tube=validate_reachable_trace(c.reconstruction,c.tube.field;
            transport=mode,nonnegative=:off,subdivisions)
        verify_certificate(tube) || error("transport ablation replay failed")
        for cell in tube.cells
            projected=only(m.Cy*collect(cell.error_end))
            push!(rows,(;transport=mode,time=Float64(cell.segment[2]),
                width=sup(projected)-inf(projected)))
        end
        push!(metadata,(;transport=mode,status=tube.status,reason=tube.reason,
            valid_until=Float64(tube.valid_until_exact),
            scope="conditional tubes at the same fixed residual W; only transport changes"))
    end
    rows,metadata
end

"""
SI controlled-bridge accuracy study using generated noisy Touchstone fixtures.
The physical calibration family, not the file extension or its samples, supplies
the intersample/tail evidence. All nonlinear circuit components are unchanged
between noise levels and explicitly requested horizons.
"""
function run_realistic_noise_certification(;output,samples=8001)
    mkpath(output)
    snapshot=_standard_versions(joinpath(output,"noise_source_manifest.csv"))
    _standard_csv(joinpath(output,"noise_run_status.csv"),[(;status="running")])
    results=NamedTuple[]
    budgets=NamedTuple[]
    requested_checks=NamedTuple[]
    for noise in (1e-3,1e-4,1e-8)
        stem=noise==1e-3 ? "1e-3" : noise==1e-4 ? "1e-4" : "1e-8"
        scattering=nonlinear_measured_rlc(;samples,noise,time_scale=1e-9,
            impedance_scale=50.,bandwidth_factor=2.,noise_radius_factor=1.1,
            touchstone_path=joinpath(output,"synthetic_calibration_$stem.s2p"))
        base=only(filter(f->f.name=="controlled_bridge",
            standard_circuit_fixtures(scattering;time_scale=1e-9,impedance_scale=50.)))
        network=circuitdynamics_ir_network(base.family;blocks=base.blocks,
            outputs=[first(base.outputs)],hardware_regime=STANDARD_CIRCUIT_HARDWARE_REGIME,
            provenance="2 GHz / 50 ohm generated Touchstone nonlinear bridge",
            allow_unstable_blocks=true)
        horizons=noise==1e-3 ? (2e-9,3e-9,6e-9) : (2e-9,)
        for horizon in horizons
            fixture=merge(base,(;times=collect(range(0.,horizon;length=97)),
                outputs=[first(base.outputs)]))
            elapsed=@elapsed simulation=certify_ir_transient(network,fixture.times;
                sources=fixture.sources,solver_options=fixture.solver_options,
                max_subdivisions=8)
            c=simulation.certificate
            c.status===:trusted || error("realistic-noise enclosure failed: $(c.reason)")
            verify_certificate(c) || error("realistic-noise physical replay failed")
            reference=_standard_reference(fixture)
            path=joinpath(output,"noise_$(stem)_$(round(Int,horizon/1e-9))ns.dat")
            bounds=_standard_trace_file(path,fixture,c,[reference])
            nominal_peak=maximum(b.nominal[1] for b in bounds)
            discrepancy=maximum(abs(bounds[j].nominal[1]-reference.values[1,j])
                for j in eachindex(bounds))
            crossing=certify_crossing(c;output=1,level=.15,direction=:rising)
            verify_certificate(crossing) || error("realistic-noise crossing replay failed")
            bracket=crossing.feature.time_interval
            push!(results,(;noise,measurement_radius=1.1noise,bandwidth_hz=2e9,
                samples,horizon,status=c.status,error_volts=only(c.error_bounds),
                nominal_peak,full_scale_volts=1.,reference_discrepancy=discrepancy,
                crossing_status=crossing.status,
                crossing_lower=bracket===nothing ? "" : Float64(first(bracket)),
                crossing_upper=bracket===nothing ? "" : Float64(last(bracket)),
                crossing_unique=crossing.feature.uniqueness,eta=scattering.eta,
                gamma21=scattering.gamma21,residual_bound=c.residual.bound,
                residual_required=c.residual.required,
                first_invocation_seconds=elapsed,certificate_snapshot=c.snapshot))
            if noise==1e-3
                for budget in (1e-5,.005,.01,.025,.05,.125)
                    push!(budgets,(;noise,horizon,budget,
                        proved=only(c.error_bounds)<=budget,
                        rule="comparison with the proved uniform bound, not observed error"))
                end
                for requested in (horizon==2e-9 ? (1e-5,.025) : (.125,))
                    checked=certify_ir_reconstruction(network,c.reconstruction;
                        sources=c.sources,tolerances=[requested],max_subdivisions=1)
                    trusted=checked.status===:trusted
                    if trusted
                        verify_certificate(checked) || error("budgeted physical replay failed")
                    else
                        checked.reason=="requested output accuracy is not certified" ||
                            error("unexpected budget refusal: $(checked.reason)")
                        try
                            output_interval(checked,0.)
                            error("unmet accuracy budget authorized an output query")
                        catch exception
                            exception isa PortEmbedCertificates.UntrustedTimeError || rethrow()
                        end
                    end
                    push!(requested_checks,(;noise,horizon,requested,status=checked.status,
                        error_volts=only(checked.error_bounds),replay_passed=trusted,
                        query_refused=!trusted,certificate_snapshot=checked.snapshot))
                    println(last(requested_checks))
                end
                if horizon==6e-9
                    transport,metadata=_noise_transport_rows(c)
                    _standard_csv(joinpath(output,"transport_ablation.csv"),transport)
                    _standard_csv(joinpath(output,"transport_scope.csv"),metadata)
                end
            end
            _standard_csv(joinpath(output,"noise_accuracy.csv"),results)
            isempty(budgets) || _standard_csv(joinpath(output,"noise_budgets.csv"),budgets)
            isempty(requested_checks) ||
                _standard_csv(joinpath(output,"requested_accuracy_checks.csv"),requested_checks)
            println(last(results))
            flush(stdout)
        end
    end
    snapshot==_standard_versions() || error("source changed during the noise study")
    _standard_csv(joinpath(output,"noise_run_status.csv"),[(;status="complete",
        provenance="generated synthetic calibration, not experimental VNA acquisition",
        source_manifest_sha256=bytes2hex(sha256(read(joinpath(output,"noise_source_manifest.csv")))))])
    results
end

if abspath(PROGRAM_FILE)==@__FILE__
    length(ARGS)==2 && ARGS[1]=="--out" ||
        throw(ArgumentError("usage: realistic_noise_certification.jl --out DIRECTORY"))
    run_realistic_noise_certification(;output=ARGS[2])
end
