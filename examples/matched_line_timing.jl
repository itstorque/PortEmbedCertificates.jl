include("standard_certification.jl")

function _timing_line_assembly(assembly;delay=.125)
    elements=map(assembly.base.elements) do element
        element.name=="rsource" ?
            NetlistElement(element.name,:R,element.positive,"launch";value=1.) : element
    end
    push!(elements,NetlistElement("tarrival",:T,"launch","0";
        control_positive="input",control_negative="0",value=1.,delay))
    ModelAssembly(ModelRegistry(),Netlist(elements);instances=assembly.instances)
end

"""
    run_matched_line_timing(; output, samples=4001)

Certify a measured S block with a nonlinear capacitive load behind an exactly
matched ideal drive line of constant unknown delay. Retain the verified
boundary transformation and compare ordinary original-line native solves at
delay/parameter endpoints against the resulting downstream enclosure.
This is not a theorem for uncertain reflective delay feedback.
"""
function run_matched_line_timing(;output=joinpath(@__DIR__,"..","docs","src","assets",
        "standard"),samples=4001)
    mkpath(output)
    scattering=nonlinear_measured_rlc(;samples)
    fixture=first(standard_circuit_fixtures(scattering))
    original=_timing_line_assembly(fixture.family.assembly)
    family=CircuitModelFamily(original;parameter_bounds=fixture.family.parameter_bounds)
    reduction=matched_drive_reduction(family;line="tarrival",source="vdrive",
        waveform=fixture.sources["vdrive"],delay_bounds=(.0625,.1875))
    seconds=@elapsed certified=certify_matched_drive(reduction,fixture.times;
        blocks=fixture.blocks,outputs=fixture.outputs,
        hardware_regime=STANDARD_CIRCUIT_HARDWARE_REGIME,
        provenance="synthetic exact matched-line constant-delay family",
        builder_options=(;allow_unstable_blocks=true),solver_options=fixture.solver_options,
        max_subdivisions=8)
    certificate=certified.certificate
    certificate.status===:trusted ||
        error("matched line not certified: "*certificate.reason)
    replay_seconds=@elapsed replay=verify_certificate(certificate)
    replay || error("matched-line physical certificate failed replay")
    references=Any[]
    for delay in (.0625,.125,.1875),upper in (false,true)
        assembly=_standard_parameter_corner(
            _timing_line_assembly(fixture.reference_builder();delay),
            fixture.family.parameter_bounds,upper)
        push!(references,_standard_reference(fixture;assembly))
    end
    _standard_trace_file(joinpath(output,"matched_line_timing.dat"),fixture,
        certificate,references)
    crossing=certify_crossing(certificate;output=1,level=.3).certificate.feature
    peak=certify_peak(certificate;output=1,reference=.5).certificate.feature
    inner=certificate.certificate
    timing=crossing.time_interval
    row=(;scenario="matched_line_timing",status=certificate.status,total_seconds=seconds,
        replay_seconds,cells=length(inner.tube.cells),delay_lower=.0625,delay_upper=.1875,
        crossing_status=crossing.status,crossing_lower=timing===nothing ? "" : Float64(first(timing)),
        crossing_upper=timing===nothing ? "" : Float64(last(timing)),
        crossing_unique=crossing.uniqueness,peak_lower=inf(peak.peak),peak_upper=sup(peak.peak),
        overshoot_lower=inf(peak.overshoot),overshoot_upper=sup(peak.overshoot),reference=.5,
        output_error=inner.error_bounds[1],residual_bound=inner.residual.bound,
        residual_required=inner.residual.required,
        scope="strictly matched independent drive line, not arbitrary delay feedback")
    _standard_csv(joinpath(output,"matched_line_timing.csv"),[row])
    println(row)
    (;reduction,certified,crossing,peak,row)
end

if abspath(PROGRAM_FILE)==@__FILE__
    length(ARGS) in (0,2) || throw(ArgumentError("usage: matched_line_timing.jl [--out path]"))
    isempty(ARGS) || first(ARGS)=="--out" || throw(ArgumentError("expected --out"))
    run_matched_line_timing(;output=isempty(ARGS) ?
        joinpath(@__DIR__,"..","docs","src","assets","standard") : ARGS[2])
end
