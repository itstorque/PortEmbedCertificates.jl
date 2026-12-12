"""
Exact boundary reduction of one lossless drive line with a matched independent
Thevenin source. Delay bounds belong to the declared circuit family. Only
downstream observations are equivalent; this is not an uncertain-delay theorem
for an arbitrary reflective feedback loop.
"""
struct MatchedDriveReduction{A,R,S,D}
    original::A
    reduced::R
    source::S
    delayed_source::D
    source_name::String
    line_name::String
    resistance_name::String
    delay_bounds::Tuple{Float64,Float64}
    forbidden_nodes::Tuple{String,String}
    snapshot::String
end

"""
    matched_drive_reduction(circuit; line, source, waveform=nothing,
        delay_bounds=nothing)

Verify a positive-real matched source/line boundary and move the line's constant
delay interval into an owned source family. Unmatched sources, extra upstream
connections and upstream observables are explicitly unsupported.
"""
function matched_drive_reduction end
function _require_matched_drive end
function _require_matched_binding end

function _matched_payload(r)
    (r.original,r.reduced,r.source,r.delayed_source,r.source_name,r.line_name,
        r.resistance_name,r.delay_bounds,r.forbidden_nodes)
end

"""A physical waveform or feature certificate retaining its exact drive reduction."""
struct CertifiedMatchedDrive{R,C}
    status::Symbol
    reason::String
    reduction::R
    certificate::C
    snapshot::String
end

_matched_waveform(c::CertifiedIRWaveform)=c
_matched_waveform(c::IRFeatureCertificate)=c.waveform

function _matched_result(reduction,certificate)
    args=(certificate.status,certificate.reason,reduction,certificate)
    CertifiedMatchedDrive(args...,_tube_digest((
        certificate.status,certificate.reason,reduction.snapshot,certificate.snapshot)))
end

function _require_matched_result(c::CertifiedMatchedDrive)
    _require_matched_drive(c.reduction)
    waveform=_matched_waveform(c.certificate)
    _require_matched_binding(c.reduction,waveform.network,waveform.sources)
    _tube_digest((c.status,c.reason,c.reduction.snapshot,c.certificate.snapshot))==c.snapshot ||
        throw(VerificationError("matched-drive certificate metadata changed"))
    nothing
end

"""
    certify_matched_drive(reduction, times; blocks, outputs, waveforms=Dict(), ...)

Certify the exactly equivalent downstream native circuit, retaining the line
reduction proof. The selected source is supplied by the reduction; additional
ordinary source definitions may be passed by name.
"""
function certify_matched_drive(reduction::MatchedDriveReduction,times;
        blocks,outputs,waveforms=Dict{String,Any}(),kwargs...)
    _require_matched_drive(reduction)
    sources=Dict{String,Any}(_network_token(String(k),"source")=>v for (k,v) in waveforms)
    haskey(sources,reduction.source_name) &&
        throw(ArgumentError("the matched drive's source is already fixed by its retained reduction"))
    sources[reduction.source_name]=reduction.delayed_source
    run=certify_ir_transient(reduction.reduced,times;blocks,outputs,waveforms=sources,kwargs...)
    _require_matched_binding(reduction,run.network,run.certificate.sources)
    (;network=run.network,simulation=run.simulation,
        certificate=_matched_result(reduction,run.certificate))
end

function output_interval(c::CertifiedMatchedDrive,query)
    _require_matched_result(c)
    output_interval(_matched_waveform(c.certificate),query)
end
function output_ball(c::CertifiedMatchedDrive,time::Real)
    _require_matched_result(c)
    output_ball(_matched_waveform(c.certificate),time)
end
function waveform_bounds(c::CertifiedMatchedDrive,time::Real)
    _require_matched_result(c)
    waveform_bounds(_matched_waveform(c.certificate),time)
end
function waveform_bounds(c::CertifiedMatchedDrive,times::AbstractVector{<:Real})
    _require_matched_result(c)
    result=waveform_bounds(_matched_waveform(c.certificate),times)
    _require_matched_result(c)
    result
end
function certify_crossing(c::CertifiedMatchedDrive;kwargs...)
    _require_matched_result(c)
    _matched_result(c.reduction,certify_crossing(_matched_waveform(c.certificate);kwargs...))
end
function certify_peak(c::CertifiedMatchedDrive;kwargs...)
    _require_matched_result(c)
    _matched_result(c.reduction,certify_peak(_matched_waveform(c.certificate);kwargs...))
end
function verify_certificate(c::CertifiedMatchedDrive)
    try
        _require_matched_result(c)
        verify_certificate(c.certificate)
    catch error
        error isa Union{VerificationError,UntrustedTimeError,ArgumentError,DimensionMismatch,
            BoundsError,DomainError} || rethrow()
        false
    end
end
