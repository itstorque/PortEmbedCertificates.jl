PortEmbedCertificates.waveform_enclosure(source::CircuitDynamics.UncertainPWL,time) =
    PortEmbedCertificates._pwl_family_range(CircuitDynamics.uncertain_pwl_data(source),time)
PortEmbedCertificates.waveform_nominal(source::CircuitDynamics.UncertainPWL,time) =
    source(time)
function PortEmbedCertificates._waveform_exact_nominal(
        source::CircuitDynamics.UncertainPWL,time)
    p=PortEmbedCertificates
    data=CircuitDynamics.uncertain_pwl_data(source)
    p._pwl_exact_nominal(data.times,(data.prehistory,Base.tail(data.values)...),
        data.values,data.prehistory,
        Rational{BigInt}(time)-Rational{BigInt}(data.nominal_delay))
end
PortEmbedCertificates._waveform_assurance(::CircuitDynamics.UncertainPWL) = :audited
PortEmbedCertificates._waveform_zero_history(source::CircuitDynamics.UncertainPWL) =
    iszero(source.prehistory)
PortEmbedCertificates._waveform_continuous(source::CircuitDynamics.UncertainPWL) =
    source.prehistory==first(source.values) ||
        (iszero(first(source.times)) && source.delay==(0.,0.))
function PortEmbedCertificates.waveform_nominal_enclosure(
        source::CircuitDynamics.UncertainPWL,time)
    point=PortEmbedCertificates._waveform_exact_point_enclosure(source,time)
    point===nothing || return point
    data=CircuitDynamics.uncertain_pwl_data(source)
    nominal=merge(data,(;delay=(data.nominal_delay,data.nominal_delay)))
    PortEmbedCertificates._pwl_family_range(nominal,time)
end
function PortEmbedCertificates._waveform_nominal_slope_enclosure(
        source::CircuitDynamics.UncertainPWL,time)
    p=PortEmbedCertificates
    data=CircuitDynamics.uncertain_pwl_data(source)
    p._pwl_data_slope_enclosure(data,
        p._nl_guaranteed_real(time,"nominal source slope clock")-p.interval(data.nominal_delay))
end
function PortEmbedCertificates._waveform_difference(
        source::CircuitDynamics.UncertainPWL,time)
    p=PortEmbedCertificates
    data=CircuitDynamics.uncertain_pwl_data(source)
    data.delay==(data.nominal_delay,data.nominal_delay) && return p.interval(0.)
    direct=p.waveform_enclosure(source,time)-p.waveform_nominal_enclosure(source,time)
    clock=p._nl_guaranteed_real(time,"source difference clock")-p.interval(data.delay...)
    slope=p._pwl_data_slope_enclosure(data,clock)
    slope===nothing && return direct
    shift=p.interval(data.nominal_delay)-p.interval(data.delay...)
    mvt=shift*slope
    lower,upper=max(p.inf(direct),p.inf(mvt)),min(p.sup(direct),p.sup(mvt))
    lower<=upper || throw(p.VerificationError("independent source difference bounds disagree"))
    p.interval(lower,upper)
end
function PortEmbedCertificates.waveform_breakpoints(source::CircuitDynamics.UncertainPWL)
    data=CircuitDynamics.uncertain_pwl_data(source)
    Tuple(sort!(unique!([t+d for t in data.times
        for d in (data.delay[1],data.nominal_delay,data.delay[2])])))
end

PortEmbedCertificates._ir_infer_source(source::CircuitDynamics.UncertainPWL,horizon) =
    source

function PortEmbedCertificates._ir_infer_source(source::CircuitDynamics.PWLSource,horizon)
    p=PortEmbedCertificates
    source.repeat &&
        throw(p.VerificationError("automatic repeating native PWL certification is unsupported; supply owned waveform evidence"))
    iszero(first(source.values)) ||
        throw(p.VerificationError("native PWL has nonzero held prehistory; supply explicit owned waveform evidence and a zero-history policy"))
    times,values=copy(source.times),copy(source.values)
    if first(times)>0
        pushfirst!(times,0.)
        pushfirst!(values,first(values))
    end
    p.ScalarWaveform(times,values)
end

function PortEmbedCertificates._ir_infer_source(source::CircuitDynamics.PulseSource,horizon)
    PortEmbedCertificates._native_pulse_evidence((source.low,source.high,
        source.delay,source.rise,source.fall,source.width,source.period),horizon)
end
