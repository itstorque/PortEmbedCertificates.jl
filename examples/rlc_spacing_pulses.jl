module RLCSpacingPulses

using Printf
include("rlc_bandwidth_pulses.jl")

function main()
    case = RLCBandwidthPulses.experiment(comparison=:spacing)
    path = RLCBandwidthPulses.write_plot(
        joinpath(@__DIR__,"..","docs","assets","rlc-spacing-pulses.svg"),case)
    for row in case.rows
        @printf("DC-40 GHz, spacing %.0f MHz, %d samples: fit RMS %.6g, gamma2 %.8g, gamma21 %.8g\n",
            row.spacing/1e6,length(row.data.frequency_hz),row.fit.rms_error,
            row.certificate.gamma2,row.certificate.gamma21)
        @printf("  step %s, max radius %.6f mV; pulse %s, max radius %.6f mV\n",
            string(row.step.status),1e3maximum(row.step.segment_radii),
            string(row.pulse.status),1e3maximum(row.pulse.segment_radii))
        @printf("  observed step / pulse errors: %.6f / %.6f microvolts (diagnostics, not certificates)\n",
            1e6row.step_error,1e6row.pulse_error)
    end
    println("Every row uses the same priors, source, model order, measurement tube and 50 mV budget.")
    println("Pulse source: five 0.2 V pulses, 20 ns period, 2 ns ON, horizon 100 ns.")
    println("Plot: ",abspath(path))
    case
end

abspath(PROGRAM_FILE) == abspath(@__FILE__) && main()

end
