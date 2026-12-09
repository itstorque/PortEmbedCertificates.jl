module RLCMeasurements

using CircuitDynamics, PortEmbedCertificates, IntervalArithmetic, Random

export measured_rlc, fitted_model, family_assumptions, exact_output

const PEC = PortEmbedCertificates

function measured_rlc(;noise=1e-4,radius=2e-4,points=2001,fmax=40e9,seed=71)
    parameters = (;R=5.004,L=2.001e-9,C=0.5002e-12)
    frequencies = collect(range(0.0,fmax;length=points))
    network = sample_rlc_scattering(frequencies;parameters...)
    values = copy(network.s)
    rng = MersenneTwister(seed)
    for j in eachindex(frequencies)
        values[:,:,j] .+= noise.*(rand(rng,ComplexF64,2,2).-complex(0.5,0.5))
    end
    ScatteringData(frequencies,values;radius,z0=50.0),parameters,network
end

function fitted_model(data)
    frequency = Frequency(data.frequency_hz)
    network = Network(frequency,data.s;z0=50.0)
    fitted = vector_fit(network;poles=2,parameter=:s,passivity=false)
    rational_scattering(fitted),fitted
end

function family_assumptions(model)
    rlc_family_assumptions(model;
        R=(4.98,5.02),L=(1.998e-9,2.002e-9),C=(0.4995e-12,0.5005e-12),
        sigma=1e10,provenance="positive series-RL/shunt-C component box, independent of realized noise")
end

function exact_output(embedding,voltage,time)
    n = size(embedding.A,1)
    flow = [embedding.A embedding.Bu;zeros(Interval{Float64},1,n+1)]
    state = (PEC.verified_exp(flow,time)*[zeros(Interval{Float64},n);interval(voltage)])[1:n]
    (embedding.Ly*state)[1]+embedding.Jy[1,1]*interval(voltage)
end

end
