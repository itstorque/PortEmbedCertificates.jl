using CircuitDynamics
using PortEmbedCertificates

const STANDARD_CIRCUIT_HARDWARE_REGIME = (
    lti_power="synthetic exactly linear series-RL/shunt-C blocks; no measured compression evidence",
    bias="zero initial storage and zero source prehistory; fixed synthetic RLC coefficients",
    temperature="fixed coefficients of each measured block; the hotspot state belongs only to its external load",
)

function _standard_fixture(name, netlist, instances, block_ports, scattering,
        outputs, sources, t0, Z; parameter_bounds=(;), crossing=nothing,
        peak_reference, description, tags, horizon=6.)
    isfinite(horizon) && horizon>0 ||
        throw(ArgumentError("fixture horizon must be positive and finite"))
    assembly = ModelAssembly(ModelRegistry(), parse_netlist(netlist); instances)
    family = isempty(parameter_bounds) ? assembly :
        CircuitModelFamily(assembly; parameter_bounds)
    blocks = [ScatteringBlockBinding(block_name, scattering;
        ports=[(input, "0"), (output, "0")])
        for (block_name, input, output) in block_ports]
    truth = join(("""
        Rtruth$j $input truth_mid$j $Z
        Ltruth$j truth_mid$j $output $(Z*t0)
        Ctruth$j $output 0 $(t0/Z)
        """ for (j, (_, input, output)) in enumerate(block_ports)), "\n")
    reference_builder = () -> ModelAssembly(ModelRegistry(),
        parse_netlist(netlist * "\n" * truth); instances)
    (; name=String(name), family, blocks, outputs,
        sources=Dict{String,Any}(sources),
        times=collect(range(0., horizon*t0; length=97)),
        solver_options=(; method=:trapezoidal, reltol=1e-7, vntol=1e-10,
            trtol=1, energy=false, force_output_steps=true),
        crossing, peak_reference=Float64(peak_reference), description=String(description),
        tags=Tuple(tags), reference_builder, reference_sources=Dict{String,Any}(sources))
end
