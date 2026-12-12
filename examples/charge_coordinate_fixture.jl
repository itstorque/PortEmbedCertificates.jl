using CircuitDynamics
using PortEmbedCertificates

isdefined(@__MODULE__,:_standard_fixture) ||
    include("standard_fixture_core.jl")

"""
    charge_coordinate_fixture(scattering; time_scale=1., impedance_scale=1.)

A synthetic charge-controlled nonlinear capacitor, expressed once as native
generic constitutive IR. The voltage-like internal coordinate `x=charge/C0`
satisfies `V=x+beta*x^3`, while physical terminal charge is `C0*x`. Thus the
provided storage graph is affine even though the differential capacitance is
`C0/(1+3beta*x^2)`. This is a declared coordinate choice and algebraic device
law, not automatic inversion of arbitrary nonlinear charge storage, a special
per-law verifier equation, or calibration of a real varactor.

`C0=.5*time_scale/impedance_scale` is fixed. The static voltage-constraint
coefficient has the declared family `beta ∈ [.5,.5625]`, nominal `.5`.
The internal coordinate uses ordinary voltage metadata; it is not coulombs.
A physical series resistor `Rlead=impedance_scale` separates the capacitor from
the measured block, avoiding direct capacitive loading of its limiting
reflection. It is part of the circuit, not a certifier-added parasitic.
The demonstration explicitly requests the finite `[0,3*time_scale]` transient
window. It makes no claim that an accepted short tube certifies later times.

The supplied certificate must describe the independently known synthetic
series-RL/shunt-C truth `R=Z`, `L=Z*t0`, `C=t0/Z`, `z0=Z`, with frequency
scale `1/t0`. The primitive-RLC `reference_builder` retains exactly the same
nonlinear IR device and is diagnostic only. No reference equivalence for
arbitrary unknown S hardware is asserted. `peak_reference=.8` is merely the
declared peak-report reference, not an asserted steady-state voltage.
"""
function charge_coordinate_fixture(scattering;time_scale=1.,impedance_scale=1.)
    t0,Z=Float64(time_scale),Float64(impedance_scale)
    all(x->isfinite(x) && x>0,(t0,Z,Z*t0,t0/Z)) ||
        throw(ArgumentError("time, impedance and derived RLC scales must be positive finite values"))
    capacitor=constitutive_device("charge_controlled_capacitor",("p","n"),
        (y,p)->begin
            voltage,charge=y[1]-y[2],y[3]
            q=p.C0*charge
            ((q,-q,zero(charge)),
                (zero(voltage),zero(voltage),voltage-charge-p.beta*charge^3))
        end;states=("charge",),parameters=(;C0=.5t0/Z,beta=.5))
    _standard_fixture("charge_coordinate_capacitor","""
        Vdrive source 0 DC 0
        Rsource source input $(.25Z)
        Rlead blockout cap $Z
        Rload cap 0 $(4Z)
        """,[device_instance(capacitor,"xcap";terminals=["cap","0"],
            reservoir="synthetic-charge-coordinate-capacitor")],
        (("xmeasured","input","blockout"),),scattering,
        [CircuitVoltage("cap"),
            CircuitState("xcap","charge";label="charge/C0 coordinate (V)"),
            CircuitCurrent("rlead")],
        Dict("vdrive"=>ScalarWaveform([0.,.25t0,6t0],[0.,1.25,1.25])),t0,Z;
        parameter_bounds=(;xcap=(;beta=(.5,.5625))),
        horizon=3.,
        crossing=(;output=1,level=.4,direction=:rising),peak_reference=.8,
        description="Explicit [0,3*t0] transient window for a synthetic charge-controlled nonlinear capacitor: q=C0*x and V=x+beta*x^3, affine known storage in normalized charge coordinates, uncertain static beta, and a declared physical series lead resistor. No arbitrary inverse-charge law or real-varactor calibration claim.",
        tags=(:charge_controlled,:nonlinear_capacitance,:DAE,:synthetic))
end
