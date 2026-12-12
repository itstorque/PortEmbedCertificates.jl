using CircuitDynamics
using PortEmbedCertificates

isdefined(@__MODULE__,:_standard_fixture) || include("standard_fixture_core.jl")

include("charge_coordinate_fixture.jl")

"""
    standard_circuit_fixtures(scattering; time_scale=1.0, impedance_scale=1.0)

Eight small native CircuitDynamics scenarios with smooth, closed constitutive IR,
declared constant storage, and explicit observables. `scattering` must describe
the **synthetic, independently known** series-RL/shunt-C block with
`R=Z`, `L=Z*t0`, `C=t0/Z`, `z0=Z`, where `t0=time_scale` and
`Z=impedance_scale`. Its frequency grid must scale as `1/t0`. This function does
not infer that topology, component values, or hardware validity from S data.

Each zero-argument `reference_builder` replaces every S binding by that known
primitive RLC truth, retaining the same original nonlinear IR devices. These
ordinary native reference solves are diagnostics, not certificates or reference
equivalence claims for arbitrary unknown physical S hardware. Parameter boxes
are external-load model premises; storage coefficients are fixed. Sources are
owned immutable `ScalarWaveform`/`UncertainPWL` records, never callback bounds.

Electrical values are volts, amperes, ohms, farads and henries under the declared
scaling. Hotspot theta is explicitly a normalized voltage-like thermal analogy,
not inferred kelvins. The phase fixture uses normalized RCSJ equations, not a
calibrated physical Josephson junction. Every added capacitance below is a
declared physical fixture element, not a certifier-added regularizer.
The declared lead inductors isolate capacitive loads at high frequency.
Direct capacitive loading of a block whose reflection tends to -1 is a
separate refusal case for the present unstructured residual-loop theorem.
"""
function standard_circuit_fixtures(scattering; time_scale=1.0, impedance_scale=1.0)
    t0, Z = Float64(time_scale), Float64(impedance_scale)
    all(x -> isfinite(x) && x > 0, (t0, Z)) ||
        throw(ArgumentError("time and impedance scales must be positive finite numbers"))
    all(x -> isfinite(x) && x > 0, (Z*t0, t0/Z, inv(Z))) ||
        throw(ArgumentError("derived component scales must be positive and finite"))
    ramp(amplitude; rise=.25) =
        ScalarWaveform([0., rise*t0, 6t0], [0., amplitude, amplitude])
    fixtures = NamedTuple[]

    ringing = constitutive_device("quintic_capacitive_load", ("p", "n"),
        (y, p) -> begin
            v = y[1]-y[2]
            q = p.C*v
            i = p.g*v+p.c*v^5
            ((q, -q), (i, -i))
        end; parameters=(; C=.25t0/Z, g=.03125/Z, c=.25/Z))
    push!(fixtures, _standard_fixture("quintic_ringing", """
        Vdrive source 0 DC 0
        Rsource source input $(.125Z)
        Llead blockout output $(.125Z*t0)
        Rload output 0 $(8Z)
        """, [device_instance(ringing, "xload"; terminals=["output", "0"],
            reservoir="synthetic-quintic")],
        (("xmeasured", "input", "blockout"),), scattering,
        [CircuitVoltage("output"), CircuitCurrent("rload")],
        Dict("vdrive"=>ramp(.75)), t0, Z;
        parameter_bounds=(; xload=(; g=(.03125/Z, .03515625/Z),
            c=(.25/Z, .3125/Z))),
        crossing=(; output=1, level=.3, direction=:rising), peak_reference=.6,
        description="Underdamped measured-RLC response with a capacitive quintic load; one-sided conductance and quintic uncertainty permits asymmetric output errors.",
        tags=(:ringing, :quintic, :one_sided_parameters, :synthetic)))

    saturation = constitutive_device("bridge_saturation", ("p", "n"),
        (y, p) -> begin
            v = y[1]-y[2]
            i = p.g*v+p.k*tanh(v/p.s)
            ((zero(v), zero(v)), (i, -i))
        end; parameters=(; g=.0625/Z, k=.0625/Z, s=.5))
    push!(fixtures, _standard_fixture("controlled_bridge", """
        Vdrive source 0 DC 0
        Rsource source input $(.25Z)
        Llead blockout a $(.125Z*t0)
        Ca a 0 $(.5t0/Z)
        Cb b 0 $(.5t0/Z)
        Ra a 0 $(2Z)
        Rb b 0 $(2Z)
        Rbridge a b $(2Z)
        Gforward 0 b a 0 $(.75/Z)
        Gfeedback a 0 b 0 $(.25/Z)
        Ebuffer sensed 0 a b .5
        Rbuffer sensed b $(4Z)
        """, [device_instance(saturation, "xload"; terminals=["b", "0"],
            reservoir="synthetic-controlled-bridge")],
        (("xmeasured", "input", "blockout"),), scattering,
        [CircuitVoltage("b"), CircuitVoltage("a", "b"), CircuitCurrent("rbridge")],
        Dict("vdrive"=>ramp(.75)), t0, Z;
        crossing=(; output=1, level=.15, direction=:rising), peak_reference=.3,
        description="Nonreciprocal bridge with cross-coupled VCCSs, differential VCVS feedback, two explicit capacitors, and a smooth saturating shunt.",
        tags=(:controlled_sources, :bridge, :feedback, :saturation, :synthetic)))

    transconductance = constitutive_device("smooth_three_terminal", ("d", "g", "s"),
        (y, p) -> begin
            vd, vg = y[1]-y[3], y[2]-y[3]
            qd, qg = p.Cd*vd, p.Cg*vg
            id = p.gd*vd+p.gm*tanh(vg/p.vs)
            ig = zero(vg)
            ((qd, qg, -qd-qg), (id, ig, -id-ig))
        end; parameters=(; Cd=.5t0/Z, Cg=.5t0/Z, gd=.25/Z,
            gm=.25/Z, vs=.5))
    push!(fixtures, _standard_fixture("smooth_transconductance", """
        Vgate source 0 DC 0
        Rsource source input $(.25Z)
        Lgate gateport gate $(.125Z*t0)
        Vdd supply 0 DC 0
        Rdrain supply drain $(2Z)
        """, [device_instance(transconductance, "xgm";
            terminals=["drain", "gate", "0"], reservoir="synthetic-transconductance")],
        (("xmeasured", "input", "gateport"),), scattering,
        [CircuitVoltage("drain"), CircuitVoltage("gate"), CircuitCurrent("rdrain")],
        Dict("vgate"=>ramp(.6), "vdd"=>ramp(.9; rise=.125)), t0, Z;
        parameter_bounds=(; xgm=(; gm=(.25/Z, .28125/Z))),
        crossing=(; output=2, level=.3, direction=:rising), peak_reference=.6,
        description="Educational three-terminal tanh transconductance with coupled drain/source current rows, an ideal capacitive gate, and fixed terminal capacitances; not a foundry MOSFET, BSIM, or calibrated compact model.",
        tags=(:multiterminal, :transconductance, :coupled_rows, :synthetic)))

    hotspot = constitutive_device("normalized_hotspot", ("p", "n"),
        (y, p) -> begin
            v, theta = y[1]-y[2], y[3]
            resistance = p.Rcold*(1+p.alpha*tanh(theta))
            i = v/resistance
            q = p.C*v
            ((q, -q, p.tau*theta),
                (i, -i, theta-p.beta*v^2/resistance))
        end; states=("theta",), parameters=(; C=.5t0/Z, tau=t0,
            Rcold=Z, alpha=.5, beta=4Z))
    delayed_drive = UncertainPWL([0., .25t0, 6t0], [0., 1.5, 1.5];
        delay=(0., .125t0), nominal_delay=.0625t0, prehistory=0.)
    push!(fixtures, _standard_fixture("electrothermal_hotspot", """
        Vdrive source 0 DC 0
        Rsource source input $(.25Z)
        Llead hotport hot $(.125Z*t0)
        """, [device_instance(hotspot, "xhot"; terminals=["hot", "0"],
            reservoir="normalized-thermal-analogy")],
        (("xmeasured", "input", "hotport"),), scattering,
        [CircuitState("xhot", "theta"; label="normalized hotspot theta (not kelvins)"),
            CircuitVoltage("hot"), CircuitCurrent("rsource")],
        Dict("vdrive"=>delayed_drive), t0, Z;
        parameter_bounds=(; xhot=(; beta=(4Z, 4.25Z))),
        crossing=(; output=1, level=.5, direction=:rising), peak_reference=.5,
        horizon=3.,
        description="Explicit finite onset window [0,3*t0] for a smooth resistive hotspot: R(theta)=Rcold*(1+0.5*tanh(theta))>0, tau*dtheta/dt=beta*V^2/R(theta)-theta. Theta is a normalized voltage-like thermal analogy; theta=0.5 is a declared onset criterion, not kelvins or a hybrid reset. Delay and heating-coefficient boxes express onset uncertainty. The same circuit's longer [0,6*t0] request is tested separately as a refusal; the certifier never silently truncates a requested solve.",
        tags=(:electrothermal, :internal_state, :uncertain_delay, :onset, :synthetic)))

    phase = ConstitutiveQuantity("phase", :phase, :radian)
    rcsj = constitutive_device("normalized_rcsj", ("p", "n"),
        (y, p) -> begin
            v, phi = y[1]-y[2], y[3]
            q = p.C*v
            i = p.g*v+p.Ic*sin(phi)
            ((q, -q, p.tau*phi), (i, -i, -v))
        end; states=(phase,), parameters=(; C=.5t0/Z, tau=t0,
            g=.5/Z, Ic=.25/Z))
    push!(fixtures, _standard_fixture("normalized_rcsj_phase", """
        Vdrive source 0 DC 0
        Rsource source input $(.25Z)
        Rbias bias junction $Z
        """, [device_instance(rcsj, "xjunction"; terminals=["junction", "0"],
            reservoir="normalized-phase-model")],
        (("xmeasured", "input", "bias"),), scattering,
        [CircuitState("xjunction", "phase"; label="normalized RCSJ phase (rad)"),
            CircuitVoltage("junction"), CircuitCurrent("rbias")],
        Dict("vdrive"=>ramp(1.25)), t0, Z;
        crossing=(; output=1, level=.75, direction=:rising), peak_reference=1.,
        description="Explicitly normalized RCSJ-type equations: i=C*dv/dt+g*v+Ic*sin(phi), t0*dphi/dt=v, with radian phase state. No SI flux-quantum calibration or measured physical Josephson-junction claim.",
        tags=(:phase, :rcsj_type, :internal_state, :normalized, :synthetic)))

    coupled_load = constitutive_device("coupled_cubic_load", ("p", "n"),
        (y, p) -> begin
            v = y[1]-y[2]
            i = p.g*v+p.c*v^3
            ((zero(v), zero(v)), (i, -i))
        end; parameters=(; g=.0625/Z, c=.25/Z))
    push!(fixtures, _standard_fixture("two_block_feedback", """
        Vdrive source 0 DC 0
        Rsource source input $(.25Z)
        Rlink left branch $(.5Z)
        Lright right_port right $(.125Z*t0)
        Lbridge left right $(.5Z*t0)
        Rfeedback right input $(4Z)
        Clocal right 0 $(.5t0/Z)
        Rload right 0 $(4Z)
        """, [device_instance(coupled_load, "xload"; terminals=["right", "0"],
            reservoir="synthetic-two-block")],
        (("xleft", "input", "left"), ("xright", "branch", "right_port")), scattering,
        [CircuitVoltage("right"), CircuitCurrent("lbridge"), CircuitVoltage("left", "branch")],
        Dict("vdrive"=>ramp(.75)), t0, Z;
        crossing=(; output=1, level=.2, direction=:rising), peak_reference=.5,
        description="Two independently named bindings of the same synthetic S certificate in an inductively bridged feedback network with a cubic load; the reference replaces both bindings by separately named primitive RLC networks. Independent bindings do not assert independently measured hardware.",
        tags=(:multiple_blocks, :inductive_bridge, :feedback, :cubic, :synthetic)))

    flux_wire = constitutive_device("nonlinear_flux_wire", ("p", "n"),
        (y,p)->begin
            v,flux=y[1]-y[2],y[3]
            i=p.Is*tanh(flux/p.fluxscale)
            ((zero(v),zero(v),p.tau*flux),(i,-i,p.R*i-v))
        end;states=("flux",),parameters=(;tau=t0,Is=2/Z,fluxscale=1.,R=.0625Z))
    push!(fixtures,_standard_fixture("nonlinear_flux_inductor","""
        Vdrive source 0 DC 0
        Rsource source input $(.25Z)
        Rload output 0 $(2Z)
        Cload output 0 $(.5t0/Z)
        """,[device_instance(flux_wire,"xwire";terminals=["feed","output"],
            reservoir="normalized-flux-wire")],
        (("xmeasured","input","feed"),),scattering,
        [CircuitVoltage("output"),CircuitState("xwire","flux";
            label="flux/t0 coordinate (V)"),CircuitCurrent("rload")],
        Dict("vdrive"=>ramp(2.)),t0,Z;
        parameter_bounds=(;xwire=(;Is=(2/Z,2.0625/Z))),
        crossing=(;output=1,level=.5,direction=:rising),peak_reference=1.2,
        description="Moderate-current flux-state nonlinear inductive wire: physical flux linkage=t0*flux, i=Is*tanh(flux/fluxscale), fluxscale=1 V, and d(linkage)/dt=v-R*i. Its differential inductance is t0*fluxscale/(Is*(1-(i/Is)^2)); it increases with current while storage is affine in the chosen flux coordinate. A separate near-saturation refusal uses the same law. This is a declared smooth kinetic-inductance analogue, not a calibrated nanowire or hotspot-switching law.",
        tags=(:nonlinear_inductance,:flux_coordinate,:kinetic_inductance_analogue,
            :internal_state,:synthetic)))
    push!(fixtures,charge_coordinate_fixture(scattering;time_scale=t0,impedance_scale=Z))
    fixtures
end
