"""Energy-scaled series-RL / shunt-C two-port, for analytical fixtures."""
function rlc_model(; R=5.0, L=2e-9, C=0.5e-12, z0=50.0)
    all(x -> isfinite(x) && x > 0,(R,L,C,z0)) ||
        throw(ArgumentError("R, L, C and z0 must be positive and finite"))
    coupling = inv(sqrt(L*C))
    a = [-(z0+R)/L -coupling; coupling -1/(z0*C)]
    b = [2sqrt(z0/L) 0.0; 0.0 2/sqrt(z0*C)]
    c = [-sqrt(z0/L) 0.0; 0.0 1/sqrt(z0*C)]
    RationalScattering(a,b,c,[1.0 0.0;0.0 -1.0];z0)
end

function rlc_interval_matrices(R,L,C,z0)
    r,l,c,z = interval(R...),interval(L...),interval(C...),interval(z0)
    inf(r)>0 && inf(l)>0 && inf(c)>0 ||
        throw(ArgumentError("component ranges must be strictly positive"))
    coupling = 1/sqrt(l*c)
    a = [-(z+r)/l -coupling;coupling -1/(z*c)]
    b = [2sqrt(z/l) interval(0.0);interval(0.0) 2/sqrt(z*c)]
    output = [-sqrt(z/l) interval(0.0);interval(0.0) 1/sqrt(z*c)]
    a,b,output,ivmatrix([1.0 0.0;0.0 -1.0])
end

"""
    rlc_family_assumptions(model; R, L, C, sigma, provenance, uniform_sigma=nothing)

Derive damping/shifted-gain and an infinite residual tail from an independently
supplied component box. The true unknown RLC is assumed to lie in that box;
no oracle waveform or realized noise is used to shrink it.
Optional `uniform_sigma` derives the shifted residual energy evidence used by
the uniform step proof, subject to the same checks as `rational_family_assumptions`.
"""
function rlc_family_assumptions(model::RationalScattering;
                                R, L, C, sigma, provenance, uniform_sigma=nothing)
    size(model.D) == (2,2) ||
        throw(ArgumentError("RLC family adapter needs a two-port nominal model"))
    model.z0[1] == model.z0[2] || throw(ArgumentError("RLC family requires equal references"))
    a,b,c,d = rlc_interval_matrices(R,L,C,model.z0[1])
    rational_family_assumptions(model,a,b,c,d;
        sigma,passive=true,reciprocal=true,provenance,uniform_sigma)
end

"""
    rational_family_assumptions(model, A, B, C, D; sigma, provenance,
                               passive=true, reciprocal=false, tail_order=20,
                               uniform_sigma=nothing)

Derive physical priors from an interval realization family. Family and fitted
model may have different state dimensions. A verified common shifted KYP
witness controls the physical family; Markov coefficient differences plus a
Neumann remainder give a complete infinite residual tail. The assertion that
the real device belongs to the supplied family remains an explicit assumption.
`passive` and `reciprocal` are independent physical assertions, not properties
inferred by the witness calculation.
Optionally set `uniform_sigma` with `0 < uniform_sigma < sigma` to derive a
strictly proper shifted residual energy bound using a verified common Gramian.
Failure to verify that additional witness raises `VerificationError`.
"""
function rational_family_assumptions(model::RationalScattering,A,B,C,D;
                                     sigma,provenance,passive=true,reciprocal=false,
                                     tail_order=20,uniform_sigma=nothing)
    tail_order isa Integer && 1<=tail_order<=64 ||
        throw(ArgumentError("tail_order must be between 1 and 64"))
    a,b,c,d = map(ivmatrix,(A,B,C,D))
    n, m = size(b)
    size(a)==(n,n) && size(c)==(m,n) && size(d)==(m,m) &&
        size(model.D)==(m,m) || throw(DimensionMismatch("invalid realization family"))
    shifted = a+interval(sigma)*ivmatrix(Matrix{Float64}(I,n,n))
    witness = gain_witness(shifted,b,c,d)
    witness === nothing && throw(VerificationError("component box has no verified shifted gain witness"))
    a0,b0,c0,d0 = map(ivmatrix,(model.A,model.B,model.C,model.D))
    omega_ref = max(1.0,sup(interval(2.1)*interval(max(norm_upper(a),norm_upper(a0)))))
    af,an = a/interval(omega_ref),a0/interval(omega_ref)
    family_power = ivmatrix(Matrix{Float64}(I,n,n))
    nominal_power = ivmatrix(Matrix{Float64}(I,size(a0,1),size(a0,1)))
    at_edge = interval(0.0)
    for j in 0:tail_order-1
        difference = (c*family_power*b-c0*nominal_power*b0)/interval(omega_ref)
        at_edge += interval(norm_upper(difference))
        family_power = family_power*af
        nominal_power = nominal_power*an
    end
    at_edge += 2*(interval(norm_upper(c*family_power))*interval(norm_upper(b))+
                  interval(norm_upper(c0*nominal_power))*interval(norm_upper(b0)))/
                  interval(omega_ref)
    tail_constant = sup(2*at_edge)
    shifted_residual = uniform_sigma === nothing ? nothing :
        _family_shifted_evidence(model,a,b,c; sigma1=uniform_sigma,sigma,provenance)
    ScatteringAssumptions(;sigma,shifted_bound=witness.beta,
        tail=ResidualTail(tail_constant,1.0,omega_ref),
        passive,reciprocal,shifted_residual,feedthrough_radius=norm_upper(d-d0),provenance)
end
