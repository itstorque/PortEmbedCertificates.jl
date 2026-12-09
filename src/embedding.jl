"""
    resistive_embedding(model; source_resistance=50, load_resistance=50, output_port=2)

Connect a two-port to a Thevenin voltage source at port 1 and a resistor at
port 2. The input is the source voltage. All elimination and reconstruction
coefficients are interval enclosures. Arbitrary linear LE environments can
instead supply a verified `Embedding` explicitly.
"""
function resistive_embedding(model::RationalScattering;
                             source_resistance=50.0, load_resistance=50.0,
                             output_port=2)
    size(model.D) == (2,2) || throw(ArgumentError("resistive convenience adapter requires two ports"))
    output_port in (1,2) || throw(ArgumentError("output_port must be 1 or 2"))
    all(x -> isfinite(x) && x > 0, (source_resistance,load_resistance)) ||
        throw(ArgumentError("termination resistances must be finite and positive"))
    z = interval.(model.z0)
    rs, rl = interval(source_resistance), interval(load_resistance)
    reflection = Diagonal([(rs-z[1])/(rs+z[1]), (rl-z[2])/(rl+z[2])])
    drive = reshape([sqrt(z[1])/(rs+z[1]),interval(0.0)],2,1)
    voltage = zeros(Interval{Float64},1,2)
    voltage[1,output_port] = sqrt(z[output_port])
    embed_environment(model;A_le=zeros(0,0),B_b=zeros(0,2),B_u=zeros(0,1),
        C_a=zeros(2,0),D_b=reflection,D_u=drive,L_y=zeros(1,0),
        J_y=zeros(1,1),K_a=voltage,K_b=voltage)
end

"""
    embed_environment(model; A_le, B_b, B_u, C_a, D_b, D_u, L_y, J_y, K_a, K_b)

Embed any real linear LE environment with wave equations
`x_le'=A_le*x_le+B_b*b+B_u*u`, `a=C_a*x_le+D_b*b+D_u*u`, and scalar
physical output `y=L_y*x_le+J_y*u+K_a*a+K_b*b`.
The supplied environment must be a correct index-1 reduction; this interface
does not silently regularize a higher-index circuit.
The returned embedding is bound to the exact nominal realization and port
references; certification refuses a different or subsequently modified model.
"""
function embed_environment(model::RationalScattering;
                           A_le,B_b,B_u,C_a,D_b,D_u,L_y,J_y,K_a,K_b)
    ale,bb,bu,cale,db,du,ly,jy,ka,kb =
        map(ivmatrix,(A_le,B_b,B_u,C_a,D_b,D_u,L_y,J_y,K_a,K_b))
    nl, m, n0 = size(ale,1),size(model.D,1),size(model.A,1)
    size(ale)==(nl,nl) && size(bb)==(nl,m) && size(bu)==(nl,1) &&
        size(cale)==(m,nl) && size(db)==(m,m) && size(du)==(m,1) &&
        size(ly)==(1,nl) && size(jy)==(1,1) && size(ka)==(1,m) &&
        size(kb)==(1,m) || throw(DimensionMismatch("invalid wave environment shapes"))
    a0,b0,c0,d0 = map(ivmatrix,(model.A,model.B,model.C,model.D))
    eye = ivmatrix(Matrix{Float64}(I,m,m))
    inverse = verified_inverse(eye-db*d0)
    ca, dau, daw = inverse*[cale db*c0],inverse*du,inverse*db
    ba = [bb*d0;b0]
    base = [ale bb*c0;zeros(Interval{Float64},n0,nl) a0]
    coupled_a = base+ba*ca
    coupled_bu = [bu;zeros(Interval{Float64},n0,1)]+ba*dau
    coupled_bw = [bb;zeros(Interval{Float64},n0,m)]+ba*daw
    output_state = [ly zeros(Interval{Float64},1,n0)]+ka*ca+
        kb*([zeros(Interval{Float64},m,nl) c0]+d0*ca)
    output_u = jy+ka*dau+kb*d0*dau
    output_w = ka*daw+kb*(eye+d0*daw)
    Embedding(coupled_a,coupled_bu,coupled_bw,ca,dau,daw,
              output_state,output_u,output_w;nominal=model)
end
