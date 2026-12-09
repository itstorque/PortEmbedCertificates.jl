"""
    terminal_environment(model; resistances=model.z0, capacitances=zeros(m),
                         source_port=1, output_port=m)

Verified wave reduction of a Thevenin voltage source at `source_port` and
parallel R/C terminations at all other ports. `resistances[source_port]` is
the source series resistance, not an additional shunt load. A capacitance
may also shunt the source port. Return the wave-environment matrices accepted
by `embed_environment` and `certify_delayed_feedback_step`; the scalar output
is the external voltage at `output_port`. Port references are `model.z0`.
All storage starts at zero. This defines the topology used by the optional
CircuitDynamics simulation/certification adapters.
"""
function terminal_environment(model::RationalScattering;
        resistances=model.z0,capacitances=zeros(length(model.z0)),
        source_port=1,output_port=length(model.z0))
    m = length(model.z0)
    all(p -> p isa Integer && !(p isa Bool) && 1 <= p <= m,(source_port,output_port)) ||
        throw(ArgumentError("source and output ports must be valid port indices"))
    length(resistances)==length(capacitances)==m ||
        throw(DimensionMismatch("one resistance and capacitance are required per port"))
    r = [_delay_exact_float(x,"termination resistance";positive=true) for x in resistances]
    c = [_delay_exact_float(x,"termination capacitance";nonnegative=true) for x in capacitances]
    dynamic = findall(>(0),c)
    nl = length(dynamic)
    ale,bb,bu = zeros(nl,nl),zeros(nl,m),zeros(nl,1)
    ca,db,du = zeros(m,nl),zeros(m,m),zeros(m,1)
    ly,jy,ka,kb = zeros(1,nl),zeros(1,1),zeros(1,m),zeros(1,m)
    a,b,u,v,d,w,l,j,k,h = map(ivmatrix,(ale,bb,bu,ca,db,du,ly,jy,ka,kb))
    for port in 1:m
        z,g = interval(model.z0[port]),1/interval(r[port])
        g0 = 1/z
        index = findfirst(==(port),dynamic)
        if index === nothing
            d[port,port] = r[port]==model.z0[port] ? interval(0.) : (g0-g)/(g0+g)
            port==source_port && (w[port,1]=sqrt(g0)*g/(g0+g))
            if port==output_port
                h[1,port] = 2sqrt(g0)/(g0+g)
                port==source_port && (j[1]=g/(g0+g))
            end
        else
            cap = interval(c[port])
            a[index,index] = -(g0+g)/cap
            b[index,port] = 2sqrt(g0/cap)
            port==source_port && (u[index,1]=g/sqrt(cap))
            v[port,index] = sqrt(g0/cap)
            d[port,port] = interval(-1.)
            port==output_port && (l[1,index]=1/sqrt(cap))
        end
    end
    (;A_le=a,B_b=b,B_u=u,C_a=v,D_b=d,D_u=w,L_y=l,J_y=j,K_a=k,K_b=h)
end
