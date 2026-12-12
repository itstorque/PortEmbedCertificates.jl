const _IRRational = Rational{BigInt}

_ir_refuse(message) = throw(PortEmbedCertificates.VerificationError(message))
_ir_rational(x) = _stamp_bounded_rational(_IRRational(x))
_ir_interval(x) = _constitutive_enclosure(PortEmbedCertificates.interval(Float64,x))
_ir_unit(unit) = get(Dict(:volt=>"V",:ampere=>"A",:radian=>"rad"),unit,string(unit))

function _ir_observable_units!(units,outputs,records)
    declared = Dict(record.name*"."*state.name=>state.unit
        for record in records for state in record.instance.implementation.states)
    for (i,output) in enumerate(outputs)
        output isa PortEmbedCertificates.CircuitState || continue
        haskey(declared,output.coordinate) || continue
        units[i] = _ir_unit(declared[output.coordinate])
    end
    units
end

function _ir_form(c, a, terms=Dict{Int,_IRRational}())
    filter!(pair -> !iszero(last(pair)),terms)
    (;c,a,terms)
end
_ir_constant(c,n) = _ir_form(_ir_rational(c),zeros(_IRRational,n))
_ir_isconstant(a) = isempty(a.terms) && all(iszero,a.a)
function _ir_scale(a,c)
    _ir_form(_ir_rational(a.c*c),[_ir_rational(x*c) for x in a.a],
        Dict(i=>_ir_rational(v*c) for (i,v) in a.terms))
end
function _ir_add(a,b,s=1)
    terms = copy(a.terms)
    for (i,v) in b.terms
        terms[i] = _ir_rational(get(terms,i,0)+s*v)
    end
    _ir_form(_ir_rational(a.c+s*b.c),
        [_ir_rational(x+s*y) for (x,y) in zip(a.a,b.a)],terms)
end

# Only dependency ancestors of q are required to be affine. Nonlinear f nodes
# never pass through an exact scalar that might accidentally round exp/log.
function _ir_analyze(ir,parameters,bounds)
    n = ir.ncoordinates
    forms,dependencies = Any[],BitSet[]
    uncertain = Set(i for i in 1:length(parameters) if bounds[i]!=(parameters[i],parameters[i]))
    parameter_dependencies = BitSet[]
    for (i,node) in enumerate(ir.nodes)
        deps = node.op===:coordinate ? BitSet((node.value,)) : BitSet()
        pdeps = node.op===:parameter ? BitSet((node.value,)) : BitSet()
        for j in node.args
            union!(deps,dependencies[j])
            union!(pdeps,parameter_dependencies[j])
        end
        push!(dependencies,deps)
        push!(parameter_dependencies,pdeps)
        atom() = _ir_form(zero(_IRRational),zeros(_IRRational,n),
            Dict(i=>one(_IRRational)))
        form = if node.op===:coordinate
            a = zeros(_IRRational,n)
            a[node.value] = 1
            _ir_form(zero(_IRRational),a)
        elseif node.op===:constant
            _ir_constant(node.value,n)
        elseif node.op===:parameter
            node.value in uncertain ? atom() : _ir_constant(parameters[node.value],n)
        elseif node.op===:add
            _ir_add(forms[node.args[1]],forms[node.args[2]])
        elseif node.op===:sub
            _ir_add(forms[node.args[1]],forms[node.args[2]],-1)
        elseif node.op===:neg
            _ir_scale(forms[only(node.args)],-1)
        elseif node.op===:mul
            a,b = forms[node.args[1]],forms[node.args[2]]
            _ir_isconstant(a) ? _ir_scale(b,a.c) :
                _ir_isconstant(b) ? _ir_scale(a,b.c) : atom()
        elseif node.op===:div
            a,b = forms[node.args[1]],forms[node.args[2]]
            _ir_isconstant(b) && !iszero(b.c) ? _ir_scale(a,inv(b.c)) : atom()
        elseif node.op===:pow && node.value==0
            _ir_constant(1,n)
        elseif node.op===:pow && node.value==1
            forms[only(node.args)]
        elseif node.op===:pow && _ir_isconstant(forms[only(node.args)])
            _ir_constant(_ir_rational(forms[only(node.args)].c^node.value),n)
        else
            atom()
        end
        push!(forms,form)
    end
    q = forms[collect(ir.q_outputs)]
    all(x -> isempty(x.terms),q) ||
        _ir_refuse("native IR storage must have an exact constant affine graph proof; nonlinear or uncertain storage refuses")
    all(i -> isempty(intersect(parameter_dependencies[i],uncertain)),ir.q_outputs) ||
        _ir_refuse("uncertain parameters in native IR storage are unsupported")
    e = reduce(vcat,(reshape(x.a,1,:) for x in q))
    f = forms[collect(ir.f_outputs)]
    k = reduce(vcat,(reshape(x.a,1,:) for x in f))
    # Native scaffold coefficients must be losslessly represented, not rounded
    # and then redefined as an ideal real proof law.
    exact_float(x) = try
        PortEmbedCertificates._linear_stamp_float(x)
    catch error
        error isa ArgumentError || rethrow()
        _ir_refuse("native IR affine storage/scaffold coefficient is not exactly Float64-representable")
    end
    ef,kf = exact_float.(e),exact_float.(k)
    residuals = Tuple((row=j,constant=x.c,
        terms=Tuple(sort!(collect(x.terms);by=first))) for (j,x) in enumerate(f)
        if !iszero(x.c) || !isempty(x.terms))
    active = BitSet()
    for residual in residuals, (id,_) in residual.terms
        union!(active,dependencies[id])
    end
    (;E=ef,K=kf,residuals,active=Tuple(active))
end

function _ir_device_record(instance,bounds)
    p = PortEmbedCertificates
    device = instance.implementation
    device isa CircuitDynamics.TerminalDevice ||
        _ir_refuse("all extra instances must be supported native closed-IR TerminalDevices")
    device.jacobian===nothing && device.limiter===nothing &&
        device.stored_energy===nothing ||
        _ir_refuse("native IR admission excludes custom Jacobians, limiters and stored-energy callbacks")
    ir = CircuitDynamics.constitutive_device_ir(device)
    parameters = map(x -> p._delay_exact_float(x,"native IR parameter"),device.parameters)
    parameter_bounds = _constitutive_parameter_bounds(parameters,bounds)
    analysis = _ir_analyze(ir,parameters,parameter_bounds)
    component = p.LinearStampComponent("ir_scaffold_"*instance.name,analysis.E,analysis.K;
        terminals=device.terminals,states=Tuple(s.name for s in device.states),
        provenance="exact closed-IR constant storage and affine static scaffold")
    binding = p.LinearComponentBinding(instance.name,component;terminals=instance.terminals)
    (;name=instance.name,instance=deepcopy(instance),ir,parameters,parameter_bounds,
        analysis,binding)
end

function _ir_digest(network)
    p = PortEmbedCertificates
    buffer = IOBuffer()
    io = p._identity_io(buffer)
    p._delay_write(io,"PortEmbedCertificates general native closed IR v1")
    for value in (_network_digest(network.linear),_network_native_digest(network.compiled),
            p.scattering_digest(network.scattering),network.state_map,network.channels,
            network.observables,network.source_names,network.residual_dimension,
            network.hardware_regime,network.provenance)
        p._delay_write(io,value)
    end
    for record in network.devices
        residuals = Tuple((r.row,string(r.constant),
            Tuple((id,string(scale)) for (id,scale) in r.terms))
            for r in record.analysis.residuals)
        p._delay_write(io,(record.name,record.instance,record.ir,record.parameters,
            record.parameter_bounds,record.analysis.E,record.analysis.K,
            residuals,record.analysis.active,record.binding))
    end
    c = network.compiled
    p._delay_write(io,(c.unknown_quantities,c.unknown_units,c.row_quantities,c.row_units))
    for block in c.devices
        p._delay_write(io,(block.instance.name,block.instance.terminals,
            block.instance.implementation,block.rows,block.cols,block.states))
    end
    for value in (c.assembly.pattern,c.assembly.dq0,c.assembly.df0,c.assembly.limiting,
            c.assembly.index_check,p._identity_type_name(io,c.assembly.scalar_type))
        p._delay_write(io,value)
    end
    for group in c.assembly.groups
        group isa CircuitDynamics._TerminalGroup ||
            _ir_refuse("unsupported native runtime group")
        for value in (group.blocks,group.rows,group.cols,group.stamp,group.charged,
                group.sptr,group.sk,group.ss,group.rptr,group.rk,group.rr,group.models)
            p._delay_write(io,value)
        end
    end
    bytes2hex(p.sha256(take!(buffer)))
end

function PortEmbedCertificates._require_native_ir_network(network::PortEmbedCertificates.CircuitIRNetwork)
    _require_network_identity(network.linear)
    _ir_digest(network)==network.snapshot ||
        _ir_refuse("native IR kernels, compiled operators, declared family or coordinate maps changed")
    nothing
end
PortEmbedCertificates._require_native_ir_network(::PortEmbedCertificates._NativeIRProofModel) = nothing

function _ir_freeze_matrix(matrix)
    p = PortEmbedCertificates
    entries = Tuple(_constitutive_lift(value) for value in matrix)
    p._IRFrozenMatrix(p.Interval{Float64},entries,size(matrix))
end

function _ir_freeze_record(record)
    residuals = Tuple((row=r.row,constant=_ir_interval(r.constant),
        terms=Tuple((id,_ir_interval(scale)) for (id,scale) in r.terms))
        for r in record.analysis.residuals)
    required = Tuple(id for residual in residuals for (id,_) in residual.terms)
    needed = falses(length(record.ir.nodes))
    needed[collect(required)] .= true
    for i in reverse(eachindex(needed))
        needed[i] || continue
        needed[collect(record.ir.nodes[i].args)] .= true
    end
    (;name=record.name,ir=record.ir,parameters=record.parameters,
        parameter_bounds=record.parameter_bounds,
        analysis=(;residuals,active=record.analysis.active),
        required,needed=Tuple(needed))
end

function PortEmbedCertificates._native_ir_proof_digest(payload)
    p = PortEmbedCertificates
    buffer = IOBuffer()
    io = p._identity_io(buffer)
    p._nonlinear_write(io,("immutable native IR mathematical model v1",payload))
    bytes2hex(p.sha256(take!(buffer)))
end

function _ir_freeze_network(network::PortEmbedCertificates.CircuitIRNetwork)
    p = PortEmbedCertificates
    p._require_native_ir_network(network)
    channels = map(value -> value isa AbstractMatrix ? _ir_freeze_matrix(value) : value,
        network.channels)
    devices = Tuple(_ir_freeze_record(record) for record in network.devices)
    p._NativeIRProofModel(channels,devices,Tuple(network.source_names),
        network.residual_dimension,Tuple(network.linear.embedding.output_units),
        network.snapshot,network.provenance)
end

function PortEmbedCertificates._nonlinear_write(io,network::PortEmbedCertificates.CircuitIRNetwork)
    PortEmbedCertificates._require_native_ir_network(network)
    PortEmbedCertificates._delay_write(io,("owned native IR network",network.snapshot))
end
function PortEmbedCertificates._nonlinear_write(io,network::PortEmbedCertificates._NativeIRProofModel)
    PortEmbedCertificates._delay_write(io,("immutable native IR proof",
        network.origin_snapshot,network.snapshot))
end

function PortEmbedCertificates._nonlinear_write(io,field::PortEmbedCertificates.NativeIRField)
    PortEmbedCertificates._nonlinear_write(io,field.network)
    PortEmbedCertificates._nonlinear_write(io,(field.sources,field.disturbance,
        field.physical,field.domain,field.provenance))
end

function PortEmbedCertificates.circuitdynamics_ir_network(
        family::CircuitDynamics.CircuitModelFamily;kwargs...)
    PortEmbedCertificates.circuitdynamics_ir_network(family.assembly;
        parameter_bounds=family.parameter_bounds,kwargs...)
end

function _ir_coupled_descriptor(E,K,B,T,model,H,J;limits)
    p = PortEmbedCertificates
    ne,ns,m,nu,ny = size(E,1),size(model.A,1),length(model.z0),size(B,2),size(H,1)
    n = ne+ns+m
    mass = zeros(_IRRational,n,n)
    mass[1:ne,1:ne] = E
    for i in 1:ns
        mass[ne+i,ne+i] = 1
    end
    f = fill(p.interval(0.),n,n)
    b = fill(p.interval(0.),n,nu+m)
    c = fill(p.interval(0.),m+ny,n)
    d = fill(p.interval(0.),m+ny,nu+m)
    a0,b0,c0,d0 = map(p.ivmatrix,(model.A,model.B,model.C,model.D))
    v = p.ivmatrix(T)
    z = p.Diagonal(sqrt.(p.interval.(model.z0)))
    g = p.Diagonal(p.interval(1.) ./ sqrt.(p.interval.(model.z0)))
    ix,is,ia = 1:ne,ne+1:ne+ns,ne+ns+1:n
    f[ix,ix] = -p.ivmatrix(K)
    f[ix,is] = transpose(v)*g*c0
    f[ix,ia] = -transpose(v)*g*(p._ividentity(m)-d0)
    f[is,is],f[is,ia] = a0,b0
    f[ia,ix],f[ia,is],f[ia,ia] = v,-z*c0,-z*(p._ividentity(m)+d0)
    b[ix,1:nu],b[ix,nu+1:nu+m] = p.ivmatrix(B),transpose(v)*g
    b[ia,nu+1:nu+m] = -z
    c[1:m,ia] = p._ividentity(m)
    c[m+1:m+ny,ix],d[m+1:m+ny,1:nu] = p.ivmatrix(H),p.ivmatrix(J)
    for (name,matrix) in ((:F,f),(:B,b),(:C,c),(:D,d)), i in CartesianIndices(matrix)
        value = matrix[i]
        p._finite_interval(value) && p.isguaranteed(value) && p.decoration(value)==p.com ||
            _ir_refuse("native coupled descriptor $name$(Tuple(i)) is not a finite guaranteed COM enclosure")
    end
    p.reduce_linear_descriptor(mass,f,b,c,d;limits...)
end

# A global Neumann inverse radius may fill exact zeros between disconnected
# algebraic subsystems. Bipartite row/column components prove those inverse
# entries are zero, even when the diagonal blocks use different permutations.
function _ir_structural_inverse(inverse,algebraic)
    p = PortEmbedCertificates
    n = size(algebraic,1)
    size(algebraic)==size(inverse)==(n,n) ||
        throw(DimensionMismatch("native algebraic inverse dimensions disagree"))
    allowed = falses(n,n)
    visited_rows,visited_columns = falses(n),falses(n)
    for seed in 1:n
        visited_rows[seed] && continue
        rows,columns = Int[seed],Int[]
        visited_rows[seed] = true
        row_head,column_head = 1,1
        while row_head<=length(rows) || column_head<=length(columns)
            while row_head<=length(rows)
                i = rows[row_head]
                row_head += 1
                for j in 1:n
                    visited_columns[j] && continue
                    p._iv_exact_zero(algebraic[i,j]) && continue
                    push!(columns,j)
                    visited_columns[j] = true
                end
            end
            while column_head<=length(columns)
                j = columns[column_head]
                column_head += 1
                for i in 1:n
                    visited_rows[i] && continue
                    p._iv_exact_zero(algebraic[i,j]) && continue
                    push!(rows,i)
                    visited_rows[i] = true
                end
            end
        end
        length(rows)==length(columns) ||
            _ir_refuse("verified native algebraic inverse has an unbalanced structural component")
        allowed[columns,rows] .= true
    end
    refined = copy(inverse)
    for index in eachindex(refined)
        allowed[index] && continue
        p.inf(refined[index])<=0<=p.sup(refined[index]) ||
            _ir_refuse("native algebraic inverse contradicts its exact block structure")
        refined[index] = p.interval(0.)
    end
    refined
end

function _ir_structural_channels(reduction)
    p = PortEmbedCertificates
    inputs,rank = reduction.inputs,reduction.rank
    li,ti = p.ivmatrix(reduction.L),p.ivmatrix(reduction.T)
    f,b,c = li*p.ivmatrix(inputs.F)*ti,li*p.ivmatrix(inputs.B),p.ivmatrix(inputs.C)*ti
    dd,aa = 1:rank,rank+1:size(inputs.E,1)
    inverse = _ir_structural_inverse(reduction.algebraic_inverse,f[aa,aa])
    constraint_x,constraint_u = inverse*f[aa,dd],inverse*b[aa,:]
    channels = (;A=f[dd,dd]-f[dd,aa]*constraint_x,
        B=b[dd,:]-f[dd,aa]*constraint_u,
        C=c[:,dd]-c[:,aa]*constraint_x,
        D=p.ivmatrix(inputs.D)-c[:,aa]*constraint_u)
    foreach(matrix -> foreach(_constitutive_enclosure,matrix),channels)
    channels
end

function _ir_intersect_output!(original,row,alternative)
    p = PortEmbedCertificates
    for column in axes(original,2)
        old,new = _constitutive_enclosure(original[row,column]),
            _constitutive_enclosure(alternative[1,column])
        lo,hi = max(p.inf(old),p.inf(new)),min(p.sup(old),p.sup(new))
        lo<=hi || _ir_refuse("native algebraic output identity contradicts its descriptor enclosure")
        original[row,column] = p.interval(lo,hi)
    end
end

# Only internal zero-storage rows are standalone constitutive identities.
# Terminal rows are KCL contributions, not equations that vanish separately.
function _ir_refine_voltage_outputs!(channels,outputs,records)
    p = PortEmbedCertificates
    residual_offset = 0
    for (device_index,record) in enumerate(records)
        device = record.instance.implementation
        terminals = Tuple(p._network_node(node) for node in record.instance.terminals)
        nt = length(device.terminals)
        offset = channels.local_offsets[device_index]
        for (output_index,output) in enumerate(outputs)
            output isa p.CircuitVoltage || continue
            positive = findfirst(==(output.positive),terminals)
            negative = findfirst(==(output.negative),terminals)
            (positive===nothing || negative===nothing || positive==negative) && continue
            for row in nt+1:size(record.analysis.E,1)
                all(iszero,record.analysis.E[row,:]) || continue
                k = record.analysis.K[row,:]
                alpha = k[positive]
                alpha in (-1.,1.) && k[negative]==-alpha || continue
                coefficients = fill(p.interval(0.),1,size(channels.Cz,1))
                for coordinate in eachindex(k)
                    coefficients[1,offset+coordinate] = p.interval(-alpha*k[coordinate])
                end
                coefficients[1,offset+positive] = p.interval(0.)
                coefficients[1,offset+negative] = p.interval(0.)
                alternative = (;Cy=coefficients*channels.Cz,Dyu=coefficients*channels.Dzu,
                    Dyw=coefficients*channels.Dzw,Dyn=coefficients*channels.Dzn)
                residual = findfirst(r -> r.row==row,record.analysis.residuals)
                residual===nothing ||
                    (alternative.Dyn[1,residual_offset+residual] -= p.interval(alpha))
                # Both maps enclose the same exact coefficients for arbitrary
                # state/source/S-residual/nonlinear-injection coordinates.
                for name in keys(alternative)
                    _ir_intersect_output!(getproperty(channels,name),output_index,
                        getproperty(alternative,name))
                end
            end
        end
        residual_offset += length(record.analysis.residuals)
    end
    channels
end

function PortEmbedCertificates.circuitdynamics_ir_network(assembly::CircuitDynamics.ModelAssembly;
        blocks,outputs,hardware_regime,provenance,parameter_bounds=(;),
        components=PortEmbedCertificates.LinearComponentBinding[],descriptor_options=(;),
        allow_unstable_blocks=false)
    p = PortEmbedCertificates
    assembly.base isa CircuitDynamics.Netlist && isempty(assembly.linear_blocks) ||
        _ir_refuse("native IR admission needs a primitive base netlist and explicit measured-block bindings")
    isempty(assembly.instances) && _ir_refuse("native IR admission needs at least one closed-IR device")
    bounds = parameter_bounds
    bounds isa NamedTuple &&
        all(k -> String(k) in [i.name for i in assembly.instances],keys(bounds)) ||
        throw(ArgumentError("parameter_bounds must be indexed by declared instance names"))
    hardware_regime isa NamedTuple &&
        Set(keys(hardware_regime))==Set((:lti_power,:bias,:temperature)) ||
        throw(ArgumentError("hardware_regime must declare lti_power, bias and temperature"))
    regime = (;lti_power=p._delay_provenance(hardware_regime.lti_power,"LTI power regime"),
        bias=p._delay_provenance(hardware_regime.bias,"LTI bias regime"),
        temperature=p._delay_provenance(hardware_regime.temperature,"LTI temperature regime"))
    text = p._delay_provenance(provenance,"native IR provenance")
    records = Tuple(_ir_device_record(i,get(bounds,Symbol(i.name),(;))) for i in assembly.instances)
    scaffolds = [r.binding for r in records]
    original = p.circuitdynamics_linear_network(assembly.base;blocks,
        components=[components;scaffolds],outputs,provenance=text,descriptor_options,
        allow_unstable_blocks)
    environment = original.environment
    native_base = CircuitDynamics.Netlist(copy(environment.netlist.elements);
        ports=assembly.base.ports,title=assembly.base.title)
    stamps = _verified_environment_stamps(environment,native_base,original.components)
    ne = length(environment.unknown_names)
    ns = length(original.source_names)
    nr = sum(length(r.analysis.residuals) for r in records)
    local_indices = Tuple(begin
        block = only(filter(b -> b.instance.name==r.name,environment.devices))
        Tuple(block.cols)
    end for r in records)
    offsets = cumsum([0;[length(i) for i in local_indices]])
    nl = last(offsets)
    b = zeros(_IRRational,ne,ns+nr)
    for (j,name) in enumerate(original.source_names)
        b[:,j] = stamps.source_stamps[name]
    end
    h0,j0,labels,units = _network_observables(environment,outputs,original.source_names)
    _ir_observable_units!(units,outputs,records)
    h = zeros(p.Interval{Float64},length(outputs)+nl,ne)
    j = zeros(p.Interval{Float64},length(outputs)+nl,ns+nr)
    h[1:length(outputs),:] = h0
    j[1:length(outputs),1:ns] = j0
    residual_index = ns
    active = Int[]
    for (record,indices,offset) in zip(records,local_indices,offsets)
        for (i,col) in enumerate(indices)
            col==0 || (h[length(outputs)+offset+i,col] = p.interval(1.))
        end
        append!(active,(offset+i for i in record.analysis.active))
        for residual in record.analysis.residuals
            residual_index += 1
            row = indices[residual.row]
            row==0 || (b[row,residual_index] = -1)
        end
    end
    ports = [pair for binding in original.blocks for pair in binding.ports]
    t = reduce(vcat,(reshape(_network_voltage_row(environment,port...),1,:) for port in ports))
    reduction = _ir_coupled_descriptor(stamps.E,stamps.K,b,t,
        original.scattering.model,h,j;limits=descriptor_options)
    reduction.rank>0 || _ir_refuse("native IR admission needs independent differential coordinates")
    output_labels = [labels;["IR coordinate $i" for i in 1:nl]]
    local_units = String[unit for record in records for unit in
        [fill("V",length(record.instance.implementation.terminals));
            [_ir_unit(s.unit) for s in record.instance.implementation.states]]]
    input_labels = [original.source_names;["ir_residual_$i" for i in 1:nr]]
    embedding = p._descriptor_embedding(original.scattering.model,reduction,input_labels,
        [original.embedding.source_units;fill("equation",nr)],
        output_labels,[units;local_units],text)
    args = (original.compiled,environment,original.blocks,original.components,
        original.scattering,embedding,original.observables,original.source_names,
        original.zero_sources,text)
    provisional = p.CircuitLinearNetwork(args...,"")
    linear = p.CircuitLinearNetwork(args...,_network_digest(provisional))
    ny = length(outputs)
    iu,ig,iy,iz = 1:ns,ns+1:ns+nr,1:ny,ny+1:ny+nl
    # Keep the original replayable descriptor certificate unchanged. These
    # channel enclosures additionally use its exact disconnected-block proof.
    refined = _ir_structural_channels(reduction)
    local_c,local_d = refined.C[length(ports)+1:end,:],refined.D[length(ports)+1:end,:]
    all(p._iv_exact_zero,local_d[ny .+ active,ig]) ||
        _ir_refuse("unsupported nonlinear algebraic feedback: active residual coordinates need verified Dzn=0")
    iw = ns+nr+1:size(refined.B,2)
    channels = (;A=refined.A,Bu=refined.B[:,iu],Bw=refined.B[:,iw],
        Bn=refined.B[:,ig],Cz=local_c[iz,:],Dzu=local_d[iz,iu],
        Dzw=local_d[iz,iw],Dzn=local_d[iz,ig],
        Cy=local_c[iy,:],Dyu=local_d[iy,iu],Dyw=local_d[iy,iw],
        Dyn=local_d[iy,ig],Ca=refined.C[1:length(ports),:],Dau=refined.D[1:length(ports),iu],
        Daw=refined.D[1:length(ports),iw],Dan=refined.D[1:length(ports),ig],
        local_offsets=Tuple(offsets),active_coordinates=Tuple(active))
    _ir_refine_voltage_outputs!(channels,outputs,records)
    instances = CircuitDynamics.ModelInstance[
        i for i in original.compiled.instances if !(i.name in [r.name for r in records])]
    append!(instances,(deepcopy(r.instance) for r in records))
    compiled = CircuitDynamics.compile_nonlinear(CircuitDynamics.ModelAssembly(
        CircuitDynamics.ModelRegistry(),native_base;instances))
    for record in records, state in record.instance.implementation.states
        index = findfirst(==(record.name*"."*state.name),compiled.unknown_names)
        index!==nothing && compiled.unknown_units[index]===state.unit &&
            compiled.unknown_quantities[index]===state.quantity ||
            _ir_refuse("native IR internal-state unit/quantity metadata changed during compilation")
    end
    mapping = _nonlinear_state_map(linear,compiled)
    args2 = (compiled,linear,records,deepcopy(original.scattering),mapping,channels,
        p.CircuitObservable[deepcopy(o) for o in outputs],copy(original.source_names),
        length(original.scattering.model.z0),regime,text)
    provisional2 = p.CircuitIRNetwork(args2...,"")
    p.CircuitIRNetwork(args2...,_ir_digest(provisional2))
end

function PortEmbedCertificates.verify_certificate(network::PortEmbedCertificates.CircuitIRNetwork)
    p = PortEmbedCertificates
    try
        p._require_native_ir_network(network)
        p.verify_certificate(network.linear) && p.verify_certificate(network.scattering)
    catch error
        error isa Union{p.VerificationError,ArgumentError,DimensionMismatch} || rethrow()
        false
    end
end

function PortEmbedCertificates.native_ir_field(network::PortEmbedCertificates.CircuitIRNetwork,
        sources;disturbance=nothing,physical=true,domain=nothing)
    PortEmbedCertificates.native_ir_field(_ir_freeze_network(network),sources;
        disturbance,physical,domain)
end

function PortEmbedCertificates.native_ir_field(network::PortEmbedCertificates._NativeIRProofModel,
        sources;disturbance=nothing,physical=true,domain=nothing)
    p = PortEmbedCertificates
    length(sources)==length(network.source_names) ||
        throw(DimensionMismatch("one source family is required per native source"))
    physical isa Bool || throw(ArgumentError("physical must be Boolean"))
    w = disturbance===nothing ? ntuple(_ -> p.interval(0.),network.residual_dimension) :
        Tuple(_constitutive_lift(v) for v in disturbance)
    length(w)==network.residual_dimension || throw(DimensionMismatch("S-residual dimension"))
    n = size(network.channels.A,1)
    d = domain===nothing ? ntuple(_ -> p.interval(-floatmax(Float64),floatmax(Float64)),n) :
        Tuple(_constitutive_lift(v) for v in domain)
    length(d)==n || throw(DimensionMismatch("independent state domain dimension"))
    p.NativeIRField(network,Tuple(sources),w,physical,d,
        network.provenance*(physical ? "; physical declared family" : "; nominal native model"))
end

PortEmbedCertificates.hermite_field_domain(field::PortEmbedCertificates.NativeIRField) = field.domain
PortEmbedCertificates.hermite_field_provenance(field::PortEmbedCertificates.NativeIRField) = field.provenance
PortEmbedCertificates.hermite_field_assurance(field::PortEmbedCertificates.NativeIRField) =
    all(s -> PortEmbedCertificates._waveform_assurance(s)===:audited,field.sources) ?
        :audited : :assumed
PortEmbedCertificates.hermite_field_breakpoints(field::PortEmbedCertificates.NativeIRField) =
    Tuple(sort!(unique!([t for source in field.sources for t in
        PortEmbedCertificates.waveform_breakpoints(source)])))

function _ir_scalar_source_range(source,T)
    p = PortEmbedCertificates
    a,b = p.inf(T),p.sup(T)
    values = [p._waveform_value(source,a),p._waveform_value(source,b)]
    for (i,t) in enumerate(source.knots)
        a<t<=b || continue
        push!(values,p.interval(source.left[i]),p.interval(source.right[i]))
    end
    p.interval(minimum(p.inf,values),maximum(p.sup,values))
end

function _ir_sources(field,T)
    p = PortEmbedCertificates
    p.Interval{Float64}[_constitutive_enclosure(source isa p.ScalarWaveform ?
        _ir_scalar_source_range(source,T) : field.physical ? p.waveform_enclosure(source,T) :
        p.waveform_nominal_enclosure(source,T)) for source in field.sources]
end

function _ir_node_data(record,y,physical;derivatives=false,required=nothing)
    ir = record.ir
    parameters = physical ? map(b -> PortEmbedCertificates.interval(b...),record.parameter_bounds) :
        record.parameters
    needed = nothing
    values = if required===nothing
        CircuitDynamics._constitutive_execute(ir,y,parameters,
            _constitutive_lift,_constitutive_enclosure)
    else
        if hasproperty(record,:needed) && required===record.required
            needed = record.needed
        else
            needed = falses(length(ir.nodes))
            needed[collect(required)] .= true
            for i in reverse(eachindex(needed))
                needed[i] || continue
                needed[collect(ir.nodes[i].args)] .= true
            end
        end
        CircuitDynamics._constitutive_inputs(ir,y,parameters,
            _constitutive_lift,_constitutive_enclosure)
        result = Vector{Any}(nothing,length(ir.nodes))
        for (i,node) in enumerate(ir.nodes)
            (needed===nothing || needed[i]) || continue
            value = node.op===:coordinate ? y[node.value] :
                node.op===:parameter ? _constitutive_lift(parameters[node.value]) :
                node.op===:constant ? _constitutive_lift(node.value) :
                CircuitDynamics._constitutive_op(node,result,
                    _constitutive_lift,_constitutive_enclosure)
            result[i] = CircuitDynamics._constitutive_finite(_constitutive_enclosure(value))
        end
        result
    end
    derivatives || return values,nothing
    n = ir.ncoordinates
    d = Matrix{Any}(nothing,length(ir.nodes),n)
    for (i,node) in enumerate(ir.nodes)
        (needed===nothing || needed[i]) || continue
        if node.op===:coordinate
            d[i,node.value] = _constitutive_lift(1)
        elseif !isempty(node.args) && any(j -> any(k -> d[j,k]!==nothing,1:n),node.args)
            partials = CircuitDynamics._constitutive_partials(node,values,values[i],
                _constitutive_lift,_constitutive_enclosure)
            for k in 1:n, (j,arg) in enumerate(node.args)
                term = CircuitDynamics._constitutive_dmul(d[arg,k],partials[j],
                    _constitutive_enclosure)
                d[i,k] = CircuitDynamics._constitutive_dadd(d[i,k],term,
                    _constitutive_enclosure)
            end
        end
    end
    values,d
end

function _ir_nonlinear_data(field,local_box;derivatives=false)
    p = PortEmbedCertificates
    c = field.network.channels
    n = p.Interval{Float64}[]
    dn = zeros(p.Interval{Float64},size(c.Bn,2),length(local_box))
    row = 0
    for (i,record) in enumerate(field.network.devices)
        offset = c.local_offsets[i]
        indices = offset+1:c.local_offsets[i+1]
        required = record.required
        values,d = _ir_node_data(record,local_box[indices],field.physical;derivatives,required)
        for residual in record.analysis.residuals
            row += 1
            value = _ir_interval(residual.constant)
            for (id,scale) in residual.terms
                value += _ir_interval(scale)*values[id]
                if derivatives
                    for j in record.analysis.active
                        d[id,j]===nothing && continue
                        dn[row,offset+j] += _ir_interval(scale)*d[id,j]
                    end
                end
            end
            push!(n,_constitutive_enclosure(value))
        end
    end
    foreach(_constitutive_enclosure,dn)
    (;n,dn)
end

function _ir_lifting(field,T,X;derivatives=false)
    p = PortEmbedCertificates
    p._require_native_ir_network(field.network)
    c = field.network.channels
    x = [_constitutive_lift(v) for v in X]
    length(x)==size(c.A,1) || throw(DimensionMismatch("independent state box"))
    p._hermite_inside(x,field.domain) || _ir_refuse("native IR state box is outside its declared domain")
    time = _constitutive_lift(T)
    u,w = _ir_sources(field,time),collect(field.disturbance)
    z0 = c.Cz*x+c.Dzu*u+c.Dzw*w
    n,dn = _ir_nonlinear_data(field,z0;derivatives)
    z = z0+c.Dzn*n
    # Recheck the fully reconstructed coordinates, not only the active
    # residual inputs: unused nodes with log/sqrt/div domains remain obligations.
    for (i,record) in enumerate(field.network.devices)
        indices = c.local_offsets[i]+1:c.local_offsets[i+1]
        _ir_node_data(record,z[indices],field.physical;derivatives)
    end
    (;c,x,u,w,n,dn,z,z0)
end

function PortEmbedCertificates.hermite_field_value(field::PortEmbedCertificates.NativeIRField,T,X)
    data = _ir_lifting(field,T,X)
    c = data.c
    _constitutive_enclosure.(c.A*data.x+c.Bu*data.u+c.Bw*data.w+c.Bn*data.n)
end
function PortEmbedCertificates.hermite_field_jacobian(field::PortEmbedCertificates.NativeIRField,T,X)
    data = _ir_lifting(field,T,X;derivatives=true)
    _constitutive_enclosure.(data.c.A+data.c.Bn*data.dn*data.c.Cz)
end
function _ir_incident_value(d)
    _constitutive_enclosure.(d.c.Ca*d.x+d.c.Dau*d.u+d.c.Daw*d.w+d.c.Dan*d.n)
end
PortEmbedCertificates.ir_incident(field::PortEmbedCertificates.NativeIRField,T,X) =
    _ir_incident_value(_ir_lifting(field,T,X))
function PortEmbedCertificates.ir_observables(field::PortEmbedCertificates.NativeIRField,T,X)
    d = _ir_lifting(field,T,X)
    _constitutive_enclosure.(d.c.Cy*d.x+d.c.Dyu*d.u+d.c.Dyw*d.w+d.c.Dyn*d.n)
end
function _ir_incident_w_jacobian(d)
    _constitutive_enclosure.(d.c.Daw+d.c.Dan*d.dn*d.c.Dzw)
end
PortEmbedCertificates.ir_incident_jacobian_w(field::PortEmbedCertificates.NativeIRField,T,X) =
    _ir_incident_w_jacobian(_ir_lifting(field,T,X;derivatives=true))
function PortEmbedCertificates._ir_incident_evaluation(field::PortEmbedCertificates.NativeIRField,T,X)
    d = _ir_lifting(field,T,X;derivatives=true)
    (;value=_ir_incident_value(d),jacobian_w=_ir_incident_w_jacobian(d))
end
function PortEmbedCertificates._ir_observable_state_jacobian(field::PortEmbedCertificates.NativeIRField,T,X)
    d = _ir_lifting(field,T,X;derivatives=true)
    _constitutive_enclosure.(d.c.Cy+d.c.Dyn*d.dn*d.c.Cz)
end

function _ir_midpoint_snapshot(value)
    p = PortEmbedCertificates
    _constitutive_enclosure(value)
    point = p.mid(value)
    isfinite(point) && p.inf(value)<=point<=p.sup(value) ||
        _ir_refuse("native residual linearization needs a finite contained midpoint")
    point
end

function _ir_source_affine(field,T,a,b)
    p = PortEmbedCertificates
    isdefined(p,:_waveform_nominal_slope_enclosure) || return nothing
    alpha,slope = Float64[],Float64[]
    error = p.Interval{Float64}[]
    offset = p.interval(0.,p.sup(p._hermite_interval(b-a)))
    for source in field.sources
        derivative = p._waveform_nominal_slope_enclosure(source,T)
        derivative===nothing && return nothing
        derivative = _constitutive_enclosure(derivative)
        initial = _constitutive_enclosure(p.waveform_nominal_enclosure(source,
            p._hermite_interval(a)))
        value,rate = _ir_midpoint_snapshot(initial),_ir_midpoint_snapshot(derivative)
        mismatch = (initial-p.interval(value))+
            (derivative-p.interval(rate))*offset
        field.physical && (mismatch += p._waveform_difference(source,T))
        push!(alpha,value)
        push!(slope,rate)
        push!(error,_constitutive_enclosure(mismatch))
    end
    (;alpha,slope,error)
end

function _ir_cubic_controls(h,cell,row,a,b,derivative)
    p = PortEmbedCertificates
    left,right = p._hermite_cell(h,cell)
    controls = p._hermite_restrict(p._hermite_controls(h,cell,row,derivative),
        (a-left)/(right-left),(b-left)/(right-left))
    length(controls)==1 && return ntuple(_ -> only(controls),4)
    derivative || return controls
    (controls[1],(controls[1]+2controls[2])/3,
        (2controls[2]+controls[3])/3,controls[3])
end

# The scalar controls and all endpoint arithmetic remain rational until the
# complete affine defect coefficient has been formed. Bernstein convex hulls
# then bound the polynomial without losing the shared-time cancellation.
function _ir_affine_defect(h,cell,a,b,A,B,constant,source)
    p = PortEmbedCertificates
    states = [_ir_cubic_controls(h,cell,i,a,b,false) for i in 1:h.dimension]
    rates = [_ir_cubic_controls(h,cell,i,a,b,true) for i in 1:h.dimension]
    inputs = [ntuple(k -> _IRRational(value)+_IRRational(rate)*(b-a)*(k-1)/3,4)
        for (value,rate) in zip(source.alpha,source.slope)]
    function accumulate(lo,hi,coefficient,value)
        lower,upper = _IRRational(p.inf(coefficient)),_IRRational(p.sup(coefficient))
        value<0 && ((lower,upper)=(upper,lower))
        lo+lower*value,hi+upper*value
    end
    result = p.Interval{Float64}[]
    for i in 1:h.dimension
        lowers,uppers = _IRRational[],_IRRational[]
        for k in 1:4
            lower,upper = -rates[i][k],-rates[i][k]
            lower,upper = accumulate(lower,upper,constant[i],one(_IRRational))
            for j in axes(A,2)
                lower,upper = accumulate(lower,upper,A[i,j],states[j][k])
            end
            for j in axes(B,2)
                lower,upper = accumulate(lower,upper,B[i,j],inputs[j][k])
            end
            push!(lowers,lower)
            push!(uppers,upper)
        end
        lo,hi = _ir_interval(minimum(lowers)),_ir_interval(maximum(uppers))
        push!(result,_constitutive_enclosure(p.interval(p.inf(lo),p.sup(hi))))
    end
    result
end

function _ir_hermite_residual_enclosure(field,h,cell,a,b,H,D)
    p = PortEmbedCertificates
    T = p._hermite_time_interval(a,b)
    source = _ir_source_affine(field,T,a,b)
    source===nothing && return p.hermite_field_value(field,T,H)-D
    data = _ir_lifting(field,T,H;derivatives=true)
    c = data.c
    center = p.interval.(_ir_midpoint_snapshot.(data.z0))
    jacobian = p.interval.(_ir_midpoint_snapshot.(data.dn))
    ncenter = _ir_nonlinear_data(field,center).n
    affine_A = c.A+c.Bn*jacobian*c.Cz
    affine_B = c.Bu+c.Bn*jacobian*c.Dzu
    affine_W = c.Bw+c.Bn*jacobian*c.Dzw
    constant = c.Bn*(ncenter-jacobian*center)
    remainder = c.Bn*((data.dn-jacobian)*(data.z0-center))
    for value in (affine_A,affine_B,affine_W,constant,remainder)
        foreach(_constitutive_enclosure,value)
    end
    polynomial = _ir_affine_defect(h,cell,a,b,affine_A,affine_B,constant,source)
    _constitutive_enclosure.(polynomial+remainder+
        affine_B*source.error+affine_W*data.w)
end

PortEmbedCertificates._hermite_residual_enclosure(
    field::PortEmbedCertificates.NativeIRField,h,cell,a,b,H,D) =
    _ir_hermite_residual_enclosure(field,h,cell,a,b,H,D)

function PortEmbedCertificates.circuitdynamics_ir_transient(network::PortEmbedCertificates.CircuitIRNetwork,
        times;sources,solver_options=(;))
    p = PortEmbedCertificates
    p._require_native_ir_network(network)
    length(sources)==length(network.source_names) || throw(DimensionMismatch("native source count"))
    t = [p._delay_exact_float(x,"sample time";nonnegative=true) for x in times]
    length(t)>=2 && first(t)==0 && all(>(0),diff(t)) ||
        throw(ArgumentError("times must increase strictly from zero"))
    corners = sort!(unique!([Float64(x) for s in sources for x in p.waveform_breakpoints(s)
        if 0<x<last(t)]))
    t = sort!(unique!([t;corners]))
    solver_options isa NamedTuple &&
        isempty(intersect(keys(solver_options),(:initial,:waveforms,:breakpoints,
            :save,:optimize,:projection))) ||
        throw(ArgumentError("native source, initialization and coordinate retention options are controlled"))
    waveforms = Dict{String,Function}(name=>(let source=source
        time -> p.waveform_nominal(source,time)
    end) for (name,source) in zip(network.source_names,sources))
    for name in network.linear.zero_sources
        waveforms[name] = _ -> 0.
    end
    c = network.compiled
    initial = isempty(c.storage_names) ? nothing : Dict(name=>0. for name in c.storage_names)
    options = merge((;reltol=1e-7,vntol=1e-10,trtol=1,energy=false),solver_options)
    result = CircuitDynamics.solve_transient(c,t;initial,waveforms,breakpoints=corners,
        save=:all,optimize=:none,projection=:all,options...)
    indices = [searchsortedfirst(result.time,time) for time in t]
    all(j -> indices[j]<=length(result.time) && result.time[indices[j]]==t[j],eachindex(t)) ||
        _ir_refuse("native solve did not retain requested sample times")
    states = network.state_map*result.state[:,indices]
    values = reduce(vcat,map(network.observables) do observable
        column = _network_observable_values(result,observable)
        reshape(column[indices],1,:)
    end)
    all(isfinite,states) && all(isfinite,values) || _ir_refuse("nonfinite native snapshots")
    field = p.native_ir_field(network,sources;physical=false)
    rates = hcat((Float64[p.mid(v) for v in p.hermite_field_value(field,
        p.interval(time),p.interval.(states[:,j]))] for (j,time) in enumerate(t))...)
    reconstruction = p.HermiteTrace(t,states,rates;provenance="original native closed-IR solve; independently checked field rates")
    p._require_native_ir_network(network)
    (;times=t,states,values,result,backend=:CircuitDynamics,reconstruction,
        source_names=copy(network.source_names),network_snapshot=network.snapshot)
end
