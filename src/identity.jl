function write_numeric(io, x::Real)
    write(io,Float64(x))
end
function write_numeric(io,x::Interval)
    write(io,Float64(inf(x)),Float64(sup(x)))
end
function write_numeric(io,x::Complex)
    write_numeric(io,real(x))
    write_numeric(io,imag(x))
end
function write_numeric(io,x::AbstractArray)
    write(io,Int64(ndims(x)))
    for dimension in size(x)
        write(io,Int64(dimension))
    end
    for entry in x
        write_numeric(io,entry)
    end
end

function trace_digest(embedding,certificate,times,centers,radii,segments,
                      valid_until,tolerance,beta,margin,source_voltage,output_limit)
    io = IOBuffer()
    for matrix in (embedding.A,embedding.Bu,embedding.Bw,embedding.Ca,
                   embedding.Dau,embedding.Daw,embedding.Ly,embedding.Jy,embedding.Ky)
        write_numeric(io,matrix)
    end
    model, data, assumptions = certificate.model, certificate.data, certificate.assumptions
    for array in (model.A,model.B,model.C,model.D,model.z0,data.frequency_hz,
                  data.s,data.radius,data.z0,certificate.envelope,times,centers,radii,segments)
        write_numeric(io,array)
    end
    for scalar in (assumptions.sigma,assumptions.shifted_bound,
                   assumptions.feedthrough_radius,certificate.gamma2,certificate.gamma21,
                   certificate.eta,valid_until,tolerance,beta,margin,source_voltage,output_limit)
        write_numeric(io,scalar)
    end
    write(io,assumptions.passive,Int64(ncodeunits(assumptions.provenance)),assumptions.provenance)
    tail = assumptions.tail
    write(io,tail!==nothing)
    if tail!==nothing
        for scalar in (tail.C,tail.p,tail.omega_ref,tail.starts_at)
            write_numeric(io,scalar)
        end
    end
    bytes2hex(sha256(take!(io)))
end

function trace_digest(trace::CertifiedTrace)
    trace_digest(trace.embedding,trace.scattering,trace.times,trace.centers,
        trace.radii,trace.segment_radii,trace.valid_until,trace.tolerance,
        trace.beta,trace.loop_margin,trace.source_voltage,trace.output_limit)
end
