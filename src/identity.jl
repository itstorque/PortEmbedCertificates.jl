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

function nominal_digest(model::RationalScattering)
    io = IOBuffer()
    write(io,"PortEmbedCertificates nominal realization v1")
    for array in (model.A,model.B,model.C,model.D,model.z0)
        write_numeric(io,array)
    end
    bytes2hex(sha256(take!(io)))
end

function _embedding_digest(matrices,nominal_snapshot)
    io = IOBuffer()
    write(io,"PortEmbedCertificates bound embedding v1")
    for matrix in matrices
        write_numeric(io,matrix)
    end
    write(io,nominal_snapshot !== nothing)
    if nominal_snapshot !== nothing
        write(io,Int64(ncodeunits(nominal_snapshot)),nominal_snapshot)
    end
    bytes2hex(sha256(take!(io)))
end

function _embedding_digest(embedding::Embedding)
    matrices = (getfield(embedding,name) for name in
        (:A,:Bu,:Bw,:Ca,:Dau,:Daw,:Ly,:Jy,:Ky))
    _embedding_digest(matrices,embedding.nominal_snapshot)
end

function _embedding_identity_matches(embedding::Embedding,certificate::AbstractScatteringCertificate)
    embedding.nominal_snapshot !== nothing &&
        embedding.nominal_snapshot == nominal_digest(certificate.model) &&
        embedding.snapshot == _embedding_digest(embedding)
end

function _require_embedding_identity(embedding::Embedding,certificate::AbstractScatteringCertificate)
    embedding.nominal_snapshot === nothing &&
        throw(VerificationError("embedding has no nominal binding; use embed_environment or supply nominal"))
    embedding.snapshot == _embedding_digest(embedding) ||
        throw(VerificationError("embedding matrices changed after construction"))
    embedding.nominal_snapshot == nominal_digest(certificate.model) ||
        throw(VerificationError("embedding and scattering certificate use different nominal models or references"))
    nothing
end

function _write_scattering_identity(io,certificate::ScatteringCertificate)
    model, data, assumptions = certificate.model, certificate.data, certificate.assumptions
    for array in (model.A,model.B,model.C,model.D,model.z0,data.frequency_hz,
                  data.s,data.radius,data.z0,certificate.envelope)
        write_numeric(io,array)
    end
    for scalar in (assumptions.sigma,assumptions.shifted_bound,
                   assumptions.feedthrough_radius,certificate.gamma2,certificate.gamma21,
                   certificate.eta)
        write_numeric(io,scalar)
    end
    write(io,assumptions.passive,assumptions.reciprocal,
        Int64(ncodeunits(assumptions.provenance)),assumptions.provenance)
    tail = assumptions.tail
    write(io,tail!==nothing)
    if tail!==nothing
        for scalar in (tail.C,tail.p,tail.omega_ref,tail.starts_at)
            write_numeric(io,scalar)
        end
    end
    shifted = assumptions.shifted_residual
    write(io,shifted!==nothing)
    if shifted!==nothing
        write_numeric(io,shifted.sigma1)
        write_numeric(io,shifted.l2_frobenius)
        write(io,Int64(ncodeunits(shifted.provenance)),shifted.provenance)
    end
end

function scattering_digest(certificate::AbstractScatteringCertificate)
    io = IOBuffer()
    _write_scattering_identity(io,certificate)
    for text in (string(certificate.status),certificate.reason)
        write(io,Int64(ncodeunits(text)),text)
    end
    bytes2hex(sha256(take!(io)))
end

function _require_scattering_identity(certificate::AbstractScatteringCertificate)
    scattering_digest(certificate)==certificate.snapshot ||
        throw(VerificationError("scattering certificate inputs or bounds changed after construction"))
end

function _replay_scattering(certificate::ScatteringCertificate)
    _require_scattering_identity(certificate)
    fresh = certify_scattering(certificate.data,certificate.model,certificate.assumptions)
    fresh.snapshot == certificate.snapshot ||
        throw(VerificationError("scattering bounds do not match independently replayed evidence"))
    fresh
end

_shifted_residual(certificate::ScatteringCertificate) = certificate.assumptions.shifted_residual
_scattering_sigma(certificate::ScatteringCertificate) = certificate.assumptions.sigma

function _dc_residual_bound(certificate::ScatteringCertificate)
    residual = _complex_enclosure(certificate.data.s[:,:,1]) -
               interval_response(certificate.model,interval(0.))
    min(certificate.gamma2,
        sup(interval(norm_upper(residual))+interval(certificate.data.radius[1])))
end

function verify_certificate(certificate::ScatteringCertificate)
    certificate.status == :bounded &&
        scattering_digest(certificate)==certificate.snapshot || return false
    fresh = certify_scattering(certificate.data,certificate.model,certificate.assumptions)
    fresh.status == :bounded && fresh.snapshot==certificate.snapshot
end

function trace_digest(embedding,certificate,times,centers,radii,segments,
                      valid_until,tolerance,beta,margin,source_voltage,output_limit,
                      bound_method=:energy)
    io = IOBuffer()
    for matrix in (embedding.A,embedding.Bu,embedding.Bw,embedding.Ca,
                   embedding.Dau,embedding.Daw,embedding.Ly,embedding.Jy,embedding.Ky)
        write_numeric(io,matrix)
    end
    for text in (something(embedding.nominal_snapshot,""),embedding.snapshot)
        write(io,Int64(ncodeunits(text)),text)
    end
    _write_scattering_identity(io,certificate)
    for array in (times,centers,radii,segments)
        write_numeric(io,array)
    end
    for scalar in (valid_until,tolerance,beta,margin,source_voltage,output_limit)
        write_numeric(io,scalar)
    end
    method = string(bound_method)
    write(io,Int64(ncodeunits(method)),method)
    bytes2hex(sha256(take!(io)))
end

function trace_digest(trace::CertifiedTrace)
    trace_digest(trace.embedding,trace.scattering,trace.times,trace.centers,
        trace.radii,trace.segment_radii,trace.valid_until,trace.tolerance,
        trace.beta,trace.loop_margin,trace.source_voltage,trace.output_limit,trace.bound_method)
end
