module SerializationPerformanceTests

using Test, SHA, IntervalArithmetic, PortEmbedCertificates, CircuitDynamics

const P = PortEmbedCertificates
# Independent copies of the pre-memoization encoding, including dictionary
# ordering and the existing endpoint-only interval representation.
function legacy_delay_write(io, value::AbstractString)
    write(io, UInt8(1), Int64(ncodeunits(value)), value)
end
legacy_delay_write(io, value::Symbol) = legacy_delay_write(io, string(value))
legacy_delay_write(io, ::Nothing) = write(io, UInt8(2))
legacy_delay_write(io, value::Bool) = write(io, UInt8(3), value)
function legacy_delay_write(io, value::Interval)
    write(io, UInt8(4))
    write(io, Float64(inf(value)), Float64(sup(value)))
end
function legacy_delay_write(io, value::Real)
    write(io, UInt8(5))
    legacy_delay_write(io, string(typeof(value)))
    write(io, value)
end
function legacy_delay_write(io, value::Complex)
    write(io, UInt8(6))
    legacy_delay_write(io, real(value))
    legacy_delay_write(io, imag(value))
end
function legacy_delay_write(io, value::AbstractArray)
    write(io, UInt8(7), Int64(ndims(value)))
    legacy_delay_write(io, string(eltype(value)))
    for dimension in size(value)
        write(io, Int64(dimension))
    end
    for entry in value
        legacy_delay_write(io, entry)
    end
end
function legacy_keys(value, writer)
    sort!(collect(keys(value)); by=key -> begin
        io = IOBuffer()
        legacy_delay_write(io, string(typeof(key)))
        writer(io, key)
        bytes2hex(take!(io))
    end)
end
function legacy_delay_write(io, value::AbstractDict)
    legacy_delay_write(io, ("dictionary", string(typeof(value)), length(value)))
    for key in legacy_keys(value, legacy_delay_write)
        legacy_delay_write(io, string(typeof(key)))
        legacy_delay_write(io, key)
        legacy_delay_write(io, value[key])
    end
end
function legacy_delay_write(io, value)
    write(io, UInt8(8))
    legacy_delay_write(io, string(typeof(value)))
    for name in fieldnames(typeof(value))
        legacy_delay_write(io, name)
        legacy_delay_write(io, getfield(value, name))
    end
end

function legacy_nonlinear_write(io, value::Rational)
    legacy_delay_write(io, "exact rational")
    legacy_delay_write(io, string(numerator(value); base=16))
    legacy_delay_write(io, string(denominator(value); base=16))
end
legacy_nonlinear_write(io, value::Union{Number,AbstractString,Symbol,Nothing}) =
    legacy_delay_write(io, value)
function legacy_nonlinear_write(io, value::AbstractArray)
    legacy_delay_write(io, ("array", size(value), string(eltype(value))))
    for entry in value
        legacy_nonlinear_write(io, entry)
    end
end
function legacy_nonlinear_write(io, value::AbstractDict)
    legacy_delay_write(io, ("dictionary", string(typeof(value)), length(value)))
    for key in legacy_keys(value, legacy_nonlinear_write)
        legacy_delay_write(io, string(typeof(key)))
        legacy_nonlinear_write(io, key)
        legacy_nonlinear_write(io, value[key])
    end
end
function legacy_nonlinear_write(io, value)
    legacy_delay_write(io, string(typeof(value)))
    for name in fieldnames(typeof(value))
        legacy_delay_write(io, name)
        legacy_nonlinear_write(io, getfield(value, name))
    end
end

function serialization_bytes(writer, value; cached=false)
    buffer = IOBuffer()
    writer(cached ? P._identity_io(buffer) : buffer, value)
    take!(buffer)
end
legacy_digest(writer, value) = bytes2hex(sha256(serialization_bytes(writer, value)))

struct NestedRecord{T}
    label::String
    payload::T
end

const TYPE_SHOW_CALLS = Ref(0)
struct CountedTypeName
    id::Int
end
function Base.show(io::IO, ::Type{CountedTypeName})
    TYPE_SHOW_CALLS[] += 1
    print(io, "SerializationPerformanceTests.CountedTypeName")
end

@testset "Proof serialization bytes and digests are unchanged" begin
    decorated = [interval(-1., 2., d) for d in (com, dac, def, trv)]
    values = Any[
        nothing, true, false, "µ-port λ", :terminal, Int8(-2), UInt128(17),
        -0.0, Float32(1.25), Inf, NaN, 1.5-2.0im,
        interval(-Inf, Inf), emptyinterval(Float64), decorated,
        zeros(Float64, 0, 3), reshape(collect(1:12), 2, 2, 3),
        Real[1, 2.0, interval(3., 4.)], Union{Int,Float64}[1, 2.5],
        fill((state=interval(-.1, .2), label=:x), 2),
        NestedRecord("owned", (matrix=[1. 2.; 3. 4.], nested=(nothing, :x))),
        Dict{Any,Any}(
            "1" => [1., 2.], 1 => (:integer, nothing), :one => decorated,
            (1, "x") => NestedRecord("keyed", (interval(0., 1.), true))),
    ]
    for (writer, legacy) in ((P._delay_write, legacy_delay_write),
                              (P._nonlinear_write, legacy_nonlinear_write))
        for value in values
            expected = serialization_bytes(legacy, value)
            actual = serialization_bytes(writer, value; cached=true)
            @test actual == expected
            @test serialization_bytes(writer, value) == expected
            @test sha256(actual) == sha256(expected)
        end
        pairs = [:a => Any[1, 2.], "a" => Any[:x, nothing], (2, :b) => decorated]
        forward = Dict{Any,Any}(pairs)
        backward = Dict{Any,Any}(reverse(pairs))
        @test serialization_bytes(writer, forward; cached=true) ==
            serialization_bytes(legacy, backward)
    end
    rationals = (big(2)^200 // big(17), -3//7, Rational{BigInt}[1//3, 5//9])
    @test serialization_bytes(P._nonlinear_write, rationals; cached=true) ==
        serialization_bytes(legacy_nonlinear_write, rationals)
    @test P._tube_digest(rationals) == legacy_digest(legacy_nonlinear_write, rationals)

    payload = (values, Dict(:rational => rationals))
    @test P._tube_digest(payload) == legacy_digest(legacy_nonlinear_write, payload)
    @test P._nonlinear_reconstruction_digest(values, rationals) ==
        legacy_digest(legacy_nonlinear_write, (values, rationals))
    @test P._native_ir_proof_digest(payload) == legacy_digest(
        legacy_nonlinear_write, ("immutable native IR mathematical model v1", payload))
end

@testset "Type-name memoization is bounded and call-scoped" begin
    for writer in (P._delay_write, P._nonlinear_write)
        for value in (fill(CountedTypeName(1), 16),
                      Dict{Any,Any}(CountedTypeName(1) => CountedTypeName(2),
                                    CountedTypeName(3) => CountedTypeName(4)))
            TYPE_SHOW_CALLS[] = 0
            serialization_bytes(writer, value; cached=true)
            @test TYPE_SHOW_CALLS[] == 1
            serialization_bytes(writer, value; cached=true)
            @test TYPE_SHOW_CALLS[] == 2
        end
    end
    value = fill(CountedTypeName(1), 16)
    # Wrapper tuple type names also contain the element's type name.
    for (digest, expected_calls) in (
            (P._tube_digest, 1),
            (P._native_ir_proof_digest, 2),
            (x -> P._nonlinear_reconstruction_digest(x, nothing), 2),
            (x -> P._delay_data_digest(x, x, 0., "test"), 1))
        TYPE_SHOW_CALLS[] = 0
        first_digest = digest(value)
        @test TYPE_SHOW_CALLS[] == expected_calls
        @test digest(value) == first_digest
        @test TYPE_SHOW_CALLS[] == 2expected_calls
    end
    first_io, second_io = P._identity_io(IOBuffer()), P._identity_io(IOBuffer())
    @test get(first_io, :pec_type_names, nothing) !== get(second_io, :pec_type_names, nothing)
    @test isempty(get(second_io, :pec_type_names, nothing))
    @test (@inferred P._identity_type_name(first_io, Int)) == string(Int)
    @test (@inferred P._identity_type_name(first_io, Union{Int,Float64})) ==
        string(Union{Int,Float64})
    @test (@inferred P._identity_type_name(first_io, Array)) == string(Array)
end

@testset "Large native IR names retain their exact encoding" begin
    nodes = ntuple(96) do i
        i == 1 ? (op=:coordinate, args=(), value=1) :
        iseven(i) ? (op=:constant, args=(), value=Float64(i)) :
        (op=:add, args=(i-1, i-2), value=nothing)
    end
    ir = CircuitDynamics.ConstitutiveIR((version=1, ncoordinates=1,
        parameter_names=(), nodes, q_outputs=(1,), f_outputs=(95,)))
    @test ncodeunits(string(typeof(ir))) > 4000
    payload = (graphs=fill(ir, 4), parameters=(interval(.5, 1., def),),
        nested=Dict{Any,Any}(:ir => ir, "ir" => (ir, ir)))
    for (writer, legacy) in ((P._delay_write, legacy_delay_write),
                              (P._nonlinear_write, legacy_nonlinear_write))
        @test serialization_bytes(writer, payload; cached=true) ==
            serialization_bytes(legacy, payload)
    end
    @test P._native_ir_proof_digest(payload) == legacy_digest(
        legacy_nonlinear_write, ("immutable native IR mathematical model v1", payload))
    io = P._identity_io(IOBuffer())
    @test (@inferred P._identity_type_name(io, typeof(ir))) == string(typeof(ir))
    @test P._identity_type_name(io, typeof(ir)) === P._identity_type_name(io, typeof(ir))
end

@testset "Fresh digests still detect mutations" begin
    values = [interval(-.1, .2), interval(.3, .4, def)]
    dictionary = Dict{Any,Any}(:values => values, "state" => [1. 2.; 3. 4.])
    before = P._tube_digest(dictionary)
    @test before == legacy_digest(legacy_nonlinear_write, dictionary)
    values[1] = interval(-.2, .2)
    @test P._tube_digest(dictionary) != before
    @test P._tube_digest(dictionary) == legacy_digest(legacy_nonlinear_write, dictionary)
    values[1] = interval(-.1, .2)
    @test P._tube_digest(dictionary) == before
    dictionary["state"][1] += 1.
    @test P._tube_digest(dictionary) != before
    dictionary["state"][1] -= 1.
    dictionary[:new_domain] = (interval(-1., 1.),)
    @test P._tube_digest(dictionary) != before

    raw = P.ScatteringData([0., 1.], zeros(ComplexF64, 1, 1, 2); radius=1e-12, z0=[1.])
    data = P.deembed_exact_common_delay(raw, 0.; provenance="serialization regression")
    buffer = IOBuffer()
    legacy_delay_write(buffer, "PortEmbedCertificates exact common delay data v1")
    for value in (data.raw, data.core, data.delay, data.provenance)
        legacy_delay_write(buffer, value)
    end
    @test data.snapshot == bytes2hex(sha256(take!(buffer)))
    @test P.verify_certificate(data)
    raw.s[1] = .25+0im
    @test !P.verify_certificate(data)
end

end
