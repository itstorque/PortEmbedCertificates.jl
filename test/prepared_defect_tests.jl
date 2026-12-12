using Test, LinearAlgebra, IntervalArithmetic, PortEmbedCertificates
const PD = PortEmbedCertificates
const PREPARED_RESIDUAL_CALLS = Ref(0)
const PREPARED_JACOBIAN_CALLS = Ref(0)

struct PreparedResidualField <: AbstractHermiteField
    forcing::Float64
end

PD.hermite_field_domain(::PreparedResidualField) = (interval(-2., 2.),)
PD.hermite_field_provenance(::PreparedResidualField) = "audited affine test field"
PD.hermite_field_assurance(::PreparedResidualField) = :audited
PD.hermite_field_value(field::PreparedResidualField, T, X) =
    [interval(field.forcing)-X[1]]
function PD.hermite_field_jacobian(::PreparedResidualField, T, X)
    PREPARED_JACOBIAN_CALLS[] += 1
    fill(interval(-1.), 1, 1)
end
function PD._hermite_residual_enclosure(field::PreparedResidualField, h, cell, a, b, H, D)
    PREPARED_RESIDUAL_CALLS[] += 1
    PD._hermite_field_vector(field, PD._hermite_time_interval(a, b), H)-D
end

@testset "candidate-independent defect is checked once per exact subcell" begin
    h = HermiteTrace([0., 1.], zeros(1, 2), zeros(1, 2))
    for transport in (:step, :history), forcing in (0., .25)
        PREPARED_RESIDUAL_CALLS[] = PREPARED_JACOBIAN_CALLS[] = 0
        tube = validate_reachable_trace(h, PreparedResidualField(forcing);
            subdivisions=8, transport, nonnegative=:off)
        @test tube.status === :trusted
        @test length(tube.cells) == 8
        @test PREPARED_RESIDUAL_CALLS[] == 8
        @test PREPARED_JACOBIAN_CALLS[] >= 8
        @test all(cell -> all(isguaranteed, cell.residual), tube.cells)
        for t in (0., .125, .5, .875, 1.)
            bound = only(state_enclosure(tube, t))
            exact = BigFloat(forcing)*(1-exp(-BigFloat(t)))
            @test inf(bound) <= exact <= sup(bound)
        end
        @test verify_certificate(tube)
        @test PREPARED_RESIDUAL_CALLS[] == 16
        @test PREPARED_JACOBIAN_CALLS[] >= 16
    end
end

@testset "unprepared private operator remains equivalent" begin
    h = HermiteTrace([0., 1.], zeros(1, 2), zeros(1, 2))
    field = PreparedResidualField(.25)
    a, b = PD._hermite_cell(h, 1)
    H = PD._hermite_range(h, 1, a, b, false)
    D = PD._hermite_range(h, 1, a, b, true)
    R = PD._hermite_checked_residual(field, h, 1, a, b, H, D)
    candidate = [interval(-.1, .1)]
    PREPARED_RESIDUAL_CALLS[] = PREPARED_JACOBIAN_CALLS[] = 0
    prepared = PD._tube_operator(field, PD.hermite_field_domain(field),
        a, b, candidate, H, D, R)
    unprepared = PD._tube_operator(h, field, PD.hermite_field_domain(field),
        1, a, b, candidate)
    @test PREPARED_RESIDUAL_CALLS[] == 1
    @test PREPARED_JACOBIAN_CALLS[] == 2
    @test all(size(x) == size(y) &&
        all(isequal_interval(a, b) for (a, b) in zip(x, y))
        for (x, y) in zip(prepared, unprepared))
end
