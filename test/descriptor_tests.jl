using Test
using LinearAlgebra
using IntervalArithmetic
using PortEmbedCertificates

const DESCRIPTOR_PEC = PortEmbedCertificates
if !isdefined(DESCRIPTOR_PEC,:VerifiedDescriptorReduction)
    Base.include(DESCRIPTOR_PEC,joinpath(@__DIR__,"..","src","descriptor.jl"))
end
const descriptor_reduce = DESCRIPTOR_PEC.reduce_linear_descriptor
const descriptor_verify = DESCRIPTOR_PEC.verify_certificate
const DescriptorQ = Rational{BigInt}

descriptor_contains(I,X) = size(I) == size(X) &&
    all(inf(I[i]) <= X[i] <= sup(I[i]) for i in eachindex(I))

function descriptor_exact_oracle(r)
    s = r.inputs
    F,B,C,D = (DescriptorQ.(x) for x in (s.F,s.B,s.C,s.D))
    f,b,c = r.L*F*r.T,r.L*B,C*r.T
    dd,aa = 1:r.rank,(r.rank+1):size(s.E,1)
    inverse = inv(f[aa,aa])
    qx,qu = inverse*f[aa,dd],inverse*b[aa,:]
    return (;A=f[dd,dd]-f[dd,aa]*qx,B=b[dd,:]-f[dd,aa]*qu,
        C=c[:,dd]-c[:,aa]*qx,D=D-c[:,aa]*qu,
        R_x=r.T[:,dd]-r.T[:,aa]*qx,R_u=-r.T[:,aa]*qu)
end

function descriptor_check_exact(r)
    @test descriptor_verify(r)
    @test r.L*r.inputs.E*r.T == r.normalized_E
    @test det(r.L) != 0 && det(r.T) != 0
    @test r.normalized_E == Matrix(Diagonal(
        [DescriptorQ(i <= r.rank) for i in 1:size(r.inputs.E,1)]))
    oracle = descriptor_exact_oracle(r)
    for name in keys(oracle)
        @test descriptor_contains(getfield(r,name),getfield(oracle,name))
    end
    s = r.inputs
    E,F,B,C,D = (DescriptorQ.(x) for x in (s.E,s.F,s.B,s.C,s.D))
    @test E*oracle.R_x*oracle.A == F*oracle.R_x
    @test E*oracle.R_x*oracle.B == F*oracle.R_u+B
    @test iszero(E*oracle.R_u)
    @test C*oracle.R_x == oracle.C
    @test C*oracle.R_u+D == oracle.D
    return oracle
end

@testset "Exact-rank descriptor reduction" begin
    @testset "Ordinary ODE and exact reconstruction" begin
        E = [2 1;3 4]
        F = [-2 1;0 -4]
        B = [1 0;2 1]
        C = [1 2]
        D = zeros(Int,1,2)
        r = descriptor_reduce(E,F,B,C,D)
        oracle = descriptor_check_exact(r)
        @test r.rank == 2
        @test size(r.algebraic_inverse) == (0,0)
        @test descriptor_contains(r.A,inv(DescriptorQ.(E))*F)
        @test descriptor_contains(r.B,inv(DescriptorQ.(E))*B)
        @test oracle.R_x == Matrix{DescriptorQ}(I,2,2)
        @test iszero(oracle.R_u)
        @test descriptor_reduce(E,F,B,C,D).snapshot == r.snapshot
        @test descriptor_check_exact(descriptor_reduce([0 2;3 0],F,B,C,D)) !== nothing
    end

    @testset "Pure algebraic and empty systems" begin
        E,F,B,C,D = zeros(Int,2,2),[-2 1;1 -3],[1 2;3 4],[1 2],[5 6]
        r = descriptor_reduce(E,F,B,C,D)
        oracle = descriptor_check_exact(r)
        @test r.rank == 0
        @test size(r.A) == (0,0)
        @test size(r.B) == (0,2)
        @test size(r.C) == (1,0)
        @test oracle.R_u == -inv(DescriptorQ.(F))*B
        @test oracle.D == D-C*inv(DescriptorQ.(F))*B
        empty_system = descriptor_reduce(zeros(0,0),zeros(0,0),zeros(0,2),
                                         zeros(3,0),ones(3,2))
        @test descriptor_verify(empty_system)
        @test empty_system.rank == 0
        @test descriptor_contains(empty_system.D,ones(3,2))
        @test descriptor_verify(descriptor_reduce(ones(1,1),-ones(1,1),
                                  zeros(1,0),zeros(0,1),zeros(0,0)))
    end

    @testset "Mixed non-diagonal singular descriptors" begin
        E = [0 0 0;0 2 4;0 4 8]
        r = descriptor_reduce(E,-Matrix{Int}(I,3,3),[1 2;3 4;5 6],
                              [1 2 3;0 1 0],zeros(Int,2,2))
        @test r.rank == 1
        descriptor_check_exact(r)
        left = DescriptorQ.([1 1 0;0 1 1;1 0 0])
        right = DescriptorQ.([0 1 1;1 0 1;1 1 1])
        base_E = DescriptorQ.([1 0 0;0 1 0;0 0 0])
        base_F = DescriptorQ.([-2 1 1;0 -3 2;1 -1 -4])
        base_B = DescriptorQ.([1 0;2 1;3 -1])
        base_C = DescriptorQ.([1 0 2;0 1 -1])
        E = inv(left)*base_E*inv(right)
        F,B,C,D = inv(left)*base_F*inv(right),inv(left)*base_B,
                    base_C*inv(right),DescriptorQ.([0 1;2 0])
        r = descriptor_reduce(E,F,B,C,D)
        @test r.rank == 2
        descriptor_check_exact(r)
        setprecision(256) do
            f = BigFloat.(r.L)*BigFloat.(F)*BigFloat.(r.T)
            b = BigFloat.(r.L)*BigFloat.(B)
            c = BigFloat.(C)*BigFloat.(r.T)
            dd,aa = 1:r.rank,(r.rank+1):size(E,1)
            inverse = inv(f[aa,aa])
            @test descriptor_contains(r.A,f[dd,dd]-f[dd,aa]*inverse*f[aa,dd])
            @test descriptor_contains(r.B,b[dd,:]-f[dd,aa]*inverse*b[aa,:])
            @test descriptor_contains(r.C,c[:,dd]-c[:,aa]*inverse*f[aa,dd])
            @test descriptor_contains(r.D,BigFloat.(D)-c[:,aa]*inverse*b[aa,:])
            zd,u = BigFloat.([1//7,-2//3]),BigFloat.([2//5,-4//9])
            oracle = descriptor_exact_oracle(r)
            x = BigFloat.(oracle.R_x)*zd+BigFloat.(oracle.R_u)*u
            xd = BigFloat.(oracle.R_x)*
                (BigFloat.(oracle.A)*zd+BigFloat.(oracle.B)*u)
            @test norm(BigFloat.(E)*xd-BigFloat.(F)*x-BigFloat.(B)*u) < big"1e-70"
            @test descriptor_contains(r.C*DESCRIPTOR_PEC.ivmatrix(reshape(zd,:,1))+
                r.D*DESCRIPTOR_PEC.ivmatrix(reshape(u,:,1)),
                reshape(BigFloat.(C)*x+BigFloat.(D)*u,:,1))
        end
    end

    @testset "Tiny exact pivots and coupled rational capacitances" begin
        tiny = 1e-250
        E = [tiny 0.;0. 1.]
        r = descriptor_reduce(E,-E,ones(2,1),ones(1,2),zeros(1,1))
        @test r.rank == 2
        @test r.inputs.E[1,1] == DescriptorQ(tiny)
        @test descriptor_contains(r.A,-Matrix{Int}(I,2,2))
        descriptor_check_exact(r)
        c = big(1)//big(3)
        E = [c -c 0;-c c 0;0 0 0]
        r = descriptor_reduce(E,-Matrix{Int}(I,3,3),reshape([1,0,1],3,1),
                              Matrix{Int}(I,3,3),zeros(Int,3,1))
        oracle = descriptor_check_exact(r)
        @test r.rank == 1
        @test oracle.A == fill(-big(3)//2,1,1)
        @test oracle.B == fill(big(3)//2,1,1)
        @test oracle.R_x == reshape(DescriptorQ.([1//2,-1//2,0]),3,1)
        @test oracle.R_u == reshape(DescriptorQ.([1//2,1//2,1]),3,1)
        @test descriptor_contains(r.R_x*DESCRIPTOR_PEC.ivmatrix(reshape([2],1,1))+
            r.R_u*DESCRIPTOR_PEC.ivmatrix(reshape([3],1,1)),
            reshape(DescriptorQ.([5//2,1//2,3]),3,1))
        nearly_singular = [big(1)//1 big(1)//1;
                           big(1)//1 1+big(1)//(big(2)^100)]
        @test det(Float64.(nearly_singular)) == 0
        exact_rank = descriptor_reduce(nearly_singular,-nearly_singular,ones(2,1),
                                      ones(1,2),zeros(1,1))
        @test exact_rank.rank == 2
        descriptor_check_exact(exact_rank)
        setprecision(256) do
            value = BigFloat(1)+big(2.0)^(-200)
            high_precision = descriptor_reduce(fill(value,1,1),fill(-value,1,1),
                                                fill(Float32(.1),1,1),
                                                fill(Float16(.2),1,1),zeros(Int,1,1))
            @test high_precision.inputs.E[1] != DescriptorQ(Float64(value))
            @test high_precision.inputs.E[1] == DescriptorQ(value)
            descriptor_check_exact(high_precision)
            setprecision(128) do
                @test descriptor_verify(high_precision)
            end
        end
    end

    @testset "Interval dynamics and independent high-precision samples" begin
        E = [1 1;1 1]
        F = [interval(-2.01,-1.99) interval(0.01,0.02);
             interval(-0.02,-0.01) interval(-3.01,-2.99)]
        B = reshape([interval(.9,1.1),interval(1.9,2.1)],2,1)
        C = reshape([interval(.99,1.01),interval(-.01,.01)],1,2)
        D = fill(interval(-.1,.1),1,1)
        r = descriptor_reduce(E,F,B,C,D)
        @test r.rank == 1
        @test descriptor_verify(r)
        setprecision(256) do
            for weight in (0,1//3,1//2,1)
                sample(A) = [BigFloat(inf(x))*(1-BigFloat(weight))+
                              BigFloat(sup(x))*BigFloat(weight) for x in A]
                f = BigFloat.(r.L)*sample(F)*BigFloat.(r.T)
                b = BigFloat.(r.L)*sample(B)
                c = sample(C)*BigFloat.(r.T)
                d = sample(D)
                inverse = inv(f[2:2,2:2])
                qx,qu = inverse*f[2:2,1:1],inverse*b[2:2,:]
                @test descriptor_contains(r.A,f[1:1,1:1]-f[1:1,2:2]*qx)
                @test descriptor_contains(r.B,b[1:1,:]-f[1:1,2:2]*qu)
                @test descriptor_contains(r.C,c[:,1:1]-c[:,2:2]*qx)
                @test descriptor_contains(r.D,d-c[:,2:2]*qu)
                @test descriptor_contains(r.R_x,BigFloat.(r.T[:,1:1])-BigFloat.(r.T[:,2:2])*qx)
                @test descriptor_contains(r.R_u,-BigFloat.(r.T[:,2:2])*qu)
            end
        end
        # A zero-containing enclosure is never a structural zero.
        uncertain = descriptor_reduce([1 0;0 0],[-1 1;0 -1],
            reshape([0,interval(-1e-8,1e-8)],2,1),[1 0],zeros(1,1))
        @test inf(uncertain.B[1]) < 0 < sup(uncertain.B[1])
        @test descriptor_verify(uncertain)
        irrational = descriptor_reduce(ones(1,1),fill(-pi,1,1),fill(pi,1,1),
                                        fill(pi,1,1),fill(pi,1,1))
        @test descriptor_verify(irrational)
        @test inf(irrational.B[1]) <= big(pi) <= sup(irrational.B[1])
    end

    @testset "Explicit singular, higher-index, and invalid-data refusal" begin
        run(E,F;B=ones(size(E,1),1),C=ones(1,size(E,1)),D=zeros(1,1),kwargs...) =
            descriptor_reduce(E,F,B,C,D;kwargs...)
        @test_throws DESCRIPTOR_PEC.VerificationError run([1 0;0 0],[0 1;1 0])
        @test_throws DESCRIPTOR_PEC.VerificationError run(zeros(2,2),[1 2;2 4])
        @test_throws DESCRIPTOR_PEC.VerificationError run(zeros(1,1),fill(interval(-1.,1.),1,1))
        @test_throws ArgumentError run(fill(interval(1.),1,1),ones(1,1))
        @test_throws ArgumentError run(fill(interval(0.,1.),1,1),ones(1,1))
        for value in (NaN,Inf,-Inf,1+0im,pi)
            @test_throws ArgumentError run(fill(value,1,1),ones(1,1))
        end
        for value in (NaN,Inf,-Inf,1+0im,emptyinterval(Float64))
            for name in (:F,:B,:C,:D)
                s = Dict{Symbol,Any}(:E=>ones(1,1),:F=>-ones(1,1),:B=>ones(1,1),
                         :C=>ones(1,1),:D=>zeros(1,1))
                s[name] = fill(value,1,1)
                @test_throws ArgumentError descriptor_reduce(s[:E],s[:F],s[:B],s[:C],s[:D])
            end
        end
        @test_throws ArgumentError descriptor_reduce([1],ones(1,1),ones(1,1),ones(1,1),zeros(1,1))
        @test_throws DimensionMismatch run(ones(1,2),ones(1,1))
        @test_throws DimensionMismatch run(ones(2,2),ones(1,1))
        @test_throws DimensionMismatch run(ones(1,1),ones(1,1);B=ones(2,1))
        @test_throws DimensionMismatch run(ones(1,1),ones(1,1);C=ones(1,2))
        @test_throws DimensionMismatch run(ones(1,1),ones(1,1);D=zeros(2,1))
        @test_throws ArgumentError run(ones(2,2),ones(2,2);max_unknowns=1)
        @test_throws ArgumentError run(ones(1,1),ones(1,1);B=ones(1,2),D=zeros(1,2),max_unknowns=1)
        @test_throws ArgumentError run(ones(1,1),ones(1,1);C=ones(2,1),D=zeros(2,1),max_unknowns=1)
        for keyword in (:max_unknowns,:max_rational_bits,:max_exact_operations,:max_exact_work_bits)
            for value in (0,-1,typemax(Int),1.5,true)
                @test_throws ArgumentError run(ones(1,1),ones(1,1);NamedTuple{(keyword,)}((value,))...)
            end
        end
        @test_throws ArgumentError run(fill(big(1)//(big(2)^100),1,1),ones(1,1);max_rational_bits=64)
        @test_throws ArgumentError run(fill(big(2)^100,1,1),ones(1,1);max_rational_bits=64)
        @test_throws ArgumentError run(fill(big(2.0)^10000,1,1),ones(1,1))
        @test_throws ArgumentError run([1 257;256 1],-Matrix{Int}(I,2,2);max_rational_bits=9)
        @test_throws ArgumentError run(ones(1,1),ones(1,1);max_exact_operations=1)
        @test_throws ArgumentError run(ones(1,1),ones(1,1);max_exact_work_bits=1)
        @test_throws ArgumentError run(ones(129,129),ones(129,129))
    end

    @testset "Copied inputs, exact rational identity, and mutation rejection" begin
        source = (DescriptorQ.([1 0;0 0]),DescriptorQ.([-2 1;1 -3]),
                  reshape(DescriptorQ.([1,2]),2,1),DescriptorQ.([1 2]),zeros(DescriptorQ,1,1))
        r = descriptor_reduce(source...)
        snapshot = r.snapshot
        for matrix in source
            matrix[1] += 1
        end
        @test descriptor_verify(r)
        @test r.snapshot == snapshot
        q1,q2 = 1+big(1)//(big(2)^100),1+big(1)//(big(2)^101)
        @test Float64(q1) == Float64(q2)
        @test inf(DESCRIPTOR_PEC._ivreal(q1)) == inf(DESCRIPTOR_PEC._ivreal(q2))
        @test sup(DESCRIPTOR_PEC._ivreal(q1)) == sup(DESCRIPTOR_PEC._ivreal(q2))
        for name in (:E,:F,:B,:C,:D)
            s1 = Dict(:E=>fill(q1,1,1),:F=>fill(q1,1,1),:B=>fill(q1,1,1),
                      :C=>fill(q1,1,1),:D=>fill(q1,1,1))
            s2 = deepcopy(s1)
            s2[name][1] = q2
            r1 = descriptor_reduce(s1[:E],s1[:F],s1[:B],s1[:C],s1[:D])
            r2 = descriptor_reduce(s2[:E],s2[:F],s2[:B],s2[:C],s2[:D])
            @test r1.snapshot != r2.snapshot
            getfield(r1.inputs,name)[1] = q2
            @test !descriptor_verify(r1)
            @test descriptor_verify(r2)
        end
        fresh() = descriptor_reduce([1 0;0 0],[-2 1;1 -3],reshape([1,2],2,1),
                                    [1 2],zeros(1,1))
        for name in (:L,:T,:normalized_E)
            candidate = fresh()
            getfield(candidate,name)[1] += q1-1
            @test !descriptor_verify(candidate)
        end
        for name in (:A,:B,:C,:D,:R_x,:R_u,:algebraic_inverse)
            candidate = fresh()
            getfield(candidate,name)[1] += interval(1.)
            @test !descriptor_verify(candidate)
        end
        for name in (:E,:F,:B,:C,:D)
            candidate = fresh()
            getfield(candidate.inputs,name)[1] += q1-1
            @test !descriptor_verify(candidate)
        end
        candidate = fresh()
        fields = Tuple(getfield(candidate,name) for name in fieldnames(typeof(candidate))[1:end-1])
        forged = DESCRIPTOR_PEC.VerifiedDescriptorReduction(fields...,"invalid snapshot")
        @test !descriptor_verify(forged)
        # A current digest is not a substitute for actually replaying the proof.
        for name in (:L,:T,:normalized_E,:A,:R_x)
            candidate = fresh()
            matrix = getfield(candidate,name)
            matrix[1] += one(eltype(matrix))
            fields = Tuple(getfield(candidate,field)
                for field in fieldnames(typeof(candidate))[1:end-1])
            forged = DESCRIPTOR_PEC.VerifiedDescriptorReduction(fields...,
                DESCRIPTOR_PEC._descriptor_digest(candidate))
            @test !descriptor_verify(forged)
        end
        @test all(descriptor_verify(fresh()) for _ in 1:4)
        @test length(unique(fresh().snapshot for _ in 1:4)) == 1
    end
end
