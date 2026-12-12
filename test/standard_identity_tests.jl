using Test,PortEmbedCertificates
const PEC=PortEmbedCertificates

@testset "canonical owned dictionary snapshots" begin
    a=Dict("drive"=>[1.,2.],"load"=>[3.])
    b=Dict{String,Vector{Float64}}()
    sizehint!(b,1024)
    b["load"]=[3.]
    b["drive"]=[1.,2.]
    @test PEC._tube_digest(a)==PEC._tube_digest(b)
    @test PEC._tube_digest(a)==PEC._tube_digest(deepcopy(a))
    b["load"][1]=4.
    @test PEC._tube_digest(a)!=PEC._tube_digest(b)
    function delayed_digest(x)
        io=IOBuffer()
        PEC._delay_write(io,x)
        take!(io)
    end
    @test delayed_digest(a)==delayed_digest(deepcopy(a))
    @test delayed_digest(a)!=delayed_digest(b)
    mixed=Dict{Any,Int}(:drive=>1,"drive"=>2)
    reversed=Dict{Any,Int}("drive"=>2,:drive=>1)
    @test PEC._tube_digest(mixed)==PEC._tube_digest(reversed)
    reversed[:drive]=2
    reversed["drive"]=1
    @test PEC._tube_digest(mixed)!=PEC._tube_digest(reversed)
end
