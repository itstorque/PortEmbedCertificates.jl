using Test, CircuitDynamics
isdefined(CircuitDynamics,:UncertainPWL) || Base.include(CircuitDynamics,
    joinpath(pkgdir(CircuitDynamics),"src","modeling","bounded_waveforms.jl"))
using PortEmbedCertificates, IntervalArithmetic

function rational_pwl(data,time,delay)
    q=Rational{BigInt}
    t=q(time)-q(delay)
    t<q(first(data.times)) && return q(data.prehistory)
    t>=q(last(data.times)) && return q(last(data.values))
    i=findlast(x->q(x)<=t,data.times)
    a,b=q(data.times[i]),q(data.times[i+1])
    q(data.values[i])+(q(data.values[i+1])-q(data.values[i]))*(t-a)/(b-a)
end

@testset "owned uncertain arrival waveforms" begin
    source=UncertainPWL([0.,.25,.5,.75,1.],[0.,1.,1.,-.5,0.];
        delay=(.03125,.09375))
    data=uncertain_pwl_data(source)
    @test source.nominal_delay==.0625
    @test waveform_nominal(source,.3125)==1.
    @test source(-1.)==0.
    @test source(2.)==0.
    @test .03125 in waveform_breakpoints(source)
    @test .09375 in waveform_breakpoints(source)
    for (a,b) in ((0.,.1),(.2,.3),(.4,.8),(.95,1.125),(0.,2.))
        enclosure=waveform_enclosure(source,interval(a,b))
        difference=PortEmbedCertificates._waveform_difference(source,interval(a,b))
        @test isguaranteed(enclosure) && decoration(enclosure)==com
        for t in range(a,b;length=17), delay in range(data.delay...;length=9)
            exact=rational_pwl(data,t,delay)
            @test inf(enclosure)<=exact<=sup(enclosure)
            delta=exact-rational_pwl(data,t,data.nominal_delay)
            @test inf(difference)<=delta<=sup(difference)
        end
    end
    exact=UncertainPWL([0.,1.],[0.,1.];delay=.125)
    @test waveform_enclosure(exact,interval(.375))==interval(.25)
    step=UncertainPWL([0.,1.],[1.,1.];delay=(.125,.25))
    @test isequal_interval(waveform_enclosure(step,interval(.125,.25)),interval(0.,1.))
    @test_throws ArgumentError UncertainPWL([0.,1.],[0.,1.];delay=(-.1,.1))
    @test_throws ArgumentError UncertainPWL([0.,0.],[0.,1.])
    @test_throws ArgumentError UncertainPWL([0.,1.],[0.,1.];nominal_delay=.1)
    @test_throws DomainError source(NaN)
    @test_throws DomainError source(Inf)
    falling=ScalarWaveform([0.,.5,1.],[0.,1.,0.],[0.,0.,0.])
    @test isequal_interval(waveform_enclosure(falling,interval(.25,.75)),interval(0.,1.))
    @test isequal_interval(waveform_enclosure(falling,interval(.25,.5)),interval(0.,1.))
    @test waveform_enclosure(falling,interval(.5))==interval(0.)
    @test waveform_enclosure(falling,interval(.5,.75))==interval(0.)
    @test_throws DomainError waveform_nominal(source,Inf)
end

@testset "nominal PWL derivative and mean-value evidence" begin
    p=PortEmbedCertificates
    source=UncertainPWL([0.,.25,.5,.75,1.],[0.,1.,1.,-.5,0.];
        delay=(.03125,.09375))
    data=uncertain_pwl_data(source)
    for (a,b) in ((0.,.1),(.1,.2),(.2,.3),(.4,.8),(.95,1.125),(0.,2.))
        S=p._waveform_nominal_slope_enclosure(source,interval(a,b))
        @test S!==nothing && isguaranteed(S) && decoration(S)==com
        for t in range(a,b;length=31)
            delta=rational_pwl(data,t,data.nominal_delay)-
                rational_pwl(data,a,data.nominal_delay)
            enclosure=S*(interval(t)-interval(a))
            @test inf(enclosure)<=delta<=sup(enclosure)
        end
    end
    falling=ScalarWaveform([0.,.5,1.],[0.,1.,0.],[0.,0.,0.])
    @test p._waveform_nominal_slope_enclosure(falling,interval(.25,.5))===nothing
    @test p._waveform_nominal_slope_enclosure(falling,interval(.5,.75))==interval(0.)
    @test p._waveform_nominal_slope_enclosure(:opaque,interval(0.,1.))===nothing
    step=UncertainPWL([0.,1.],[1.,1.];delay=(.125,.25))
    @test p._waveform_nominal_slope_enclosure(step,interval(.1,.2))===nothing
    @test p._waveform_nominal_slope_enclosure(step,interval(.2,.3))==interval(0.)
    ramp=ScalarWaveform([0.,.25,.5],[0.,1.,0.])
    @test p._waveform_nominal_slope_enclosure(ramp,interval(0.,.25))==interval(4.)
    @test p._waveform_nominal_slope_enclosure(ramp,interval(.25,.5))==interval(-4.)
    @test p._waveform_nominal_slope_enclosure(ramp,interval(.5))==interval(0.)
    for t in (0.,.0625,.1,.25,.3125,.9,1.1)
        @test p._waveform_exact_nominal(source,t)==
            rational_pwl(data,t,data.nominal_delay)
    end
    @test p._waveform_exact_nominal(falling,.5)==0
    @test p._waveform_exact_nominal(ramp,big(1)//big(3))==big(2)//big(3)
    @test p._waveform_exact_nominal(:opaque,0.)===nothing
end
