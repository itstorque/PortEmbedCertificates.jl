using Test, LinearAlgebra, IntervalArithmetic, PortEmbedCertificates

const BRAIN_PEC = PortEmbedCertificates
brain_contains(x,y) = BigFloat(inf(x))<=BigFloat(y)<=BigFloat(sup(x))

@testset "Two-channel closure against an exact positive feedback system" begin
    a,bw,bn,ca,cz = 2//1,1//1,1//1,1//1,1//1
    delta,ell,beta = 1//10,1//2,1//2
    m = [delta*ca*bw/a delta*ca*bn/a;ell*cz*bw/a ell*cz*bn/a]
    pole_margin = a-bw*delta*ca-bn*ell*cz
    @test pole_margin==7//5
    @test tr(m)==3//10
    @test det(m)==0
    @test (1-m[1,1])*(1-m[2,2])-m[1,2]*m[2,1]>0
    exact_budget = (Matrix{Rational{Int}}(I,2,2)-m)\[delta,0//1]
    @test exact_budget==[3//28,1//28]
    inverse = BRAIN_PEC.verified_inverse(Matrix{Rational{Int}}(I,2,2)-m)
    budget = inverse*BRAIN_PEC.ivmatrix(reshape([delta,0//1],2,1))
    @test all(brain_contains(budget[j],exact_budget[j]) for j in 1:2)
    k_state = 1//2
    peak_budget = k_state*sum(exact_budget)
    @test peak_budget==1//14
    @test peak_budget<2//25
    coefficient = delta/(pole_margin-beta)
    exact_energy = coefficient^2*(1/(2beta)+1/(2pole_margin)-2/(beta+pole_margin))
    @test exact_energy==1//266
    actual_n_energy = ell^2*exact_energy
    actual_w_energy = delta^2*((1+coefficient)^2/(2beta)+
        coefficient^2/(2pole_margin)-2coefficient*(1+coefficient)/(beta+pole_margin))
    @test actual_n_energy<=exact_budget[2]^2
    @test actual_w_energy<=exact_budget[1]^2
    setprecision(BigFloat,256) do
        for t in (BigFloat(k)/32 for k in 0:1024)
            actual = BigFloat(coefficient)*
                (exp(-BigFloat(beta)*t)-exp(-BigFloat(pole_margin)*t))
            @test abs(actual)<=BigFloat(peak_budget)
        end
    end
end

@testset "A failed magnitude small-gain test need not mean instability" begin
    a,delta,ell = 1//1,1//10,2//1
    @test delta/a+ell/a>1
    negative_feedback_pole = -a+delta-ell
    @test negative_feedback_pole==-29//10
    @test negative_feedback_pole<0
    @test 1+ell>0
    @test 1-ell<0
end

@testset "Nonlinear saturation obeys the same whole-domain incremental bound" begin
    derivative = interval(.5)/cosh(interval(-.08,.08))^2
    @test sup(derivative)<=.5
    @test inf(derivative)>0
    setprecision(BigFloat,256) do
        for k in 0:80
            q = BigFloat(k)/1000
            @test 0<=BigFloat(.5)*tanh(q)<=BigFloat(.5)*q
        end
    end
end

@testset "Residual history must enter both energy and peak closure" begin
    delta,direct,history = 1//10,1//2,1//50
    loop = delta*direct
    exact = (delta+history)/(1-loop)
    @test loop<1
    @test exact==12//95
    @test exact==delta*(1+direct*exact)+history
    omitted_history_peak = delta/(1-loop)
    @test omitted_history_peak<exact
    bound = (interval(Float64,delta)+interval(Float64,history))/
        (1-interval(Float64,loop))
    @test brain_contains(bound,exact)
end

@testset "Validated contracting defect-radius recurrence" begin
    alpha,h,d,r0 = interval(2.),interval(.125),interval(.02),interval(.1)
    decay = exp(-alpha*h)
    radius = r0
    setprecision(BigFloat,256) do
        for k in 1:200
            radius = decay*radius+(1-decay)*d/alpha
            time = BigFloat(k)/8
            exact = BigFloat(.1)*exp(-2time)+BigFloat(.02)/2*(1-exp(-2time))
            @test brain_contains(radius,exact)
        end
    end
    @test abs(mid(radius)-.01)<1e-13
    @test sup(radius)-inf(radius)<1e-12
    outgoing = decay*r0+(1-decay)*d/alpha
    @test sup(outgoing)<.095<inf(r0)
end

@testset "Nonnormal transient growth and a verified energy metric" begin
    a = [-1//1 10//1;0//1 -2//1]
    p = [1//2 5//3;5//3 103//12]
    alpha = 6//109
    @test a'*p+p*a == -Matrix{Rational{Int}}(I,2,2)
    @test BRAIN_PEC.verified_spd(p)
    @test BRAIN_PEC.verified_spd(-(a'*p+p*a+2alpha*p))
    setprecision(BigFloat,256) do
        t = BigFloat(1)/5
        x = [10(exp(-t)-exp(-2t)),exp(-2t)]
        @test sqrt(sum(abs2,x))>1.5
        value = sqrt((x'*BigFloat.(p)*x)[1])
        initial = sqrt(BigFloat(p[2,2]))
        @test value<=exp(-BigFloat(alpha)*t)*initial
    end
end

@testset "Frozen Hurwitz matrices can yield an unstable switched transition" begin
    a1 = [-1//1 4//1;0//1 -1//1]
    a2 = [-1//1 0//1;4//1 -1//1]
    for a in (a1,a2)
        @test tr(a)==-2
        @test det(a)==1
    end
    h = interval(Float64,1//10)
    cycle_gain = exp(-2h)*(1+8h^2+4h*sqrt(1+4h^2))
    @test inf(cycle_gain)>1.2
end

@testset "Large-amplitude saturation can have a small local incremental gain" begin
    local_gain = interval(20.)/cosh(interval(Float64,49//10))^2
    @test sup(local_gain)<.005
    @test 20>1
    setprecision(BigFloat,256) do
        for k in 0:200
            point = BigFloat(49)/10+BigFloat(k)/1000
            derivative = 20/cosh(point)^2
            @test derivative<=BigFloat(sup(local_gain))
        end
    end
end

@testset "Quadratic tube barriers and their failure are comparison statements" begin
    alpha,kappa,b = 2//1,1//1,1//5
    radius = 1//5
    @test kappa*radius^2-alpha*radius+b<0
    discriminant = alpha^2-4kappa*b
    @test discriminant==16//5
    root = sqrt(interval(Float64,discriminant))
    lower = (interval(Float64,alpha)-root)/(2interval(Float64,kappa))
    upper = (interval(Float64,alpha)+root)/(2interval(Float64,kappa))
    @test sup(lower)<radius<inf(upper)
    larger_forcing = 2//1
    @test alpha^2-4kappa*larger_forcing<0
    minimum_comparison_derivative = larger_forcing-alpha^2/(4kappa)
    @test minimum_comparison_derivative>0
    invariant_radius = 3//2
    @test kappa*invariant_radius^2-alpha*invariant_radius+b<0
    @test -alpha+2kappa*invariant_radius>0
end

@testset "Interval arithmetic does not supply integration truncation error" begin
    backward_euler = interval(1.)/(1+interval(1.))
    @test inf(backward_euler)==sup(backward_euler)==.5
    @test !brain_contains(backward_euler,exp(-BigFloat(1)))
end

@testset "Direct action has no finite L2-to-peak gain" begin
    for k in 1:20
        duration = 2. ^(-2k)
        amplitude = 2. ^k
        @test duration*amplitude^2==1.
        @test amplitude>1
    end
end

@testset "Tiny delay or event-time uncertainty need not mean tiny waveform error" begin
    setprecision(BigFloat,256) do
        tau0 = BigFloat(1)/2
        tau1 = tau0+BigFloat(1)/1000
        omega = BigFloat(pi)/(tau1-tau0)
        difference = abs(exp(-im*omega*tau1)-exp(-im*omega*tau0))
        @test isapprox(difference,BigFloat(2);rtol=big"1e-68")
    end
    for center in (k//100 for k in 0:100)
        @test max(abs(center),abs(1-center))>=1//2
    end
end

@testset "Sharpness, omitted remainders and genuine finite-time blowup" begin
    for k in 5:20
        width = 2. ^(-k)
        perturbation = width
        @test tanh(perturbation/width)==tanh(1.)
        @test tanh(perturbation/width)>.75
        @test 1/width>=32
    end
    nominal = 1//1
    nonlinearity(x) = x^2
    @test nonlinearity(nominal)>0
    @test nonlinearity(nominal)-nonlinearity(nominal)==0
    for e in (-1//10,0//1,1//10)
        @test nonlinearity(nominal+e)==
            (nonlinearity(nominal+e)-nonlinearity(nominal))+nonlinearity(nominal)
    end
    initial = 1//10
    @test initial/(1-initial*(99//10))==10
    @test 1-initial*10==0
    @test 1/(1-initial*(99//10))^2==10000
end

@testset "Positive resistance does not remove electrothermal instability" begin
    resistance_range = 1+interval(.5)*tanh(interval(-Inf,Inf))
    @test inf(resistance_range)>0
    for beta in (2//1,3//1,4//1)
        a = [-2//1 -beta;2//1 beta-1]
        @test tr(a)==beta-3
        @test det(a)==2
        if beta<3
            @test tr(a)<0 && det(a)>0
        elseif beta==3
            @test tr(a)==0 && det(a)>0
        else
            @test tr(a)>0 && det(a)>0
        end
    end
    @test -2<0
end

@testset "Sharp exponential remainders and resonant amplification" begin
    one_scale = exp(interval(1.))-2
    five_scales = exp(interval(5.))-6
    @test .718<inf(one_scale)<=sup(one_scale)<.719
    @test 142<inf(five_scales)<=sup(five_scales)<143
    @test inf(five_scales)>28*5
    for damping in (1//10,1//100,1//1000)
        response = 1/(im*2damping)
        @test abs2(response)==1/(4damping^2)
    end
end

@testset "Bounded continuous discrepancy can admit waiting-time nonuniqueness" begin
    for wait in (0//1,1//1), rate in (0//1,1//4,1//2,1//1)
        time = wait+2rate
        state = (time-wait)^2/4
        @test rate>=0 && rate<=1
        @test state==rate^2
    end
    @test (1//1)^2/4>0
end
