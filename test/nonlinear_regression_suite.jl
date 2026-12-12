using Test

@testset "Nonlinear integration and existing behavior" begin
    for file in ("runtests.jl","descriptor_tests.jl","composition_tests.jl",
            "multiport_step_tests.jl","waveform_tests.jl","linear_stamp_tests.jl",
            "linear_network_tests.jl","circuitdynamics_integration.jl",
            "circuitdynamics_multiport_integration.jl","unequal_reference_integration.jl",
            "hermite_tests.jl","nonlinear_closure_tests.jl","nonlinear_network_tests.jl",
            "nonlinear_brainstorm_math_tests.jl","nonlinear_nanowire_feasibility_tests.jl",
            "constitutive_ir_integration_tests.jl")
        name = gensym(:NonlinearRegression)
        path = joinpath(@__DIR__,file)
        Core.eval(Main,:(module $name
            include($path)
        end))
    end
end
