module SourceFamilyValidation
include("source_family_tests.jl")
end
module SourceInferenceValidation
include("standard_source_inference_tests.jl")
end
module StandardValidation
include("standard_certification_tests.jl")
end
module ReadoutValidation
include("uniform_readout_tests.jl")
end
module StandardIdentityValidation
include("standard_identity_tests.jl")
end
module NativeNetworkValidation
include("native_ir_network_tests.jl")
end
module NativeResidualValidation
include("native_ir_residual_tests.jl")
end
module NativeFrozenValidation
include("native_ir_frozen_tests.jl")
end
module NativeMultidriveValidation
include("native_ir_multidrive_tests.jl")
end
module NativeOutputValidation
include("native_ir_output_identity_tests.jl")
end
module NativeEvaluationValidation
include("native_ir_evaluation_tests.jl")
end
module ReachableValidation
include("private_reachable_tubes_tests.jl")
end
module ResidualHookValidation
include("private_hermite_residual_hook_tests.jl")
end
module HistoryValidation
include("history_transport_tests.jl")
end
module FacetValidation
include("facet_invariant_tests.jl")
end
module MatchedDriveValidation
include("matched_drive_tests.jl")
end
module MatchedBindingValidation
include("matched_ir_binding_tests.jl")
end
