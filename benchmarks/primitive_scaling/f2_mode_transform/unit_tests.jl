root = joinpath(@__DIR__,"vendor","LatticeDynamicsToolkit.jl","test")
include(joinpath(root,"f1_covariance.jl"))
include(joinpath(root,"f2_mode_transform.jl"))
