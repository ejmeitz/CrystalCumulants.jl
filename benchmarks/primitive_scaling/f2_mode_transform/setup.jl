using Pkg
Pkg.activate(joinpath(@__DIR__, "julia"))
Pkg.develop(path=joinpath(@__DIR__, "vendor", "LatticeDynamicsToolkit.jl"))
Pkg.precompile()
