using Pkg
root = @__DIR__
Pkg.activate(joinpath(root, "julia"))
Pkg.develop([
    PackageSpec(path=joinpath(root,"vendor","LatticeDynamicsToolkit.jl")),
    PackageSpec(path=joinpath(root,"vendor","CrystalCumulants.jl")),
])
Pkg.instantiate()
using CrystalCumulants, LatticeDynamicsToolkit, StaticArrays, TDEPWrapper
println("CrystalCumulants loaded from ", pathof(CrystalCumulants))
println("LatticeDynamicsToolkit loaded from ", pathof(LatticeDynamicsToolkit))
println("Julia environment ready")
