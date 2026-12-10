using Pkg
Pkg.activate(joinpath(@__DIR__,"converter_julia"))
Pkg.develop(path=joinpath(@__DIR__,"vendor","ifc_converter"))
Pkg.add("StaticArrays")
Pkg.instantiate()
