using LatticeDynamicsToolkit, StaticArrays, TOML
uc=CrystalStructure(joinpath(@__DIR__,"vendor","LatticeDynamicsToolkit.jl","data","MgO","infile.ucposcar"))
result=try
    SimpleMesh(uc,SVector(3,3,3))
    Dict("reproduced"=>false)
catch err
    message=sprint(showerror,err)
    Dict("reproduced"=>err isa MethodError && occursin("det",message) && occursin("Lattice",message),
        "exception"=>message,"package_path"=>pathof(LatticeDynamicsToolkit))
end
open(joinpath(@__DIR__,"baseline_mesh_probe.toml"),"w") do io
    TOML.print(io,result)
end
@assert result["reproduced"]
println("Baseline reproduces det(::CrystallographyCore.Lattice) mesh error")
