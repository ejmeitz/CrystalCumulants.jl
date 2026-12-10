# Geometry-only preflight; no IFC construction or expensive F1/F2 calculations.
using LatticeDynamicsToolkit, LinearAlgebra, StaticArrays, TOML
const LDT = LatticeDynamicsToolkit
const SG = LDT.Spglib
BLAS.set_num_threads(1)
root = @__DIR__
out = joinpath(root,"preflight")
mkpath(out)

fcc = [0.0 0.5 0.5; 0.5 0.0 0.5; 0.5 0.5 0.0]
bcc = [-0.5 0.5 0.5; 0.5 -0.5 0.5; 0.5 0.5 -0.5]
hex = [1.0 -0.5 0.0; 0.0 sqrt(3)/2 0.0; 0.0 0.0 sqrt(8/3)]
cubic = Matrix{Float64}(I,3,3)
origin = [[0.,0.,0.]]
diamond2 = [[0.,0.,0.],[.25,.25,.25]]
fcc4 = [[0.,0.,0.],[0.,.5,.5],[.5,0.,.5],[.5,.5,0.]]
diamond8 = vcat(fcc4,[mod.(x .+ .25,1) for x in fcc4])
z = 1/16
lonsdaleite = [[1/3,2/3,z],[2/3,1/3,z+.5],[2/3,1/3,1-z],[1/3,2/3,.5-z]]
a15 = [[0.,0.,0.],[.5,.5,.5],[.25,0.,.5],[.75,0.,.5],
       [.5,.25,0.],[.5,.75,0.],[0.,.5,.25],[0.,.5,.75]]
cases = [("fcc",fcc,origin,1),("bcc",bcc,origin,1),
         ("diamond",fcc,diamond2,2),
         ("hcp",hex,[[0.,0.,0.],[2/3,1/3,.5]],2),
         ("lonsdaleite",hex,lonsdaleite,4),("a15_monatomic",cubic,a15,8),
         ("fcc_conventional_control",cubic,fcc4,1),
         ("diamond_conventional_control",cubic,diamond8,2)]
strain = [1.03 .037 .021; .037 .97 .043; .021 .043 1.07]
for (name,L,x,n) in copy(cases)
    endswith(name,"control") && continue
    displaced = [mod.(p .+ .009 .* [sin(1.3i),cos(2.1i),sin(3.7i)],1) for (i,p) in enumerate(x)]
    push!(cases,(name*"_low_symmetry",strain*L,displaced,n))
end
results = []
for (name,L,x,expected) in cases
    # Equal atomic volume: absolute scale has no effect on the mesh orbit counts.
    L = L .* cbrt(20length(x)/det(L))
    poscar = joinpath(out,name*".poscar")
    open(poscar,"w") do io
        println(io,name,"\n1.0")
        for v in eachcol(L)
            println(io,join(v," "))
        end
        println(io,"Si\n",length(x),"\nDirect")
        foreach(p->println(io,join(p," ")),x)
    end
    uc = CrystalStructure(poscar)
    nprim = LDT.n_atoms_primitive(uc)
    nprim == expected || error("$name: expected $expected nprim atoms; found $nprim")
    cell = SG.SpglibCell(Matrix(uc.L),uc.x_frac,fill(14,length(uc)))
    bzm = SG.get_ir_reciprocal_mesh(cell,[15,15,15];is_time_reversal=true)
    nir = length(unique(bzm.ir_mapping_table))
    row = Dict("name"=>name,"input_atoms"=>length(uc),"primitive_atoms"=>nprim,
               "kernel_modes"=>3length(uc),"spacegroup_number"=>uc.sym_data.spacegroup_number,
               "n_operations"=>length(uc.sym_data.rotations),"full_grid"=>[15,15,15],
               "n_full"=>3375,"n_irreducible"=>nir,"n_q_pairs"=>nir*3375,
               "is_time_reversal"=>true,"symprec"=>1e-5,
               "is_primitive_input"=>nprim==length(uc))
    # Report production FFTMesh compatibility separately from crystallographic counts.
    try
        mesh = FFTMesh(uc,[15,15,15])
        row["production_fftmesh"] = "passed"
        row["production_n_irreducible"] = LDT.n_irr_point(mesh)
    catch e
        row["production_fftmesh"] = sprint(showerror,e)
    end
    push!(results,row)
    println(name,": input=",length(uc),", nprim=",nprim,", modes=",3length(uc),
            ", SG=",row["spacegroup_number"],", IBZ=",nir,", pairs=",nir*3375)
end
open(joinpath(out,"symmetry.toml"),"w") do io
    TOML.print(io,Dict("cases"=>results,"scope"=>"Geometry and symmetry only; no measured F1/F2 runtimes"))
end
