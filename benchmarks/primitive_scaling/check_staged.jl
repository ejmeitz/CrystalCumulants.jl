# Read-only checks of staged inputs. Does not run or claim F1/F2 timings.
using CrystalCumulants, LatticeDynamicsToolkit, LinearAlgebra, TOML
const LDT = LatticeDynamicsToolkit
const SG = LDT.Spglib
BLAS.set_num_threads(1)
root = @__DIR__
rows = []
for (name,relative) in [("LJ_Argon_80K","data/existing/LJ_Argon_80K"),
                        ("LJ_Neon_14K","data/existing/LJ_Neon_14K"),
                        ("SW_Silicon_1600K","data/existing/SW_Silicon_1600K"),
                        ("GaN_reference","data/external/GaN/reference")]
    folder = joinpath(root,relative)
    poscar = joinpath(folder,"infile.ucposcar")
    uc = CrystalStructure(poscar)
    species = Int.(LDT.AtomsBase.atomic_number(uc,:))
    cell = SG.SpglibCell(Matrix(uc.L),uc.x_frac,species)
    bz = SG.get_ir_reciprocal_mesh(cell,[15,15,15];is_time_reversal=true)
    row = Dict("name"=>name, "input_atoms"=>length(uc),
        "primitive_atoms"=>LDT.n_atoms_primitive(uc),
        "spacegroup"=>uc.sym_data.spacegroup_number,
        "n_full"=>length(bz.grid_address),
        "n_ibz"=>length(unique(bz.ir_mapping_table)))
    for (suffix,reader,key) in [("",read_ifc2,"IFC2"),
                               ("_thirdorder",read_ifc3,"IFC3"),
                               ("_fourthorder",read_ifc4,"IFC4")]
        path = joinpath(folder,"infile.forceconstant"*suffix)
        if isfile(path)
            fc = reader(path,poscar)
            @assert fc.na == length(uc)
            row[key] = "parsed"
        else
            row[key] = "not staged"
        end
    end
    push!(rows,row)
    println(row)
end
mkpath(joinpath(root,"preflight"))
open(joinpath(root,"preflight","staged_inputs.toml"),"w") do io
    TOML.print(io,Dict("cases"=>rows,"scope"=>"Input parsing and actual 15^3 symmetry counts; no runtime measurements"))
end

for (name,source,element,n) in [("LJ_Ar_conventional","LJ_Argon_80K","Ar",4),
                              ("SW_Si_conventional","SW_Silicon_1600K","Si",8)]
    original = CrystalStructure(joinpath(root,"data/existing",source,"infile.ucposcar"))
    a = sqrt(2)*norm(original.L[:,1])*LDT.bohr_to_A
    basis = [[0.,0.,0.],[0.,.5,.5],[.5,0.,.5],[.5,.5,0.]]
    n == 8 && append!(basis,[mod.(p .+ .25,1) for p in copy(basis)])
    folder = joinpath(root,"data/generated",name)
    mkpath(folder)
    poscar = joinpath(folder,"infile.ucposcar")
    open(poscar,"w") do io
        println(io,name,"\n",a,"\n1 0 0\n0 1 0\n0 0 1\n",element,"\n",n,"\nDirect")
        foreach(p->println(io,join(p," ")),basis)
    end
    uc = CrystalStructure(poscar)
    cell = SG.SpglibCell(Matrix(uc.L),uc.x_frac,Int.(LDT.AtomsBase.atomic_number(uc,:)))
    bz = SG.get_ir_reciprocal_mesh(cell,[15,15,15];is_time_reversal=true)
    row = Dict("name"=>name,"input_atoms"=>length(uc),
               "primitive_atoms"=>LDT.n_atoms_primitive(uc),
               "spacegroup"=>uc.sym_data.spacegroup_number,
               "n_full"=>length(bz.grid_address),
               "n_ibz"=>length(unique(bz.ir_mapping_table)),
               "IFCs"=>"periodic remapping pending")
    push!(rows,row)
    println(row)
end
open(joinpath(root,"preflight","staged_inputs.toml"),"w") do io
    TOML.print(io,Dict("cases"=>rows,"scope"=>"Input parsing and actual 15^3 symmetry counts; no runtime measurements"))
end
