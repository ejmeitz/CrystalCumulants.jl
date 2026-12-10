using LatticeDynamicsToolkit, LinearAlgebra, StaticArrays, TOML, SHA
const LDT = LatticeDynamicsToolkit
BLAS.set_num_threads(1)

function main()
    root = @__DIR__
    folder = joinpath(root,"runs","GaN_nonpolar_rc2max_rc3_4.0_rc4_3.4_s10")
    meta = TOML.parsefile(joinpath(folder,"fit.toml"))
    meta["status"] in ("fit_completed_pending_validation", "validated_for_timing") || error("Fit has not completed successfully")
    poscar = joinpath(folder,"infile.ucposcar")
    uc = CrystalStructure(poscar)
    fcs = [read_ifc2(joinpath(folder,"outfile.forceconstant"),poscar),
           read_ifc3(joinpath(folder,"outfile.forceconstant_thirdorder"),poscar),
           read_ifc4(joinpath(folder,"outfile.forceconstant_fourthorder"),poscar)]
    @assert !fcs[1].has_polar_data
    counts = Int[]
    cutoffs = Float64[]
    for fc in fcs
        @assert fc.na == 4
        blocks = [t.ifcs for atom in fc.atoms for t in atom]
        @assert all(t->all(isfinite,t),blocks)
        @assert any(t->any(!iszero,t),blocks)
        push!(counts,length(blocks))
        push!(cutoffs,fc.r_cut*LDT.bohr_to_A)
    end
    nb = 3length(uc)
    freqs = Matrix{Float64}(undef,3375,nb)
    points = [SVector(i/15,j/15,k/15) for i in 0:14 for j in 0:14 for k in 0:14]
    Threads.@threads for iq in eachindex(points)
        q = points[iq]
        D = dynmat_q(fcs[1],uc,q;include_polar=false)
        ev,_ = LDT.get_modes(Hermitian(D),Val{LDT.is_gamma(q)}())
        freqs[iq,:] = LDT.negsqrt.(LDT.clean_eigenvalue.(ev))
    end
    @assert all(isfinite,freqs)
    nskip = count(<(LDT.lo_freqtol),freqs)
    nnegative = count(<(-LDT.lo_freqtol),freqs)
    nongamma_skip = count(<(LDT.lo_freqtol),freqs[2:end,:])
    sg = LDT.Spglib
    cell = sg.SpglibCell(Matrix(uc.L),uc.x_frac,Int.(LDT.AtomsBase.atomic_number(uc,:)))
    bz = sg.get_ir_reciprocal_mesh(cell,[15,15,15];is_time_reversal=true)
    report = Dict("scope"=>"Timing-input checks, not thermodynamic convergence",
        "polar"=>false,"temperature_K"=>300,"input_atoms"=>4,
        "primitive_atoms"=>LDT.n_atoms_primitive(uc),"branches"=>nb,
        "full_mesh"=>[15,15,15],"n_full"=>3375,"n_ibz"=>length(unique(bz.ir_mapping_table)),
        "spacegroup"=>uc.sym_data.spacegroup_number,
        "interaction_blocks_IFC2_IFC3_IFC4"=>counts,"actual_cutoffs_A"=>cutoffs,
        "negative_modes"=>nnegative,"kernel_skipped_modes"=>nskip,
        "nongamma_skipped_modes"=>nongamma_skip,
        "minimum_frequency_THz"=>minimum(freqs)*LDT.frequency_Hartree_to_THz,
        "minimum_nongamma_frequency_THz"=>minimum(freqs[2:end,:])*LDT.frequency_Hartree_to_THz,
        "maximum_frequency_THz"=>maximum(freqs)*LDT.frequency_Hartree_to_THz,
        "fit_elapsed_seconds"=>meta["elapsed_seconds"])
    report["passed"] = nnegative==0 && nongamma_skip==0 && nskip==3
    open(io->TOML.print(io,report),joinpath(folder,"validation.toml"),"w")
    TOML.print(stdout,report)
    report["passed"] || error("Spectrum validation failed; do not promote this fit")
    dest = joinpath(root,"data/generated/GaN_nonpolar")
    mkpath(dest)
    for suffix in ("","_thirdorder","_fourthorder")
        cp(joinpath(folder,"outfile.forceconstant"*suffix),joinpath(dest,"infile.forceconstant"*suffix);force=true)
    end
    for file in ("infile.ucposcar","infile.ssposcar","fit.toml","validation.toml")
        cp(joinpath(folder,file),joinpath(dest,file);force=true)
    end
    hashes = Dict(file=>bytes2hex(sha256(read(joinpath(dest,file)))) for file in readdir(dest) if isfile(joinpath(dest,file)))
    open(io->TOML.print(io,hashes),joinpath(dest,"sha256.toml"),"w")
    mkpath(joinpath(root,"final"))
    cp(joinpath(folder,"validation.toml"),joinpath(root,"final/gan_fit_validation.toml");force=true)
    println("\nValidated fit staged at ",dest)
end
main()
