# Readiness checks only; no free-energy kernels or timing measurements.
include(joinpath(@__DIR__,"..","benchmark_common.jl"))
using TOML
function check_candidate(name)
    folder=joinpath(@__DIR__,name,"prepared")
    structure=joinpath(folder,"infile.ucposcar")
    uc=CrystalStructure(structure)
    fc2=read_ifc2(joinpath(folder,"infile.forceconstant"),structure)
    fc3=read_ifc3(joinpath(folder,"infile.forceconstant_thirdorder"),structure)
    fc4=read_ifc4(joinpath(folder,"infile.forceconstant_fourthorder"),structure)
    @assert all(fc->all(a->all(x->all(isfinite,x.ifcs),a),fc.atoms),(fc2,fc3,fc4))
    mesh=benchmark_mesh(uc,15)
    # The converted candidates have no NAC block; keep the timing comparison nonpolar.
    @assert !fc2.has_polar_data
    pd=LDT.PhononDispersions(uc,fc2,mesh;n_threads=4)
    negative=sum(p->count(<(-LDT.lo_freqtol),p.omega),pd.aq)
    skipped=sum(p->count(<(LDT.lo_freqtol),p.omega),pd.aq)
    minimum_frequency=minimum(minimum(p.omega) for p in pd.aq)*LDT.frequency_Hartree_to_THz
    residual=maximum(maximum(abs,sum(x.ifcs for x in a)) for a in fc2.atoms)
    scale=maximum(maximum(abs,x.ifcs) for a in fc2.atoms for x in a)
    row=Dict("case"=>name,"atoms"=>length(uc),"full_mesh"=>[15,15,15],"n_ibz"=>length(mesh),
        "negative_modes"=>negative,"skipped_modes"=>skipped,"minimum_frequency_THz"=>minimum_frequency,
        "ifc2_acoustic_sum_relative_residual"=>residual/scale,
        "interaction_blocks"=>[sum(length,fc.atoms) for fc in (fc2,fc3,fc4)],
        "ready_for_kernel_validation"=>negative==0 && skipped==3,
        "scope"=>"Harmonic spectrum and parsing checks only; F1/F2 benchmark has not run")
    save_toml(joinpath(@__DIR__,name,"harmonic_check.toml"),row)
    println(row);flush(stdout)
end
for name in ARGS
    check_candidate(name)
end
