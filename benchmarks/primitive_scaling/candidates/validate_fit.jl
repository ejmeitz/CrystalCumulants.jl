include(joinpath(@__DIR__,"..","benchmark_common.jl"))
using SHA
function validate_fit(name)
    @assert name in ("beta_Zr","MgO")
    folder=joinpath(@__DIR__,name,"fit","initial")
    meta=TOML.parsefile(joinpath(folder,"fit.toml"))
    @assert meta["status"]=="fit_completed_pending_rank_and_spectrum_validation"
    p=joinpath(folder,"infile.ucposcar")
    uc=CrystalStructure(p)
    fcs=(read_ifc2(joinpath(folder,"outfile.forceconstant"),p),
         read_ifc3(joinpath(folder,"outfile.forceconstant_thirdorder"),p),
         read_ifc4(joinpath(folder,"outfile.forceconstant_fourthorder"),p))
    @assert !fcs[1].has_polar_data
    for fc in fcs
        blocks=[x.ifcs for a in fc.atoms for x in a]
        @assert all(x->all(isfinite,x),blocks) && any(x->any(!iszero,x),blocks)
    end
    mesh=benchmark_mesh(uc,15)
    pd=LDT.PhononDispersions(uc,fcs[1],mesh;n_threads=4)
    negative=sum(p->count(<(-LDT.lo_freqtol),p.omega),pd.aq)
    skipped=sum(p->count(<(LDT.lo_freqtol),p.omega),pd.aq)
    residual=maximum(maximum(abs,sum(x.ifcs for x in a)) for a in fcs[1].atoms)
    scale=maximum(maximum(abs,x.ifcs) for a in fcs[1].atoms for x in a)
    report=Dict("case"=>name,"passed"=>negative==0 && skipped==3 && residual/scale<1e-8,
        "atoms"=>length(uc),"n_ibz"=>length(mesh),"full_mesh"=>[15,15,15],
        "negative_modes"=>negative,"skipped_modes"=>skipped,"ifc2_acoustic_sum_relative_residual"=>residual/scale,
        "interaction_blocks"=>[sum(length,fc.atoms) for fc in fcs],
        "actual_cutoffs_A"=>[fc.r_cut*LDT.bohr_to_A for fc in fcs],
        "fit_elapsed_seconds"=>meta["elapsed_seconds"],"scope"=>"Nonpolar timing inputs; physical cutoff convergence not established")
    save_toml(joinpath(@__DIR__,name,"fit_validation.toml"),report)
    println(report);flush(stdout)
    @assert report["passed"] "Fit spectrum/sum-rule checks failed; not promoted"
    dest=joinpath(@__DIR__,name,"prepared");mkpath(dest)
    for suffix in ("","_thirdorder","_fourthorder")
        cp(joinpath(folder,"outfile.forceconstant"*suffix),joinpath(dest,"infile.forceconstant"*suffix);force=true)
    end
    cp(p,joinpath(dest,"infile.ucposcar");force=true)
    save_toml(joinpath(@__DIR__,name,"prepared_sha256.toml"),Dict(f=>bytes2hex(sha256(read(joinpath(dest,f)))) for f in readdir(dest)))
end
for name in ARGS;validate_fit(name);end
