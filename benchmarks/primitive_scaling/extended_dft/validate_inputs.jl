# Input validation only: no F1/F2 timing runs.
include(joinpath(@__DIR__,"..","benchmark_common.jl"))
using SHA, Test
function validate_input(name)
    base=joinpath(@__DIR__,name);folder=joinpath(base,"prepared")
    structure=joinpath(folder,"infile.ucposcar")
    uc=CrystalStructure(structure)
    fcs=(read_ifc2(joinpath(folder,"infile.forceconstant"),structure),
         read_ifc3(joinpath(folder,"infile.forceconstant_thirdorder"),structure),
         read_ifc4(joinpath(folder,"infile.forceconstant_fourthorder"),structure))
    @assert !fcs[1].has_polar_data
    @assert LDT.n_atoms_primitive(uc)==length(uc)
    @assert all(fc->all(a->all(x->all(isfinite,x.ifcs),a),fc.atoms),fcs)
    maxerr=0.;nprobes=0
    for line in eachline(joinpath(base,"coefficient_probes.txt"))
        fields=split(line);n=parse(Int,fields[1]);i=2
        ids=parse.(Int,fields[i:i+n-1]);i+=n
        images=[SVector{3,Int}(parse.(Int,fields[i+3*(j-1):i+3*j-1])) for j in 1:n];i+=3*n
        component=parse.(Int,fields[i:i+n-1]);i+=n
        expected=parse(Float64,fields[i])*LDT.eV_to_Hartree/LDT.A_to_bohr^n
        matching=filter(fcs[n-1].atoms[ids[1]]) do block
            collect(block.idxs)==ids && all(j->norm(uc.L_inv*block.lvs[j]-images[j])<1e-8,1:n)
        end
        @assert length(matching)==1
        observed=only(matching).ifcs[component...]
        @assert isapprox(observed,expected;rtol=1e-12,atol=1e-15)
        maxerr=max(maxerr,abs(observed-expected));nprobes+=1
    end
    mesh=benchmark_mesh(uc,15)
    pd=LDT.PhononDispersions(uc,fcs[1],mesh;n_threads=4)
    negative=sum(p->count(<(-LDT.lo_freqtol),p.omega),pd.aq)
    skipped=sum(p->count(<(LDT.lo_freqtol),p.omega),pd.aq)
    scale=maximum(maximum(abs,x.ifcs) for a in fcs[1].atoms for x in a)
    residual=maximum(maximum(abs,sum(x.ifcs for x in a)) for a in fcs[1].atoms)
    row=Dict("case"=>name,"n_primitive"=>length(uc),"n_ibz"=>length(mesh),"full_mesh"=>[15,15,15],
        "negative_modes"=>negative,"skipped_modes"=>skipped,
        "minimum_frequency_THz"=>minimum(minimum(p.omega) for p in pd.aq)*LDT.frequency_Hartree_to_THz,
        "ifc2_acoustic_sum_relative_residual"=>residual/scale,
        "coefficient_probes"=>nprobes,"coefficient_max_absolute_error_au"=>maxerr,
        "interaction_blocks"=>[sum(length,fc.atoms) for fc in fcs],
        "ready_for_kernel_validation"=>negative==0 && skipped==3 && residual/scale<1e-8,
        "input_sha256"=>Dict(f=>bytes2hex(sha256(read(joinpath(folder,f)))) for f in readdir(folder)),
        "scope"=>"Input parsing, coefficient probes and full-grid harmonic check. No free-energy benchmark.")
    save_toml(joinpath(base,"validation.toml"),row)
    println(row);flush(stdout)
end
for name in ARGS;validate_input(name);end
