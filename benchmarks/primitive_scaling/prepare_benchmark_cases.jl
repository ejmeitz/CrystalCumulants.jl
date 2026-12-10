include("benchmark_common.jl")
rows = []
for c in CASES
    uc,fcs,err = load_case(c;prepare=true)
    mesh = benchmark_mesh(uc,15)
    pd = LDT.PhononDispersions(uc,fcs[1],mesh;n_threads=Threads.nthreads())
    row = Dict("case"=>c.name,"atoms"=>length(uc),"primitive_atoms"=>LDT.n_atoms_primitive(uc),
        "n_ibz"=>length(mesh),"n_full"=>3375,"modes"=>pd.n_mode,
        "folding_relative_error"=>err,"interaction_blocks"=>[sum(length,fc.atoms) for fc in fcs],
        "spectrum"=>spectrum_check(pd))
    push!(rows,row)
    println("VALIDATED ",row);flush(stdout)
end
save_toml(joinpath(ROOT,"preflight/benchmark_cases.toml"),Dict("cases"=>rows,"passed"=>true))
