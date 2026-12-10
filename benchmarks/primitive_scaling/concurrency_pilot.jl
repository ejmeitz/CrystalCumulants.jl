# Cost estimate only; not a production timing. Keep the actual 15^3 modes and
# all IBZ tasks, sampling four q2 points to exercise 40 concurrent large buffers.
include("benchmark_common.jl")
source = replace(read(joinpath(ROOT,"vendor/LatticeDynamicsToolkit.jl/src/anharmonic/free_energy.jl"),String),"\r\n"=>"\n")
for fname in ("free_energy_fourthorder","free_energy_thirdorder")
    pattern = Regex("function "*fname*"\\([\\s\\S]*?\\nend\\n")
    body = match(pattern,source).match
    @assert count("for q2 in 1:n_full",body)==1
    body = replace(body,"function "*fname*"("=>"function "*fname*"_concurrency_pilot(",
                   "for q2 in 1:n_full"=>"for q2 in (167, 911, 1801, 2329)")
    Base.include_string(LDT,body,"concurrency_pilot_generated.jl")
end

function main()
    c = only(filter(c->c.name=="SW_Si_conventional",CASES))
    uc,fcs,_ = load_case(c)
    mesh = benchmark_mesh(uc)
    pd = LDT.PhononDispersions(uc,fcs[1],mesh;n_threads=Threads.nthreads())
    spectrum_check(pd)
    pi,pa = LDT.precompute_planck_data(mesh,pd,c.temperature,Threads.nthreads())
    rows = []
    for (which,fname,fc) in (("F1",:free_energy_fourthorder_concurrency_pilot,fcs[3]),
                            ("F2",:free_energy_thirdorder_concurrency_pilot,fcs[2]))
        fn = getfield(LDT,fname)
        # First pass compiles and exercises the same concurrency; second is timed.
        println("CONCURRENCY WARMUP ",which);flush(stdout)
        fn(uc,fc,mesh,pd,pi,pa,c.temperature,true;n_threads=Threads.nthreads())
        GC.gc()
        println("CONCURRENCY PILOT ",which);flush(stdout)
        t = @elapsed fn(uc,fc,mesh,pd,pi,pa,c.temperature,true;n_threads=Threads.nthreads())
        row = Dict("kernel"=>which,"seconds"=>t,"estimated_full_seconds"=>t*3375/4)
        push!(rows,row)
        save_toml(joinpath(ROOT,"preflight/concurrency_pilot.toml"),
            Dict("scope"=>"Extrapolated cost only, never a plotted runtime", "q2_samples"=>4,
                 "n_ibz"=>length(mesh),"threads"=>Threads.nthreads(),"records"=>rows))
        println(row);flush(stdout)
    end
end
main()
