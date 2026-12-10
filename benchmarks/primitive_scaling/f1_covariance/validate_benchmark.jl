# Run against the isolated optimized LDT environment, not the baseline env.
const BENCHMARK_ROOT = get(ENV,"F1_BENCHMARK_ROOT",normpath(joinpath(@__DIR__,"..","..")))
include(joinpath(BENCHMARK_ROOT,"benchmark_common.jl"))
using Test, SHA, Statistics
Base.include(LDT,joinpath(dirname(pathof(LDT)),"..","test","reference","f1_branch_sum.jl"))
const OUT = joinpath(@__DIR__,"final")
mkpath(OUT)

function call_f1(fn,uc,fc,mesh,pd,pi,pa,T,quantum)
    fn(uc,fc,mesh,pd,pi,pa,T,quantum;n_threads=Threads.nthreads())
end

function main()
    results = Any[]
    names = isempty(ARGS) ? ["LJ_Ar_primitive","SW_Si_primitive"] : ARGS
    @assert all(name->name in ["LJ_Ar_primitive","SW_Si_primitive","GaN_wurtzite"],names)
    for name in names
        c = only(filter(c->c.name==name,CASES))
        uc,fcs,_ = load_case(c)
        small = benchmark_mesh(uc,3)
        spd = LDT.PhononDispersions(uc,fcs[1],small;n_threads=Threads.nthreads())
        spectrum_check(spd)
        errors = Float64[]
        @testset "$name small-grid F1 parity" begin
            for quantum in (false,true), T in (8.,c.temperature)
                pi,pa = LDT.precompute_planck_data(small,spd,T,Threads.nthreads())
                old = call_f1(LDT.free_energy_fourthorder_reference,uc,fcs[3],small,spd,pi,pa,T,quantum)
                new = call_f1(LDT.free_energy_fourthorder,uc,fcs[3],small,spd,pi,pa,T,quantum)
                for (x,y) in zip(new,old)
                    @test isapprox(x,y;rtol=2e-10,atol=1e-15)
                    push!(errors,abs(x-y)/max(abs(y),1e-30))
                end
            end
        end
        mesh = benchmark_mesh(uc,15)
        pd = LDT.PhononDispersions(uc,fcs[1],mesh;n_threads=Threads.nthreads())
        spectrum_check(pd)
        pi,pa = LDT.precompute_planck_data(mesh,pd,c.temperature,Threads.nthreads())
        baseline_path = joinpath(ROOT,"runs","benchmark",name,"results.toml")
        baseline = TOML.parsefile(baseline_path)
        old_records = filter(r->r["kernel"]=="F1",baseline["records"])
        @assert !isempty(old_records)
        expected = old_records[1]["result_F_S_Cv_atomic_units"]
        row = Dict("case"=>name,"atoms"=>length(uc),"n_ibz"=>length(mesh),
            "full_mesh"=>[15,15,15],"threads"=>Threads.nthreads(),
            "blas_threads"=>BLAS.get_num_threads(),"small_grid_max_relative_error"=>maximum(errors),
            "baseline_records"=>old_records,"records"=>Any[],"discarded_compile_records"=>Any[])
        progress = LDT.Progress(length(mesh);dt=0.0,desc="Progress warmup")
        LDT.next!(progress); LDT.finish!(progress)
        for repetition in 1:3
            accepted = false
            for attempt in 1:3
                GC.gc()
                timed = @timed call_f1(LDT.free_energy_fourthorder,uc,fcs[3],mesh,pd,pi,pa,c.temperature,true)
                @test all(isapprox.(collect(timed.value),expected;rtol=2e-10,atol=1e-15))
                record = Dict("repetition"=>repetition,"seconds"=>timed.time,"allocated_bytes"=>timed.bytes,
                    "gc_seconds"=>timed.gctime,"compile_seconds"=>get(timed,:compile_time,0.),
                    "result_F_S_Cv_atomic_units"=>collect(timed.value),
                    "max_relative_error"=>maximum(abs.((collect(timed.value).-expected)./expected)))
                if record["compile_seconds"]>0.001 && record["compile_seconds"]>0.001timed.time
                    push!(row["discarded_compile_records"],record)
                    continue
                end
                push!(row["records"],record)
                save_toml(joinpath(OUT,name*".toml"),row)
                println("F1 RESULT ",name," repetition=",repetition," seconds=",timed.time,
                    " relative_error=",record["max_relative_error"]);flush(stdout)
                accepted = true
                break
            end
            @assert accepted "Unable to obtain a compilation-free F1 timing"
        end
        row["mean_seconds"] = mean(r["seconds"] for r in row["records"])
        row["std_seconds"] = std([r["seconds"] for r in row["records"]])
        row["baseline_mean_seconds"] = mean(r["seconds"] for r in old_records)
        row["speedup"] = row["baseline_mean_seconds"]/row["mean_seconds"]
        save_toml(joinpath(OUT,name*".toml"),row)
        push!(results,row)
    end
    summary_name = isempty(ARGS) ? "summary.toml" : "summary_"*join(names,"_")*".toml"
    save_toml(joinpath(OUT,summary_name),Dict("status"=>"passed","cases"=>results,
        "julia_version"=>string(VERSION),"scope"=>"F1 including covariance preparation and fused S/Cv; F2 unchanged",
        "source_sha256"=>Dict(f=>bytes2hex(sha256(read(joinpath(dirname(pathof(LDT)),"anharmonic",f))))
            for f in ["free_energy.jl","f1_covariance.jl"])))
end
main()
