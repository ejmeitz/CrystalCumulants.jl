include(normpath(joinpath(@__DIR__,"..","..","benchmark_common.jl")))
using Test, SHA, Statistics
for file in ("f1_branch_sum.jl","f2_branch_sum.jl")
    Base.include(LDT,joinpath(dirname(pathof(LDT)),"..","test","reference",file))
end

function kernel(fn,uc,fc,mesh,pd,pi,pa,T,quantum)
    fn(uc,fc,mesh,pd,pi,pa,T,quantum;n_threads=Threads.nthreads())
end

function memory_status()
    text = read("/proc/self/status",String)
    Dict(key=>parse(Int,match(Regex("(?m)^"*key*":\\s+(\\d+)"),text).captures[1])*1024
         for key in ("VmRSS","VmHWM"))
end

function main()
    c = only(filter(c->c.name=="SW_Si_conventional",CASES))
    uc,fcs,fold_error = load_case(c)
    nt = Threads.nthreads()
    @assert length(uc)==8 && nt==40 && BLAS.get_num_threads()==1
    row = Dict("case"=>c.name,"atoms"=>8,"primitive_atoms"=>LDT.n_atoms_primitive(uc),
        "modes"=>24,"temperature_K"=>c.temperature,"threads"=>nt,"blas_threads"=>1,
        "full_mesh"=>[15,15,15],"folding_relative_error"=>fold_error,
        "interaction_blocks"=>[sum(length,fc.atoms) for fc in fcs],
        "source_sha256"=>Dict(f=>bytes2hex(sha256(read(joinpath(dirname(pathof(LDT)),"anharmonic",f))))
            for f in ("free_energy.jl","f1_covariance.jl","f2_mode_transform.jl")),
        "validation"=>Any[],"records"=>Any[],"discarded_compile_records"=>Any[],
        "status"=>"validating","julia_version"=>string(VERSION),
        "scope"=>"Optimized reciprocal-space F1/F2 with fused S/Cv, covariance/scaled-eigenvector preparation, Fourier transforms and allocations; excludes phonons, occupations and compilation",
        "baseline_note"=>"Original eight-atom full-grid runtimes were never measured; earlier concurrency-pilot extrapolations are not timing baselines")
    runpath = joinpath(@__DIR__,"runs","results.toml")
    save_toml(runpath,row)
    small = benchmark_mesh(uc,3)
    spd = LDT.PhononDispersions(uc,fcs[1],small;n_threads=nt)
    spectrum_check(spd)
    spi,spa = LDT.precompute_planck_data(small,spd,c.temperature,nt)
    methods = (("F1",LDT.free_energy_fourthorder,LDT.free_energy_fourthorder_reference,fcs[3]),
               ("F2",LDT.free_energy_thirdorder,LDT.free_energy_thirdorder_reference,fcs[2]))
    @testset "Eight-atom original versus optimized kernels" begin
        for (name,newfn,oldfn,fc) in methods, quantum in (false,true)
            println("VALIDATING ",name," quantum=",quantum);flush(stdout)
            old = kernel(oldfn,uc,fc,small,spd,spi,spa,c.temperature,quantum)
            new = kernel(newfn,uc,fc,small,spd,spi,spa,c.temperature,quantum)
            errors = Float64[]
            for (x,y) in zip(new,old)
                @test isapprox(x,y;rtol=2e-10,atol=1e-15)
                push!(errors,abs(x-y)/max(abs(y),1e-30))
            end
            push!(row["validation"],Dict("kernel"=>name,"quantum"=>quantum,
                "mesh"=>[3,3,3],"reference"=>collect(old),"optimized"=>collect(new),
                "max_relative_error"=>maximum(errors)))
            save_toml(runpath,row)
        end
    end
    mesh = benchmark_mesh(uc,15)
    pd = LDT.PhononDispersions(uc,fcs[1],mesh;n_threads=nt)
    row["spectrum"] = spectrum_check(pd)
    pi,pa = LDT.precompute_planck_data(mesh,pd,c.temperature,nt)
    row["n_ibz"] = length(mesh)
    row["n_full"] = length(mesh.k_full)
    @assert pd.n_mode==24 && length(mesh)==120 && length(mesh.k_full)==3375
    row["status"] = "timing"
    save_toml(runpath,row)
    progress = LDT.Progress(length(mesh);dt=0.0,desc="Progress warmup")
    LDT.next!(progress);LDT.finish!(progress)
    for repetition in 1:3
        order = repetition==2 ? reverse(methods) : methods
        for (name,fn,_,fc) in order
            accepted = false
            for attempt in 1:3
                GC.gc()
                row["current_kernel"] = name
                row["current_repetition"] = repetition
                row["measurement_started_unix"] = time()
                save_toml(runpath,row)
                println("TIMING ",name," repetition=",repetition," attempt=",attempt);flush(stdout)
                timed = @timed kernel(fn,uc,fc,mesh,pd,pi,pa,c.temperature,true)
                @test all(isfinite,timed.value)
                previous = filter(r->r["kernel"]==name,row["records"])
                if !isempty(previous)
                    @test all(isapprox.(collect(timed.value),previous[1]["result_F_S_Cv_atomic_units"];rtol=2e-12,atol=1e-15))
                end
                record = Dict("kernel"=>name,"repetition"=>repetition,"seconds"=>timed.time,
                    "allocated_bytes"=>timed.bytes,"gc_seconds"=>timed.gctime,
                    "compile_seconds"=>get(timed,:compile_time,0.),
                    "result_F_S_Cv_atomic_units"=>collect(timed.value),"process_memory_bytes"=>memory_status())
                if record["compile_seconds"]>.001 && record["compile_seconds"]>.001timed.time
                    push!(row["discarded_compile_records"],record)
                    save_toml(runpath,row)
                    continue
                end
                push!(row["records"],record)
                save_toml(runpath,row)
                println("RESULT ",name," repetition=",repetition," seconds=",timed.time);flush(stdout)
                accepted = true
                break
            end
            @assert accepted "Failed to obtain compilation-free timing"
        end
    end
    row["summary"] = [Dict("kernel"=>name,
        "mean_seconds"=>mean(r["seconds"] for r in row["records"] if r["kernel"]==name),
        "std_seconds"=>std([r["seconds"] for r in row["records"] if r["kernel"]==name]),
        "mean_allocated_bytes"=>mean(r["allocated_bytes"] for r in row["records"] if r["kernel"]==name))
        for name in ("F1","F2")]
    row["status"] = "complete"
    delete!(row,"current_kernel")
    delete!(row,"current_repetition")
    save_toml(runpath,row)
    save_toml(joinpath(@__DIR__,"final","results.toml"),row)
    println("COMPLETE ",row["summary"]);flush(stdout)
end
main()
