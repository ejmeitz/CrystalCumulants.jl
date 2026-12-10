include(normpath(joinpath(@__DIR__,"..","..","benchmark_common.jl")))
using Profile, SHA, Statistics, Test
const OUT = joinpath(@__DIR__,"final")
const SF = Base.StackTraces.StackFrame
mkpath(OUT)

function category(frames)
    funcs = [string(f.func) for f in frames]
    files = [basename(string(f.file)) for f in frames]
    if any(s->occursin(r"task_get_next|uv_cond_wait|pthread_cond_wait|poptask|jl_thread_suspend|ijl_thread_suspend",s),funcs)
        return "scheduler_or_idle"
    elseif any(s->occursin("pretransform_phi4!",s),funcs)
        return "F1_Fourier"
    elseif any(s->occursin("pretransform_phi3!",s),funcs)
        return "F2_Fourier"
    elseif any(s->occursin("_contract_fourthorder_covariances",s),funcs) ||
           any(f->basename(string(f.file))=="f1_covariance.jl" && f.line>=48,frames)
        return "F1_contraction"
    elseif "f1_covariance.jl" in files
        return "F1_covariance_preparation"
    elseif any(s->occursin("_thirdorder_modes!",s),funcs) ||
           any(f->basename(string(f.file))=="f2_mode_transform.jl" && f.line>=28,frames)
        return "F2_mode_transforms"
    elseif "f2_mode_transform.jl" in files
        return "F2_eigenvector_preparation"
    elseif any(s->occursin("fft_third_grid_index",s)||occursin("q_cart_from_frac",s),funcs)
        return "q_coordinate_and_momentum"
    elseif any(f->basename(string(f.file))=="free_energy.jl" && 210<=f.line<=284,frames)
        return "F2_thermal_branch_loop"
    elseif any(s->occursin(r"gc_collect|gc_mark|gc_sweep|gc_safepoint",s),funcs)
        return "GC_runtime"
    elseif "free_energy.jl" in files
        return "kernel_other_or_dispatch"
    else
        return "other_runtime"
    end
end

function cpu_summary(data,dict)
    counts = Dict{String,Int}()
    selflines = Dict{String,Int}()
    frames = SF[]
    for ip in data
        if ip==0
            isempty(frames) && continue
            c = category(frames)
            counts[c] = get(counts,c,0)+1
            top = first(frames)
            key = string(top.file,":",top.line," ",top.func)
            selflines[key] = get(selflines,key,0)+1
            empty!(frames)
        else
            append!(frames,get(dict,ip,SF[]))
        end
    end
    total = sum(values(counts))
    active = total-get(counts,"scheduler_or_idle",0)
    return Dict("sample_count"=>total,"nonidle_sample_count"=>active,
        "categories"=>[Dict("category"=>k,"samples"=>v,"all_sample_percent"=>100v/total,
            "nonidle_sample_percent"=>k=="scheduler_or_idle" ? 0. : 100v/active)
            for (k,v) in sort(collect(counts);by=last,rev=true)],
        "top_leaf_frames"=>[Dict("location"=>k,"samples"=>v) for (k,v) in first(sort(collect(selflines);by=last,rev=true),min(30,length(selflines)))],
        "interpretation"=>"Mutually exclusive algorithm-stack categories; include nested runtime costs. Nonidle shares are active sampled-stack shares, not wall-time fractions. Scheduler classification is heuristic; raw profiles are retained.")
end

function timed_record(t)
    Dict("seconds"=>t.time,"allocated_bytes"=>t.bytes,"gc_seconds"=>t.gctime,
         "compile_seconds"=>get(t,:compile_time,0.))
end

function phase!(report,label,fn)
    haskey(report["phases"],label) && return fn()
    fn() # warm this exact wrapper separately
    rows = Any[]
    value = nothing
    for _ in 1:3
        GC.gc()
        t = @timed fn()
        push!(rows,timed_record(t))
        value = t.value
    end
    report["phases"][label] = Dict("records"=>rows,"median_seconds"=>median(r["seconds"] for r in rows),
        "mean_allocated_bytes"=>mean(r["allocated_bytes"] for r in rows))
    save_toml(joinpath(OUT,"profile_summary.toml"),report)
    println("PHASE ",label," ",report["phases"][label]);flush(stdout)
    return value
end

function profile_cpu!(report,name,fn,expected)
    println("CPU PROFILE ",name);flush(stdout)
    rawpath = joinpath(OUT,"cpu_"*name*".jls")
    if isfile(rawpath)
        rawdata,dict = deserialize(rawpath)
        hasmeta = Profile.has_meta(rawdata)
        data = hasmeta ? Profile.strip_meta(rawdata) : rawdata
        printdata = hasmeta ? rawdata : Profile.add_fake_meta(rawdata)
        timing = Dict("recovered_raw_profile"=>true,"wall_time_not_saved"=>true)
        buffer_full = false
    else
        GC.gc()
        Profile.clear()
        t = @timed Profile.@profile fn()
        @test all(isapprox.(collect(t.value),expected;rtol=2e-12,atol=1e-15))
        rawdata,dict = Profile.retrieve()
        data = Profile.strip_meta(rawdata)
        printdata = rawdata
        timing = timed_record(t)
        buffer_full = Profile.is_buffer_full()
        @assert !buffer_full "Incomplete CPU profile"
        serialize(rawpath,(rawdata,dict))
    end
    summary = cpu_summary(data,dict)
    summary["profiled_call"] = timing
    summary["buffer_full"] = buffer_full
    @assert !summary["buffer_full"] "Incomplete CPU profile"
    report["cpu"][name] = summary
    save_toml(joinpath(OUT,"profile_summary.toml"),report)
    for (format,kwargs) in ((:flat,(sortedby=:overhead,mincount=20)),(:tree,(maxdepth=35,mincount=40)))
        open(joinpath(OUT,"cpu_"*name*"_"*string(format)*".txt"),"w") do io
            Profile.print(IOContext(io,:displaysize=>(2000,240)),printdata,dict;format,C=true,kwargs...)
        end
    end
    report["cpu"][name] = summary
    save_toml(joinpath(OUT,"profile_summary.toml"),report)
    Profile.clear()
    println("CPU COMPLETE ",name," ",summary["categories"]);flush(stdout)
end

function profile_allocs!(report,name,fn,expected)
    println("ALLOCATION PROFILE ",name);flush(stdout)
    Profile.Allocs.clear()
    GC.gc()
    rate = 0.0001
    t = @timed Profile.Allocs.@profile sample_rate=rate fn()
    @test all(isapprox.(collect(t.value),expected;rtol=2e-12,atol=1e-15))
    allocs = Profile.Allocs.fetch()
    serialize(joinpath(OUT,"allocations_"*name*".jls"),allocs)
    counts = Dict{Tuple{String,String,String},Tuple{Int,Int}}()
    for a in allocs.allocs
        c = category(a.stacktrace)
        frames = filter(f->occursin("LatticeDynamicsToolkit.jl/src",string(f.file)),a.stacktrace)
        site = isempty(frames) ? "outside_LDT" : string(first(frames).file,":",first(frames).line," ",first(frames).func)
        key = (c,string(a.type),site)
        n,b = get(counts,key,(0,0))
        counts[key] = (n+1,b+a.size)
    end
    rows = [Dict("category"=>k[1],"type"=>k[2],"site"=>k[3],"sampled_count"=>v[1],"sampled_bytes"=>v[2])
        for (k,v) in sort(collect(counts);by=x->last(x)[1],rev=true)]
    summary = Dict("sample_rate"=>rate,"sampled_allocations"=>length(allocs.allocs),
        "groups"=>rows,"profiled_call"=>timed_record(t),
        "interpretation"=>"Samples are uniform by allocation event, not bytes; rare large buffers can be missed. Use measured allocation totals for bytes, sampled stacks to identify sources. Profiled wall times are not benchmark replacements.")
    report["allocations"][name] = summary
    save_toml(joinpath(OUT,"allocations_"*name*".toml"),summary)
    save_toml(joinpath(OUT,"profile_summary.toml"),report)
    Profile.Allocs.clear()
    println("ALLOCATION COMPLETE ",name," samples=",summary["sampled_allocations"]);flush(stdout)
end

function main()
    nt = Threads.nthreads()
    @assert nt==40 && BLAS.get_num_threads()==1
    c = only(filter(c->c.name=="SW_Si_conventional",CASES))
    report = Dict{String,Any}("status"=>"preparing","case"=>c.name,"threads"=>nt,"blas_threads"=>1,
        "full_mesh"=>[15,15,15],"phases"=>Dict{String,Any}(),"cpu"=>Dict{String,Any}(),"allocations"=>Dict{String,Any}(),
        "source_sha256"=>Dict(f=>bytes2hex(sha256(read(joinpath(dirname(pathof(LDT)),"anharmonic",f))))
            for f in ("free_energy.jl","f1_covariance.jl","f2_mode_transform.jl")))
    checkpoint = joinpath(OUT,"profile_summary.toml")
    if isfile(checkpoint)
        previous = TOML.parsefile(checkpoint)
        @assert previous["source_sha256"]==report["source_sha256"]
        report = previous
    end
    setup = @timed load_case(c)
    uc,fcs,fold_error = setup.value
    report["cold_input_load_remap_and_folding_check"] = timed_record(setup)
    report["cold_setup_note"] = "Includes JIT, I/O, remapping and validation; not a warmed production setup measurement."
    small = benchmark_mesh(uc,3)
    spd = LDT.PhononDispersions(uc,fcs[1],small;n_threads=nt)
    spi,spa = LDT.precompute_planck_data(small,spd,c.temperature,nt)
    for name in ("F1","F2")
        kernel_call(name,uc,fcs,small,spd,spi,spa,c.temperature,nt)
    end
    mesh = phase!(report,"mesh_adapter_including_validation",()->benchmark_mesh(uc,15))
    pd = phase!(report,"phonons",()->LDT.PhononDispersions(uc,fcs[1],mesh;n_threads=nt))
    spectrum_check(pd)
    pi,pa = phase!(report,"occupations",()->LDT.precompute_planck_data(mesh,pd,c.temperature,nt))
    phase!(report,"F1_covariances",()->(LDT._fourthorder_covariances(pd.iq,pi,c.temperature,true,nt),
                                       LDT._fourthorder_covariances(pd.aq,pa,c.temperature,true,nt)))
    phase!(report,"F2_scaled_eigenvectors",()->(LDT._thirdorder_eigenvectors(pd.iq,nt),LDT._thirdorder_eigenvectors(pd.aq,nt)))
    baseline = TOML.parsefile(joinpath(@__DIR__,"..","eight_atom_optimized","final","results.toml"))
    report["unprofiled_baseline_summary"] = baseline["summary"]
    Profile.init(n=2_000_000,delay=.01)
    Profile.@profile sleep(.02)
    Profile.clear()
    Profile.Allocs.@profile sample_rate=.0001 sleep(.01)
    Profile.Allocs.clear()
    report["status"] = "profiling"
    for name in ("F1","F2")
        expected = first(filter(r->r["kernel"]==name,baseline["records"]))["result_F_S_Cv_atomic_units"]
        fn = ()->kernel_call(name,uc,fcs,mesh,pd,pi,pa,c.temperature,nt)
        profile_cpu!(report,name,fn,expected)
        profile_allocs!(report,name,fn,expected)
    end
    report["status"] = "complete"
    save_toml(joinpath(OUT,"profile_summary.toml"),report)
    println("PROFILING COMPLETE");flush(stdout)
end
main()
