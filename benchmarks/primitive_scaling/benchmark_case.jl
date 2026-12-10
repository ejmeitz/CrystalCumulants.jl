include("benchmark_common.jl")
using SHA

material_compilation(r) = get(r,"compile_seconds",0.0)>0.001 && get(r,"compile_seconds",0.0)>0.001*r["seconds"]

function main()
    name = ARGS[1]
    mode = length(ARGS)>1 ? ARGS[2] : "run"
    c = only(filter(x->x.name==name,CASES))
    nt = Threads.nthreads()
    out = joinpath(ROOT,"runs/benchmark",name)
    mkpath(out)
    started = time()
    uc,fcs,fold_error = load_case(c;prepare=true)
    mesh = benchmark_mesh(uc,15)
    pd = LDT.PhononDispersions(uc,fcs[1],mesh;n_threads=nt)
    check = spectrum_check(pd)
    pi,pa = LDT.precompute_planck_data(mesh,pd,c.temperature,nt)
    info = Dict("case"=>name,"atoms"=>length(uc),"primitive_atoms"=>LDT.n_atoms_primitive(uc),
        "modes"=>3length(uc),"n_ibz"=>length(mesh),"n_full"=>3375,"mesh"=>[15,15,15],
        "julia_threads"=>nt,"blas_threads"=>BLAS.get_num_threads(),
        "quantum"=>true,"temperature_K"=>c.temperature,"conventional"=>c.conventional,
        "interaction_blocks"=>[sum(length,fc.atoms) for fc in fcs],
        "folding_relative_error"=>fold_error,"spectrum"=>check,
        "setup_seconds"=>time()-started,"julia_version"=>string(VERSION),
        "driver_sha256"=>bytes2hex(sha256(read(@__FILE__))),
        "compile_acceptance"=>"Compilation must be <=1 ms or <=0.1% of measured wall time; otherwise warm-up record is retained separately and repeated",
        "scope"=>"Unmodified production F1/F2 kernels including fused S/Cv, Fourier transform and scratch allocation; excludes setup and compilation",
        "status"=>"prepared","records"=>Any[])
    resultpath = joinpath(out,"results.toml")
    if isfile(resultpath) && mode=="run"
        old = TOML.parsefile(resultpath)
        if !isempty(get(old,"records",[]))
            @assert old["julia_threads"]==nt && old["mesh"]==[15,15,15]
            previous_sha = get(old,"driver_sha256",bytes2hex(sha256(read(joinpath(ROOT,"preflight/benchmark_case_initial.jl")))))
            for r in old["records"]
                get!(r,"measurement_driver_sha256",previous_sha)
            end
            info["records"] = filter(r->!material_compilation(r),old["records"])
            info["discarded_compile_records"] = vcat(get(old,"discarded_compile_records",[]),filter(material_compilation,old["records"]))
        end
    end
    save_toml(joinpath(out,"results.toml"),info)
    println("PREPARED ",name," atoms=",length(uc)," IBZ=",length(mesh)," threads=",nt); flush(stdout)
    mode=="prepare" && return

    # Two small-grid calls per kernel: compile identical mode-dependent code,
    # then measure a rough cost pilot. Pilot values are never plotted as timings.
    warmmesh = benchmark_mesh(uc,3)
    warmpd = LDT.PhononDispersions(uc,fcs[1],warmmesh;n_threads=nt)
    spectrum_check(warmpd)
    wi,wa = LDT.precompute_planck_data(warmmesh,warmpd,c.temperature,nt)
    pilots = Dict{String,Float64}()
    for which in ("F1","F2")
        println("WARMUP ",name," ",which); flush(stdout)
        kernel_call(which,uc,fcs,warmmesh,warmpd,wi,wa,c.temperature,nt)
        GC.gc()
        pilot = @timed kernel_call(which,uc,fcs,warmmesh,warmpd,wi,wa,c.temperature,nt)
        pilots[which] = pilot.time
        println("PILOT ",name," ",which," seconds=",pilot.time); flush(stdout)
    end
    info["pilot_3cubed_seconds"] = pilots
    info["pilot_n_ibz"] = length(warmmesh)
    info["status"] = "warmed"
    save_toml(joinpath(out,"results.toml"),info)
    mode=="pilot" && return
    # Fast small-grid warmups may never print a progress update; compile that
    # reporting path explicitly before timing the full calls.
    progress = LDT.Progress(length(mesh);dt=0.0,desc="Progress warmup")
    LDT.next!(progress)
    LDT.finish!(progress)
    for repetition in 1:3
        # Reverse kernel order for the middle repetition.
        order = repetition==2 ? ("F2","F1") : ("F1","F2")
        for which in order
            any(r->r["kernel"]==which && r["repetition"]==repetition,info["records"]) && continue
            for attempt in 1:3
                GC.gc()
                println("START ",name," ",which," repetition=",repetition," attempt=",attempt); flush(stdout)
                result = @timed kernel_call(which,uc,fcs,mesh,pd,pi,pa,c.temperature,nt)
                @assert all(isfinite,result.value)
                row = Dict("kernel"=>which,"repetition"=>repetition,"seconds"=>result.time,
                    "allocated_bytes"=>result.bytes,"gc_seconds"=>result.gctime,
                    "compile_seconds"=>get(result,:compile_time,0.0),
                    "measurement_driver_sha256"=>info["driver_sha256"],
                    "result_F_S_Cv_atomic_units"=>collect(result.value))
                if material_compilation(row)
                    push!(get!(info,"discarded_compile_records",Any[]),row)
                    save_toml(joinpath(out,"results.toml"),info)
                    println("DISCARDED compilation warmup: ",row["compile_seconds"]," seconds");flush(stdout)
                    attempt==3 && error("Repeated material compilation in timing")
                    continue
                end
                push!(info["records"],row)
                info["status"] = "running"
                save_toml(joinpath(out,"results.toml"),info)
                println("DONE ",name," ",which," repetition=",repetition," seconds=",result.time); flush(stdout)
                break
            end
        end
    end
    info["status"] = "complete"
    info["total_process_seconds"] = time()-started
    save_toml(joinpath(out,"results.toml"),info)
end
main()
