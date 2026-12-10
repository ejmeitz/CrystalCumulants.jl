# Warmed timings of the final, validated reciprocal-space kernels.
include(joinpath(@__DIR__,"..","benchmark_common.jl"))
using Test, SHA, Statistics
if !("--skip-reference" in ARGS)
    for file in ("f1_branch_sum.jl","f2_branch_sum.jl")
        Base.include(LDT,joinpath(dirname(pathof(LDT)),"..","test","reference",file))
    end
end
const TEMPERATURES = Dict("beta_Zr"=>1300.,"MgO"=>307.0668660633561,"LiCoO2"=>300.,"SnSe"=>300.)
const EXPECTED_IBZ = Dict("beta_Zr"=>120,"MgO"=>120,"LiCoO2"=>344,"SnSe"=>512)
const EXTENDED_IBZ = Dict("BeTe"=>120,"CaF2"=>120,"LiYS2"=>344,"Li4NCl"=>344,
    "Cu3VSe4"=>120,"CuAlSe2"=>288,"Rb2AlTlH6"=>120,"MgAl2O4"=>120,"CuSbS2"=>512,"LiRhO2"=>120,"Ca2NH"=>120)
kernel(fn,uc,fc,mesh,pd,pi,pa,T,q) = fn(uc,fc,mesh,pd,pi,pa,T,q;n_threads=Threads.nthreads())
function memory_status()
    text=read("/proc/self/status",String)
    Dict(key=>parse(Int,match(Regex("(?m)^"*key*":\\s+(\\d+)"),text).captures[1])*1024 for key in ("VmRSS","VmHWM"))
end
function main(name;validate_only=false,reference=true)
    @assert reference || !validate_only
    @assert name != "SW_Si_conventional" && name != "CsPbBr3"
    extended=haskey(EXTENDED_IBZ,name)
    campaign_root=extended ? joinpath(ROOT,"extended_dft") : @__DIR__
    if extended
        c=(name=name,source=joinpath("extended_dft",name,"prepared"),temperature=300.,conventional=false)
        validation=TOML.parsefile(joinpath(ROOT,"extended_dft",name,"validation.toml"))
        @assert validation["ready_for_kernel_validation"]
        for (file,expected) in validation["input_sha256"]
            @assert bytes2hex(sha256(read(joinpath(ROOT,c.source,file))))==expected
        end
    elseif name=="LJ_Ne_primitive"
        c=(name=name,source="data/existing/LJ_Neon_14K",temperature=14.,conventional=false)
    elseif haskey(TEMPERATURES,name)
        c=(name=name,source=joinpath("candidates",name,"prepared"),temperature=TEMPERATURES[name],conventional=false)
    else
        c=only(filter(c->c.name==name,CASES))
    end
    uc,fcs,fold_error=load_case(c)
    nt=Threads.nthreads()
    @assert (validate_only || nt==40) && BLAS.get_num_threads()==1
    row=Dict("case"=>name,"atoms"=>length(uc),"primitive_atoms"=>LDT.n_atoms_primitive(uc),
        "temperature_K"=>c.temperature,"threads"=>nt,"blas_threads"=>1,"full_mesh"=>[15,15,15],
        "folding_relative_error"=>fold_error,"interaction_blocks"=>[sum(length,fc.atoms) for fc in fcs],
        "source_sha256"=>Dict(f=>bytes2hex(sha256(read(joinpath(dirname(pathof(LDT)),"anharmonic",f)))) for f in ("free_energy.jl","f1_covariance.jl","f2_mode_transform.jl")),
        "input_sha256"=>Dict(f=>bytes2hex(sha256(read(joinpath(ROOT,c.source,f)))) for f in ("infile.ucposcar","infile.forceconstant","infile.forceconstant_thirdorder","infile.forceconstant_fourthorder")),
        "validation"=>Any[],"records"=>Any[],"warmup_records"=>Any[],"discarded_compile_records"=>Any[],
        "status"=>"validating","julia_version"=>string(VERSION),
        "reference_validation_policy"=>reference ? "Classical and quantum F1/F2 parity on 3^3 mesh" : "No new reference run; unchanged kernels validated previously and on smallest new cases",
        "scope"=>"F1/F2 with fused S/Cv, internal preparation, Fourier transforms and allocations; excludes file loading, phonons, occupations and compilation",
        "repetition_note"=>"Three warmed deterministic repetitions, not independent stochastic seeds")
    runpath=joinpath(campaign_root,"runs",validate_only ? "validation" : "benchmark",name,"results.toml")
    save()=save_toml(runpath,row)
    save()
    methods=(("F1",LDT.free_energy_fourthorder,reference ? LDT.free_energy_fourthorder_reference : nothing,fcs[3]),
             ("F2",LDT.free_energy_thirdorder,reference ? LDT.free_energy_thirdorder_reference : nothing,fcs[2]))
    if reference
    small=benchmark_mesh(uc,3)
    spd=LDT.PhononDispersions(uc,fcs[1],small;n_threads=nt)
    spectrum_check(spd)
    spi,spa=LDT.precompute_planck_data(small,spd,c.temperature,nt)
    @testset "$name reference parity" begin
        for (label,newfn,oldfn,fc) in methods, q in (false,true)
            println("VALIDATING ",name," ",label," quantum=",q);flush(stdout)
            old=kernel(oldfn,uc,fc,small,spd,spi,spa,c.temperature,q)
            new=kernel(newfn,uc,fc,small,spd,spi,spa,c.temperature,q)
            @test all(isapprox.(collect(new),collect(old);rtol=2e-10,atol=1e-15))
            push!(row["validation"],Dict("kernel"=>label,"quantum"=>q,"mesh"=>[3,3,3],
                "reference"=>collect(old),"optimized"=>collect(new),
                "max_absolute_error"=>maximum(abs.(collect(new).-collect(old)))))
            save()
        end
    end
    end # optional reference validation
    if validate_only
        row["status"]="small_grid_validation_passed"
        save();return
    end
    mesh=benchmark_mesh(uc,15)
    pd=LDT.PhononDispersions(uc,fcs[1],mesh;n_threads=nt)
    row["spectrum"]=spectrum_check(pd)
    row["n_ibz"]=length(mesh)
    @assert length(mesh.k_full)==3375
    haskey(EXPECTED_IBZ,name) && @assert length(mesh)==EXPECTED_IBZ[name]
    extended && @assert length(mesh)==EXTENDED_IBZ[name]
    pi,pa=LDT.precompute_planck_data(mesh,pd,c.temperature,nt)
    row["status"]="warming"
    save()
    progress=LDT.Progress(length(mesh);dt=0.0,desc="Progress warmup")
    LDT.next!(progress);LDT.finish!(progress)
    for (label,fn,_,fc) in methods
        println("WARMING ",name," ",label);flush(stdout)
        GC.gc()
        timed=@timed kernel(fn,uc,fc,mesh,pd,pi,pa,c.temperature,true)
        @test all(isfinite,timed.value)
        push!(row["warmup_records"],Dict("kernel"=>label,"seconds"=>timed.time,
            "compile_seconds"=>get(timed,:compile_time,0.),"result_F_S_Cv_atomic_units"=>collect(timed.value)))
        save()
    end
    row["status"]="timing"
    for repetition in 1:3
        order=repetition==2 ? reverse(methods) : methods
        for (label,fn,_,fc) in order
            accepted=false
            for attempt in 1:3
                row["current_kernel"]=label;row["current_repetition"]=repetition;save()
                println("TIMING ",name," ",label," repetition=",repetition," attempt=",attempt);flush(stdout)
                GC.gc()
                timed=@timed kernel(fn,uc,fc,mesh,pd,pi,pa,c.temperature,true)
                expected=only(filter(r->r["kernel"]==label,row["warmup_records"]))["result_F_S_Cv_atomic_units"]
                @test all(isfinite,timed.value)
                @test all(isapprox.(collect(timed.value),expected;rtol=2e-12,atol=1e-15))
                record=Dict("kernel"=>label,"repetition"=>repetition,"seconds"=>timed.time,
                    "allocated_bytes"=>timed.bytes,"gc_seconds"=>timed.gctime,"compile_seconds"=>get(timed,:compile_time,0.),
                    "result_F_S_Cv_atomic_units"=>collect(timed.value),"process_memory_bytes"=>memory_status())
                if record["compile_seconds"]>0.001
                    push!(row["discarded_compile_records"],record);save();continue
                end
                push!(row["records"],record);save()
                println("RESULT ",name," ",label," repetition=",repetition," seconds=",timed.time);flush(stdout)
                accepted=true;break
            end
            @assert accepted "Unable to obtain compilation-free timing"
        end
    end
    row["summary"]=[Dict("kernel"=>label,"mean_seconds"=>mean(r["seconds"] for r in row["records"] if r["kernel"]==label),
        "median_seconds"=>median([r["seconds"] for r in row["records"] if r["kernel"]==label]),
        "std_seconds"=>std([r["seconds"] for r in row["records"] if r["kernel"]==label]),
        "mean_allocated_bytes"=>mean(r["allocated_bytes"] for r in row["records"] if r["kernel"]==label)) for label in ("F1","F2")]
    row["status"]="complete";delete!(row,"current_kernel");delete!(row,"current_repetition");save()
    save_toml(joinpath(campaign_root,extended ? "timings" : "final",name*".toml"),row)
    println("COMPLETE ",name," ",row["summary"]);flush(stdout)
end
validate_only="--validate-only" in ARGS
names=filter(x->x ∉ ("--validate-only","--skip-reference"),ARGS)
length(names)==1 || error("Supply one selected case and optional --validate-only")
main(only(names);validate_only,reference=!("--skip-reference" in ARGS))
