include(normpath(joinpath(@__DIR__,"..","..","benchmark_common.jl")))
using Test, SHA, Statistics
const OUT = joinpath(@__DIR__,"final")
mkpath(OUT)
# Preserve the validated source/environment and give its covariance routine
# a separate name for a paired, warmed preparation-only comparison.
original = joinpath(dirname(pathof(LDT)),"anharmonic","f1_covariance.jl")
Base.include_string(LDT,replace(read(original,String),
    "function _fourthorder_covariances("=>"function _fourthorder_covariances_boxed_reference("),original)
Base.include(LDT,joinpath(@__DIR__,"f1_covariance.jl"))
include(joinpath(dirname(pathof(LDT)),"..","test","f1_covariance.jl"))

function main()
    nt=Threads.nthreads()
    @assert nt==40 && BLAS.get_num_threads()==1
    c=only(filter(c->c.name=="SW_Si_conventional",CASES))
    uc,fcs,fold_error=load_case(c)
    mesh=benchmark_mesh(uc,15)
    pd=LDT.PhononDispersions(uc,fcs[1],mesh;n_threads=nt)
    spectrum_check(pd)
    pi,pa=LDT.precompute_planck_data(mesh,pd,c.temperature,nt)
    @assert length(uc)==8 && length(mesh)==120 && length(mesh.k_full)==3375
    row=Dict("status"=>"running","threads"=>nt,"blas_threads"=>1,
        "atoms"=>8,"full_mesh"=>[15,15,15],"n_ibz"=>length(mesh),
        "source_sha256"=>bytes2hex(sha256(read(joinpath(@__DIR__,"f1_covariance.jl")))),
        "preparation"=>Any[],"records"=>Any[],"discarded_compile_records"=>Any[])
    save()=save_toml(joinpath(OUT,"results.toml"),row)
    old=LDT._fourthorder_covariances_boxed_reference
    new=LDT._fourthorder_covariances
    prep(fn)=(fn(pd.iq,pi,c.temperature,true,nt),fn(pd.aq,pa,c.temperature,true,nt))
    a=prep(old);b=prep(new)
    @testset "Covariance arrays unchanged" begin
        for q in 1:2, key in (:value,:first,:second)
            @test getproperty(a[q],key)==getproperty(b[q],key)
        end
    end
    expected=3*16*24^2*(120+3375)
    for rep in 1:3
        methods=rep==2 ? (("concrete",new),("boxed",old)) : (("boxed",old),("concrete",new))
        for (label,fn) in methods
            GC.gc(); t=@timed prep(fn)
            push!(row["preparation"],Dict("method"=>label,"repetition"=>rep,
                "seconds"=>t.time,"allocated_bytes"=>t.bytes,"gc_seconds"=>t.gctime,
                "required_output_bytes"=>expected))
            label=="concrete" && @test t.bytes < expected+2_000_000
            println("PREP ",last(row["preparation"]));flush(stdout);save()
        end
    end
    previous=TOML.parsefile(joinpath(@__DIR__,"..","eight_atom_optimized","final","results.toml"))
    reference=first(filter(r->r["kernel"]=="F1",previous["records"]))["result_F_S_Cv_atomic_units"]
    for rep in 1:3
        accepted=false
        for attempt in 1:3
            GC.gc()
            t=@timed LDT.free_energy_fourthorder(uc,fcs[3],mesh,pd,pi,pa,c.temperature,true;n_threads=nt)
            @test all(isapprox.(collect(t.value),reference;rtol=2e-12,atol=1e-15))
            record=Dict("repetition"=>rep,"seconds"=>t.time,"allocated_bytes"=>t.bytes,
                "gc_seconds"=>t.gctime,"compile_seconds"=>get(t,:compile_time,0.),
                "result_F_S_Cv_atomic_units"=>collect(t.value))
            if record["compile_seconds"]>.001 && record["compile_seconds"]>.001t.time
                push!(row["discarded_compile_records"],record);save();continue
            end
            push!(row["records"],record);save()
            println("RESULT ",record);flush(stdout)
            accepted=true;break
        end
        @assert accepted
    end
    row["summary"]=Dict("mean_seconds"=>mean(r["seconds"] for r in row["records"]),
        "std_seconds"=>std([r["seconds"] for r in row["records"]]),
        "mean_allocated_bytes"=>mean(r["allocated_bytes"] for r in row["records"]))
    row["status"]="complete";save()
    println("COMPLETE ",row["summary"])
end
main()
