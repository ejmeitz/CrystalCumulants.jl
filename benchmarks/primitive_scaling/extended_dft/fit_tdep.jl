using TDEPWrapper,TOML,Dates
@assert length(ARGS) in (1,2,3)
name=ARGS[1]
attempt=length(ARGS)>=2 ? ARGS[2] : "initial"
ranks=length(ARGS)==3 ? parse(Int,ARGS[3]) : 40
@assert name in ("LiYS2","Li4NCl","KTaO3","CuSbS2")
folder=joinpath(@__DIR__,name,"fit",attempt)
@assert !isfile(joinpath(folder,"fit.toml")) "Existing fit: select a new attempt directory"
rc3,rc4=name in ("LiYS2","KTaO3") ? (4.1,3.2) : (3.4,2.9)
cmd=ExtractForceConstants(secondorder_cutoff=100.,thirdorder_cutoff=rc3,
    fourthorder_cutoff=rc4,stride=1,polar=false,potential_energy_differences=false)
meta=Dict("case"=>name,"cutoffs_A"=>[100.,rc3,rc4],"mpi_ranks"=>ranks,
    "status"=>"running","started_utc"=>string(now(UTC)))
save()=open(io->TOML.print(io,meta),joinpath(folder,"fit.toml"),"w")
save();start=time()
try
    execute(cmd,folder,ranks,true)
    meta["status"]="fit_completed_pending_validation"
catch err
    meta["status"]="failed";meta["error"]=sprint(showerror,err);rethrow()
finally
    meta["elapsed_seconds"]=time()-start;meta["finished_utc"]=string(now(UTC));save()
end
