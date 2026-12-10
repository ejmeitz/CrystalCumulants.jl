using TDEPWrapper, TOML
# Explicit invocation only. This script is staged now; no candidate fit is launched.
length(ARGS)>=1 || error("Usage: fit_tdep.jl beta_Zr|MgO|CsPbBr3 [rc2 rc3 rc4 stride ranks]")
name=ARGS[1]
defaults=Dict("beta_Zr"=>(100.,5.2,3.7,4,8),"MgO"=>(100.,4.4,3.2,2,8),"CsPbBr3"=>(7.5,4.5,3.8,1,8))
haskey(defaults,name) || error("Unknown candidate")
rc2,rc3,rc4,stride,ranks=length(ARGS)==6 ? (parse(Float64,ARGS[2]),parse(Float64,ARGS[3]),parse(Float64,ARGS[4]),parse(Int,ARGS[5]),parse(Int,ARGS[6])) : defaults[name]
length(ARGS) in (1,6) || error("Supply either no overrides or all five parameters")
folder=joinpath(@__DIR__,name,"fit","initial")
for file in ("infile.ucposcar","infile.ssposcar","infile.meta","infile.positions","infile.forces","infile.stat")
    isfile(joinpath(folder,file)) || error("Missing $file; run prepare_fits.py after staging/generating data")
end
cmd=ExtractForceConstants(secondorder_cutoff=rc2,thirdorder_cutoff=rc3,fourthorder_cutoff=rc4,
    stride=stride,polar=false,potential_energy_differences=false)
details=Dict("case"=>name,"cutoffs_A"=>[rc2,rc3,rc4],"stride"=>stride,"mpi_ranks"=>ranks,"status"=>"running")
save()=open(io->TOML.print(io,details),joinpath(folder,"fit.toml"),"w")
save();start=time()
try
    execute(cmd,folder,ranks,true)
    details["status"]="fit_completed_pending_rank_and_spectrum_validation"
catch err
    details["status"]="failed";details["error"]=sprint(showerror,err);rethrow()
finally
    details["elapsed_seconds"]=time()-start;save()
end
