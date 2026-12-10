using TDEPWrapper, TOML, Dates
root = @__DIR__
if "--help-binary" in ARGS
    cmd = TDEPWrapper.TDEP_jll.extract_forceconstants()
    run(`$cmd --help`)
    exit()
end

function main()
    rc2,rc3,rc4 = 100.0,4.0,3.4
    stride = 10
    ncores = 8
    name = "GaN_nonpolar_rc2max_rc3_4.0_rc4_3.4_s10"
    folder = joinpath(root,"runs",name)
    mkpath(folder)
    for file in ("infile.ucposcar","infile.ssposcar","infile.meta",
                 "infile.positions","infile.forces","infile.stat")
        dest = joinpath(folder,file)
        ispath(dest) || symlink(joinpath(root,"data/external/GaN/raw",file),dest)
    end
    # Deliberately omit infile.lotosplitting and the --polar flag.
    cmd = ExtractForceConstants(secondorder_cutoff=rc2,thirdorder_cutoff=rc3,
        fourthorder_cutoff=rc4,polar=false,stride=stride,potential_energy_differences=false)
    details = Dict("name"=>name,"secondorder_cutoff_requested_A"=>rc2,
        "thirdorder_cutoff_requested_A"=>rc3,"fourthorder_cutoff_requested_A"=>rc4,
        "stride"=>stride,"mpi_ranks"=>ncores,"polar"=>false,
        "started_utc"=>string(now(UTC)),"status"=>"running",
        "scope"=>"Fit for computational timing inputs, not a convergence study")
    metadata = joinpath(folder,"fit.toml")
    open(io->TOML.print(io,details),metadata,"w")
    start = time()
    try
        execute(cmd,folder,ncores,true)
        details["status"] = "fit_completed_pending_validation"
    catch e
        details["status"] = "failed"
        details["error"] = sprint(showerror,e)
        rethrow()
    finally
        details["elapsed_seconds"] = time()-start
        details["finished_utc"] = string(now(UTC))
        open(io->TOML.print(io,details),metadata,"w")
    end
    println("Fit finished in ",details["elapsed_seconds"]," seconds; output: ",folder)
end
main()
