using ForceConstantConversion, StaticArrays, LinearAlgebra, TOML, Test
const FCC=ForceConstantConversion

function read_fourphonon4(path,uc)
    data=[FCC.FC4Data[] for _ in 1:length(uc)]
    lines=filter(!isempty,strip.(readlines(path)))
    count=parse(Int,lines[1]);at=2;cutoff=0.
    @assert length(lines)==1+count*(1+3+1+81)
    for block in 1:count
        @assert parse(Int,lines[at])==block;at+=1
        lvs=SVector{3,Float64}[SVector(0.,0.,0.)]
        for _ in 1:3
            lv=SVector{3,Float64}(parse.(Float64,split(lines[at])));at+=1
            frac=uc.L_inv*lv
            @assert maximum(abs,frac-round.(frac))<1e-7 "Translation is not a lattice image"
            push!(lvs,lv)
        end
        ids=SVector{4,Int}(parse.(Int,split(lines[at])));at+=1
        @assert all(i->1<=i<=length(uc),ids)
        tensor=zeros(3,3,3,3);seen=falses(3,3,3,3)
        for _ in 1:81
            fields=split(lines[at]);at+=1
            indices=Tuple(parse.(Int,fields[1:4]))
            @assert !seen[indices...]
            seen[indices...]=true;tensor[indices...]=parse(Float64,fields[5])
        end
        @assert all(seen) && all(isfinite,tensor)
        pos=[uc.x_cart[ids[j]]+lvs[j] for j in 1:4]
        rv=[pos[j]-pos[1] for j in 1:4]
        for i in 1:4, j in i+1:4
            cutoff=max(cutoff,norm(pos[i]-pos[j]))
        end
        flags=[SVector{3,Int16}(round.(Int16,uc.L_inv*rv[j])) for j in 2:4]
        push!(data[ids[1]],FCC.FC4Data(ids,SVector{4}(lvs),rv...,flags...,
            SArray{Tuple{3,3,3,3},Float64,4,81}(tensor)))
    end
    FCC.IFC4(cutoff,data)
end

function main()
    raw=joinpath(@__DIR__,"LiCoO2","raw")
    out=joinpath(@__DIR__,"LiCoO2","prepared")
    src=ShengBTE(joinpath(raw,"CONTROL");ifc2_path=joinpath(raw,"FORCE_CONSTANTS_2ND"),
        ifc3_path=joinpath(raw,"FORCE_CONSTANTS_3RD"))
    fc4=read_fourphonon4(joinpath(raw,"FORCE_CONSTANTS_4TH"),src.uc)
    convert_ifc(src,TDEP,out,2,3)
    FCC.write_ifc4(fc4,src,TDEP,out)
    restored=TDEP(joinpath(out,"infile.ucposcar");ssposcar_path=joinpath(out,"infile.ssposcar"),
        ifc2_path=joinpath(out,"infile.forceconstant"),ifc3_path=joinpath(out,"infile.forceconstant_thirdorder"),
        ifc4_path=joinpath(out,"infile.forceconstant_fourthorder"))
    @testset "LiCoO2 conversion roundtrip" begin
        @test Matrix(src.ifc2,src.uc,src.sc) ≈ Matrix(restored.ifc2,restored.uc,restored.sc)
        for (before,after) in ((src.ifc3,restored.ifc3),(fc4,restored.ifc4))
            @test sum(length,before.data)==sum(length,after.data)
            for (a,b) in zip(Iterators.flatten(before.data),Iterators.flatten(after.data))
                @test a.idxs==b.idxs
                @test all(isapprox.(a.lvs,b.lvs;atol=1e-7,rtol=1e-10))
                @test isapprox(a.ifcs,b.ifcs;atol=1e-12,rtol=1e-10)
            end
        end
    end
    info=Dict("status"=>"converted_pending_full_grid_harmonic_check","primitive_atoms"=>length(src.uc),
        "supercell_atoms"=>length(src.sc),"orders"=>[2,3,4],"units"=>"eV/angstrom^order",
        "blocks"=>[sum(length,src.ifc2.data),sum(length,src.ifc3.data),sum(length,fc4.data)],
        "cutoffs_A"=>[src.ifc2.r_cut,src.ifc3.r_cut,fc4.r_cut],
        "converter_commit"=>"ab856a8f3b13d789184a6537562ffe605bbf0c99",
        "polar_note"=>"Published CONTROL sets nonanalytic=true but supplies no Born/dielectric arrays; this conversion is nonpolar.")
    open(io->TOML.print(io,info),joinpath(@__DIR__,"LiCoO2","conversion_summary.toml"),"w")
    println(info)
end
main()
