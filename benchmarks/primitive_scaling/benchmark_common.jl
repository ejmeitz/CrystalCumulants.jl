using CrystalCumulants, LatticeDynamicsToolkit, LinearAlgebra, StaticArrays, TOML, Serialization
const LDT = LatticeDynamicsToolkit
const ROOT = @__DIR__
BLAS.set_num_threads(1)
const CASES = [
    (name="LJ_Ar_primitive",source="data/existing/LJ_Argon_80K",temperature=80.0,conventional=false),
    (name="SW_Si_primitive",source="data/existing/SW_Silicon_1600K",temperature=1600.0,conventional=false),
    (name="LJ_Ar_conventional",source="data/existing/LJ_Argon_80K",temperature=80.0,conventional=true),
    (name="GaN_wurtzite",source="data/generated/GaN_nonpolar",temperature=300.0,conventional=false),
    (name="SW_Si_conventional",source="data/existing/SW_Silicon_1600K",temperature=1600.0,conventional=true),
]

function load_source(c)
    folder = joinpath(ROOT,c.source)
    p = joinpath(folder,"infile.ucposcar")
    uc = CrystalStructure(p)
    fcs = (read_ifc2(joinpath(folder,"infile.forceconstant"),p),
           read_ifc3(joinpath(folder,"infile.forceconstant_thirdorder"),p),
           read_ifc4(joinpath(folder,"infile.forceconstant_fourthorder"),p))
    return uc,fcs
end

# Preserve every stored periodic interaction, including different images of one
# basis atom. This avoids enumerating unstored triplets/quartets at the cutoff.
function periodic_remap(uc,sc,fcs)
    z = SVector{3,Float64}(0,0,0)
    central = map(1:length(sc)) do i
        matches = filter(1:length(uc)) do u
            d = uc.L_inv*(sc.x_cart[i]-uc.x_cart[u])
            sc.species[i] == uc.species[u] && norm(d-round.(d))<1e-8
        end
        length(matches)==1 || error("Nonunique primitive basis mapping")
        only(matches)
    end
    function locate(i,r)
        p = sc.L_inv*(sc.x_cart[i]+r)
        for j in 1:length(sc)
            d = p-sc.x_frac[j]
            n = SVector{3,Int16}(round.(Int,d))
            if norm(d-n)<1e-8
                lv = sc.L*n
                @assert norm(sc.x_cart[j]+lv-sc.x_cart[i]-r)<1e-8
                return j,lv,n
            end
        end
        error("Unmapped periodic interaction")
    end
    fc2,fc3,fc4 = fcs
    @assert !fc2.has_polar_data
    a2 = [map(fc2.atoms[central[i]]) do t
        j,lv,n = locate(i,t.r)
        LDT.FC2Data(SVector(i,j),SVector(z,lv),t.r,n,t.ifcs)
    end for i in 1:length(sc)]
    a3 = [map(fc3.atoms[central[i]]) do t
        j,lv2,n2 = locate(i,t.rv2)
        k,lv3,n3 = locate(i,t.rv3)
        LDT.FC3Data(SVector(i,j,k),SVector(z,lv2,lv3),z,t.rv2,t.rv3,n2,n3,t.ifcs)
    end for i in 1:length(sc)]
    a4 = [map(fc4.atoms[central[i]]) do t
        j,lv2,n2 = locate(i,t.rv2)
        k,lv3,n3 = locate(i,t.rv3)
        l,lv4,n4 = locate(i,t.rv4)
        LDT.FC4Data(SVector(i,j,k,l),SVector(z,lv2,lv3,lv4),z,t.rv2,t.rv3,t.rv4,n2,n3,n4,t.ifcs)
    end for i in 1:length(sc)]
    remapped = (IFC2(length(sc),fc2.r_cut,a2,false,LDT.PolarIFC2(length(sc))),
                IFC3(length(sc),fc3.r_cut,a3),IFC4(length(sc),fc4.r_cut,a4))
    factor = length(sc) ÷ length(uc)
    for (old,new) in zip(fcs,remapped)
        @assert sum(length,new.atoms)==factor*sum(length,old.atoms)
    end
    return remapped
end

function folding_check(uc,sc,fc2,newfc2)
    factor = length(sc) ÷ length(uc)
    maxerr = 0.0
    for qs in (SVector(0.,0.,0.),SVector(.13,.21,.31),SVector(.37,.11,.07))
        primitive_q = SVector{3,Float64}[]
        for a in 0:3,b in 0:3,c in 0:3
            q = mod.(uc.L' * sc.L_inv' * (qs+SVector(a,b,c)),1)
            all(p->norm((q-p)-round.(q-p))>1e-8,primitive_q) && push!(primitive_q,q)
        end
        @assert length(primitive_q)==factor
        expected = sort(vcat([eigvals(Hermitian(dynmat_q(fc2,uc,q;include_polar=false))) for q in primitive_q]...))
        actual = eigvals(Hermitian(dynmat_q(newfc2,sc,qs;include_polar=false)))
        err = maximum(abs,expected-actual)/maximum(abs,expected)
        maxerr = max(maxerr,err)
    end
    @assert maxerr<1e-8 "Folded phonon spectra disagree"
    return maxerr
end

function load_case(c;prepare=false)
    uc,fcs = load_source(c)
    if !c.conventional
        return uc,fcs,0.0
    end
    folder = joinpath(ROOT,"data/generated",c.name)
    p = joinpath(folder,"infile.ucposcar")
    sc = CrystalStructure(p)
    newfcs = periodic_remap(uc,sc,fcs)
    err = folding_check(uc,sc,fcs[1],newfcs[1])
    if prepare
        serialize(joinpath(folder,"periodic_ifcs.jls"),newfcs)
    end
    return sc,newfcs,err
end

# Spglib determines the IBZ. Reindex its full grid to the z-fast order expected
# by fft_third_grid_index. Use input-cell volume and atom count consistently.
# This adapter does not modify either timed F1/F2 kernel.
function benchmark_mesh(uc,n=15)
    sg = LDT.Spglib
    cell = sg.SpglibCell(Matrix(uc.L),uc.x_frac,Int.(LDT.AtomsBase.atomic_number(uc,:)))
    bz = sg.get_ir_reciprocal_mesh(cell,[n,n,n];is_time_reversal=true)
    idx(g) = mod(g[1],n)*n*n+mod(g[2],n)*n+mod(g[3],n)+1
    mapping = zeros(Int,n^3)
    for i in eachindex(bz.grid_address)
        mapping[idx(bz.grid_address[i])] = idx(bz.grid_address[bz.ir_mapping_table[i]])
    end
    reps = sort(unique(mapping))
    @assert minimum(reps)>0
    ir = Dict(r=>i for (i,r) in enumerate(reps))
    points = [SVector(i/n,j/n,k/n) for i in 0:n-1 for j in 0:n-1 for k in 0:n-1]
    full = [QPointFull(points[i],1/n^3,ir[mapping[i]]) for i in 1:n^3]
    weights = [count(==(r),mapping)/n^3 for r in reps]
    radius = cbrt(3/(4pi*abs(det(uc.L))*n^3))
    mesh = FFTMesh{true,Int}(SVector(n,n,n),points[reps],weights,reps,full,radius,length(uc))
    @assert isapprox(sum(weights),1;atol=1e-12)
    for i in reps,j in 1:n^3
        k = fft_third_grid_index(i,j,(n,n,n))
        q = points[i]+points[j]+points[k]
        @assert norm(q-round.(q))<1e-12
    end
    return mesh
end

function spectrum_check(pd)
    negative = sum(p->count(<(-LDT.lo_freqtol),p.omega),pd.aq)
    skipped = sum(p->count(<(LDT.lo_freqtol),p.omega),pd.aq)
    @assert negative==0 "Negative modes would understate timing workload"
    @assert skipped==3 "Unexpected mode skipping would understate timing workload"
    return Dict("negative_modes"=>negative,"skipped_modes"=>skipped)
end

function kernel_call(which,uc,fcs,mesh,pd,pi,pa,T,nt)
    if which=="F1"
        LDT.free_energy_fourthorder(uc,fcs[3],mesh,pd,pi,pa,T,true;n_threads=nt)
    else
        LDT.free_energy_thirdorder(uc,fcs[2],mesh,pd,pi,pa,T,true;n_threads=nt)
    end
end

function save_toml(path,data)
    mkpath(dirname(path))
    open(io->TOML.print(io,data),path*".tmp","w")
    mv(path*".tmp",path;force=true)
end
