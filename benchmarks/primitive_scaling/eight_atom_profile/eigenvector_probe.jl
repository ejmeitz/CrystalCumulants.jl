# Allocation diagnostic only; does not alter either production kernel.
using LatticeDynamicsToolkit, StaticArrays, Random, TOML
const LDT = LatticeDynamicsToolkit
function read_field(p,repetitions)
    result = 0.0+0.0im
    n = length(p.omega)
    for _ in 1:repetitions, b in 1:n, i in 1:n
        result += p.egv[i,b]
    end
    result
end
function read_concrete(p::LDT.PhononDispersionPoint{N},repetitions) where N
    egv = p.egv::SMatrix{N,N,ComplexF64,N*N}
    result = 0.0+0.0im
    for _ in 1:repetitions, b in 1:N, i in 1:N
        result += egv[i,b]
    end
    result
end
function main()
    n=24
    p=LDT.PhononDispersionPoint{n}(ones(SVector{n,Float64}),zeros(SMatrix{3,n,Float64}),
        SMatrix{n,n,ComplexF64}(randn(MersenneTwister(741),ComplexF64,n,n)))
    read_field(p,1);read_concrete(p,1)
    a=@timed read_field(p,100)
    b=@timed read_concrete(p,100)
    @assert a.value==b.value
    result=Dict("declared_field_type"=>string(fieldtype(typeof(p),:egv)),
        "declared_field_is_concrete"=>isconcretetype(fieldtype(typeof(p),:egv)),
        "actual_value_type"=>string(typeof(p.egv)),"element_reads"=>100n*n,
        "field_access_allocated_bytes"=>a.bytes,"concrete_access_allocated_bytes"=>b.bytes,
        "results_identical"=>true,
        "scope"=>"Isolated getter allocation probe, not an end-to-end speedup measurement or production change")
    open(joinpath(@__DIR__,"final","eigenvector_probe.toml"),"w") do io
        TOML.print(io,result)
    end
    println(result)
end
main()
