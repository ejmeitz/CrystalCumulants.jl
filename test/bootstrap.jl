@testset "Paired V0 resampling" begin
    cc = CrystalCumulants
    rng = Xoshiro(358)
    n, b = 137, 53
    ce = AnalyticalEstimator("", "", "", n, b)
    v2 = rand(rng, n)
    v3 = 0.05 .* randn(rng, n)
    v4 = 0.01 .* rand(rng, n)
    v = v2 .+ v3 .+ v4 .- 6.0 .+ 1e-3 .* randn(rng, n)
    T = 80.0

    function run_bootstrap(data, hot, nt)
        Random.seed!(541)
        out = ntuple(_ -> fill(NaN, b), 4)
        cc._bootstrap!(out, data, T, ce, hot, nt, cc.Progress(b; enabled=false))
        return out
    end

    # Classical inputs alias V2. Quantum inputs include the explicit derivative.
    for (ref, dref) in ((v2, zeros(n)), (v2 .^ 2, v2 ./ T)), hot in (false, true)
        data = (v, v2, v3, v4, ref, dref)
        original = deepcopy(data)
        serial = run_bootstrap(data, hot, 1)
        for nt in (2, Threads.nthreads(), Threads.nthreads())
            @test run_bootstrap(data, hot, nt) == serial
        end
        @test data == original

        # Recreate the same paired draws using the direct estimator.
        Random.seed!(541)
        seeds = rand(UInt64, b)
        idxs = zeros(Int, n)
        for i in eachindex(seeds)
            cc.sample!(Xoshiro(seeds[i]), 1:n, idxs; replace=true)
            expected = cc.calculate_cumulants(map(a -> a[idxs], data)..., T, ce, hot)
            @test all(k -> isapprox(serial[k][i], expected[k]; rtol=1e-9, atol=1e-11), 1:4)
        end
    end

    @test_throws ArgumentError run_bootstrap((v, v2, v3, v4, v2, zeros(n)), false, 0)
    @test_throws DimensionMismatch run_bootstrap((v, v2, v3, v4, v2, zeros(n-1)), false, 1)
end
