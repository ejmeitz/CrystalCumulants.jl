using Test
using CrystalCumulants
using DelimitedFiles
using Random
using Statistics
using Tar
using p7zip_jll: p7zip

const FIXTURES = joinpath(@__DIR__, "fixtures")

include("bootstrap.jl")

# Extract only the selected temperature from the existing paper archives.
function material_test(material, prefix, T, reference, potential; quantum=false, nconf=4)
    archive = joinpath(@__DIR__, "..", "paper", material * ".tar.gz")
    folder = "$(prefix)_ANALYTICAL_sTDEP_FINAL/T$T"
    mktempdir() do tmp
        Tar.extract(h -> startswith(h.path, folder * "/"), `$(p7zip()) x -so $archive`, tmp)
        dir = joinpath(tmp, folder)
        estimator = AnalyticalEstimator(
            joinpath(dir, "infile.forceconstant"),
            joinpath(dir, "infile.forceconstant_thirdorder"),
            joinpath(dir, "infile.forceconstant_fourthorder"),
            nconf, 16,
        )
        # Only V0 depends on sampling. The other tests use a few configurations
        # to exercise the same estimator, with no assertions on sampled derivatives.
        Random.seed!(20261217)
        (F, S, U, Cv), _ = estimate(estimator, T, dir, potential;
            quantum, harmonic_q_mesh=fill(30, 3), free_energy_q_mesh=fill(5, 3),
            n_threads=1, write_result=false)

        # Reference columns are F, U (eV/atom), S, Cv (kB/atom), in that order.
        expected = readdlm(joinpath(FIXTURES, reference), Float64; comments=true)
        @test size(expected) == (3, 4)
        for (col, value) in enumerate((F, U, S, Cv))
            @testset "$(value.property)" begin
                # The paper archive uses the same 30³ harmonic mesh as estimate.
                saved = joinpath(dir, value.property * "_mean.txt")
                harmonic = readdlm(saved, Float64; skipstart=3)[1, 1]
                @test value.harmonic ≈ harmonic atol=5.1e-8
                # The two frozen cumulant rows use a much cheaper 5³ grid.
                tol = quantum ? 5e-5 : 1e-8
                @test value.corrections[2] ≈ expected[2, col] rtol=tol atol=1e-12
                @test value.corrections[3] ≈ expected[3, col] rtol=tol atol=1e-12
            end
        end

        if material == "LJ_Argon"
            @testset "V0" begin
                energies = readdlm(joinpath(dir, "outfile.all_energies"), Float64; skipstart=2)
                @test size(energies, 1) == 1000
                # V, Vp, V2, V3, V4, V2_tilde, dV2_tilde_dT in supercell units.
                residuals = (energies[:, 1] - energies[:, 3] - energies[:, 4] - energies[:, 5]) / 256
                @test F.corrections[1] ≈ mean(residuals) atol=1e-12
                # 100,000-sample T80 reference, SE 0.15 micro-eV/atom. Allow
                # six standard errors at 1,000 samples, rounded up to 10 micro-eV.
                @test F.corrections[1] ≈ -0.07914232 atol=1e-5
            end
        end
    end
end

@testset "CrystalCumulants" begin
    @testset "Classical LJ argon, 80 K" begin
        material_test("LJ_Argon", "LJ", 80, "Argon_80K_4UC_Classical_Reference",
            ["pair_style lj/cut 8.5", "pair_coeff * * 0.010423 3.4", "pair_modify shift yes"];
            nconf=1000)
    end
    @testset "Quantum LJ neon, 14 K" begin
        material_test("LJ_Neon", "Neon", 14, "Neon_14K_4UC_Quantum_Reference",
            ["pair_style lj/cut 6.955", "pair_coeff * * 0.0032135 2.782", "pair_modify shift yes"];
            quantum=true)
    end
    @testset "Classical SW silicon, 1600 K" begin
        sw = joinpath(FIXTURES, "Si.sw")
        material_test("SW_Silicon", "SW", 1600, "Silicon_1600K_3UC_Classical_Reference",
            ["pair_style sw", "pair_coeff * * \"$sw\" Si"])
    end
end
