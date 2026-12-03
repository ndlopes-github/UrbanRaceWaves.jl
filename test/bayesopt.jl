@testset "Bayesian optimisation over wave configurations (§6, R2c)" begin

    m = ModelSpec(Baseline())

    @testset "GPSpec validates its hyperparameters" begin
        @test GPSpec().sigma_f == 1.0
        @test_throws ArgumentError GPSpec(lengthscale = 0.0)
        @test_throws ArgumentError GPSpec(lengthscale = [0.1, -0.2])
        @test_throws ArgumentError GPSpec(sigma_f = 0.0)
        @test_throws ArgumentError GPSpec(sigma_n = -0.1)
        @test_throws ArgumentError GPSpec(jitter = -1.0)
        @test GPSpec(sigma_n = 0.0) isa GPSpec       # noiseless is admissible
    end

    @testset "the Matérn-5/2 kernel is what §6 writes" begin
        # k(r) = σ_f²(1 + √5r + 5r²/3)e^{−√5r}
        @test matern52(0.0, 1.0) == 1.0
        @test matern52(0.0, 2.0) == 4.0              # σ_f², not σ_f
        for r in (0.1, 0.5, 1.0, 2.0)
            s = sqrt(5) * r
            @test matern52(r, 1.3) ≈ 1.3^2 * (1 + s + s^2 / 3) * exp(-s)
        end
        rs = 0.0:0.25:5.0
        @test issorted([matern52(r, 1.0) for r in rs]; rev = true)   # monotone
        @test matern52(20.0, 1.0) < 1e-10                            # decays
        @test all(r -> matern52(r, 1.0) > 0, rs)                     # positive
    end

    @testset "erf is accurate enough for an acquisition" begin
        # Abramowitz & Stegun 7.1.26, |ε| < 1.5e-7 — orders below the Monte-Carlo
        # noise on the values the acquisition compares.
        for (x, want) in ((0.0, 0.0), (0.5, 0.5204998778130465), (1.0, 0.8427007929497149),
                          (2.0, 0.9953222650189527), (3.0, 0.9999779095030014))
            @test UrbanRaceWaves.erf(x) ≈ want atol = 1.5e-7
            @test UrbanRaceWaves.erf(-x) ≈ -want atol = 1.5e-7           # odd
        end
        @test UrbanRaceWaves._Φ(0.0) ≈ 0.5 atol = 1e-7
        @test UrbanRaceWaves._Φ(-1.96) ≈ 0.025 atol = 1e-5
        @test UrbanRaceWaves._Φ(1.96) ≈ 0.975 atol = 1e-5
        @test UrbanRaceWaves._φ(0.0) ≈ 1 / sqrt(2π)
    end

    # A fixed design, reused below.
    X = [0.1 0.4 0.7 0.9; 0.2 0.5 0.3 0.8]
    y = [1.0, 0.3, 0.7, 0.5]

    @testset "fit_gp checks its inputs" begin
        @test_throws ArgumentError fit_gp(X, [1.0, 2.0], GPSpec())
        @test_throws ArgumentError fit_gp(zeros(2, 0), Float64[], GPSpec())
        @test_throws ArgumentError fit_gp(X, y, GPSpec(lengthscale = [0.2]))   # d = 2
        @test fit_gp(X, y, GPSpec(lengthscale = [0.2, 0.3])) isa GPFit
    end

    @testset "the noiseless posterior interpolates exactly" begin
        # THE defining property, and the reason the GP is written out rather than
        # imported: it can be checked against the mathematics §6 states, not
        # against another package's behaviour. With σ_n = 0 the posterior must
        # pass through every observation and have zero variance there.
        f = fit_gp(X, y, GPSpec(sigma_n = 0.0, jitter = 1e-12))
        for i in 1:4
            μ, σ2 = posterior(f, X[:, i])
            @test μ ≈ y[i] atol = 1e-8
            @test σ2 ≥ 0
            @test σ2 < 1e-8
        end
    end

    @testset "far from the data the prior is recovered" begin
        f = fit_gp(X, y, GPSpec(sigma_n = 0.0))
        μ, σ2 = posterior(f, [50.0, 50.0])
        @test abs(μ) < 1e-12                          # zero-mean prior
        @test σ2 ≈ 1.0 atol = 1e-9                    # σ_f² = 1
        # and with a different amplitude, that amplitude
        f2 = fit_gp(X, y, GPSpec(sigma_n = 0.0, sigma_f = 1.7))
        _, σ2b = posterior(f2, [50.0, 50.0])
        @test σ2b ≈ 1.7^2 atol = 1e-8
    end

    @testset "observation noise smooths rather than interpolates" begin
        # σ_n is the Monte-Carlo error of Ĵ_M, not a conditioning nugget, so a
        # noisy fit must NOT pass through its data and must keep variance there.
        f = fit_gp(X, y, GPSpec(sigma_n = 0.2))
        for i in 1:4
            μ, σ2 = posterior(f, X[:, i])
            @test μ != y[i]
            @test abs(μ - y[i]) < 0.2                 # but stays close
            @test σ2 > 1e-3                           # and stays uncertain
        end
        # more noise pulls the posterior further toward the prior mean
        f3 = fit_gp(X, y, GPSpec(sigma_n = 1.0))
        μ1, _ = posterior(f, X[:, 1])
        μ3, _ = posterior(f3, X[:, 1])
        @test abs(μ3) < abs(μ1)
    end

    @testset "posterior variance is never negative" begin
        f = fit_gp(X, y, GPSpec(sigma_n = 0.0))
        rng = Xoshiro(17)
        for _ in 1:400
            ξ = rand(rng, 2)
            _, σ2 = posterior(f, ξ)
            @test σ2 ≥ 0.0
        end
    end

    @testset "expected improvement behaves like an acquisition" begin
        f = fit_gp(X, y, GPSpec(sigma_n = 0.0, jitter = 1e-12))
        yb = minimum(y)
        # essentially zero where the posterior is certain — this is what stops
        # the search re-proposing a point it has already measured
        @test expected_improvement(f, X[:, 2], yb) < 1e-5
        # positive where it is not
        @test expected_improvement(f, [0.5, 0.4], yb) > 0
        rng = Xoshiro(23)
        for _ in 1:300
            @test expected_improvement(f, rand(rng, 2), yb) ≥ 0.0
        end
        # a point far away, where the prior is wide, beats a point near the data
        @test expected_improvement(f, [5.0, 5.0], yb) >
              expected_improvement(f, X[:, 2] .+ 1e-3, yb)
        # raising the incumbent can only make improvement easier
        @test expected_improvement(f, [0.5, 0.4], yb + 1) >
              expected_improvement(f, [0.5, 0.4], yb)
    end

    # ---- encoding and sampling -------------------------------------------
    ospec = ObjectiveSpec(Kmax = 5, gmin = 60.0, gmax = 600.0)

    @testset "the encoding scales every coordinate into [0,1]" begin
        wc = WaveConfig(3, [0.25, 0.75], [60.0, 600.0])
        ξ = UrbanRaceWaves._encode(wc, ospec)
        @test length(ξ) == 2 * (wc.K - 1)
        @test ξ[1] == 0.25 && ξ[2] == 0.75
        @test ξ[3] == 0.0 && ξ[4] == 1.0              # gmin and gmax map to 0, 1
        @test all(0 .≤ ξ .≤ 1)
        mid = UrbanRaceWaves._encode(WaveConfig(2, [0.5], [330.0]), ospec)
        @test mid[2] ≈ 0.5 atol = 1e-9
    end

    @testset "random_config draws admissible points of the continuous domain" begin
        rng = Xoshiro(31)
        for K in 2:5, _ in 1:60
            wc = random_config(rng, K, ospec, 10_000)
            wc === nothing && continue
            @test wc.K == K
            @test feasible(wc, ospec, 10_000).ok
            @test issorted(wc.q, lt = <=)                          # strictly increasing
            @test all(≥(ospec.delta_q - 1e-12), wave_shares(wc))   # every share at the floor
            @test sum(wave_shares(wc)) ≈ 1.0 atol = 1e-12
            @test all(g -> ospec.gmin ≤ g ≤ ospec.gmax, wc.g)
        end
        @test random_config(rng, 1, ospec, 10_000) == WaveConfig(1)
        # There is no lattice. A draw is a generic point of the simplex crossed
        # with the gap box, so it must NOT sit on the old 5 % / whole-second
        # grids — landing on them has probability zero, and an assertion that it
        # does would be the fallback parameterisation creeping back in.
        wcs = [wc for wc in (random_config(rng, 4, ospec, 10_000) for _ in 1:40)
               if wc !== nothing]
        @test !isempty(wcs)
        @test any(wc -> any(q -> abs(q / 0.05 - round(q / 0.05)) > 1e-6, wc.q), wcs)
        @test any(wc -> any(g -> g != round(g), wc.g), wcs)
        # more waves than the minimum share admits is impossible
        coarse = ObjectiveSpec(delta_q = 0.3, Kmax = 9)
        @test random_config(rng, 5, coarse, 10_000) === nothing
    end

    # ---- the loop ---------------------------------------------------------
    xs = collect(range(0.0, 1_500.0; length = 16))
    course = Course("small", xs, zeros(16), fill(6.0, 16))
    cfg = SimConfig(endtime = 2_400.0, sample_every = 4.0)
    xspec = CrossingSpec()
    ospec2 = ObjectiveSpec(Kmax = 3)
    N = 300
    ref = objective_reference(m, cfg, course, N, xspec, ospec2; seed = 1)

    @testset "a run is reproducible, accounted for, and admissible" begin
        kw = (Ks = 1:3, n_init = 2, budget = 4, M = 1, n_candidates = 40, seed = 9)
        r = bayesopt(m, cfg, course, N, ospec2, ref, xspec; kw...)
        @test feasible(r.best, ospec2, N).ok
        @test isfinite(r.best_J)
        @test r.best_J == minimum(h[3] for h in r.history)
        @test length(r.history) ≥ 2 * 3               # at least the initial design
        @test r.races == 2 * 1 * length(r.history)    # M replicates × 2 races each
        @test sum(r.pulls) == length(r.history)
        @test all(≥(0), r.pulls)
        # the returned terms belong to the returned configuration
        @test r.best_terms.J ≈ r.best_J rtol = 1e-9      # M = 1, so the mean is the replicate
        # same seed, same run
        r2 = bayesopt(m, cfg, course, N, ospec2, ref, xspec; kw...)
        @test r2.best_J == r.best_J
        @test [h[3] for h in r2.history] == [h[3] for h in r.history]
        @test r2.pulls == r.pulls
    end

    @testset "the bandit spends its budget on arms that can use it" begin
        r = bayesopt(m, cfg, course, N, ospec2, ref, xspec;
                     Ks = 1:3, n_init = 2, budget = 6, M = 1, n_candidates = 40, seed = 4)
        @test length(r.pulls) == 3
        @test all(>(0), r.pulls)                      # every arm got its design
        # K = 1 is a single point, WaveConfig(1): one design evaluation, never
        # more. Under CRN a second would return the same number for the same
        # seeds, so n_init of them buys no information.
        @test r.pulls[1] == 1
        # And it must not enter the bandit. Its incumbent is noiseless by
        # construction so its UCB score never widens; left in the arm set it
        # wins selections and burns budget iterations that evaluate nothing.
        # The budget is therefore spent in full on the optimisable arms:
        #   1 (K=1 design) + 2 + 2 (K=2,3 designs) + 6 (budget) = 11.
        @test length(r.history) == 1 + 2 * 2 + 6
        @test sum(r.pulls) == length(r.history)
        @test any(p -> p > 2, r.pulls)
        # Reproducible, and the race count still follows the evaluation count.
        @test r.races == 2 * 1 * length(r.history)
        r2 = bayesopt(m, cfg, course, N, ospec2, ref, xspec;
                      Ks = 1:3, n_init = 2, budget = 6, M = 1, n_candidates = 40, seed = 4)
        @test r2.pulls == r.pulls
    end

    @testset "an arm with no feasible configuration is dropped, not starved" begin
        # The capacity bound is gone, so the only thing that can empty an arm is
        # the minimum wave share: K waves of at least δ_q each need K·δ_q ≤ 1.
        # At δ_q = 0.4 every K ≥ 3 is empty and the loop must skip those arms
        # rather than sample them forever.
        tight = ObjectiveSpec(delta_q = 0.4, Kmax = 4)
        @test feasible(WaveConfig(1), tight, 10_000).ok            # one wave is the whole field
        @test feasible(WaveConfig(2, [0.5], [120.0]), tight, 10_000).ok
        @test random_config(Xoshiro(5), 3, tight, 10_000) === nothing
        @test random_config(Xoshiro(5), 4, tight, 10_000) === nothing
        # and the loop must refuse outright when no arm in `Ks` is admissible
        impossible = ObjectiveSpec(delta_q = 0.6, Kmax = 3)
        @test_throws ArgumentError bayesopt(m, cfg, course, N, impossible, ref, xspec;
                                            Ks = 2:3, n_init = 1, budget = 1, M = 1)
    end
end
