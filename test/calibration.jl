@testset "§4 calibration and population generation" begin

    # A synthetic record with a known structure, so that the estimator can be
    # checked against an answer rather than against itself. Two runners, two
    # races each, a planted uphill and downhill response.
    function synthetic_splits()
        rng = Xoshiro(11)
        rows = NamedTuple[]
        truth = Dict("fast" => (vbar = 14.4, α = -0.20, η = -0.10),
                     "slow" => (vbar = 10.8, α = -0.40, η = -0.05))
        for (name, t) in truth, race in 1:2, lap in 1:30
            up   = race == 1 ? 20.0 * rand(rng) : 0.0
            down = race == 1 ? 0.0 : -20.0 * rand(rng)
            dev  = t.α * up + t.η * down + 0.05 * randn(rng)
            push!(rows, (runner = name, race_id = "r$race", lap = lap,
                         speed_dev_pct = dev, baseline_speed = t.vbar,
                         elev_up = up, elev_down = down, frac_race = lap / 30))
        end
        return DataFrame(rows), truth
    end

    @testset "load_splits derives the lag and keeps every row" begin
        df, _ = synthetic_splits()
        path = joinpath(mktempdir(), "splits.csv")
        CSV.write(path, df)
        loaded = load_splits(path)

        # Every row is kept; the lag is missing exactly on each pair's first.
        @test nrow(loaded) == nrow(df)
        npairs = length(groupby(loaded, [:runner, :race_id]))
        @test count(ismissing, loaded.prev_dev) == npairs
        @test npairs == 4

        # The lag is the PREVIOUS lap of the SAME runner-race pair. Grouping by
        # race alone would chain one runner's sequence onto the next runner's.
        sorted = sort(loaded, [:runner, :race_id, :lap])
        for g in groupby(sorted, [:runner, :race_id])
            @test ismissing(g.prev_dev[1])
            @test all(g.prev_dev[2:end] .≈ g.speed_dev_pct[1:end-1])
        end

        @test_throws ArgumentError load_splits(joinpath(mktempdir(), "nope.csv"))
        bad = joinpath(mktempdir(), "bad.csv")
        CSV.write(bad, select(df, Not(:elev_up)))
        @test_throws ArgumentError load_splits(bad)
    end

    @testset "fit_runners recovers a planted response" begin
        df, truth = synthetic_splits()
        path = joinpath(mktempdir(), "s.csv"); CSV.write(path, df)
        fits = fit_runners(load_splits(path); spec = :elevation)
        @test length(fits) == 2
        for f in fits
            t = truth[f.runner]
            @test f.alpha ≈ t.α atol = 0.02
            @test f.eta   ≈ t.η atol = 0.02
            @test f.alpha_sig                       # planted, and strong
            @test f.vbar ≈ t.vbar / 3.6 rtol = 1e-9 # the file is km/h, v̄ is m/s
            @test f.r2 > 0.9
            # :elevation carries no momentum or fatigue term
            @test f.momentum == 0.0 && f.fatigue == 0.0
            @test f.alpha_quad == 0.0 && f.eta_quad == 0.0
        end
    end

    @testset "the slope conversion is the one the speed law needs" begin
        # speed_dev_pct = α·elev_up with elev_up in m gained over the kilometre;
        # a slope s means elev_up = 1000s, so the fractional change is 10·α·s and
        # the law's additive coefficient is 10·v̄·α.
        f = RunnerFit("x", 50, 3.6, -0.25, -0.20, 0.0, 0.0, 0.0, 0.0, 0.5, 45, true, true)
        @test slope_up_lin(f)   ≈ 10 * 3.6 * -0.25
        @test slope_down_lin(f) ≈ 10 * 3.6 * -0.20
        # A 1 % grade should cost a 3.6 m/s runner 0.09 m/s at α = -0.25.
        @test slope_up_lin(f) * 0.01 ≈ -0.09 atol = 1e-12
    end

    @testset "design states which specification carries which term" begin
        df, _ = synthetic_splits()
        path = joinpath(mktempdir(), "s.csv"); CSV.write(path, df)
        loaded = dropmissing(load_splits(path), :prev_dev)
        g = first(groupby(loaded, :runner))
        for (spec, ncol) in ((:elevation, 3), (:joint, 5), (:quadratic, 7))
            X, ix = UrbanRaceWaves.design(g, spec)
            @test size(X, 2) == ncol
            @test all(X[:, 1] .== 1)              # the intercept
            @test ix.a != 0 && ix.e != 0          # α and η are always present
        end
        @test UrbanRaceWaves.design(g, :elevation)[2].m == 0     # no momentum term
        @test UrbanRaceWaves.design(g, :joint)[2].aq == 0        # no quadratic terms
        @test UrbanRaceWaves.design(g, :quadratic)[2].aq != 0
        @test_throws ArgumentError UrbanRaceWaves.design(g, :nonesuch)
    end

    @testset "momentum_length inverts the autocorrelation" begin
        # λ = Δx / log(1/r) by construction, so a planted r must come back.
        rng = Xoshiro(3)
        n = 4000
        r_true = 0.5
        dev = zeros(n); for i in 2:n; dev[i] = r_true*dev[i-1] + sqrt(1-r_true^2)*randn(rng); end
        df = DataFrame(runner = fill("a", n), race_id = fill("r", n), lap = 1:n,
                       speed_dev_pct = dev, baseline_speed = fill(12.0, n),
                       elev_up = zeros(n), elev_down = zeros(n),
                       frac_race = (1:n) ./ n)
        path = joinpath(mktempdir(), "ar.csv"); CSV.write(path, df)
        λ, r = momentum_length(load_splits(path); split_m = 1000.0)
        @test r ≈ r_true atol = 0.05
        @test λ ≈ 1000 / log(1 / r) rtol = 1e-12
        # A non-positive autocorrelation has no memory length at all.
        df.speed_dev_pct .= [isodd(i) ? 1.0 : -1.0 for i in 1:n]
        path2 = joinpath(mktempdir(), "alt.csv"); CSV.write(path2, df)
        @test_throws ArgumentError momentum_length(load_splits(path2))
    end

    @testset "the closed-form line matches least squares" begin
        # The bootstrap uses _fit_line 5×10⁴ times instead of forming a design
        # matrix; it must agree with the matrix route to machine precision.
        rng = Xoshiro(5)
        for _ in 1:50
            x = 2 .+ 3 .* rand(rng, 14)
            y = 1.5 .- 0.7 .* x .+ 0.2 .* randn(rng, 14)
            a, b, sd = UrbanRaceWaves._fit_line(x, y)
            ref = UrbanRaceWaves._ols([ones(14) x], y)
            @test a ≈ ref.b[1] rtol = 1e-10
            @test b ≈ ref.b[2] rtol = 1e-10
            @test sd ≈ sqrt(sum(abs2, ref.resid) / 12) rtol = 1e-10
        end
        @test_throws ArgumentError UrbanRaceWaves._fit_line(fill(2.0, 5), rand(5))
        c = conditional_fit([1.0, 2.0, 3.1], [1.0, 2.0, 3.0])
        @test c.n == 3 && c.slope > 0 && c.r > 0.99
        @test_throws ArgumentError conditional_fit([1.0, 2.0], [1.0, 2.0])
        @test_throws DimensionMismatch conditional_fit([1.0, 2.0, 3.0], [1.0, 2.0])
    end
end

@testset "§4 population generation" begin

    function two_runner_fits()
        [RunnerFit("a", 60, 2.8, -0.40, -0.05, 0.0, 0.0, 0.0, -20.0, 0.5, 55, true, true),
         RunnerFit("b", 60, 3.6, -0.25, -0.15, 0.0, 0.0, 0.0,  -8.0, 0.5, 55, true, true),
         RunnerFit("c", 60, 4.2, -0.18, -0.22, 0.0, 0.0, 0.0,  -4.0, 0.5, 55, true, true),
         RunnerFit("d", 60, 3.1, -0.33, -0.09, 0.0, 0.0, 0.0, -14.0, 0.5, 55, true, true)]
    end

    @testset "bootstrap_population is reproducible and in range" begin
        fits = two_runner_fits()
        pop = bootstrap_population(Xoshiro(7), fits, 500)
        @test pop.N == 500
        @test all(>(0), pop.baseline_speed)
        @test all(iszero, pop.pacing)             # pacing is drawn by PacedField, not here
        @test length(unique(pop.slope_down_lin)) > 1
        again = bootstrap_population(Xoshiro(7), fits, 500)
        @test again.baseline_speed == pop.baseline_speed
        @test again.slope_up_lin == pop.slope_up_lin
        @test again.slope_down_lin == pop.slope_down_lin
        @test_throws ArgumentError bootstrap_population(Xoshiro(1), fits, 0)
        @test_throws ArgumentError bootstrap_population(Xoshiro(1), fits[1:2], 10)
    end

    @testset "climbing never makes a synthetic runner faster" begin
        # Every calibrated runner has α < 0, so a non-negative draw is residual
        # noise escaping the support. Truncating is not cosmetic: without it
        # roughly one in a hundred of a 10⁴ field runs uphill faster than flat.
        fits = two_runner_fits()
        on  = bootstrap_population(Xoshiro(2), fits, 3000; truncate_uphill = true)
        off = bootstrap_population(Xoshiro(2), fits, 3000; truncate_uphill = false)
        @test all(<(0), on.slope_up_lin)
        @test count(≥(0), off.slope_up_lin) > 0
        # It is a truncation, not a clamp. A clamp would put an atom on the
        # boundary; the fallback fires only where the resampled line itself
        # predicts a non-negative response, which happens when a drawn v̄ sits
        # beyond the range the fourteen runners cover, and must stay rare.
        @test count(x -> x > -1e-6, on.slope_up_lin) < 0.02 * length(on.slope_up_lin)
        @test mean(on.slope_up_lin) ≈ mean(off.slope_up_lin) atol = 0.5
    end

    @testset "refitting inside the loop is what carries the n=14 uncertainty" begin
        # The scientific point of the construction. Drawing from ONE fixed line
        # plus residual noise carries only the scatter about a line treated as
        # known; refitting on each resample also carries the uncertainty in the
        # line itself, so the population must be strictly more dispersed.
        fits = two_runner_fits()
        vb = [f.vbar for f in fits]
        fixed = conditional_fit([f.alpha for f in fits], vb)
        rng = Xoshiro(13)
        pop = bootstrap_population(Xoshiro(13), fits, 4000; truncate_uphill = false)
        # the same draws, but from the single fitted line
        naive = [fixed.intercept + fixed.slope * v + fixed.resid_sd * randn(rng)
                 for v in pop.baseline_speed ./ 1.0]
        boot_alpha = pop.slope_up_lin ./ (10 .* pop.baseline_speed)
        @test std(boot_alpha) > std(naive)
    end
end

@testset "§4 leave-one-race-out validation" begin

    # Three runners with a known structure, written through `load_splits` so the
    # harness sees exactly the DataFrame the real path hands it:
    #   "clean"  — one linear law, obeyed noiselessly in all three races;
    #   "fickle" — the same three races, but the uphill response flips sign;
    #   "once"   — a single race, the case §4 requires be named, not dropped.
    # Both predictors vary in EVERY race by construction: a runner with one hilly
    # race and the rest flat loses that fold to rank deficiency, which is a
    # separate behaviour and is not what these tests are measuring.
    function loro_splits()
        rng = Xoshiro(2024)
        rows = NamedTuple[]
        row(name, race, lap, up, dn, dev) =
            (runner = name, race_id = race, lap = lap, speed_dev_pct = dev,
             baseline_speed = 12.0, elev_up = up, elev_down = dn,
             frac_race = lap / 12)
        for race in 1:3, lap in 1:12
            up, dn = 30 * rand(rng), -30 * rand(rng)
            push!(rows, row("clean", "r$race", lap, up, dn, -0.3 * up - 0.1 * dn))
        end
        for race in 1:3, lap in 1:12
            up, dn = 30 * rand(rng), -30 * rand(rng)
            a = isodd(race) ? -0.5 : 0.4
            push!(rows, row("fickle", "r$race", lap, up, dn, a * up - 0.1 * dn))
        end
        for lap in 1:12
            up, dn = 30 * rand(rng), -30 * rand(rng)
            push!(rows, row("once", "r1", lap, up, dn,
                            -0.2 * up - 0.1 * dn + 0.3 * randn(rng)))
        end
        path = joinpath(mktempdir(), "loro.csv")
        CSV.write(path, DataFrame(rows))
        return load_splits(path)
    end

    score(scores, name) = only(filter(s -> s.runner == name, scores))

    @testset "one law obeyed everywhere scores 1 in sample AND out" begin
        scores = loro_r2(loro_splits(); spec = :elevation)
        s = score(scores, "clean")
        @test s.nraces == 3
        @test s.nfolds == 3                     # every race could be held out
        @test s.r2_in  ≈ 1.0 atol = 1e-10
        @test s.r2_out ≈ 1.0 atol = 1e-10
        # The point of the harness: an in-sample 1.0 alone cannot distinguish
        # this runner from one who has merely interpolated their own data.
    end

    @testset "races that disagree generalise worse, and may score below zero" begin
        scores = loro_r2(loro_splits(); spec = :elevation)
        s = score(scores, "fickle")
        @test s.nfolds == 3
        @test s.r2_out < s.r2_in
        # Nothing clamps a negative out-of-sample R². It says the pooled fit
        # predicts a held-out race worse than that race's own mean does, which
        # is exactly what a sign-flipping response should produce.
        @test s.r2_out < 0
        @test isfinite(s.r2_out)
        # and the in-sample fit is NOT bad — that is the whole contrast
        @test s.r2_in > 0.3
    end

    @testset "the single-race runner is named, not silently dropped" begin
        scores = loro_r2(loro_splits(); spec = :elevation)
        @test length(scores) == 3                # all three runners come back
        s = score(scores, "once")
        @test s.nraces == 1
        @test s.nfolds == 0                      # LORO is undefined for them
        @test isnan(s.r2_out)
        @test isfinite(s.r2_in)                  # the in-sample fit IS defined

        pooled = loro_summary(scores)
        @test pooled.nrunners == 3
        @test UrbanRaceWaves.nscored(pooled) == 2
        @test length(pooled.excluded) == 1
        @test pooled.excluded[1].runner == "once"
        @test pooled.nfolds == 6                 # 3 + 3 + 0

        # Excluded from the out-of-sample mean, so that mean is finite rather
        # than NaN-poisoned by the runner that has no fold.
        @test isfinite(pooled.mean_r2_out)
        @test pooled.mean_r2_out ≈ mean(x.r2_out for x in scores if x.nfolds > 0)
        # ...but its in-sample R² still counts in the all-runner mean, which is
        # how §4's 0.386 is formed.
        @test pooled.mean_r2_in ≈ mean(x.r2_in for x in scores)
        @test pooled.mean_r2_in_scored ≈ mean(x.r2_in for x in scores if x.nfolds > 0)
        @test pooled.mean_r2_in != pooled.mean_r2_in_scored

        # The summary must SAY it, and say why.
        msg = sprint(show, MIME"text/plain"(), pooled)
        @test occursin("once", msg)
        @test occursin("single race", msg)
        @test occursin("excluded", msg)

        # A record in which NO runner has two races leaves nothing to validate,
        # and that is an error rather than a NaN.
        onlyone = filter(r -> r.runner == "once", loro_splits())
        @test_throws ArgumentError loro_summary(loro_r2(onlyone; spec = :elevation))
        @test_throws ArgumentError loro_summary(LOROScore[])
    end

    @testset "the real data reproduces §4's 0.386 against 0.350" begin
        path = joinpath(@__DIR__, "..", "data", "exp_raw", "section5_clean_splits.csv")
        if !isfile(path)
            # `data/` is gitignored, so a clean checkout has no split file.
            @info "skipping the §4 leave-one-race-out fixture: $path is absent"
            @test_skip isfile(path)
        else
            real = load_splits(path)
            scores = loro_r2(real; spec = :elevation)
            pooled = loro_summary(scores)

            @test pooled.nrunners == 14
            # §4: "mean in-sample R² = 0.386 across runners against a mean
            # leave-one-race-out R² = 0.350". The in-sample figure is the mean
            # over ALL fourteen; the out-of-sample one cannot include the
            # single-race runner. The tolerance is 0.002, half the last quoted
            # digit, so a genuine change in either number fails here.
            @test pooled.mean_r2_in  ≈ 0.386 atol = 0.002
            @test pooled.mean_r2_out ≈ 0.350 atol = 0.002

            # The like-for-like comparison, same thirteen runners both sides.
            @test pooled.mean_r2_out < pooled.mean_r2_in_scored

            # Exactly one runner is excluded, and it is the single-race one.
            @test length(pooled.excluded) == 1
            @test pooled.excluded[1].nraces == 1
            @test isnan(pooled.excluded[1].r2_out)

            # 88 runner-race pairs in the file, minus the one that cannot be
            # held out, and no fold lost to rank deficiency.
            @test pooled.nfolds == 87
            @test all(s -> s.nfolds == s.nraces || s.nraces == 1, scores)

            # The in-sample column is exactly what `fit_runners` reports; the
            # harness must not be refitting it differently.
            @test mean(f.r2 for f in fit_runners(real; spec = :elevation)) ≈
                  pooled.mean_r2_in

            # Observed on this dataset, not a theorem: every scored runner loses
            # R² out of sample. A sign or indexing error in the fold split would
            # break this before it broke the means.
            @test all(s -> s.r2_out ≤ s.r2_in, filter(s -> s.nfolds > 0, scores))
        end
    end
end
