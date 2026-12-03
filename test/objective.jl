@testset "the organiser's objective and feasible set (§6, R2a)" begin

    m = ModelSpec(Baseline())

    @testset "ObjectiveSpec insists the weights are shares" begin
        @test sum(ObjectiveSpec().alpha) ≈ 1.0
        @test_throws ArgumentError ObjectiveSpec(alpha = (1.0, 1.0, 0.0, 0.0, 0.0))
        @test_throws ArgumentError ObjectiveSpec(alpha = (0.5, -0.5, 0.5, 0.25, 0.25))
        @test_throws ArgumentError ObjectiveSpec(Kmax = 1)
        @test_throws ArgumentError ObjectiveSpec(Tmax = 0.0)
        @test_throws ArgumentError ObjectiveSpec(delta_q = 0.0)
        @test_throws ArgumentError ObjectiveSpec(gmin = 600.0, gmax = 60.0)
        @test_throws ArgumentError ObjectiveSpec(delta_q = 1.0)
        @test_throws ArgumentError ObjectiveSpec(tau = 1.5)
        # the default weights are a starting point, and must be a valid one
        @test ObjectiveSpec() isa ObjectiveSpec
    end

    @testset "feasible decides everything a race is not needed for" begin
        spec = ObjectiveSpec(Kmax = 5, gmin = 60.0, gmax = 600.0)
        N = 10_000
        # K = 1 is admissible: there is no upper bound on wave size.
        @test feasible(WaveConfig(1), spec, N).ok
        f = feasible(WaveConfig(3, [0.35, 0.65], [120.0, 180.0]), spec, N)
        @test f.ok
        @test f.min_share && f.gaps_in_range && f.quantiles_ordered && f.wave_count
        @test isempty(f.reasons)
        @test !feasible(WaveConfig(3, [0.35, 0.65], [120.0, 180.0]),
                        ObjectiveSpec(Kmax = 2), N).wave_count

        roomy = ObjectiveSpec()
        # q is CONTINUOUS: a cutoff off any lattice is perfectly admissible, and
        # that is the point of the revision -- the 5 % grid is a documented
        # fallback, not part of the model.
        for q in (0.0731, 1/3, 0.4999, 0.87)
            @test feasible(WaveConfig(2, [q], [120.0]), roomy, N).ok
        end
        # what is NOT admissible is a wave below the share floor
        thin = feasible(WaveConfig(2, [0.99], [120.0]), roomy, N)
        @test !thin.ok && !thin.min_share
        @test occursin("below the floor", only(thin.reasons))

        # g is continuous too, and bounded only
        @test feasible(WaveConfig(2, [0.5], [roomy.gmin]), roomy, N).gaps_in_range
        @test feasible(WaveConfig(2, [0.5], [roomy.gmax]), roomy, N).gaps_in_range
        @test feasible(WaveConfig(2, [0.5], [137.4]), roomy, N).gaps_in_range   # no grid
        for g in (roomy.gmin - 1, roomy.gmax + 1)
            @test !feasible(WaveConfig(2, [0.5], [g]), roomy, N).gaps_in_range
        end
    end

    @testset "the bound on wave size is a floor, not a cap" begin
        # The revision removes the per-wave capacity cap outright: "There is no
        # upper bound on wave size: a large wave is penalised by the objective."
        # What replaces it is a FLOOR, delta_q, so the optimiser can trade a
        # crowded wave against a shorter event instead of being forbidden the
        # trade. K = 1 is therefore feasible at any field size, which under the
        # old cap it was not.
        spec = ObjectiveSpec()
        N = 10_000
        @test feasible(WaveConfig(1), spec, N).ok
        @test feasible(WaveConfig(1), spec, 10_000_000).ok      # no cap at all
        @test wave_shares(WaveConfig(1)) == [1.0]

        # The floor binds on the SMALLEST share and nothing binds on the largest.
        lopsided = WaveConfig(2, [0.97], [60.0])
        @test wave_shares(lopsided) ≈ [0.97, 0.03]
        @test !feasible(lopsided, spec, N).min_share            # 0.03 < 0.05
        @test feasible(WaveConfig(2, [0.95], [60.0]), spec, N).min_share   # 0.05, exactly
        @test feasible(WaveConfig(2, [0.5], [60.0]), spec, N).ok

        # It is a property of q alone, so it is decidable without a race and
        # contributes no evaluation noise -- the point of Proposition 1.
        @test wave_shares(WaveConfig(3, [0.35, 0.65], [60.0, 60.0])) ≈ [0.35, 0.30, 0.35]
        @test feasible(WaveConfig(3, [0.35, 0.65], [60.0, 60.0]), spec, N).ok
        # K waves cannot all clear the floor once K*delta_q exceeds one
        @test spec.Kmax * spec.delta_q ≤ 1.0 + 1e-12
    end

    @testset "the share floor is deterministic, which is the point of Proposition 1" begin
        # It constrains q alone, so it is decidable without a simulation and
        # contributes no evaluation noise. Asserting it depends on nothing else:
        # not on the gaps, not on the field size, not on the seed.
        spec = ObjectiveSpec()
        for g in (60.0, 137.4, 400.0)
            @test feasible(WaveConfig(2, [0.5], [g]), spec, 10_000).min_share
            @test !feasible(WaveConfig(2, [0.98], [g]), spec, 10_000).min_share
        end
        wc = WaveConfig(2, [0.4], [120.0])
        for N in (1_000, 10_000, 10_000_000)
            @test feasible(wc, spec, N).min_share           # independent of N
        end
        @test wave_shares(wc) ≈ [0.4, 0.6]
    end

    # ---- evaluation -----------------------------------------------------
    # A small course and field: four races per check, so everything below is
    # sized to run in the suite rather than to be realistic.
    xs = collect(range(0.0, 1_500.0; length = 16))
    course = Course("small", xs, zeros(16), fill(6.0, 16))
    cfg = SimConfig(endtime = 2_400.0, sample_every = 4.0)
    xspec = CrossingSpec()
    spec = ObjectiveSpec()
    N = 400

    ref = objective_reference(m, cfg, course, N, xspec, spec; seed = 1)

    @testset "the reference is what the ratios are taken against" begin
        @test ref.N == N && ref.seed == 1
        @test isfinite(ref.T_lost) && ref.T_lost > 0
        @test isfinite(ref.T_span) && ref.T_span > 0
        @test ref.safety ≥ 0
        @test ref.proximity ≥ 0
    end

    @testset "K = 1 at the reference seed reproduces the reference exactly" begin
        # The sharpest self-consistency check available: the reference IS the
        # K = 1 configuration at that seed, so every measured ratio must be
        # exactly one and the wave term exactly zero. Any drift here means the
        # reference and the evaluation are not running the same race.
        t = evaluate(m, cfg, course, N, WaveConfig(1), spec, ref, xspec; seed = 1)
        @test t.lost == 1.0
        @test t.span == 1.0
        @test t.safety == 1.0
        @test t.proximity == 1.0
        @test t.waves == 0.0
        @test t.J ≈ sum(spec.alpha[k] for k in 1:3) + spec.alpha[5]
        @test t.T_lost == ref.T_lost
        @test t.T_span == ref.T_span
    end

    @testset "J is the weighted sum of the term vector, and nothing else" begin
        t = evaluate(m, cfg, course, N, WaveConfig(2, [0.5], [120.0]), spec, ref, xspec;
                     seed = 3)
        v = term_vector(t)
        @test length(v) == 5
        @test v == (t.lost, t.span, t.safety, t.waves, t.proximity)
        @test t.J ≈ sum(spec.alpha[k] * v[k] for k in 1:5)
        @test all(≥(0), v)
        @test t.waves ≈ 1 / (spec.Kmax - 1)
        @test isfinite(t.Bmax) && t.Bmax ≥ 0
    end

    @testset "more waves cut the time lost, which is the trade-off being posed" begin
        t1 = evaluate(m, cfg, course, N, WaveConfig(1), spec, ref, xspec; seed = 5)
        t3 = evaluate(m, cfg, course, N, WaveConfig(3, [0.35, 0.65], [120.0, 120.0]),
                      spec, ref, xspec; seed = 5)
        @test t3.lost < t1.lost                 # splitting the field helps runners
        @test t3.span ≥ t1.span                 # and lengthens the event
        @test t3.waves > t1.waves               # at a wave-count cost
    end

    @testset "SAA averages, reports its own noise, and uses common seeds" begin
        wc = WaveConfig(2, [0.5], [120.0])
        e = saa(m, cfg, course, N, wc, spec, ref, xspec; M = 3)
        @test e.M == 3
        @test e.seeds == [1, 2, 3]              # CRN by default
        @test length(e.terms) == 3
        @test e.J ≈ sum(t.J for t in e.terms) / 3
        @test e.stderr > 0
        # the same seeds give the same estimate, to the last bit: without that
        # the bisection and the optimiser are comparing races, not configurations
        e2 = saa(m, cfg, course, N, wc, spec, ref, xspec; M = 3)
        @test e2.J == e.J
        @test [t.J for t in e2.terms] == [t.J for t in e.terms]
        # a single replicate has no spread to report
        @test saa(m, cfg, course, N, wc, spec, ref, xspec; M = 1).stderr == 0.0
        @test_throws ArgumentError saa(m, cfg, course, N, wc, spec, ref, xspec;
                                       M = 3, seeds = [1, 2])
    end

    @testset "rescore re-weights the log without re-simulating" begin
        # This is what §8's elasticity sweep is, and why the per-replicate term
        # vectors are retained rather than collapsed to J.
        wc = WaveConfig(2, [0.5], [120.0])
        e = saa(m, cfg, course, N, wc, spec, ref, xspec; M = 2)
        @test rescore(e, spec.alpha) ≈ e.J          # the identity weights
        β = (0.2, 0.2, 0.2, 0.2, 0.2)
        direct = sum(sum(β[k] * term_vector(t)[k] for k in 1:5) for t in e.terms) / 2
        @test rescore(e, β) ≈ direct
        # and it really is different from J, or the test proves nothing
        @test !isapprox(rescore(e, β), e.J; atol = 1e-12)
        @test_throws ArgumentError rescore(e, (1.0, 1.0, 1.0, 1.0, 1.0))
    end


    @testset "an unsimulable configuration is Inf, never NaN (the first run's defect)" begin
        # `total_time` is NaN when anyone is still on course at `endtime`. A NaN
        # objective poisons everything downstream in silence: a GP fitted on one
        # scores every candidate NaN, `ei > best` is false for NaN, and the search
        # proposes nothing while still spending its budget. The first full run
        # lost 101 of 120 Bayesian evaluations that way and returned NaN.
        xs = collect(range(0.0, 3_000.0; length = 16))
        crs = Course("long", xs, zeros(16), fill(6.0, 16))
        short = SimConfig(endtime = 400.0, sample_every = 8.0)   # far too short
        xs = CrossingSpec()
        sp = ObjectiveSpec(Kmax = 3)
        rf = objective_reference(m, SimConfig(sample_every = 8.0), crs, 200, xs, sp; seed = 1)
        t = evaluate(m, short, crs, 200, WaveConfig(2, [0.5], [120.0]), sp, rf, xs; seed = 1)
        @test t.n_unfinished > 0
        @test t.J == Inf
        @test !isnan(t.J)
        # and a configuration that does finish reports zero and a finite J
        ok = evaluate(m, SimConfig(sample_every = 8.0), crs, 200,
                      WaveConfig(2, [0.5], [120.0]), sp, rf, xs; seed = 1)
        @test ok.n_unfinished == 0
        @test isfinite(ok.J)
    end

    @testset "the horizon guard rejects before spending races" begin
        # Not the event horizon T_max, which is an organiser's constraint, but
        # the integrator's own endtime. The bound is Σg + T_span^ref, which can
        # only over-reject, so it never discards a configuration that would in
        # fact have finished.
        cfg = SimConfig()                     # endtime 8080 s
        rf = UrbanRaceWaves.ObjectiveReference(0.1, 0.1, 400.0, 6452.0, 10_000, 1)
        @test within_horizon(WaveConfig(3, [0.35, 0.65], [434.0, 441.0]), rf, cfg)
        # the configuration the first run's BO ended on: gaps summing to 2224 s
        @test !within_horizon(WaveConfig(5, [0.4, 0.7, 0.75, 0.95],
                                         [598.0, 479.0, 572.0, 575.0]), rf, cfg)
        @test within_horizon(WaveConfig(1), rf, cfg)          # no gaps at all
        # exactly at the boundary is admitted; a second past it is not
        slack = cfg.endtime - rf.T_span
        @test within_horizon(WaveConfig(2, [0.5], [slack]), rf, cfg)
        @test !within_horizon(WaveConfig(2, [0.5], [slack + 1]), rf, cfg)
        # `admissible` is the conjunction an optimiser needs
        sp = ObjectiveSpec(gmax = 4005.0)
        @test admissible(WaveConfig(2, [0.5], [495.0]), sp, 10_000, rf, cfg)
        @test !admissible(WaveConfig(2, [0.5], [3000.0]), sp, 10_000, rf, cfg)   # horizon
        # q = 0.33 and g = 500 are now ADMISSIBLE: both coordinates are
        # continuous, so what `admissible` still rejects is the share floor and
        # the gap box, not a lattice.
        @test admissible(WaveConfig(2, [0.33], [495.0]), sp, 10_000, rf, cfg)
        @test admissible(WaveConfig(2, [0.5], [500.0]), sp, 10_000, rf, cfg)
        @test !admissible(WaveConfig(2, [0.98], [495.0]), sp, 10_000, rf, cfg)   # share floor
        @test !admissible(WaveConfig(2, [0.5], [sp.gmin - 1]), sp, 10_000, rf, cfg)  # gap box
    end

    @testset "the cap on foreign runners is a constraint, not a clamp" begin
        # §6: in scenario m a wave of fewer than 2(K−1)m runners is outside Θ.
        # Until 10 October 2026 the optimisers admitted such a configuration and
        # mixture_for scored it under a lowered m.
        cfg = SimConfig()
        rf = UrbanRaceWaves.ObjectiveReference(0.1, 0.1, 400.0, 6452.0, 10_000, 1)
        sp = ObjectiveSpec(gmax = 4005.0)
        thirds = WaveConfig(3, [1/3, 2/3], [300.0, 300.0])     # m = 500 ≤ m_max = 830
        @test cap_admissible(thirds, 10_000, 0.30)
        @test admissible(thirds, sp, 10_000, rf, cfg; mixing = 0.30)
        # a first wave of 840 runners holds at most 105 per pair at K = 5, and
        # p = 0.30 asks for 150: admissible at p = 0.10 (50), not at 0.30
        small = WaveConfig(5, [0.084, 0.3, 0.6, 0.8], fill(100.0, 4))
        @test !cap_admissible(small, 10_000, 0.30)
        @test !admissible(small, sp, 10_000, rf, cfg; mixing = 0.30)
        @test admissible(small, sp, 10_000, rf, cfg; mixing = 0.10)
        @test admissible(small, sp, 10_000, rf, cfg)               # no scenario, no cap
        @test cap_admissible(WaveConfig(1), 10_000, 0.30)           # K = 1: nothing to cap
        # it agrees with mixture_for: admissible exactly when m is not lowered
        rng = Xoshiro(20261010)
        for _ in 1:300, p in (0.10, 0.20, 0.30)
            K = rand(rng, 2:10)
            wc = random_config(rng, K, ObjectiveSpec(), 10_000)
            wc === nothing && continue
            want = 5 * round(Int, p * 10_000 / (K * (K - 1)) / 5)
            @test cap_admissible(wc, 10_000, p) == (mixture_for(wc, 10_000, p)[2] == want)
        end
    end

    @testset "the optimisers refuse an unsimulable start and never rank one" begin
        xs = collect(range(0.0, 1_500.0; length = 16))
        crs = Course("small", xs, zeros(16), fill(6.0, 16))
        cfg = SimConfig(endtime = 2_400.0, sample_every = 8.0)
        xs = CrossingSpec()
        sp = ObjectiveSpec(Kmax = 3, gmax = 3000.0)
        rf = objective_reference(m, cfg, crs, 200, xs, sp; seed = 1)
        # a start whose schedule cannot finish is refused with a reason, not run
        far = WaveConfig(2, [0.5], [2_500.0])
        @test !within_horizon(far, rf, cfg)
        @test_throws ArgumentError anneal(m, cfg, crs, 200, far, sp, rf, xs;
                                          opts = SAOptions(iterations = 2, M0 = 1, Mmax = 1))
        # and a short run never returns a non-finite objective
        near = WaveConfig(2, [0.5], [120.0])
        r = anneal(m, cfg, crs, 200, near, sp, rf, xs;
                   opts = SAOptions(iterations = 6, M0 = 1, Mmax = 1, seed = 2))
        @test isfinite(r.best_J)
        @test all(s -> !isnan(s.J), r.trace)
        b = bayesopt(m, cfg, crs, 200, sp, rf, xs;
                     Ks = 2:3, n_init = 2, budget = 3, M = 1, n_candidates = 30, seed = 2)
        @test isfinite(b.best_J)
        @test all(h -> isfinite(h[3]), b.history)
        @test b.discarded ≥ 0
        @test length(b.history) == sum(b.pulls)
    end
    @testset "the horizon is checked on the race, not on θ" begin
        t = evaluate(m, cfg, course, N, WaveConfig(1), spec, ref, xspec; seed = 1)
        @test satisfies_horizon(t, ObjectiveSpec(Tmax = 1e9))
        @test !satisfies_horizon(t, ObjectiveSpec(Tmax = 1.0))
        # and it is exactly T_span against Tmax
        @test satisfies_horizon(t, ObjectiveSpec(Tmax = t.T_span))
        @test !satisfies_horizon(t, ObjectiveSpec(Tmax = prevfloat(t.T_span)))
    end
end
