@testset "§5 remediation sweep and the chance constraints" begin

    m = ModelSpec(Baseline())
    spec = CrossingSpec(spacing = 2.0)

    # A 1 km course, 10 m wide, pinching to 2 m across the middle quarter with
    # linear shoulders. Deliberately small: one race is ~20 ms, so the sweeps
    # below are a second in total rather than the 30 s the design-2 acceptance
    # test in `crossings.jl` costs.
    #
    # The pinch width is what makes the fixture useful. At 2 m the hard
    # threshold is n_hard = ceil(1.2·2·v̄·2) crossings per 2 s window, which 240
    # runners clear by a few percent when the two waves meet and fall short of
    # by a few percent when they do not — so the GAP is the deciding variable
    # rather than the field size, which is the regime the sweep is for.
    function pinch_course(L::Float64 = 1_000.0; narrow = 2.0, wide = 10.0)
        xc, hw = L / 2, L / 8
        x = collect(range(0.0, L; length = 41))
        w = [abs(xi - xc) ≤ hw ? narrow :
             abs(xi - xc) ≤ 2hw ?
                 narrow + (wide - narrow) * (abs(xi - xc) - hw) / hw : wide
             for xi in x]
        return Course("pinch", x, zeros(length(x)), w)
    end

    course = pinch_course()
    # 800 s. The slowest runner in the published finishing-time distribution
    # runs at 10 000/(101·60) = 1.65 m/s and so covers this course in 606 s;
    # with the largest gap any test here uses (60 s) the horizon still clears
    # the whole field. That is not a performance detail: a truncated race loses
    # crossings and therefore reads as SAFER, and truncation gets more likely as
    # the gap grows, so it would fake exactly the monotonicity the sweep assumes.
    cfg = SimConfig(endtime = 800.0, sample_every = 20.0)
    pop = sample_population(Xoshiro(1), 240)
    wc = WaveConfig(2, [0.5], [0.0])            # the paper's reference: K=2, q₁=0.5

    @testset "bmax_at_gap varies the gap and nothing else" begin
        # Reproducible, and a fixed population means the same race twice.
        @test bmax_at_gap(m, cfg, course, pop, wc, spec, 5.0; seed = 1) ==
              bmax_at_gap(m, cfg, course, pop, wc, spec, 5.0; seed = 1)
        # Every gap of the configuration is overwritten, so the gaps already in
        # `wc` are irrelevant and two configurations differing only in them agree.
        other = WaveConfig(2, [0.5], [123.0])
        @test bmax_at_gap(m, cfg, course, pop, other, spec, 5.0; seed = 1) ==
              bmax_at_gap(m, cfg, course, pop, wc, spec, 5.0; seed = 1)
        # K = 1 has no gap: silently ignoring g would make a sweep over it return
        # a constant, which is the one failure mode a sweep cannot detect itself.
        @test_throws ArgumentError bmax_at_gap(m, cfg, course, pop, WaveConfig(1), spec, 5.0)
        @test_throws ArgumentError bmax_at_gap(m, cfg, course, pop, wc, spec, -1.0)
    end

    @testset "a larger gap does not increase Bmax when the waves merely separate" begin
        # At mixing = 0 the waves are ability-sorted, so wave 2 never catches
        # wave 1: the gap's only job is to stop wave 2's head arriving while
        # wave 1's tail is still there. Once separated, extra gap changes
        # nothing, and B is flat.
        gs = [0.0, 1.0, 2.0, 5.0, 15.0, 40.0]
        bs = [bmax_at_gap(m, cfg, course, pop, wc, spec, g; seed = 1) for g in gs]
        @test bs[1] > 1.0                        # back-to-back waves are unsafe
        @test bs[end] ≤ 1.0                      # separated ones are not
        # Non-increasing. The slack is 1e-6, far below the ~1/n_hard ≈ 0.07 that
        # one crossing moving across a window edge is worth: it absorbs
        # floating-point reassociation of the window's mean speed, nothing more.
        @test all(diff(bs) .≤ 1e-6)
    end

    @testset "threshold_gap brackets the switch" begin
        r = threshold_gap(m, cfg, course, pop, wc, spec;
                          gmin = 0.0, gmax = 40.0, tol = 0.25, seed = 1)
        @test r isa ThresholdGap
        @test r.found
        @test r.monotone
        @test all(isnan, r.violation)
        # The invariant the bisection maintains, read back off the result.
        @test r.lo < r.hi ≤ r.lo + r.tol
        @test r.g == r.hi
        @test r.bmax_hi ≤ 1.0 < r.bmax_lo
        # The bracket is not a claim about an interpolated point: both endpoints
        # were actually simulated, and re-running them reproduces them exactly.
        @test bmax_at_gap(m, cfg, course, pop, wc, spec, r.hi; seed = 1) == r.bmax_hi
        @test bmax_at_gap(m, cfg, course, pop, wc, spec, r.lo; seed = 1) == r.bmax_lo
        @test length(r.gaps) == length(r.bmaxes) == r.nevals
        @test r.nevals ≥ 5                       # the probe grid, at least
        @test r.n_truncated == 0                 # or the answer would be void
        @test occursin("g*", sprint(show, r))
    end

    @testset "the floor is already safe, and the ceiling is not" begin
        # Searching above the switch: nothing to bisect, g* ≤ gmin, and the
        # bracket is open below — which `lo` being NaN is how it says so.
        hi_only = threshold_gap(m, cfg, course, pop, wc, spec;
                                gmin = 20.0, gmax = 60.0, tol = 1.0, seed = 1)
        @test hi_only.found
        @test hi_only.g == 20.0
        @test isnan(hi_only.lo) && isnan(hi_only.bmax_lo)
        @test hi_only.nevals == 5                # the probe grid and no more

        # A field no gap can fix. 300 runners through a 2 m pinch exceed the hard
        # threshold inside a single wave, so splitting cannot help and the sweep
        # must say so rather than return its ceiling as if it were a threshold.
        crowded = sample_population(Xoshiro(1), 300)
        none = threshold_gap(m, cfg, course, crowded, wc, spec;
                             gmin = 0.0, gmax = 60.0, tol = 1.0, seed = 1)
        @test !none.found
        @test isnan(none.g) && isnan(none.hi)
        @test none.lo == 60.0 && none.bmax_lo > 1.0
    end

    @testset "non-monotonicity is reported, not bisected over" begin
        # The core, against a predicate whose switches are known exactly. Safe on
        # [2,6), unsafe again on [6,10), safe from 10: two switches, and the
        # conservative answer is the LAST one.
        twostep(g) = (g < 2 ? 1.5 : g < 6 ? 0.5 : g < 10 ? 1.5 : 0.5, 0)
        bad = threshold_gap(twostep; gmin = 0.0, gmax = 12.0, tol = 0.1, nprobe = 7)
        @test !bad.monotone
        @test bad.violation[1] < bad.violation[2]
        @test bad.found
        @test 10.0 ≤ bad.g ≤ 10.0 + bad.tol      # above the last switch, not the first

        # and the same core on a monotone predicate brackets the true switch.
        onestep(g) = (g < 7.3 ? 2.0 : 0.5, 0)
        good = threshold_gap(onestep; gmin = 0.0, gmax = 20.0, tol = 0.05, nprobe = 5)
        @test good.monotone && good.found
        @test good.lo < 7.3 ≤ good.g             # the switch lies inside (lo, hi]
        @test good.g - good.lo ≤ good.tol

        # End to end, with the simulator. Measured on this fixture at 30 %
        # misplacement: B = 1.049 at g = 0, 0.886 at g = 5, 1.019 at g = 10,
        # 0.909 at 15, 1.033 at 20. Mixing puts fast runners in wave 2, so they
        # catch wave 1's tail and a larger gap moves WHERE they meet instead of
        # removing the meeting. The predicate is genuinely not monotone, and a
        # bisection that assumed it was would return one switch of several.
        mixed = threshold_gap(m, cfg, course, pop, wc, spec;
                              gmin = 0.0, gmax = 25.0, tol = 1.0, nprobe = 6,
                              seed = 1, mixing = 0.3)
        @test !mixed.monotone
        @test mixed.violation[1] < mixed.violation[2]
        @test occursin("NON-MONOTONE", sprint(show, mixed))

        @test_throws ArgumentError threshold_gap(onestep; gmin = 5.0, gmax = 5.0)
        @test_throws ArgumentError threshold_gap(onestep; tol = 0.0)
        @test_throws ArgumentError threshold_gap(onestep; nprobe = 1)
        @test_throws ArgumentError threshold_gap(onestep; gmin = -1.0)
    end

    @testset "the Wilson interval, which is why it is not the normal one" begin
        for n in (1, 5, 20, 100), k in 0:n
            lo, hi = wilson_interval(k, n)
            @test 0.0 ≤ lo ≤ k / n ≤ hi ≤ 1.0    # contains the point estimate
        end
        # Valid, and non-degenerate, exactly where the Wald interval collapses to
        # the single point [0,0] or [1,1] — which is the case that matters, since
        # a well-configured race is meant to produce k = 0.
        @test wilson_interval(0, 50).lower == 0.0
        @test wilson_interval(50, 50).upper == 1.0
        @test 0.0 < wilson_interval(0, 50).upper < 1.0
        @test 0.0 < wilson_interval(50, 50).lower < 1.0
        # At k = 0 the upper limit is z²/(n+z²) and at k = n the lower limit is
        # n/(n+z²), so the two sum to 1 and the implied z² is the same at every
        # n. Both identities pin the functional form without naming z here.
        @test wilson_interval(0, 50).upper + wilson_interval(50, 50).lower ≈ 1.0
        let u50 = wilson_interval(0, 50).upper, u200 = wilson_interval(0, 200).upper
            @test 50 * u50 / (1 - u50) ≈ 200 * u200 / (1 - u200)
        end
        # and it shrinks like 1/n, so it can certify a tolerance given enough runs
        @test wilson_interval(0, 500).upper < wilson_interval(0, 50).upper
        @test wilson_interval(0, 100).upper < 0.05       # the default nseeds, ε = 0.05
        # a higher confidence level is a wider interval
        @test wilson_interval(5, 50; level = 0.99).upper >
              wilson_interval(5, 50; level = 0.90).upper
        @test_throws ArgumentError wilson_interval(3, 2)
        @test_throws ArgumentError wilson_interval(-1, 5)
        @test_throws ArgumentError wilson_interval(0, 0)
        @test_throws ArgumentError wilson_interval(1, 5; level = 1.0)
    end

    @testset "exceedance_probability redraws the field per seed" begin
        e = exceedance_probability(m, cfg, course, 240, wc, spec; nseeds = 8, seed0 = 1)
        @test e isa ExceedanceEstimate
        @test e.nseeds == 8 && length(e.bmaxes) == 8
        @test e.seeds == collect(1:8)
        @test e.p == e.nexceed / e.nseeds
        @test e.lower ≤ e.p ≤ e.upper
        @test e.n_truncated == 0

        # THE regression guard. A previous version took a fixed `Population`;
        # `assign_start` consumes no randomness at mixing = 0, so every seed then
        # ran the identical race and every replicate returned the identical
        # B_max. Eight distinct values is what rules that out, and it is
        # impossible to pass while holding the field fixed.
        @test length(unique(e.bmaxes)) == 8
        # Reproducible given the seed block, and a different block is different
        # evidence rather than the same evidence relabelled.
        @test exceedance_probability(m, cfg, course, 240, wc, spec;
                                     nseeds = 8, seed0 = 1).bmaxes == e.bmaxes
        @test exceedance_probability(m, cfg, course, 240, wc, spec;
                                     nseeds = 8, seed0 = 101).bmaxes != e.bmaxes

        # The constraint responds to the decision it is meant to constrain: the
        # same eight realisations are safer under a gap that separates the waves.
        separated = WaveConfig(2, [0.5], [30.0])
        es = exceedance_probability(m, cfg, course, 240, separated, spec;
                                    nseeds = 8, seed0 = 1)
        @test es.p < e.p

        @test_throws ArgumentError exceedance_probability(m, cfg, course, 240, wc, spec;
                                                          nseeds = 0)
        @test_throws ArgumentError exceedance_probability(m, cfg, course, 0, wc, spec;
                                                          nseeds = 2)
    end

    @testset "one pinch point versus the whole course" begin
        f = CrossingField(m, course, spec)
        st = assign_start(Xoshiro(1), pop, wc, course)
        simulate(m, cfg, course, pop, st; crossings = f)
        xb = f.centres[argmax(f.peak_hard)]

        @test proximity_at(f, xb) == bmax(f)
        @test proximity_at(f, xb + 0.4) == bmax(f)        # snaps to the nearest candidate
        @test proximity_at(f, -100.0) == f.peak_hard[1]   # clamped, never out of bounds
        @test proximity_at(f, 1e6) == f.peak_hard[end]
        @test all(k -> proximity_at(f, f.centres[k]) ≤ bmax(f), eachindex(f.centres))

        # The pinch-point constraint P(B_max(x_b) > 1) ≤ ε_b is dominated by the
        # course-wide one P(∃x: ...) ≤ ε, replicate by replicate: B at one
        # candidate is at most the max over all of them, so its indicator is at
        # most the other's and the counts are ordered. Same seeds, so this is the
        # pointwise statement and not a comparison of two samples.
        whole = exceedance_probability(m, cfg, course, 240, wc, spec; nseeds = 8, seed0 = 1)
        point = exceedance_probability(m, cfg, course, 240, wc, spec;
                                       nseeds = 8, seed0 = 1, at = xb)
        @test all(point.bmaxes .≤ whole.bmaxes)
        @test point.nexceed ≤ whole.nexceed
    end
end
