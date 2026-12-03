# B2: the quality metric of published eq. (8).
#
# Assumes `using UrbanRaceWaves, Test, Random, Statistics, CSV, DataFrames` is
# already in scope (runtests.jl).
#
# The 10 000-runner acceptance measurement against the `metric` column of
# Tables 2-5 needs ~19 s per race and is not run here.
# What is asserted here is everything checkable
# without a full race: the three worked examples of published §2.7, the
# marginal-bracket structure, the recovery of wave departure times, every term
# of eq. (8) on a hand-built race whose value is derived by hand, and an
# end-to-end run cross-checked against an independent re-implementation.

@testset "metric — the delay weight of published §2.7" begin

    @testset "the three worked examples of §2.7" begin
        # Quoted verbatim from the paper, p. 9. These are the only published
        # numbers that pin the bracket semantics, so they are the acceptance
        # test for `delay_weight` on its own.
        @test 20 * delay_weight(25.0) == 1000.0          # "20 × 25 × 2 = 1000"
        @test 4 * delay_weight(125.0) == 740.0           # "4 × (30×2 + 30×1.5 + 60×1.25 + 5×1)"

        # The third example is printed as "10 runners with 20 s of delayed time
        # ... contribute with a total of 10 × (30 × 2 + 20 × 1.5) = 900 units".
        # The printed *formula* and *total* are the calculation for 50 s; 20 s
        # cannot reach the second bracket at all. The paper's own remark that
        # "the total delay in all three examples is the same" settles it:
        # 20×25 = 4×125 = 10×50 = 500 s, while 10×20 = 200 s. Both readings are
        # asserted, so the typo cannot be quietly "fixed" in either direction.
        @test 10 * delay_weight(50.0) == 900.0           # the intended example
        @test 10 * delay_weight(20.0) == 400.0           # the delay as printed
    end

    @testset "brackets are marginal, not a single bucket weight" begin
        # The distinguishing test. A single-bucket reading would give
        # 125 × 1 = 125 and 45 × 1.5 = 67.5; the marginal reading gives 185 and
        # 82.5. The difference is a factor of ~1.5 on the whole metric.
        @test delay_weight(125.0) == 185.0
        @test delay_weight(125.0) != 125.0
        @test delay_weight(45.0) == 82.5
        @test delay_weight(45.0) != 67.5
    end

    @testset "piecewise linear, continuous, concave, with the published slopes" begin
        # slope inside each bracket
        for (lo, hi, w) in ((0.0, 30.0, 2.0), (30.0, 60.0, 1.5),
                            (60.0, 120.0, 1.25), (120.0, 400.0, 1.0))
            a, b = lo + 0.25 * (hi - lo), lo + 0.75 * (hi - lo)
            @test (delay_weight(b) - delay_weight(a)) / (b - a) ≈ w
        end
        # continuity at the knots: the published "tl < 30" and the published
        # code's "tl <= 30" therefore agree, and neither reading is a choice
        @test delay_weight(30.0) == 60.0
        @test delay_weight(60.0) == 105.0
        @test delay_weight(120.0) == 180.0
        for k in (30.0, 60.0, 120.0)
            @test delay_weight(k) ≈ delay_weight(k - 1e-9) atol = 1e-6
            @test delay_weight(k) ≈ delay_weight(k + 1e-9) atol = 1e-6
        end
        @test delay_weight(0.0) == 0.0
        # the service-quality property §2.7 is after: spreading a fixed total
        # delay over more runners costs more
        @test 2 * delay_weight(250.0) > delay_weight(500.0)
        @test 100 * delay_weight(5.0) > 10 * delay_weight(50.0)
        # strictly increasing, and concave
        ts = collect(0.0:1.0:400.0)
        @test all(diff(delay_weight.(ts)) .> 0)
        @test all(diff(diff(delay_weight.(ts))) .≤ 1e-12)
        # extended linearly below zero, matching the published post-processing's
        # first branch applied to a signed difference of official times
        @test delay_weight(-7.0) == -14.0
    end

    @testset "the bracket split is a partition of the delay" begin
        rng = Xoshiro(20230808)
        for t in vcat(collect(0.0:0.5:400.0), 400 .* rand(rng, 200), [-3.0, 1e-9, 1e6])
            b = UrbanRaceWaves._bracket_split(t)
            @test sum(b) ≈ t atol = 1e-9            # nothing lost, nothing double-counted
            t ≥ 0 && @test all(b .≥ -1e-12)         # and each part is a real portion
            @test 2b[1] + 1.5b[2] + 1.25b[3] + b[4] ≈ delay_weight(t)
        end
        # each bracket saturates at its own width
        @test UrbanRaceWaves._bracket_split(1e6)[1:3] == (30.0, 30.0, 60.0)
    end
end

@testset "metric — wave departure times are recovered from the assignment" begin
    c = flat_course()
    pop = sample_population(Xoshiro(5), 500)

    @testset "mixture_start" begin
        st = mixture_start(Xoshiro(9), pop, [200 0 0; 0 150 50; 0 50 50],
                           [0.0, 137.0, 402.5], [3.34, 2.92, 2.50], c)
        @test UrbanRaceWaves._wave_departures(st) == [0.0, 137.0, 402.5]
        # and it really is the minimum, i.e. row 0 of each wave is occupied
        for w in 1:3
            @test minimum(st.release_time[st.wave .== w]) == [0.0, 137.0, 402.5][w]
        end
    end

    @testset "assign_start, including a mixed field" begin
        wc = WaveConfig(3, [1 / 3, 2 / 3], [200.0, 300.0])
        # Under the paper's definition g is the time from one wave CLEARING
        # the line to the next starting, so the departures are not known from
        # the configuration alone: only wave 1 has a release time, and the rest
        # are resolved by the integrator. `departure_times` still returns the
        # cumulative sum, which is now a lower bound on the schedule rather than
        # the schedule itself -- the waves also have to clear.
        @test departure_times(wc) == [0.0, 200.0, 500.0]
        st = assign_start(Xoshiro(4), pop, wc, c)
        @test !scheduled(st)
        @test st.gap == [200.0, 300.0]
        d = UrbanRaceWaves._wave_departures(st)
        @test d[1] == 0.0
        @test all(isinf, d[2:3])
        stm = assign_start(Xoshiro(4), pop, wc, c; mixing = 0.3)
        @test UrbanRaceWaves._wave_departures(stm)[1] == 0.0
        # A hand-built assignment is fully scheduled and keeps the old behaviour.
        hand = StartAssignment([1, 1, 2, 2], zeros(4), [0.0, 0.4, 90.0, 90.4],
                               fill(2.5, 4))
        @test scheduled(hand)
        @test UrbanRaceWaves._wave_departures(hand) == [0.0, 90.0]
    end
end

# Build a RaceRun carrying only the fields eq. (8) reads, so that every term can
# be given a value derived by hand. The per-sample series are irrelevant here
# and are left empty.
function _fake_run(start_time::Vector{Float64}, net_time::Vector{Float64};
                   unfinished::Int = 0)
    n = length(start_time)
    return RaceRun(Float64[], Float64[], Int[], Int[], Int[], Int[], Int[],
                   Float64[], Float64[],
                   copy(start_time), start_time .+ net_time, copy(net_time),
                   Int[], zeros(0, 0), zeros(0, 0), 0, 0.0, unfinished)
end

@testset "metric — every term of published eq. (8), derived by hand" begin
    # Six runners, two waves departing at 0 and 100 s. Runners 1-3 are wave 1,
    # 4-6 wave 2. Crossing times after their own wave's departure: 5, 20, 35 |
    # 10, 30, 60 s. Lost official time: 10, 25, 45, 90, 125, 200 s.
    c = flat_course()
    wave = [1, 1, 1, 2, 2, 2]
    wdt = [0.0, 100.0]
    crossing = [5.0, 20.0, 35.0, 10.0, 30.0, 60.0]
    start_time = crossing .+ wdt[wave]
    st = StartAssignment(wave, zeros(6), Float64[wdt[w] for w in wave],
                         fill(3.0, 6))

    lost = [10.0, 25.0, 45.0, 90.0, 125.0, 200.0]
    net_ref = fill(1000.0, 6)
    ref = _fake_run(start_time, net_ref)
    race = _fake_run(start_time, net_ref .+ lost)

    # --- the hand-derived terms ------------------------------------------
    T0 = 5 + 20 + 35 + 10 + 30 + 60                       # = 160
    T1 = 10 + 25 + 30 + 30 + 30 + 30                      # = 155
    T2 = 0 + 0 + 15 + 30 + 30 + 30                        # = 105
    T3 = 0 + 0 + 0 + 30 + 60 + 60                         # = 150
    T4 = 0 + 0 + 0 + 0 + 5 + 80                           # =  85
    penalty = 3 * 5 * (2 - 1)                             # =  15
    @test T1 + T2 + T3 + T4 == sum(lost)                  # the split is exact

    span_ref = 1300.0
    t = metric_breakdown(race, ref, st, span_ref)

    @test t.N == 6
    @test t.nwaves == 2
    @test t.T0 == T0
    @test t.T1 == T1
    @test t.T2 == T2
    @test t.T3 == T3
    @test t.T4 == T4
    @test t.wave_penalty == penalty
    @test t.span_time == maximum(race.finish_time) == 1360.0
    @test t.span_reference == span_ref
    @test t.p ≈ (1360.0 - 1300.0) / 1300.0

    base = 0.2T0 + 2T1 + 1.5T2 + 1.25T3 + T4 + penalty    # = 32 + 740 + 15 = 787
    @test base == 787.0
    @test t.value ≈ base / 6 * (1 + t.p / 2)
    @test quality_metric(race, ref, st, span_ref) == t.value

    @testset "each term actually moves the score" begin
        # A metric that silently dropped a term would still pass the identity
        # above, so perturb each term in turn and require the score to move.
        # T0: delay one runner's crossing by 50 s (his official time is unchanged)
        st2_time = copy(start_time); st2_time[1] += 50
        t0 = metric_breakdown(_fake_run(st2_time, net_ref .+ lost),
                              _fake_run(st2_time, net_ref), st, span_ref)
        @test t0.value ≈ t.value + 0.2 * 50 / 6 * (1 + t.p / 2)

        # the wave penalty: move runner 4 into wave 1 (crossing time unchanged)
        st3 = StartAssignment([1, 1, 1, 1, 2, 2], zeros(6),
                              [0.0, 0.0, 0.0, 0.0, 100.0, 100.0], fill(3.0, 6))
        t3 = metric_breakdown(_fake_run(crossing .+ [0.0, 0, 0, 0, 100, 100],
                                        net_ref .+ lost),
                              _fake_run(crossing .+ [0.0, 0, 0, 0, 100, 100], net_ref),
                              st3, span_ref)
        @test t3.wave_penalty == 2 * 5.0
        @test t3.value < t.value

        # the span factor: a race that runs long against the same reference
        @test metric_breakdown(race, ref, st, 1360.0).value ≈ base / 6
        @test metric_breakdown(race, ref, st, 680.0).value ≈ base / 6 * 1.5
        # and it multiplies the WHOLE bracket, not just the delay terms
        @test metric_breakdown(race, ref, st, 680.0).value ≈
              1.5 * metric_breakdown(race, ref, st, 1360.0).value
    end

    @testset "a race with no density delay scores only T₀ and the wave penalty" begin
        t0 = metric_breakdown(ref, ref, st, total_time(ref))
        @test t0.T1 == t0.T2 == t0.T3 == t0.T4 == 0.0
        @test t0.p == 0.0
        @test t0.value ≈ (0.2 * T0 + penalty) / 6
    end

    @testset "single-wave races are their own span reference" begin
        st1 = StartAssignment(ones(Int, 6), zeros(6), zeros(6), fill(3.0, 6))
        r1 = _fake_run(crossing, net_ref .+ lost)
        f1 = _fake_run(crossing, net_ref)
        @test quality_metric(r1, f1, st1) ==
              quality_metric(r1, f1, st1, total_time(r1))
        @test metric_breakdown(r1, f1, st1).wave_penalty == 0.0
        @test metric_breakdown(r1, f1, st1).p == 0.0
    end

    @testset "cheap enough to sit inside an optimiser loop" begin
        # The metric will be evaluated once per candidate θ, alongside races
        # costing ~16 s, so it must not become a second cost centre: O(N), type
        # stable, and allocating only the K-element vector of wave departures.
        @test Base.return_types(metric_breakdown,
                                (RaceRun, RaceRun, StartAssignment, Float64)) ==
              [MetricTerms]
        n = 10_000
        big_st = StartAssignment(rand(Xoshiro(21), 1:3, n), zeros(n),
                                 100 .* rand(Xoshiro(22), n), fill(3.0, n))
        big = _fake_run(fill(10.0, n), fill(1000.0, n))
        metric_breakdown(big, big, big_st, 1000.0)          # warm up
        # Measured 80 bytes (the K-element departure vector). The bound is
        # 4 KiB, not 1 KiB: `@allocated` reads a process-wide counter and picks
        # up a few hundred bytes of unrelated traffic under load — the same
        # effect that makes test/simulate.jl:449 flaky. Anything O(N) here
        # would be ≥ 80 kB, so the bound still has all its content.
        @test (@allocated metric_breakdown(big, big, big_st, 1000.0)) < 4096
    end

    @testset "validation" begin
        # a multi-wave field has no defensible default span reference
        @test_throws ArgumentError quality_metric(race, ref, st)
        @test_throws ArgumentError metric_breakdown(race, ref, st, 0.0)
        @test_throws ArgumentError metric_breakdown(race, ref, st, -1.0)
        # a NaN objective would fail silently inside an optimiser
        @test_throws ArgumentError metric_breakdown(_fake_run(start_time, net_ref .+ lost;
                                                              unfinished = 3),
                                                    ref, st, span_ref)
        @test_throws ArgumentError metric_breakdown(race,
                                                    _fake_run(start_time, net_ref;
                                                              unfinished = 1),
                                                    st, span_ref)
        # mismatched field sizes
        short = _fake_run(start_time[1:5], net_ref[1:5])
        @test_throws ArgumentError metric_breakdown(race, short, st, span_ref)
        st_short = StartAssignment(wave[1:5], zeros(5), zeros(5), fill(3.0, 5))
        @test_throws ArgumentError metric_breakdown(race, ref, st_short, span_ref)
    end
end

@testset "metric — the span factor, against the published tables directly" begin
    # No simulation. Five published row pairs pin the span factor on their own:
    # within a mixture block, a row whose published `tlpr` equals the gap = 1
    # row's is a race with (to the printed precision) the *same* delay
    # distribution and the same crossing times relative to each wave's
    # departure, so the only thing that can separate their scores is `1 + p/2`.
    #
    # Those rows are reproduced here by construction: a wave-`w` runner's
    # crossing shifts by (w-1)(gap-1) together with his wave's departure, which
    # leaves T₀ and every bracket term untouched and moves only the span time.
    # If `metric_breakdown` placed the factor anywhere else — on the wave
    # penalty alone, say, or not at all — the ratio would come out 1.0004 or
    # 1.0000 instead of the published 1.0227.
    fixdir = joinpath(@__DIR__, "..", "data", "published_tables")
    pairs = NamedTuple[]
    for n in 2:9
        df = CSV.read(joinpath(fixdir, "table$n.csv"), DataFrame)
        base = nothing
        for r in eachrow(filter(q -> q.wave == 1, df))
            if r.gap_s == 1
                base = r
            elseif base !== nothing && r.tlpr_s == base.tlpr_s
                push!(pairs, (table = n, row = r.row, gap = r.gap_s,
                              K = count(==(r.row), df.row),
                              T_base = Float64(base.total_time_s),
                              T_row = Float64(r.total_time_s),
                              J_base = base.metric, J_row = r.metric))
            end
        end
    end
    # T2 r2, T3 r2, T3 r4, T5 r2, T9 r2 — the only rows in all eight tables
    # whose printed tlpr equals their block's gap = 1 row, over K = 2, 3 and 4
    # waves and gaps of 60 and 300 s.
    @test length(pairs) == 5

    @testset "table $(q.table) row $(q.row), gap $(q.gap), K = $(q.K)" for q in pairs
        K = q.K
        # The published totals obey T(gap) = T(1) + (K-1)(gap-1) exactly on
        # these rows, which is what makes the reconstruction below faithful.
        @test q.T_row - q.T_base == (K - 1) * (q.gap - 1)

        n = 60
        wave = [1 + (i - 1) % K for i in 1:n]
        @test wave[n] == K                       # the last runner is in the last wave
        crossing = [10.0 + i for i in 1:n]       # time from own departure to the line
        lost = [3.5 * i for i in 1:n]            # 3.5 … 210 s: all four brackets
        # net times chosen so that the gap = 1 race's total time is the
        # published one, which is what fixes p
        net_ref = fill(q.T_base - crossing[n] - lost[n], n)
        @test all(net_ref .> 0)

        function runs(shift)
            wdt = [(w - 1) * shift for w in 1:K]
            st = StartAssignment(wave, zeros(n), Float64[wdt[w] for w in wave],
                                 fill(3.0, n))
            s = crossing .+ Float64[wdt[w] for w in wave]
            return _fake_run(s, net_ref .+ lost), _fake_run(s, net_ref), st
        end

        r0, f0, s0 = runs(0.0)                   # the gap = 1 race
        r1, f1, s1 = runs(Float64(q.gap - 1))    # the same race, gapped

        # `crossing + lost` increases with i and the wave index does not
        # decrease, so the last runner is the last finisher in both races, and
        # the gap moves the span by exactly (K-1)(gap-1) — the published law.
        @test total_time(r0) == q.T_base
        @test total_time(r1) == q.T_row

        t0 = metric_breakdown(r0, f0, s0, q.T_base)
        t1 = metric_breakdown(r1, f1, s1, q.T_base)

        # every term but the span is untouched by the shift, by construction
        @test (t1.T0, t1.T1, t1.T2, t1.T3, t1.T4, t1.wave_penalty) ==
              (t0.T0, t0.T1, t0.T2, t0.T3, t0.T4, t0.wave_penalty)
        @test t0.p == 0.0
        @test t1.p ≈ (q.T_row - q.T_base) / q.T_base

        # ... so the ratio of the two scores is the span factor alone, and it
        # is the ratio the published table prints
        @test t1.value / t0.value ≈ q.J_row / q.J_base rtol = 1e-3
        @test t1.value / t0.value ≈ 1 + t1.p / 2

        # ... and the test has content: the factor is an order of magnitude
        # larger than the agreement it is verified to. Two readings are ruled
        # out — no span factor at all (ratio 1), and the factor applied to the
        # wave penalty alone.
        ratio_pub = q.J_row / q.J_base
        @test t1.p / 2 > 20 * abs(ratio_pub - (1 + t1.p / 2))
        base0 = t0.value * n                                  # t0.p == 0
        ratio_wave_only = 1 + (t0.wave_penalty / base0) * (t1.p / 2)
        @test abs(ratio_pub - ratio_wave_only) > 10 * abs(ratio_pub - (1 + t1.p / 2))
    end
end

@testset "metric — end to end on a simulated race" begin
    # Small enough to run in the suite, large enough that the field is genuinely
    # congested: 400 runners on a 600 m course 10 m wide.
    c = flat_course("mini"; length_m = 600.0)
    cfg = SimConfig(; endtime = 900.0)
    m = ModelSpec(Baseline())
    rng = Xoshiro(20230808)
    pop = sample_population(rng, 400)
    mixture = [180 20; 20 180]
    st = mixture_start(rng, pop, mixture, [0.0, 60.0], [3.34, 2.92], c)

    ref = reference_run(m, cfg, c, pop, st)
    race = simulate(m, cfg, c, pop, st; reference_net_time = ref.net_time)
    @test race.n_unfinished == 0 && ref.n_unfinished == 0

    # The no-gap reference of §2.7: the same field in the same initial
    # configuration, with only the wave-2 departure moved. Rebuilding the whole
    # rng chain (not just the assignment) is what makes the field identical.
    rng1 = Xoshiro(20230808)
    pop1 = sample_population(rng1, 400)
    st1 = mixture_start(rng1, pop1, mixture, [0.0, 34.0], [3.34, 2.92], c)
    @test pop1.baseline_speed == pop.baseline_speed
    @test st1.wave == st.wave && st1.start_pos == st.start_pos
    race1 = simulate(m, cfg, c, pop1, st1)
    T = total_time(race1)
    @test race1.n_unfinished == 0

    t = metric_breakdown(race, ref, st, T)

    @testset "independent re-implementation of eq. (8)" begin
        # Written straight from the printed formula, deliberately in the least
        # efficient way, so that it shares no code with src/metric.jl.
        # The departures are resolved by the race now, not read off the assignment.
        wdt = UrbanRaceWaves._wave_departures(st, race)
        T0 = sum(race.start_time[i] - wdt[st.wave[i]] for i in 1:400)
        function w8(tl)
            tl ≤ 30 && return 2tl
            tl ≤ 60 && return 2 * 30 + 1.5 * (tl - 30)
            tl ≤ 120 && return 2 * 30 + 1.5 * 30 + 1.25 * (tl - 60)
            return 2 * 30 + 1.5 * 30 + 1.25 * 60 + (tl - 120)
        end
        weighted = sum(w8(race.net_time[i] - ref.net_time[i]) for i in 1:400)
        pen = sum(5 * (st.wave[i] - 1) for i in 1:400)
        p = (total_time(race) - T) / T
        @test t.value ≈ (0.2T0 + weighted + pen) / 400 * (1 + p / 2)
    end

    @testset "the terms are physically sane" begin
        @test t.value > 0
        @test t.T0 > 0
        # Termwise, a runner crosses no earlier than his release — up to B1's
        # recorded `δt/2` branch artefact: a row-0 runner released strictly
        # inside a step starts at x = 0 exactly, and the step's linear crossing
        # interpolation then places him on the line at the step's left end.
        # The excursion is bounded by one step and confined to row 0, so it is
        # worth < 0.2·δt·(rows 0)/N ≈ 1e-4 of a score of order 10².
        @test all(race.start_time .≥ st.release_time .- cfg.dt)
        @test sum(max.(0.0, st.release_time .- race.start_time)) < cfg.dt * 2 * 10
        @test t.T1 > 0                                  # somebody is delayed
        @test t.wave_penalty == 5.0 * count(==(2), st.wave)
        @test t.nwaves == 2
        # the weighted delay dominates the crossing term on a congested course
        @test 2t.T1 + 1.5t.T2 + 1.25t.T3 + t.T4 > 0.2t.T0
    end

    @testset "density can only raise the score (flat course, Baseline)" begin
        # The reference run scored against itself carries T₀ and the wave
        # penalty only, so it is a lower bound for the race — provided the
        # bracket terms are non-negative, i.e. no runner is faster in traffic.
        @test all(race.net_time .≥ ref.net_time .- 1e-9)
        base = metric_breakdown(ref, ref, st, T)
        @test base.value < t.value
    end
end
