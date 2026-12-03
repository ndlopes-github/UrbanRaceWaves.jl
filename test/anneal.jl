@testset "simulated annealing over wave configurations (§6, R2b)" begin

    m = ModelSpec(Baseline())

    @testset "SAOptions validates its schedule" begin
        @test SAOptions().eta < 1
        @test_throws ArgumentError SAOptions(iterations = 0)
        @test_throws ArgumentError SAOptions(T0 = 0.0)
        @test_throws ArgumentError SAOptions(eta = 1.0)
        @test_throws ArgumentError SAOptions(eta = 0.0)
        @test_throws ArgumentError SAOptions(sigma0 = 0.0)
        @test_throws ArgumentError SAOptions(M0 = 3, Mmax = 2)
        @test_throws ArgumentError SAOptions(M0 = 0)
        @test_throws ArgumentError SAOptions(anneal_at = 1.0)
        @test_throws ArgumentError SAOptions(split_prob = 1.5)
        @test_throws ArgumentError SAOptions(epsilon = 0.0)
    end

    # ---- moves ----------------------------------------------------------
    # q and g are continuous: δ_q is a minimum wave share, not a grid step, and
    # there is no lattice for either coordinate to land on.
    spec = ObjectiveSpec(Kmax = 5, gmin = 60.0, gmax = 600.0, delta_q = 0.05)
    Nf = 10_000                                  # `feasible` takes an N; q and g do not use it

    @testset "a quantile move stays in the simplex and moves the whole point" begin
        rng = Xoshiro(4)
        wc = WaveConfig(3, [0.30, 0.70], [120.0, 120.0])
        props = [UrbanRaceWaves._move_quantile(rng, wc, spec, 0.6) for _ in 1:200]
        n = 0
        for p in props
            p === nothing && continue
            n += 1
            @test p.K == wc.K
            @test issorted(p.q, lt = <=)         # free: renormalisation cannot break it
            @test all(0 .< p.q .< 1)
            @test sum(wave_shares(p)) ≈ 1.0      # still a point of the simplex
            @test feasible(p, spec, Nf).ok
            @test p.g == wc.g                    # a quantile move touches only q
            # §6 perturbs ONE weight but renormalises, so every cutoff moves. A
            # test asserting a single-coordinate step would be testing the old
            # lattice move, not this one.
            @test count(d -> abs(d) > 1e-12, p.q .- wc.q) == 2
        end
        @test n > 150
        # nothing here snaps: proposals are off the old 5 % lattice, and are not
        # even rational multiples of anything
        @test any(p -> p !== nothing &&
                       any(q -> abs(q / 0.05 - round(q / 0.05)) > 1e-6, p.q), props)
        @test UrbanRaceWaves._move_quantile(rng, WaveConfig(1), spec, 0.6) === nothing
    end

    @testset "the share floor is the only reason a quantile move is refused" begin
        # This is the point of the reparametrisation. In (q, g) a perturb-and-
        # project scheme rejects on ordering; in Δ-coordinates ordering cannot be
        # violated at all, and the whole rejection rate is the minimum share δ_q.
        # Two waves just above the floor: a weight that shrinks falls through it,
        # and a weight that grows pushes the others through it by renormalisation.
        rng = Xoshiro(11)
        tight = WaveConfig(3, [0.06, 0.94], [120.0, 120.0])   # shares 0.06, 0.88, 0.06
        out = [UrbanRaceWaves._move_quantile(rng, tight, spec, 0.6) for _ in 1:400]
        rate = count(isnothing, out) / length(out)
        @test 0.0 < rate < 1.0                   # the floor bites, and not always
        for p in out
            p === nothing && continue
            @test issorted(p.q, lt = <=)         # no ill-ordered proposal, ever
            @test all(0 .< p.q .< 1)
            @test minimum(wave_shares(p)) ≥ spec.delta_q - 1e-12
        end
        # Away from the floor the move never rejects. This is provable rather
        # than observed: with every share at 1/3 and σ = 0.1, a rejection needs
        # exp(0.1 z) ≈ 1/6.7, i.e. |z| ≈ 19.
        roomy = WaveConfig(3, [1 / 3, 2 / 3], [120.0, 120.0])
        @test all(!isnothing,
                  [UrbanRaceWaves._move_quantile(rng, roomy, spec, 0.1) for _ in 1:400])
    end

    @testset "gap moves keep the log-slack form, the floor and the range" begin
        rng = Xoshiro(5)
        wc = WaveConfig(3, [0.30, 0.70], [120.0, 400.0])
        floors = [60.0, 60.0]                    # = spec.gmin: the default case
        props = [UrbanRaceWaves._move_gap(rng, wc, spec, floors, 0.6, 1.0) for _ in 1:300]
        for p in props
            p === nothing && continue
            @test p.K == wc.K && p.q == wc.q     # a gap move touches only g
            @test all(g -> spec.gmin ≤ g ≤ spec.gmax, p.g)
            @test count(!=(0), p.g .- wc.g) ≤ 1  # one gap at a time
            @test feasible(p, spec, Nf).ok
        end
        # g is continuous: no 15 s grid, and not even whole seconds
        @test any(p -> p !== nothing && any(g -> g != round(g), p.g), props)
        # A move repairs only the gap it touches, so a raised floor binds on that
        # one; the others keep whatever the incumbent had. Enforcing the floor on
        # the whole vector is the starting configuration's job, and `anneal`
        # checks it there.
        for _ in 1:200
            p = UrbanRaceWaves._move_gap(rng, wc, spec, [300.0, 300.0], 0.6, 1.0)
            p === nothing && continue
            moved = findall(!=(0), p.g .- wc.g)
            @test length(moved) ≤ 1
            isempty(moved) || @test p.g[only(moved)] ≥ 300.0
        end
    end

    @testset "split is the even split, and merge is its inverse" begin
        rng = Xoshiro(6)
        wc = WaveConfig(2, [0.50], [120.0])
        got = [UrbanRaceWaves._move_split(rng, wc, spec) for _ in 1:100]
        @test count(!isnothing, got) == length(got)   # a 50/50 field always divides
        for p in got
            p === nothing && continue
            @test p.K == wc.K + 1
            @test length(p.q) == p.K - 1 && length(p.g) == p.K - 1
            @test issorted(p.q, lt = <=)
            @test feasible(p, spec, Nf).ok
            # §6 fixes the division: Δ_r → (Δ_r/2, Δ_r/2), deterministically, so
            # that split and merge are exact inverses. The new gap enters at the
            # boundary the split created — index r, between the two halves — at
            # its floor, with zero slack.
            @test p.q ≈ [0.25, 0.50] || p.q ≈ [0.50, 0.75]
            @test (p.q ≈ [0.25, 0.50]) == (p.g == [spec.gmin, 120.0])
            @test (p.q ≈ [0.50, 0.75]) == (p.g == [120.0, spec.gmin])
        end
        # a §5 floor above gmin is where the new gap is inserted instead
        p = UrbanRaceWaves._move_split(rng, WaveConfig(2, [0.5], [320.0]), spec, [300.0, 300.0])
        @test p !== nothing && 300.0 in p.g
        # a wave narrower than 2δ_q cannot be divided evenly, and is refused
        # rather than repaired
        narrow = WaveConfig(2, [0.06], [120.0])  # wave 1 is 6 %, wave 2 is 94 %
        tries = [UrbanRaceWaves._move_split(rng, narrow, spec) for _ in 1:300]
        @test any(isnothing, tries)
        @test any(!isnothing, tries)
        @test all(p -> p === nothing || feasible(p, spec, Nf).ok, tries)
        # Kmax is a hard ceiling on splitting
        capped = ObjectiveSpec(Kmax = 2)
        @test UrbanRaceWaves._move_split(rng, WaveConfig(2, [0.5], [120.0]), capped) === nothing

        # Merging is unambiguous — Δ_r, Δ_{r+1} → Δ_r + Δ_{r+1}, with the gap
        # between them deleted — and can never be refused on the share floor: a
        # sum of two admissible shares is at least either of them.
        atfloor = WaveConfig(3, [0.05, 0.10], [120.0, 180.0])  # shares .05, .05, .90
        for _ in 1:100
            p = UrbanRaceWaves._move_merge(rng, atfloor, spec)
            @test p !== nothing
            @test p.K == 2
            @test feasible(p, spec, Nf).ok
            @test (p.q ≈ [0.10] && p.g == [180.0]) || (p.q ≈ [0.05] && p.g == [120.0])
        end
        @test UrbanRaceWaves._move_merge(rng, WaveConfig(1), spec) === nothing
        @test UrbanRaceWaves._move_merge(rng, WaveConfig(2, [0.5], [120.0]), spec) == WaveConfig(1)
    end

    @testset "the split is size-informed, not uniform" begin
        # §6 chooses the wave to split with probability proportional to its own
        # stick-breaking weight, so effort goes where the runners are. With one
        # wave holding 90 % of the field, splits should land there far more often
        # than at a uniform 1/2. (This asymmetry is also why Hajek's symmetric
        # neighbourhood assumption is assumed rather than verified in §6.)
        rng = Xoshiro(2718)
        lop = WaveConfig(2, [0.90], [120.0])     # wave 1 is 90 %, wave 2 is 10 %
        inbig = 0; n = 0
        for _ in 1:600
            p = UrbanRaceWaves._move_split(rng, lop, spec)
            p === nothing && continue
            n += 1
            # splitting wave 1 puts the new cutoff at 0.45, before the old one;
            # splitting wave 2 puts it at 0.95, after it
            p.q[1] < 0.9 - 1e-9 && (inbig += 1)
        end
        @test n > 500
        @test inbig / n > 0.7                    # uniform would give ≈ 0.5
    end

    @testset "_sample_proportional is proportional" begin
        rng = Xoshiro(99)
        w = [0.1, 0.6, 0.3]
        counts = zeros(Int, 3)
        for _ in 1:20_000
            counts[UrbanRaceWaves._sample_proportional(rng, w)] += 1
        end
        @test all(i -> isapprox(counts[i] / 20_000, w[i]; atol = 0.02), 1:3)
    end

    # ---- the chain ------------------------------------------------------
    xs = collect(range(0.0, 1_500.0; length = 16))
    course = Course("small", xs, zeros(16), fill(6.0, 16))
    cfg = SimConfig(endtime = 2_400.0, sample_every = 4.0)
    xspec = CrossingSpec()
    ospec = ObjectiveSpec(Kmax = 4)
    N = 300
    ref = objective_reference(m, cfg, course, N, xspec, ospec; seed = 1)
    wc0 = WaveConfig(2, [0.5], [120.0])
    opts = SAOptions(iterations = 8, M0 = 1, Mmax = 1, T0 = 0.05, eta = 0.9, seed = 3)

    @testset "the chain refuses an infeasible start" begin
        bad = WaveConfig(2, [0.01], [120.0])      # a 1 % wave, under the share floor
        @test_throws ArgumentError anneal(m, cfg, course, N, bad, ospec, ref, xspec; opts)
        demanding = ObjectiveSpec(Kmax = 4, delta_q = 0.6)   # no 2-wave split meets it
        @test_throws ArgumentError anneal(m, cfg, course, N, wc0, demanding, ref, xspec; opts)
        # and a start below the gap floor it was handed
        @test_throws ArgumentError anneal(m, cfg, course, N, wc0, ospec, ref, xspec;
                                          opts, floors = [300.0])
    end

    @testset "a run is reproducible, accounted for, and never leaves Θ" begin
        r = anneal(m, cfg, course, N, wc0, ospec, ref, xspec; opts)
        @test length(r.trace) == opts.iterations
        @test feasible(r.best, ospec, N).ok          # the answer is admissible
        @test isfinite(r.best_J)
        @test r.best_J ≤ r.trace[1].J + 1e-12        # best is best-so-far
        @test 0 ≤ r.accepted ≤ opts.iterations
        @test r.rejected_infeasible + count(s -> s.feasible, r.trace) == opts.iterations
        # races: one evaluation for the start, plus one per feasible proposal,
        # each of M replicates of two races. The incumbent is cached, so this is
        # well below a naive two-per-iteration count.
        nev = 1 + count(s -> s.feasible, r.trace)
        @test r.races == 2 * opts.M0 * nev
        @test r.races < 2 * 2 * opts.M0 * opts.iterations
        # same seed, same chain — the whole point of CRN plus a seeded proposal
        # stream is that a run is a function, not a sample
        r2 = anneal(m, cfg, course, N, wc0, ospec, ref, xspec; opts)
        @test r2.best_J == r.best_J
        @test r2.best.K == r.best.K && r2.best.q == r.best.q && r2.best.g == r.best.g
        @test [s.accepted for s in r2.trace] == [s.accepted for s in r.trace]
        # a different proposal seed explores differently
        r3 = anneal(m, cfg, course, N, wc0, ospec, ref, xspec;
                    opts = SAOptions(iterations = 8, M0 = 1, Mmax = 1, T0 = 0.05,
                                     eta = 0.9, seed = 4))
        @test [s.move for s in r3.trace] != [s.move for s in r.trace]
    end

    @testset "temperature cools and step size follows it" begin
        r = anneal(m, cfg, course, N, wc0, ospec, ref, xspec; opts)
        Ts = [s.T for s in r.trace]
        @test issorted(Ts; rev = true)
        @test Ts[1] ≈ opts.T0
        @test Ts[end] ≈ opts.T0 * opts.eta^(opts.iterations - 1) rtol = 1e-9
    end

    @testset "variance annealing raises M once the chain is exploitative" begin
        # M must step up when T falls below anneal_at·T0, and the extra
        # replicates must be paid for in races.
        o = SAOptions(iterations = 12, M0 = 1, Mmax = 3, T0 = 0.05, eta = 0.7,
                      anneal_at = 0.5, seed = 8)
        r = anneal(m, cfg, course, N, wc0, ospec, ref, xspec; opts = o)
        Ms = [s.M for s in r.trace]
        @test minimum(Ms) == 1
        @test maximum(Ms) == 3
        @test issorted(Ms)                           # never steps back down
    end

    @testset "acceptance_rate counts only what was actually decided" begin
        r = anneal(m, cfg, course, N, wc0, ospec, ref, xspec; opts)
        ev = count(s -> s.feasible, r.trace)
        @test acceptance_rate(r) ≈ (ev == 0 ? 0.0 : r.accepted / ev)
        @test 0.0 ≤ acceptance_rate(r) ≤ 1.0
        # a chain hemmed in by the share floor and by Kmax still rates between 0
        # and 1, and says 0 rather than NaN if it never decided anything
        boxed = ObjectiveSpec(Kmax = 2, delta_q = 0.45)
        r2 = anneal(m, cfg, course, N, WaveConfig(2, [0.5], [120.0]), boxed, ref, xspec;
                    opts = SAOptions(iterations = 4, M0 = 1, Mmax = 1, seed = 1))
        @test 0.0 ≤ acceptance_rate(r2) ≤ 1.0
    end
end
