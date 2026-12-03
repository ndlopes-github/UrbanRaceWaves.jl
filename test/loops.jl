@testset "§9 courses of several laps" begin

    mε = ModelSpec(Enriched(); kernel_ramp = 0.5)
    mW = ModelSpec(Enriched(); kernel_ramp = 0.5, delay_fade = 0.01)
    d, ε = mε.vital_length, mε.kernel_ramp
    cfg = SimConfig()

    @testset "the loop course: design 3's widths over 5 km, flat, closed" begin
        c = silvestre_loop_course()
        s3 = silvestre_course()
        @test c.nlaps == 2 && c.lap_length == 5000.0 && racedistance(c) == 10_000.0
        @test width(c, 0.0) == 16.0 && width(c, 5000.0) == 16.0
        @test width(c, 2500.0) == width(c, 7500.0)          # lap 2 reads lap 1's road
        @test all(x -> elevation(c, x) == 0.0 && slope(c, x) == 0.0, 0.0:7.3:10_000.0)
        # design 3's road up to where the closing ramp's influence on the global
        # spline has decayed (about 0.27 per 10 m knot): 26 knots short of 4960 m
        @test maximum(abs(width(c, x) - width(s3, x)) for x in 0.0:0.5:4700.0) < 1e-9
        @test width(c, 1000.0) ≈ 6.0 atol = 1e-3
        @test width(c, 4980.0) ≈ 12.0 atol = 1e-2               # midway up the closing ramp
    end

    @testset "away from the line the loop sweep IS the ramped sweep, bit for bit" begin
        # One field on the loop's 5 km as one lap and as two: nobody within d + ε of
        # the line, nobody behind it, nobody finished. Positions unsorted on entry.
        c1 = silvestre_loop_course(; nlaps = 1)
        c2 = silvestre_loop_course(; nlaps = 2)
        rng = Xoshiro(7)
        N = 3000
        x = 1500.0 .+ 2000.0 .* rand(rng, N)
        vl = 2.0 .+ 2.0 .* rand(rng, N)
        vf = 2.0 .+ 2.0 .* rand(rng, N)
        for m in (mε, mW)
            w1 = SimWorkspace(m, cfg, c1, N)
            w2 = SimWorkspace(m, cfg, c2, N)
            w1.vfree .= vf
            w2.vfree .= vf
            s1 = UrbanRaceWaves._density_pass!(w1, m, x, vl, racedistance(c1))
            s2 = UrbanRaceWaves._density_pass!(w2, m, x, vl, racedistance(c2))
            @test w1.dens == w2.dens && w1.rho == w2.rho && w1.vG == w2.vG && s1 == s2
            @test count(>(0.0), w2.dens) > N ÷ 2               # a crowded field, not an empty one
        end
    end

    @testset "across the line and across laps, a neighbour is at its wrapped offset" begin
        ring = flat_course("ring"; length_m = 1000.0, nlaps = 2)     # 10 m wide: A = 40 m²
        L = 1000.0
        fin = 2L
        one(z) = d / (40 * kernel_mass(mε)) * kernel(mε, z)      # one neighbour at offset z
        cases = [
            ([L - 1.0, L + 1.0], 1, one(2.0)),       # end of lap 1, start of lap 2: 2 m ahead
            ([L - 1.0, L + 1.0], 2, one(-2.0)),      # seen from ahead: 2 m behind, off the support
            ([L - 0.3, L + 0.1], 2, one(-0.4)),      # but within ε behind, across the line
            ([500.0, L + 501.0], 1, one(1.0)),       # lap 1 at 500 m, lap 2 at 501 m
            ([L + 500.0, 500.3], 1, one(0.3)),       # lap 2 at 500 m, lap 1 at 500.3 m
            ([0.2, -0.2], 1, one(-0.4)),             # just past the line, the start area within ε
            ([L - 0.1, -0.2], 1, 0.0),               # end of the lap: the start area is not there
            ([L - 0.1, L + 0.2], 1, one(0.3)),       # the start of lap 2 is ahead of it
            ([0.1, fin + 0.5], 1, 0.0),              # a finisher has left the road
            ([fin - 1.0, fin + 0.5], 1, 0.0),        # also for one about to finish
            ([0.1, fin - 0.2], 1, one(-0.3)),        # one about to finish, 0.3 m behind
        ]
        for (x, i, D) in cases
            ws = SimWorkspace(mε, cfg, ring, length(x))
            ws.vfree .= 3.0
            UrbanRaceWaves._density_pass!(ws, mε, x, fill(3.0, length(x)), fin)
            # decimal positions put the offsets ~1e-13 off their nominal values
            @test ws.dens[i] ≈ D rtol = 1e-10 atol = 1e-15
        end
    end

    @testset "a uniform field around the loop has no edge at the line" begin
        # One runner every h metres on both laps, so two at every point: translation
        # invariance on the loop makes every runner's density the same, at the line as
        # anywhere. Each sees his twin on the other lap at K(0) = 1 and the lattice
        # twice, so D = 2 D₀ − 1/(wZ) to the trapezoid rule's 1e-5 (see test/enriched.jl).
        ring = flat_course("ring"; length_m = 1000.0, nlaps = 2)
        hh = 1 / 32                    # exact in binary; trapezoid error ~1e-5 of Z/h below
        lap1 = collect(0.0:hh:(1000.0 - hh))
        x = vec(permutedims(hcat(lap1, lap1 .+ 1000.0)))     # lap by lap at each point: sorted
        N = length(x)
        ws = SimWorkspace(mε, cfg, ring, N)
        ws.vfree .= 3.0
        UrbanRaceWaves._density_pass!(ws, mε, x, fill(3.0, N), 2000.0)
        @test maximum(ws.dens) - minimum(ws.dens) ≤ 1e-12 * maximum(ws.dens)
        @test ws.dens[1] ≈ 2 / (10hh) - 1 / (10 * kernel_mass(mε)) rtol = 1e-5
    end

    @testset "refusals: the published law, the hard-edged kernel, κ_loop on one lap" begin
        loop = silvestre_loop_course()
        @test_throws ArgumentError SimWorkspace(ModelSpec(Baseline()), cfg, loop, 2)
        @test_throws ArgumentError SimWorkspace(ModelSpec(Enriched()), cfg, loop, 2)
        @test SimWorkspace(mε, cfg, loop, 2) isa SimWorkspace
        @test_throws ArgumentError CrossingField(mε, silvestre_course(), CrossingSpec(kappa_loop = 0.7))
        @test_throws ArgumentError CrossingSpec(kappa_loop = 0.0)
        @test_throws ArgumentError CrossingSpec(kappa_loop = 1.1)
        tiny = flat_course("tiny"; length_m = 8.0, nlaps = 3)    # support 4.5 m ≥ half a lap
        @test_throws ArgumentError SimWorkspace(mε, cfg, tiny, 2)
    end

    @testset "the fingerprint omits κ_loop at 1, so old journals replay" begin
        fp(x) = (io = IOBuffer(); UrbanRaceWaves._fp(io, x); String(take!(io)))
        # verbatim, the crossings part of every final-model journal's fingerprint line
        @test fp(CrossingSpec(x_start = 500.0)) ==
              "CrossingSpec(spacing=2.0;rho_mild=0.375;dt_mild=5.0;rho_hard=1.2;dt_hard=2.0;" *
              "vbar=3.0;tau=0.8;x_start=500.0;)"
        @test occursin("kappa_loop=0.7;", fp(CrossingSpec(x_start = 500.0, kappa_loop = 0.7)))
    end

    @testset "the crossing field: a candidate counts both laps" begin
        ring = flat_course("ring"; length_m = 1000.0, nlaps = 2)
        f = CrossingField(mε, ring, CrossingSpec(x_start = 100.0))
        @test ncandidates(f) == 500 && f.centres[end] == 999.0
        # one runner over both laps in 0.8 m steps that never land on a centre
        x, t, hh = -0.37, 0.0, 0.4
        while x < 2000.0
            sweep_crossings!(f, x, x + 0.8, t, hh)
            x += 0.8
            t += hh
        end
        @test all(==(2), f.ncross)
        # the two crossings of the candidate at 501 m are a lap apart, 1000/2 s
        @test f.tlast[251] - f.tfirst[251] ≈ 500.0 atol = 1e-6
    end

    @testset "the start zone is lap 1's; κ_loop divides the ratios at the line" begin
        ring = flat_course("ring"; length_m = 1000.0, nlaps = 2)
        rec! = UrbanRaceWaves._record_crossing_loop!
        # A burst of first-lap crossings inside the zone (candidate at 51 m) is
        # departure queueing: it is left out of B_max, and bmax_zone reports it.
        # 100 crossings in 1 s at 3 m/s on 10 m: B = 100/(1.2·10·3·2) ≈ 1.39.
        f = CrossingField(mε, ring, CrossingSpec(x_start = 100.0))
        for q in 1:100
            rec!(f, 26, 0.01q, 3.0, 0)
        end
        @test f.peak_hard[26] > 1.0 && f.peak_hard_late[26] == 0.0
        @test bmax(f) == 0.0 && bmax_zone(f) == f.peak_hard[26]
        @test isempty(congested(f))
        # One second-lap crossing joins that window: the loop's congestion, tested.
        rec!(f, 26, 0.605, 3.0, 1)
        @test f.peak_hard_late[26] > 1.0 && bmax(f) == f.peak_hard_late[26]
        @test bmax_location(f) == 51.0 && congested(f) == [26]
        # κ_loop at the candidates within d of the line: the same crossings give a
        # ratio larger by 1/κ_loop there than at a candidate of the same width.
        g = CrossingField(mε, ring, CrossingSpec(kappa_loop = 0.7))
        @test g.anchor[1] == 0.7 && g.anchor[2] == 0.7 && g.anchor[3] == 1.0   # 1, 3 m in; 5 m out
        @test g.anchor[end] == 0.7 && g.anchor[end - 2] == 1.0                 # 999, 997 in; 995 out
        for q in 1:30
            rec!(g, 1, 0.05q, 3.0, 0)
            rec!(g, 251, 0.05q, 3.0, 0)
        end
        @test g.peak_hard[1] ≈ g.peak_hard[251] / 0.7 rtol = 1e-12
        @test g.peak_mild[1] ≈ g.peak_mild[251] / 0.7 rtol = 1e-12
    end

    @testset "a two-lap race runs, and a reused workspace gives a fresh one's race" begin
        m = ModelSpec(Enriched(); kernel_ramp = 0.5, delay_fade = 0.01, pace_from_line = true,
                      wave_start_median = true, memory_length = 859.0)
        loop = silvestre_loop_course()
        N = 600
        pop = draw_pacing!(Xoshiro(5), sample_population(Xoshiro(5), N), published_pacing())
        st = assign_start(Xoshiro(6), pop, WaveConfig(2, [0.5], [15.0]), loop;
                          start_speed = :median, paced = true)
        cf = SimConfig(endtime = 9_000.0, sample_every = 8.0)
        xs = CrossingSpec(x_start = 500.0, kappa_loop = 0.7)
        ws = SimWorkspace(m, cf, loop, N)
        f1 = CrossingField(m, loop, xs)
        r1 = simulate(m, cf, loop, pop, st; crossings = f1, workspace = ws)
        d1 = loop_diagnostics(ws)
        @test r1.n_unfinished == 0
        @test all(==(2N), f1.ncross)                     # everyone crosses every candidate twice
        @test 0.0 < d1.crosslap_share < 1.0 && 0 < d1.n_mixed < d1.n_eval
        # each mixed evaluation is tallied once per κ, in its runner's group
        @test all(c -> sum(d1.prop3[:, :, c]) == d1.n_mixed, eachindex(d1.kappas))
        f2 = CrossingField(m, loop, xs)
        r2 = simulate(m, cf, loop, pop, st; crossings = f2, workspace = ws)   # reused
        ws3 = SimWorkspace(m, cf, loop, N)
        f3 = CrossingField(m, loop, xs)
        r3 = simulate(m, cf, loop, pop, st; crossings = f3, workspace = ws3)  # fresh
        @test r2.net_time == r1.net_time == r3.net_time
        @test loop_diagnostics(ws) == loop_diagnostics(ws3) == d1
        @test f2.peak_hard == f1.peak_hard == f3.peak_hard
        # the same field on the 5 km loop run once is a different race
        one = silvestre_loop_course(; nlaps = 1)
        r4 = simulate(m, cf, one, pop, st)
        @test r4.n_unfinished == 0 && sum(r4.net_time) < 0.6 * sum(r1.net_time)
        # a workspace built for one course is refused on the other
        @test_throws ArgumentError simulate(m, cf, one, pop, st; workspace = ws)
    end
end
