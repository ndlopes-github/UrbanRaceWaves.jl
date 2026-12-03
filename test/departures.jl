@testset "g as clearance-to-start: the departures the race resolves" begin

    m = ModelSpec(Baseline())

    @testset "a wave departs only once its predecessor has cleared" begin
        # Two waves, a 60 s gap, and a field small enough that the clearance
        # time is easy to reason about. The second wave cannot leave before the
        # first has finished crossing, whatever the gap says.
        c = flat_course("mini"; length_m = 600.0)
        cfg = SimConfig(endtime = 2_000.0, sample_every = 4.0)
        pop = sample_population(Xoshiro(5), 300)
        wc = WaveConfig(2, [0.5], [60.0])
        st = assign_start(Xoshiro(6), pop, wc, c)

        @test !scheduled(st)
        @test st.gap == [60.0]
        @test all(isfinite, st.release_time[st.wave .== 1])
        @test all(isinf, st.release_time[st.wave .== 2])   # not yet known

        r = simulate(m, cfg, c, pop, st)
        @test length(r.wave_departure) == 2
        @test r.wave_departure[1] == 0.0
        clear1 = maximum(r.start_time[st.wave .== 1])
        @test r.wave_departure[2] ≈ clear1 + 60.0
        # No wave-2 runner crosses more than one step before their wave departs.
        # The slack is a Heun artefact, not a scheduling error: a step's
        # displacement uses the average of the endpoint speeds, so a runner
        # whose release falls inside the step gets a share of that step. It is
        # bounded by dt and vanishes with it.
        @test minimum(r.start_time[st.wave .== 2]) ≥ r.wave_departure[2] - cfg.dt
    end

    @testset "simulating twice from one assignment gives one answer" begin
        # The departures are resolved into the workspace, not written back into
        # the assignment, so the second run cannot inherit the first one's
        # schedule. `evaluate` runs the same StartAssignment twice -- once
        # density-free, once not -- so this is load-bearing, not hygiene.
        c = flat_course("mini"; length_m = 600.0)
        cfg = SimConfig(endtime = 2_000.0, sample_every = 4.0)
        pop = sample_population(Xoshiro(7), 300)
        st = assign_start(Xoshiro(8), pop, WaveConfig(2, [0.5], [45.0]), c)
        a = simulate(m, cfg, c, pop, st)
        b = simulate(m, cfg, c, pop, st)
        @test a.wave_departure == b.wave_departure
        @test a.start_time == b.start_time
        @test all(isinf, st.release_time[st.wave .== 2])   # untouched
    end

    @testset "a longer gap moves every later departure by exactly that much" begin
        # Clearance of wave r is unaffected by the gap that follows it, so the
        # schedule shifts rigidly. This is what makes the gap an organiser's
        # lever rather than a quantity with its own dynamics.
        c = flat_course("mini"; length_m = 600.0)
        cfg = SimConfig(endtime = 3_000.0, sample_every = 4.0)
        pop = sample_population(Xoshiro(9), 300)
        d = map((30.0, 90.0)) do g
            st = assign_start(Xoshiro(10), pop, WaveConfig(2, [0.5], [g]), c)
            simulate(m, cfg, c, pop, st).wave_departure
        end
        @test d[1][1] == d[2][1] == 0.0
        @test d[2][2] - d[1][2] ≈ 60.0 atol = 1e-6
    end

    @testset "a fully scheduled assignment is simulated as before" begin
        # The four-argument constructor says every release time is known, so the
        # integrator resolves nothing and reports no departures.
        c = flat_course("mini"; length_m = 600.0)
        cfg = SimConfig(endtime = 2_000.0, sample_every = 4.0)
        pop = sample_population(Xoshiro(11), 200)
        st = mixture_start(Xoshiro(12), pop, [90 10; 10 90], [0.0, 60.0],
                           [3.34, 2.92], c)
        @test scheduled(st)
        r = simulate(m, cfg, c, pop, st)
        @test isempty(r.wave_departure)
        @test UrbanRaceWaves._wave_departures(st, r) == [0.0, 60.0]
    end

    @testset "per-wave start speeds" begin
        c = flat_course("mini"; length_m = 600.0)
        pop = sample_population(Xoshiro(13), 120)
        wc = WaveConfig(3, [1/3, 2/3], [30.0, 30.0])
        st = assign_start(Xoshiro(14), pop, wc, c; start_speed = [3.34, 2.92, 2.50])
        for (w, s) in enumerate((3.34, 2.92, 2.50))
            @test all(==(s), st.max_start_speed[st.wave .== w])
        end
        scalar = assign_start(Xoshiro(14), pop, wc, c; start_speed = 2.5)
        @test all(==(2.5), scalar.max_start_speed)
        @test_throws ArgumentError assign_start(Xoshiro(14), pop, wc, c;
                                                start_speed = [3.0, 2.5])
        @test_throws ArgumentError assign_start(Xoshiro(14), pop, wc, c;
                                                start_speed = [3.0, 2.5, 0.0])
    end

    @testset "ACCEPTANCE: the published departure times are reproduced" begin
        # The strongest check available on the whole reading of `g`. The
        # original paper's Table 8 prints both the gap it configured and the
        # departure times that resulted. Feeding it the gaps, with the per-wave
        # start speeds from its own table headers, the simulator must produce
        # the departures -- and nothing here was fitted to them.
        cfg = SimConfig(endtime = 12_000.0, sample_every = 4.0)
        course = silvestre_course()
        pop = sample_population(Xoshiro(1), 10_000)
        wms = [3.34, 2.92, 2.50]
        for (gap, published) in ((1.0, [0.0, 117.0, 241.0]),
                                 (300.0, [0.0, 416.0, 839.0]))
            wc = WaveConfig(3, [1/3, 2/3], [gap, gap])
            st = assign_start(Xoshiro(2), pop, wc, course; start_speed = wms)
            d = simulate(m, cfg, course, pop, st).wave_departure
            @test d[1] == 0.0
            # Within 2 s on departures of up to 839 s: a quarter of a percent.
            @test d ≈ published atol = 2.0
        end
    end
end
