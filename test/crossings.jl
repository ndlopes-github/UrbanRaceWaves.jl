@testset "§5 congestion as a crossing count" begin

    m = ModelSpec(Baseline())
    flat10 = flat_course()                      # 10 km, 10 m wide throughout

    @testset "CrossingSpec validates its two levels" begin
        s = CrossingSpec()
        @test s.spacing == 2.0
        @test (s.rho_mild, s.dt_mild) == (0.375, 5.0)
        @test (s.rho_hard, s.dt_hard) == (1.2, 2.0)
        @test s.vbar == 3.0
        @test s.rho_mild < s.rho_hard           # discomfort below danger
        @test s.dt_hard < s.dt_mild             # the danger window is the shorter
        @test_throws ArgumentError CrossingSpec(spacing = 0.0)
        @test_throws ArgumentError CrossingSpec(rho_mild = 0.0)
        @test_throws ArgumentError CrossingSpec(rho_mild = 2.0, rho_hard = 1.0)
        @test_throws ArgumentError CrossingSpec(rho_mild = 1.0, rho_hard = 1.0)
        @test_throws ArgumentError CrossingSpec(dt_hard = 0.0)
        @test_throws ArgumentError CrossingSpec(vbar = 0.0)
        @test_throws ArgumentError CrossingSpec(tau = 1.5)
    end

    @testset "n_level is the paper's own arithmetic" begin
        # "At a representative pinch width w(x) = 4 m and vbar ~ 3 m/s: the hard
        # level gives n_hard ~ 29; the mild level gives n_mild ~ 23."
        narrow = Course("pinch", collect(range(0.0, 1_000.0; length = 11)),
                        zeros(11), fill(4.0, 11))
        @test crossing_threshold(narrow, 500.0, 1.2, 2.0, 3.0) == 29
        @test crossing_threshold(narrow, 500.0, 0.375, 5.0, 3.0) == 23
        # units: (runners/m^2)(m)(m/s)(s) is a count, so it scales linearly in
        # each factor and is at least one however small they are
        @test crossing_threshold(flat10, 500.0, 1.2, 2.0, 3.0) ==
              ceil(Int, 1.2 * 10.0 * 3.0 * 2.0)
        @test crossing_threshold(narrow, 500.0, 1e-9, 1e-9, 1e-9) == 1
    end

    @testset "the candidate grid refuses to be coarser than d/2" begin
        # The spacing rule is a correctness argument, not a cost one: no pinch
        # point of the model's own characteristic scale may fall entirely between
        # two candidates.
        @test CrossingField(m, flat10, CrossingSpec(spacing = m.vital_length / 2)) isa CrossingField
        @test_throws ArgumentError CrossingField(m, flat10,
                                        CrossingSpec(spacing = m.vital_length / 2 + 0.5))
        f = CrossingField(m, flat10, CrossingSpec())
        @test ncandidates(f) == 5000                 # 10 km at 2 m
        @test f.centres[1] ≈ 1.0
        @test all(≈(10.0), f.widths)
    end

    @testset "the window counts what it should, and B is the ratio to threshold" begin
        # A hand-built field, so the count is checkable by hand. Width 10 m,
        # vbar 3 m/s, dt_hard 2 s -> n_hard = ceil(1.2*10*3*2) = 72 crossings,
        # but B is computed against the REALISED speed, so feeding crossings at
        # exactly vbar reproduces the nominal threshold.
        f = CrossingField(m, flat10, CrossingSpec())
        k = 100
        # 72 crossings inside one 2 s window, all at 3 m/s: B should be 1.
        for i in 1:72
            record_crossing!(f, k, 10.0 + 0.02 * i, 3.0)
        end
        @test f.peak_hard[k] ≈ 1.0 rtol = 0.02
        @test congested(f; level = :hard) == [k]
        @test bmax(f) ≈ f.peak_hard[k]
        # Spread the same crossings over 20 s and the window holds a tenth.
        g = CrossingField(m, flat10, CrossingSpec())
        for i in 1:72
            record_crossing!(g, k, 10.0 + 0.28 * i, 3.0)
        end
        @test g.peak_hard[k] < 0.2
        @test isempty(congested(g; level = :hard))
    end

    @testset "the start zone: B_max beyond x_start, R_safety everywhere" begin
        @test CrossingSpec().x_start == 0.0
        @test_throws ArgumentError CrossingSpec(x_start = -1.0)
        @test_throws ArgumentError CrossingSpec(x_start = Inf)
        # one window at the threshold inside the zone, a weaker one beyond it, and a
        # mild excess inside the zone only
        function field(x0)
            f = CrossingField(m, flat10, CrossingSpec(x_start = x0))
            kin, kout = 100, 400                           # at 199 m and 799 m
            for i in 1:72
                record_crossing!(f, kin, 10.0 + 0.02 * i, 3.0)
            end
            for i in 1:36
                record_crossing!(f, kout, 50.0 + 0.04 * i, 3.0)
            end
            return f, kin, kout
        end
        f0, kin, kout = field(0.0)
        f5, _, _ = field(500.0)
        @test (f0.centres[kin], f0.centres[kout]) == (199.0, 799.0)
        # x_start = 0 leaves the old bmax exactly: the maximum over every candidate
        @test bmax(f0) === maximum(f0.peak_hard)
        @test bmax_location(f0) == 199.0
        @test bmax_zone(f0) == 0.0                          # no zone, nothing left out
        # x_start = 500: the window at 199 m is not tested, the one at 799 m is
        @test bmax(f5) === f5.peak_hard[kout]
        @test bmax_location(f5) == 799.0
        @test bmax_zone(f5) === f5.peak_hard[kin]
        @test bmax_zone(f5) > bmax(f5)                      # the zone changed B_max here
        @test congested(f0; level = :hard) == [kin]
        @test isempty(congested(f5; level = :hard))         # neither level is tested inside
        @test isempty(filter(k -> f5.centres[k] < 500, congested(f5; level = :mild)))
        @test !isempty(congested(f0; level = :mild))
        # the mild level is not restricted: R_safety counts the start zone
        @test safety_excess(f5) === safety_excess(f0) > 0
        # nothing to locate when nothing crossed
        e = CrossingField(m, flat10, CrossingSpec(x_start = 500.0))
        @test bmax(e) == 0.0 && isnan(bmax_location(e)) && bmax_zone(e) == 0.0
        # a zone longer than the course leaves no candidate to test
        z = CrossingField(m, flat10, CrossingSpec(x_start = 20_000.0))
        @test bmax(z) == 0.0
        # the fingerprint omits x_start at 0, so every earlier journal replays, and
        # prints any other value
        fp(x) = (io = IOBuffer(); UrbanRaceWaves._fp(io, x); String(take!(io)))
        @test !occursin("x_start", fp(CrossingSpec()))
        @test occursin("x_start=500.0;", fp(CrossingSpec(x_start = 500.0)))
    end

    @testset "B is a density, not a flux: speed divides out" begin
        # THE correction. A fixed reference speed would make a faster pack read
        # as denser merely for being faster -- measured, that inverted the
        # paper's premise that K = 1 is the worst case. Inverting the
        # relation per window, the same spatial density at twice the speed
        # delivers twice the crossings in the window and must give the SAME B.
        f = CrossingField(m, flat10, CrossingSpec())
        for i in 1:36                                  # 36 crossings at 3 m/s
            record_crossing!(f, 100, 10.0 + 0.05 * i, 3.0)
        end
        g = CrossingField(m, flat10, CrossingSpec())
        for i in 1:72                                  # twice as many at 6 m/s
            record_crossing!(g, 100, 10.0 + 0.025 * i, 6.0)
        end
        @test g.peak_hard[100] ≈ f.peak_hard[100] rtol = 0.05
    end

    @testset "a burst fed backwards gives the same peak" begin
        # Runners are processed in index order, so several crossing one candidate
        # inside one step can arrive out of time order. The window trims against
        # the largest time seen, not the newest, so a burst shorter than the window
        # is counted whole in either order. (Out-of-order arrival is NOT exact in
        # general under the default recorder: see the next testset.)
        f = CrossingField(m, flat10, CrossingSpec())
        g = CrossingField(m, flat10, CrossingSpec())
        ts = [10.0 + 0.02 * i for i in 1:72]
        for t in ts;              record_crossing!(f, 7, t, 3.0); end
        for t in reverse(ts);     record_crossing!(g, 7, t, 3.0); end
        @test f.peak_hard[7] ≈ g.peak_hard[7] rtol = 1e-9
    end

    @testset "time_ordered: the recorder returns the sliding-window maximum" begin
        # The definition, by brute force: at a candidate, the largest ratio over the
        # windows (t_j − Δt, t_j] that end at a crossing. Summed in time order, as
        # the recorder sums, so the comparison can be exact. For the same reason `w`
        # is always the candidate's own width, `f.widths[k]`: the flat course's is
        # 10 m from a spline, which returns 10.000000000000002 at 3 % of the
        # candidates, and the literal 10.0 then differs in the last digit.
        function brute(ts, vs, dt, rho, w, vbar, harmonic; laps = nothing)
            p = sortperm(ts; alg = MergeSort)
            t = ts[p]; v = vs[p]
            l = laps === nothing ? nothing : laps[p]
            best = 0.0; bestlate = 0.0
            for j in eachindex(t)
                s = 0.0; n = 0; late = false
                for i in eachindex(t)
                    t[j] - dt < t[i] ≤ t[j] || continue
                    s += harmonic ? 1.0 / v[i] : v[i]
                    n += 1
                    l === nothing || (late |= l[i] ≥ 1)
                end
                b = harmonic ? s / (rho * w * dt) :
                    (vm = s / n; vm > 0 || (vm = vbar); n / (rho * w * vm * dt))
                best = max(best, b)
                late && (bestlate = max(bestlate, b))
            end
            return best, bestlate
        end

        @testset "the smallest stream the default recorder gets wrong" begin
            # One early crossing, then two of one step, the later one recorded
            # first. The window that ends at 2.05 s holds the first and the third
            # crossing; the default recorder dropped the first when 2.35 s arrived.
            stream = ((0.1, 1.0), (2.35, 4.0), (2.05, 4.0))
            for harmonic in (false, true)
                d = CrossingField(m, flat10, CrossingSpec(harmonic_speed = harmonic))
                o = CrossingField(m, flat10, CrossingSpec(harmonic_speed = harmonic,
                                                          time_ordered = true))
                for (t, v) in stream
                    record_crossing!(d, 350, t, v)
                    record_crossing!(o, 350, t, v)
                end
                @test o.peak_hard[350] == 0.0            # nothing evaluated before the flush
                flush_crossings!(o)
                ts = [s[1] for s in stream]; vs = [s[2] for s in stream]
                exact = brute(ts, vs, 2.0, 1.2, o.widths[350], 3.0, harmonic)[1]
                @test o.peak_hard[350] == exact
                harmonic && @test d.peak_hard[350] < exact
                harmonic && @test exact ≈ 1.25 / (1.2 * o.widths[350] * 2.0)
                @test isempty(o.touched) && all(isinf, o.tnew)
                # the totals do not depend on the recorder
                @test (o.ncross[350], o.vsum[350], o.tfirst[350], o.tlast[350]) ==
                      (d.ncross[350], d.vsum[350], d.tfirst[350], d.tlast[350])
            end
        end

        @testset "random streams, a step at a time, against brute force" begin
            rng = Xoshiro(20261204)
            hh = 0.4
            for harmonic in (false, true), trial in 1:20
                d = CrossingField(m, flat10, CrossingSpec(harmonic_speed = harmonic))
                o = CrossingField(m, flat10, CrossingSpec(harmonic_speed = harmonic,
                                                          time_ordered = true))
                s = CrossingField(m, flat10, CrossingSpec(harmonic_speed = harmonic))
                ts = Float64[]; vs = Float64[]
                for n in 0:59
                    # up to 14 crossings in the step, in the order of the runners
                    tstep = [n * hh + hh * rand(rng) for _ in 1:rand(rng, 0:14)]
                    vstep = [1.0 + 4.0 * rand(rng) for _ in tstep]
                    for (t, v) in zip(tstep, vstep)
                        record_crossing!(d, 9, t, v)
                        record_crossing!(o, 9, t, v)
                    end
                    flush_crossings!(o)
                    flush_crossings!(d)                  # a no-op under the default
                    p = sortperm(tstep)                  # the same step, in time order
                    for i in p
                        record_crossing!(s, 9, tstep[i], vstep[i])
                    end
                    append!(ts, tstep); append!(vs, vstep)
                end
                hard = brute(ts, vs, 2.0, 1.2, o.widths[9], 3.0, harmonic)[1]
                mild = brute(ts, vs, 5.0, 0.375, o.widths[9], 3.0, harmonic)[1]
                @test o.peak_hard[9] == hard
                @test o.peak_mild[9] == mild
                # fed in time order, the default recorder is exact too
                @test s.peak_hard[9] == hard
                @test s.peak_mild[9] == mild
                # fed in the runners' order it is a lower bound (harmonic ratio)
                if harmonic
                    @test d.peak_hard[9] ≤ hard
                    @test d.peak_mild[9] ≤ mild
                end
                # what is kept is at most two windows deep
                @test all(>(ts[end] - 2 * 5.0 - hh), o.tmild[9])
                @test length(o.thard[9]) ≤ length(o.tmild[9])
            end
        end

        @testset "equal times, within a step and across two" begin
            # 0.4 s ends one step and starts the next; three crossings share it.
            o = CrossingField(m, flat10, CrossingSpec(harmonic_speed = true, time_ordered = true))
            for (t, v) in ((0.1, 2.0), (0.4, 3.0), (0.4, 1.5))
                record_crossing!(o, 3, t, v)
            end
            flush_crossings!(o)
            for (t, v) in ((0.4, 2.5), (0.7, 4.0), (0.7, 4.0))
                record_crossing!(o, 3, t, v)
            end
            flush_crossings!(o)
            ts = [0.1, 0.4, 0.4, 0.4, 0.7, 0.7]; vs = [2.0, 3.0, 1.5, 2.5, 4.0, 4.0]
            @test o.peak_hard[3] == brute(ts, vs, 2.0, 1.2, o.widths[3], 3.0, true)[1]
            @test o.peak_mild[3] == brute(ts, vs, 5.0, 0.375, o.widths[3], 3.0, true)[1]
        end

        @testset "runners swept through a stretch, as the integrator sweeps them" begin
            # 150 runners at changing speeds; each step sweeps them in index order,
            # then flushes. The crossing times are recomputed here from the same
            # interpolation, candidate by candidate.
            rng = Xoshiro(5)
            hh = 0.4
            xs = CrossingSpec(harmonic_speed = true, time_ordered = true)
            o = CrossingField(m, flat10, xs)
            d = CrossingField(m, flat10, CrossingSpec(harmonic_speed = true))
            x = -30.0 .* rand(rng, 150)
            rec = Dict{Int,Tuple{Vector{Float64},Vector{Float64}}}()
            for n in 0:149
                for i in eachindex(x)
                    x1 = x[i] + hh * (0.5 + 4.5 * rand(rng))
                    sweep_crossings!(o, x[i], x1, n * hh, hh)
                    sweep_crossings!(d, x[i], x1, n * hh, hh)
                    dx = x1 - x[i]
                    for k in max(1, ceil(Int, x[i] / 2.0 + 0.5)):floor(Int, x1 / 2.0 + 0.5)
                        tv = get!(rec, k, (Float64[], Float64[]))
                        push!(tv[1], n * hh + hh * (o.centres[k] - x[i]) / dx)
                        push!(tv[2], dx / hh)
                    end
                    x[i] = x1
                end
                flush_crossings!(o)
            end
            @test length(rec) > 50
            lower = 0
            for (k, (ts, vs)) in rec
                @test o.ncross[k] == length(ts)
                @test o.peak_hard[k] == brute(ts, vs, 2.0, 1.2, o.widths[k], 3.0, true)[1]
                @test o.peak_mild[k] == brute(ts, vs, 5.0, 0.375, o.widths[k], 3.0, true)[1]
                @test d.peak_hard[k] ≤ o.peak_hard[k] && d.peak_mild[k] ≤ o.peak_mild[k]
                lower += d.peak_hard[k] < o.peak_hard[k]
            end
            @test lower > 0                    # the default recorder does miss windows
            @test bmax(d) ≤ bmax(o) && safety_excess(d) ≤ safety_excess(o)
        end

        @testset "a course of several laps: later-lap windows and κ_loop" begin
            mε = ModelSpec(Enriched(); kernel_ramp = 0.5)
            ring = flat_course("ring"; length_m = 1000.0, nlaps = 2)
            rec! = UrbanRaceWaves._record_crossing_loop!
            rng = Xoshiro(8)
            xs = CrossingSpec(x_start = 100.0, kappa_loop = 0.7, harmonic_speed = true,
                              time_ordered = true)
            o = CrossingField(mε, ring, xs)
            for k in (1, 26, 300)              # in the closure zone, in the start zone, beyond
                ts = Float64[]; vs = Float64[]; ls = Int[]
                for n in 0:79
                    for _ in 1:rand(rng, 0:9)
                        t = n * 0.4 + 0.4 * rand(rng); v = 1.0 + 4.0 * rand(rng)
                        lap = n < 40 ? 0 : rand(rng, 0:1)
                        rec!(o, k, t, v, lap)
                        push!(ts, t); push!(vs, v); push!(ls, lap)
                    end
                    flush_crossings!(o)
                end
                a = o.anchor[k]
                @test a == (k == 1 ? 0.7 : 1.0)
                hard, hardlate = brute(ts, vs, 2.0, a * 1.2, o.widths[k], 3.0, true; laps = ls)
                mild, mildlate = brute(ts, vs, 5.0, a * 0.375, o.widths[k], 3.0, true; laps = ls)
                @test o.peak_hard[k] == hard && o.peak_hard_late[k] == hardlate
                @test o.peak_mild[k] == mild && o.peak_mild_late[k] == mildlate
                @test hardlate > 0 && hardlate ≤ hard
            end
        end

        @testset "in a race: the same race, peaks at least the default's" begin
            law = ModelSpec(Enriched(); kernel_ramp = 0.5, delay_fade = 0.01,
                            pace_from_line = true, wave_start_median = true,
                            memory_length = 0.0, kernel_reach = 5.5, kernel_taper = 2.5)
            course = silvestre_course()
            cfg = SimConfig(endtime = 9_000.0, sample_every = 8.0)
            pop = sample_population(Xoshiro(3), 1500)
            st  = assign_start(Xoshiro(3), pop, WaveConfig(1), course)
            d = CrossingField(law, course, CrossingSpec(x_start = 500.0, harmonic_speed = true))
            o = CrossingField(law, course, CrossingSpec(x_start = 500.0, harmonic_speed = true,
                                                        time_ordered = true))
            rd = simulate(law, cfg, course, pop, st; crossings = d)
            ro = simulate(law, cfg, course, pop, st; crossings = o)
            @test isequal(ro.finish_time, rd.finish_time)   # the recorder only watches
            @test o.ncross == d.ncross && o.vsum == d.vsum
            @test isempty(o.touched) && all(isinf, o.tnew)  # flushed at every step
            @test all(o.peak_hard .≥ d.peak_hard) && all(o.peak_mild .≥ d.peak_mild)
            @test any(o.peak_hard .> d.peak_hard)
            @test bmax(o) ≥ bmax(d) && safety_excess(o) ≥ safety_excess(d)
        end

        @testset "the fingerprint omits it at false, so old journals replay" begin
            fp(x) = (io = IOBuffer(); UrbanRaceWaves._fp(io, x); String(take!(io)))
            @test fp(CrossingSpec(x_start = 500.0, harmonic_speed = true)) ==
                  "CrossingSpec(spacing=2.0;rho_mild=0.375;dt_mild=5.0;rho_hard=1.2;dt_hard=2.0;" *
                  "vbar=3.0;tau=0.8;x_start=500.0;harmonic_speed=true;)"
            @test occursin("time_ordered=true;", fp(CrossingSpec(time_ordered = true)))
            @test !CrossingSpec().time_ordered
        end
    end

    @testset "sweep_crossings! finds every candidate in the step" begin
        f = CrossingField(m, flat10, CrossingSpec())
        # a step from 100 m to 111 m covers candidates at 101,103,...,111
        sweep_crossings!(f, 100.0, 111.0, 50.0, 1.0)
        hit = [k for k in eachindex(f.ncross) if f.ncross[k] > 0]
        @test f.centres[hit] ≈ [101.0, 103.0, 105.0, 107.0, 109.0, 111.0]
        # the crossing time is interpolated inside the step, not the step start
        @test f.tfirst[hit[1]] > 50.0 && f.tfirst[hit[end]] ≤ 51.0
        @test issorted([f.tfirst[k] for k in hit])
        # a backward or stationary step records nothing
        g = CrossingField(m, flat10, CrossingSpec())
        sweep_crossings!(g, 100.0, 100.0, 0.0, 1.0)
        sweep_crossings!(g, 100.0, 99.0, 0.0, 1.0)
        @test all(iszero, g.ncross)
    end

    @testset "R_safety sums the excess over the mild level" begin
        f = CrossingField(m, flat10, CrossingSpec())
        @test safety_excess(f) == 0.0                 # an empty course owes nothing
        # n_mild here is ceil(0.375*10*3*5) = 57 in a 5 s window
        for i in 1:114                                # twice the threshold
            record_crossing!(f, 42, 10.0 + 0.04 * i, 3.0)
        end
        @test f.peak_mild[42] > 1.0
        @test safety_excess(f) ≈ f.peak_mild[42] - 1.0 rtol = 1e-9
        # it is a SUM: a second congested candidate adds to it
        for i in 1:114
            record_crossing!(f, 43, 10.0 + 0.04 * i, 3.0)
        end
        @test safety_excess(f) ≈ (f.peak_mild[42] - 1) + (f.peak_mild[43] - 1) rtol = 1e-9
    end

    @testset "ACCEPTANCE: design 2's documented pinch point is recovered" begin
        # The one external check available. The original paper introduces design 2
        # specifically to force a bottleneck and documents it at about 4000 m.
        # Nothing here is told where it is.
        #
        # At the PUBLISHED field size. The pinch point is a capacity effect and
        # only dominates once there are enough runners to bind it: at N = 3000
        # the worst candidate is at 2233 m, at N = 10^4 it is at 3881 m. A
        # cheaper version of this test would pass while measuring the wrong
        # thing, so it is run at 10^4 and costs about 30 s.
        course = published_course("variable")
        cfg = SimConfig(endtime = 12_000.0, sample_every = 8.0)
        pop = sample_population(Xoshiro(1), 10_000)
        st  = assign_start(Xoshiro(1), pop, WaveConfig(1), course)
        f   = CrossingField(m, course, CrossingSpec())
        simulate(m, cfg, course, pop, st; crossings = f)
        worst = f.centres[argmax(f.peak_hard)]
        @test 3_500 ≤ worst ≤ 4_500
        @test bmax(f) > 1                             # it is genuinely congested
        @test mean_density(f) > 0
        @test !isempty(bottleneck_positions(f))
    end
end
