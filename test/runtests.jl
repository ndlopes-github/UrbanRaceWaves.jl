using UrbanRaceWaves
using Test
using Random
using Statistics
using Aqua
using CSV
using DataFrames

@testset "UrbanRaceWaves" begin

@testset "package quality (Aqua)" begin
    # This Project.toml serves double duty: package manifest AND DrWatson
    # experiment environment. DrWatson is declared for the scripts but is not
    # `using`ed by the module itself, so it reads as stale. It is ignored by
    # name rather than switching the check off, which keeps it live for
    # genuinely stale deps added later. CSV and DataFrames left this list when
    # src/calibration.jl landed; CairoMakie left it when src/visualize.jl did.
    Aqua.test_all(UrbanRaceWaves; ambiguities = false,
                  stale_deps = (ignore = [:DrWatson],))
end

@testset "Course" begin
    c = flat_course()
    @test racedistance(c) ≈ 10_000.0
    @test width(c, 0.0) ≈ 10.0
    @test width(c, 9_999.0) ≈ 10.0
    @test elevation(c, 5_000.0) ≈ 0.0 atol = 1e-9
    @test slope(c, 5_000.0) ≈ 0.0 atol = 1e-9
    # vital area on a constant-width course is exactly w * d
    @test vital_area(c, 100.0, 4.0) ≈ 40.0

    # a genuinely sloped course: slope is the derivative of elevation
    x = collect(range(0.0, 1_000.0; length = 11))
    c2 = Course("ramp", x, 0.05 .* x, fill(8.0, length(x)))
    @test slope(c2, 500.0) ≈ 0.05 rtol = 1e-6
    @test elevation(c2, 500.0) ≈ 25.0 rtol = 1e-6

    # constant extrapolation past the finish keeps lookups finite
    @test isfinite(width(c2, 1_200.0))
    @test isfinite(elevation(c2, 1_200.0))

    @testset "validation" begin
        @test_throws ArgumentError Course("bad", [0.0, 1.0], [0.0, 1.0], [1.0, 1.0])
        @test_throws ArgumentError Course("bad", x, 0 .* x, fill(-1.0, length(x)))
        @test_throws ArgumentError Course("bad", reverse(x), 0 .* x, fill(1.0, length(x)))
        @test_throws ArgumentError vital_area(c, 0.0, 0.0)
    end

    @testset "lap wrapping" begin
        loop = flat_course("loop"; length_m = 5_000.0, nlaps = 2)
        @test racedistance(loop) ≈ 10_000.0
        @test wrap(loop, 7_500.0) ≈ 2_500.0
        @test laps(loop, 7_500.0) == 1
        @test laps(loop, 2_500.0) == 0
        # runners still behind the line are not wrapped to the end of the lap
        @test wrap(loop, -3.0) ≈ -3.0
        @test laps(loop, -3.0) == 0
        # geometry repeats lap to lap
        @test width(loop, 1_000.0) ≈ width(loop, 6_000.0)
        # crossing the start/finish zone mid-race DOES wrap
        @test wrap(loop, 5_000.0) ≈ 0.0
        @test laps(loop, 5_000.0) == 1
    end

    @testset "the finish line does not wrap to the start" begin
        # mod(L, L) == 0, so a naive wrap reads start-line geometry at the
        # finish. On a course that is wide at the start and narrow at the end
        # that is a large error, and it lands exactly where finishers are
        # densest. The integrator steps onto and past racedistance by design.
        narrowing = Course("narrowing", collect(range(0.0, 10_000.0; length = 11)),
                           zeros(11), [16.0, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6])
        @test width(narrowing, 10_000.0) ≈ 6.0 atol = 1e-6      # not 16.0
        @test width(narrowing, 10_010.0) ≈ 6.0 atol = 1e-6      # past the finish
        @test wrap(narrowing, 10_000.0) ≈ 10_000.0
        @test laps(narrowing, 10_000.0) == 0                    # not lap 1

        # and the same on a genuine loop: the finish is the end of the last lap
        loop2 = Course("loop2", collect(range(0.0, 5_000.0; length = 11)),
                       zeros(11), [16.0, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6]; nlaps = 2)
        @test racedistance(loop2) ≈ 10_000.0
        @test wrap(loop2, 10_000.0) ≈ 5_000.0                   # not 0.0
        @test width(loop2, 10_000.0) ≈ 6.0 atol = 1e-6
        @test laps(loop2, 10_000.0) == 1                        # not 2
        # but mid-race the start/finish zone still wraps normally
        @test wrap(loop2, 5_000.0) ≈ 0.0
        @test width(loop2, 5_000.0) ≈ 16.0 atol = 1e-6
    end
end

@testset "ModelSpec / SimConfig" begin
    @test ModelSpec(Baseline()) isa ModelSpec{Baseline}
    @test ModelSpec(Enriched()) isa ModelSpec{Enriched}

    @testset "congestion weight, enriched" begin
        m = ModelSpec(Enriched())
        @test congestion_weight(m, 0.0) == 0.0
        @test congestion_weight(m, -1.0) == 0.0
        # monotone non-decreasing and bounded by the cap
        Ds = range(0, 20; length = 500)
        ws = congestion_weight.(Ref(m), Ds)
        @test issorted(ws)
        @test all(0 .≤ ws .≤ m.congestion_cap + 1e-12)
        # uncapped variant approaches 1
        mu = ModelSpec(Enriched(); congestion_cap = 1.0)
        @test congestion_weight(mu, 1e6) > 0.999
    end

    @testset "congestion weight, baseline matches published eq. 6" begin
        m = ModelSpec(Baseline())
        # Published eq. (6), transcribed directly, as the reference:
        published(D) = D < 0.375 ? 0.0 : D > 0.625 ? 0.8 : (D - 0.125) / 0.625

        @test congestion_weight(m, 0.2)    == 0.0       # below the knee
        @test congestion_weight(m, 0.3749) == 0.0
        @test congestion_weight(m, 0.625)  ≈ 0.8        # at the upper knee
        @test congestion_weight(m, 1.0)    ≈ 0.8        # capped above
        @test congestion_weight(m, 0.5)    ≈ 0.6        # on the ramp

        # The published rule JUMPS from 0 to 0.4 at D = 0.375: the ramp applies
        # on the closed interval, so the lower knee carries 0.4, not 0. This is
        # the discontinuity the enriched model exists to remove, and Baseline
        # must reproduce it.
        @test congestion_weight(m, 0.375) ≈ 0.4
        @test congestion_weight(m, 0.375) == published(0.375)

        # and it is reachable: D is an integer count over the vital area, which
        # is exactly 40 m² on the flat 10 m course, so 15 runners give exactly
        # 0.375. Not an edge case — a routinely visited state.
        @test 15 / vital_area(flat_course(), 100.0, 4.0) === 0.375
        @test congestion_weight(m, 15 / 40.0) ≈ 0.4

        # agreement with the published formula across the whole range
        for D in range(0, 1.2; length = 1201)
            @test congestion_weight(m, D) ≈ published(D) atol = 1e-12
        end

        Ds = range(0, 2; length = 500)
        @test issorted(congestion_weight.(Ref(m), Ds))
    end

    @testset "β calibration agrees with the paper's Table 2" begin
        # The follow-up paper's Table 2 sets β = 1/0.4375 so that the smooth
        # weight equals the published ramp at D = 0.4375, where both give 50 %
        # weight to the delaying runner. That holds for the paper's UNCAPPED
        # form, 1 - F(D) = βD/(1+βD), which is the default here.
        published(D) = D < 0.375 ? 0.0 : D > 0.625 ? 0.8 : (D - 0.125) / 0.625
        m = ModelSpec(Enriched())
        @test m.congestion_cap == 1.0
        @test m.congestion_beta ≈ 1 / 0.4375
        @test published(0.4375) ≈ 0.5
        @test congestion_weight(m, 0.4375) ≈ 0.5 atol = 1e-12   # exact agreement

        # Capping at 0.8 without refitting β breaks exactly that agreement —
        # this is the combination that produced a spurious review finding, and
        # the assertion below is what would have caught it.
        mc = ModelSpec(Enriched(); congestion_cap = 0.8)
        @test congestion_weight(mc, 0.4375) ≈ 0.4 atol = 1e-12
        @test !isapprox(congestion_weight(mc, 0.4375), published(0.4375); atol = 1e-6)

        # With the cap, β must be refitted to recover the agreement.
        mr = ModelSpec(Enriched(); congestion_cap = 0.8,
                       congestion_beta = (0.5 / (0.8 - 0.5)) / 0.4375)
        @test congestion_weight(mr, 0.4375) ≈ 0.5 atol = 1e-12
        @test mr.congestion_beta ≈ 3.8095 rtol = 1e-4
    end

    @testset "kernel" begin
        m = ModelSpec(Enriched())
        @test kernel(m, 0.0) ≈ 1.0
        @test kernel(m, -0.1) == 0.0            # only runners ahead count
        @test kernel(m, m.vital_length + 1) == 0.0
        @test kernel(m, 4.0) ≈ exp(-4 / 1.3) rtol = 1e-12
        @test kernel(m, 1.0) > kernel(m, 2.0)   # decreasing
    end

    @testset "momentum is calibrated as a length, not a step" begin
        m = ModelSpec(Enriched())
        # λ solves exp(-1000/λ) = 0.36, the measured per-kilometre correlation
        @test m.memory_length ≈ 1000 / log(1 / 0.36) rtol = 1e-3

        # memory TIME is per runner: a faster runner covers λ sooner
        @test memory_time(m, 3.0) ≈ 979.0 / 3.0
        @test memory_time(m, 5.0) < memory_time(m, 3.0)
        @test_throws ArgumentError memory_time(m, 0.0)

        # matches the value revision 2 of the paper states for v̄=3, δt=0.4
        @test momentum_persistence(m, 3.0, 0.4) ≈ 0.9988 atol = 1e-4
        @test_throws ArgumentError momentum_persistence(m, 3.0, -0.1)

        # consistency: ψ → 1 as δt → 0, so the recursion has a continuum limit
        @test momentum_persistence(m, 3.0, 0.0) ≈ 1.0
        @test issorted([momentum_persistence(m, 3.0, dt) for dt in (0.4, 0.1, 0.01, 0.0)])

        # THE point of storing a length: the physical memory must not depend on
        # the integrator step. Half-life in metres is invariant across δt.
        halflife(dt) = (log(0.5) / log(momentum_persistence(m, 3.0, dt))) * dt * 3.0
        @test halflife(0.1) ≈ halflife(0.4) rtol = 1e-9
        @test halflife(0.01) ≈ halflife(0.4) rtol = 1e-9
        @test halflife(0.4) ≈ 979.0 * log(2) rtol = 1e-6

        # and it is nowhere near the 1.17 m that ψ = 0.36 at δt = 0.4 implied
        @test halflife(0.4) > 600
    end

    @testset "numerics are separate from physics" begin
        # No SimConfig field may appear in ModelSpec: that separation is what
        # keeps the time step from acting as a modelling parameter.
        @test isempty(intersect(fieldnames(ModelSpec), fieldnames(SimConfig)))
        cfg = SimConfig(; endtime = 100.0, sample_every = 1.0)
        @test nsamples(cfg) == 101
    end
end

@testset "WaveConfig" begin
    wc = WaveConfig(3, [0.3, 0.7], [180.0, 120.0])
    @test nwaves(wc) == 3
    @test sum(wave_fractions(wc)) ≈ 1.0
    @test wave_fractions(wc) ≈ [0.3, 0.4, 0.3]
    @test departure_times(wc) ≈ [0.0, 180.0, 300.0]

    single = WaveConfig(1)
    @test nwaves(single) == 1
    @test wave_fractions(single) ≈ [1.0]
    @test departure_times(single) ≈ [0.0]

    @testset "sizes partition the field exactly" begin
        for K in 1:5, N in (1, 7, 999, 10_000)
            q = collect(range(0, 1; length = K + 1))[2:end-1]
            w = WaveConfig(K, q, fill(60.0, K - 1))
            s = wave_sizes(w, N)
            @test sum(s) == N
            @test all(≥(0), s)
            @test length(s) == K
        end
    end

    @testset "stick-breaking round trip" begin
        for wc in (WaveConfig(1), WaveConfig(2, [0.5], [60.0]),
                   WaveConfig(4, [0.2, 0.55, 0.8], [60.0, 90.0, 120.0]))
            Δ = wave_fractions(wc)
            @test from_fractions(Δ, wc.g).q ≈ wc.q
            @test nwaves(from_fractions(Δ, wc.g)) == nwaves(wc)
        end
        # unnormalised weights are renormalised, as the SA move relies on
        @test from_fractions([2.0, 2.0], [60.0]).q ≈ [0.5]
    end

    @testset "validation" begin
        @test_throws ArgumentError WaveConfig(0, Float64[], Float64[])
        @test_throws ArgumentError WaveConfig(3, [0.5], [60.0, 60.0])   # wrong |q|
        @test_throws ArgumentError WaveConfig(3, [0.7, 0.3], [60.0, 60.0])  # unordered
        @test_throws ArgumentError WaveConfig(2, [1.5], [60.0])         # outside (0,1)
        @test_throws ArgumentError WaveConfig(2, [0.5], [-1.0])         # negative gap
        @test_throws ArgumentError from_fractions([0.5, -0.5], [60.0])  # negative weight
    end
end

@testset "Population" begin
    @test length(FINISH_TIME_COUNTS) == 71
    @test sum(FINISH_TIME_COUNTS) == 10_000   # the published field size
    @test all(>(0), FINISH_TIME_COUNTS)       # needed for a strictly increasing CDF

    @testset "quantile function is monotone and spans the data" begin
        for edge in (:left, :mid, :right)
            Q = finish_time_quantile(; bin_edge = edge)
            ts = Q.(range(0, 1; length = 2001))
            @test issorted(ts)
            @test all(isfinite, ts)
            @test minimum(ts) ≥ 30.0
            @test maximum(ts) ≤ 101.0
        end
        @test_throws ArgumentError finish_time_quantile(; bin_edge = :nonsense)
    end

    @testset "reproduces the published q = 0.4 example" begin
        # "if q = 0.4, the corresponding finishing time is about 55 minutes,
        #  and the speed v = 10000/(55*60) ≈ 3.03 m/s"  (published §2.3)
        Q = finish_time_quantile(; bin_edge = :left)
        @test Q(0.4) ≈ 55.0 atol = 1.0
        @test 10_000 / (Q(0.4) * 60) ≈ 3.03 atol = 0.05
        # the conventions are ordered and a minute apart
        @test finish_time_quantile(; bin_edge = :mid)(0.4) >
              finish_time_quantile(; bin_edge = :left)(0.4)
        @test finish_time_quantile(; bin_edge = :right)(0.4) ≈
              finish_time_quantile(; bin_edge = :left)(0.4) + 1.0 atol = 1e-6
        # no convention invents a finisher faster than the fastest bin
        for edge in (:left, :mid, :right)
            @test finish_time_quantile(; bin_edge = edge)(0.0) ≈ 30.0
        end
    end

    @testset "sampling is reproducible and physically sane" begin
        p1 = sample_population(Xoshiro(1), 500)
        p2 = sample_population(Xoshiro(1), 500)
        p3 = sample_population(Xoshiro(2), 500)
        @test p1.baseline_speed == p2.baseline_speed      # same seed, same field
        @test p1.baseline_speed != p3.baseline_speed      # different seed, different field
        @test length(p1) == 500
        @test all(>(0), p1.baseline_speed)
        # 10 km in 30..101 minutes. Written as two separate comparisons: Julia
        # does not broadcast a chained comparison elementwise.
        @test minimum(p1.baseline_speed) ≥ 10_000 / (101 * 60)
        @test maximum(p1.baseline_speed) ≤ 10_000 / (30 * 60)
        @test_throws ArgumentError sample_population(Xoshiro(1), 0)
    end
end

@testset "StartAssignment" begin
    c = flat_course()
    rng = Xoshiro(7)
    pop = sample_population(rng, 2_000)
    wc = WaveConfig(2, [0.5], [300.0])
    a = assign_start(Xoshiro(7), pop, wc, c)

    @test length(a) == 2_000
    @test all(a.start_pos .≤ 0)                  # everyone starts at or behind the line
    @test all(a.release_time .≥ 0)
    @test all(1 .≤ a.wave .≤ 2)
    @test count(==(1), a.wave) == 1_000

    @testset "unmixed waves are ability-ordered" begin
        # with mixing = 0 the slowest of wave 1 is faster than the fastest of wave 2
        v1 = pop.baseline_speed[a.wave .== 1]
        v2 = pop.baseline_speed[a.wave .== 2]
        @test minimum(v1) ≥ maximum(v2)
    end

    @testset "rows and release times are consistent" begin
        per_row = floor(Int, width(c, 0.0))
        rows_w1 = cld(1_000, per_row)
        # deepest row of wave 1 sits (rows-1) spacings back
        @test minimum(a.start_pos[a.wave .== 1]) ≈ -(rows_w1 - 1) * 0.5
        # wave 2 is released no earlier than its official start
        @test minimum(a.release_time[a.wave .== 2]) ≥ 300.0
    end

    @testset "mixing displaces runners and is reproducible" begin
        am = assign_start(Xoshiro(7), pop, wc, c; mixing = 0.2)
        @test am.wave != a.wave
        @test assign_start(Xoshiro(7), pop, wc, c; mixing = 0.2).wave == am.wave
        @test_throws ArgumentError assign_start(rng, pop, wc, c; mixing = 1.5)
    end

    @testset "single wave releases everyone at t = 0 or later" begin
        a1 = assign_start(Xoshiro(1), pop, WaveConfig(1), c)
        @test all(a1.wave .== 1)
        @test minimum(a1.release_time) ≈ 0.0
    end
end

# --- task-scoped suites, kept in their own files so parallel work does not collide ---
include("published_fixtures.jl")   # G1: published Tables 2-9 acceptance fixtures
include("visualize.jl")            # G2: figure structure and rendering
include("course_fixtures.jl")      # G3: the three published course designs
include("simulate.jl")             # B1: integrator, Baseline speed law, observer
include("crossings.jl")            # §5: crossing counts, detection, proximity
include("remediation.jl")          # §5: the g*_sim sweep and the chance constraints
include("enriched.jl")             # §3: the enriched speed law
include("metric.jl")               # B2: the quality metric of published eq. (8)
include("objective.jl")            # R2a: the objective J and the feasible set
include("anneal.jl")               # R2b: simulated annealing over configurations
include("bayesopt.jl")             # R2c: Bayesian optimisation, GP surrogate + EI
include("journal.jl")              # resumable runs: the per-evaluation journal
include("benchmark.jl")            # the published Table 8-9 benchmark harness
include("calibration.jl")        # §4: per-runner calibration and the synthetic field
include("departures.jl")         # g as clearance-to-start, and the published departures
include("organizer.jl")           # the two entry points for race organizers, and their figures
include("pacing.jl")              # the pacing types that replaced the energy budget (2026-11-03)
include("loops.jl")               # §9: courses of several laps (2026-11-12)
include("plateau.jl")             # 11.14: plateau kernel, no momentum, harmonic window speed

end # UrbanRaceWaves
