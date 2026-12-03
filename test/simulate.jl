# B1: the integrator, the published Baseline speed law, the observer, and the
# density-free reference run.
#
# The acceptance measurement against published Tables 2-5 needs 10 000 runners
# and ~19 s per race, so it is not run here.
# What is asserted here is everything that can be checked
# without a full race: each branch of published eq. (2), the density of eq. (7)
# on hand-built configurations, the observer's time labelling, the sorting and
# selection primitives, and that the time loop allocates nothing per step.

@testset "simulate — geometry table" begin
    m = ModelSpec(Baseline())
    cfg = SimConfig()
    c = flat_course()
    g = GeometryTable(c, m, cfg)

    @testset "exact on the flat course" begin
        # Not "close to": bit-for-bit. D = 15/40 = 0.375 is exactly the lower
        # knee of published eq. (6), where the weight jumps from 0 to 0.4, and
        # the count is an integer — so one ulp on the area decides a jump of 0.4.
        for x in (0.0, 0.5, 1.7, 3_333.333, 9_999.9, 10_000.0, 10_009.0)
            @test UrbanRaceWaves.table_area(g, x) === 40.0
            @test UrbanRaceWaves.table_slope(g, x) === 0.0
        end
        @test 15 / UrbanRaceWaves.table_area(g, 1_234.5) === 0.375
        @test congestion_weight(m, 15 / UrbanRaceWaves.table_area(g, 1_234.5)) ≈ 0.4
    end

    @testset "clamped outside the tabulated range" begin
        @test UrbanRaceWaves.table_area(g, -50.0) === UrbanRaceWaves.table_area(g, 0.0)
        @test isfinite(UrbanRaceWaves.table_slope(g, 1e6))
    end

    @testset "second-order accurate on a curved course" begin
        x = collect(range(0.0, 1_000.0; length = 11))
        curved = Course("curved", x, 20 .* sin.(2π .* x ./ 1_000),
                        6 .+ 3 .* cos.(2π .* x ./ 1_000))
        probes = range(5.0, 950.0; length = 97)
        err(h) = maximum(abs(UrbanRaceWaves.table_slope(
                                 GeometryTable(curved, m, SimConfig(; geometry_resolution = h)), p) -
                             slope(curved, p)) for p in probes)
        e1, e2 = err(1.0), err(0.5)
        @test e1 < 1e-4                      # already negligible at 1 m
        @test e2 < e1 / 3                    # and converging at ~O(h²)

        aerr(h) = maximum(abs(UrbanRaceWaves.table_area(
                                  GeometryTable(curved, m, SimConfig(; geometry_resolution = h)), p) -
                              vital_area(curved, p, m.vital_length)) for p in probes)
        @test aerr(1.0) < 1e-3
        @test aerr(0.5) < aerr(1.0) / 3
    end

    @test_throws ArgumentError GeometryTable(c, m, SimConfig(; geometry_resolution = 0.0))
end

@testset "simulate — sorting and selection primitives" begin
    rng = Xoshiro(11)

    @testset "_resort! fully sorts from any permutation" begin
        for n in (1, 2, 7, 200)
            x = randn(rng, n)
            order = shuffle(rng, collect(1:n))
            xs = zeros(n)
            UrbanRaceWaves._resort!(order, xs, x)
            @test issorted(xs)
            @test sort(order) == collect(1:n)
            @test xs == x[order]
            @test x[order] == sort(x)
        end
        # nearly-sorted input, the case the hot loop actually sees
        x = sort(randn(rng, 500))
        order = collect(1:500)
        x[100], x[101] = x[101], x[100]
        x[400] += 0.5
        xs = zeros(500)
        UrbanRaceWaves._resort!(order, xs, x)
        @test issorted(xs)
        @test xs == x[order]
    end

    @testset "_mean_n_smallest equals the partialsort reference" begin
        buf = zeros(8)
        for _ in 1:500
            w = rand(rng, 1:60)
            n = rand(rng, 1:5)
            v = randn(rng, w + 3)
            lo, hi = 2, w + 1
            got = UrbanRaceWaves._mean_n_smallest(v, lo, hi, n, buf)
            want = mean(partialsort(v[lo:hi], 1:min(n, hi - lo + 1)))
            @test got ≈ want
        end
        # window shorter than n: average whatever is there
        v = [3.0, 1.0, 2.0]
        @test UrbanRaceWaves._mean_n_smallest(v, 1, 3, 5, buf) ≈ 2.0
        # empty window
        @test UrbanRaceWaves._mean_n_smallest(v, 2, 1, 5, buf) == 0.0
    end
end

@testset "simulate — density, published eqs. (6) and (7)" begin
    m = ModelSpec(Baseline())
    cfg = SimConfig()
    c = flat_course()
    L = racedistance(c)

    @testset "D counts the runners in the vital space, area is ∫w" begin
        # runner 1 at the origin, 15 others inside the 4 m vital space, one just
        # outside it, and one exactly on its far edge (counted: eq. 7 closes the
        # interval at x+d).
        N = 18
        x = zeros(N)
        x[1] = 100.0
        for k in 2:16
            x[k] = 100.0 + 0.2 * (k - 1)        # 100.2 … 103.0
        end
        x[17] = 104.0                            # exactly at x + d  -> counted
        x[18] = 104.5                            # outside           -> not
        vlag = collect(range(2.0, 4.0; length = N))
        ws = SimWorkspace(m, cfg, c, N)
        UrbanRaceWaves._density_pass!(ws, m, x, vlag, L)

        @test ws.dens[1] ≈ 16 / 40                # 15 inside + the one at x+d
        @test ws.rho[1] ≈ congestion_weight(m, 16 / 40)
        @test ws.rho[1] > 0                       # 16/40 = 0.4 is above the knee

        # drop the runner sitting on the far edge: 15 left, exactly the knee
        x2 = copy(x)
        x2[17] = 104.0 + 1e-9
        UrbanRaceWaves._density_pass!(ws, m, x2, vlag, L)
        @test ws.dens[1] === 15 / 40.0
        @test ws.rho[1] ≈ 0.4                     # the published jump, not 0

        # one fewer: below the knee, weight exactly zero
        x3 = copy(x2)
        x3[16] = 104.2
        UrbanRaceWaves._density_pass!(ws, m, x3, vlag, L)
        @test ws.dens[1] ≈ 14 / 40
        @test ws.rho[1] == 0.0
    end

    @testset "the delaying speed averages the 5 slowest INSIDE the vital space" begin
        # 20 neighbours within 4 m, all fast; 20 more just beyond it, all slow.
        # The paper's rule must ignore the slow ones entirely.
        N = 41
        x = zeros(N)
        x[1] = 500.0
        vlag = zeros(N)
        vlag[1] = 3.0
        for k in 2:21
            x[k] = 500.0 + 0.15 * (k - 1)         # inside  (max 3.0 m)
            vlag[k] = 4.0 + 0.01 * k
        end
        for k in 22:41
            x[k] = 520.0 + 0.5 * k                # far outside
            vlag[k] = 1.0
        end
        ws = SimWorkspace(m, cfg, c, N)
        UrbanRaceWaves._density_pass!(ws, m, x, vlag, L)
        @test ws.dens[1] ≈ 20 / 40
        @test ws.vG[1] ≈ mean(sort(vlag[2:21])[1:5])
        @test ws.vG[1] > 4.0                      # never sees the slow group

        # the superseded rule does see them, which is the point of the switch
        UrbanRaceWaves._density_pass!(ws, m, x, vlag, L, Val(:positional))
        @test ws.vG[1] ≈ 1.0
    end

    @testset "no density before the start line or after the finish" begin
        N = 20
        x = fill(-1.0, N)
        x[1] = -1.0
        for k in 2:N
            x[k] = -1.0 + 0.1 * k
        end
        ws = SimWorkspace(m, cfg, c, N)
        UrbanRaceWaves._density_pass!(ws, m, x, ones(N), L)
        @test ws.rho[1] == 0.0
        @test ws.dens[1] == 0.0

        xf = [L + 0.5 + 0.1 * k for k in 1:N]
        UrbanRaceWaves._density_pass!(ws, m, xf, ones(N), L)
        @test all(ws.dens .== 0.0)
    end

    @testset "reported diagnostics" begin
        N = 30
        x = collect(range(200.0, 200.0 + 0.1 * (N - 1); length = N))   # tight pack
        ws = SimWorkspace(m, cfg, c, N)
        maxD, n_empty, n_cong, n_onc = UrbanRaceWaves._density_pass!(ws, m, x, fill(3.0, N), L)
        @test maxD ≈ maximum(ws.dens)
        @test n_onc == N
        @test n_empty == 1                       # only the leader has nobody ahead
        @test n_cong == count(>(0.0), ws.rho)
    end
end

@testset "simulate — the speed law, published eq. (2)" begin
    m = ModelSpec(Baseline())
    c = flat_course()
    cfg = SimConfig(; endtime = 4_000.0, sample_every = 1.0)

    "A field of `n` isolated runners: far apart, so no density anywhere."
    function lonely(n; v = fill(3.0, n), release = zeros(n), pos = zeros(n),
                    wms = fill(99.0, n))
        pop = Population(n, collect(Float64, v), zeros(n), zeros(n), zeros(n))
        st = StartAssignment(ones(Int, n), collect(Float64, pos),
                             collect(Float64, release), collect(Float64, wms))
        return pop, st
    end

    @testset "an isolated runner on the flat runs at v̄ and finishes at L/v̄" begin
        pop, st = lonely(1; v = [3.0])
        run = simulate(m, cfg, c, pop, st; track = [1])
        @test run.n_unfinished == 0
        @test run.start_time[1] ≈ 0.0 atol = 1e-12
        @test run.net_time[1] ≈ 10_000 / 3.0 rtol = 1e-12
        @test total_time(run) ≈ 10_000 / 3.0 rtol = 1e-12
        @test all(run.max_density .== 0.0)
    end

    @testset "eq. (2) branch 1: nothing moves before the release time" begin
        pop, st = lonely(1; v = [3.0], release = [500.0])
        run = simulate(m, cfg, c, pop, st; track = [1])
        # Every sample strictly before the release step is exactly at the start.
        j = findlast(<(500.0 - cfg.dt), run.times)
        @test all(run.track_pos[1, 1:j] .== 0.0)
        # Heun's second stage sits at tₙ + δt, so in the one step that straddles
        # the release the runner already moves at half weight and the recovered
        # crossing time is up to δt early. That is the O(δt) error of a
        # second-order scheme at a jump in the right-hand side, not a bug; the
        # published Adams–Bashforth–Moulton has the same behaviour. Its size is
        # measured, and its convergence asserted, in the next testset.
        @test run.start_time[1] ≥ 500.0 - cfg.dt
        @test run.net_time[1] ≈ 10_000 / 3.0 atol = cfg.dt
    end

    @testset "eq. (2) branch 2 and eq. (3): capped at min(v̄, wms) behind the line" begin
        # v̄ = 5 but the wave cap is 2.5, from 100 m back: 40 s to the line.
        pop, st = lonely(1; v = [5.0], pos = [-100.0], wms = [2.5])
        run = simulate(m, cfg, c, pop, st; track = [1])
        @test run.start_time[1] ≈ 40.0 atol = cfg.dt
        # and the cap is lifted at the line: the official time is L/v̄
        @test run.net_time[1] ≈ 10_000 / 5.0 rtol = 1e-3

        # a runner slower than the cap is not sped up by it, and with no jump in
        # the speed at the line his crossing time is exact
        pop2, st2 = lonely(1; v = [2.0], pos = [-100.0], wms = [2.5])
        run2 = simulate(m, SimConfig(; endtime = 8_080.0), c, pop2, st2)
        @test run2.start_time[1] ≈ 50.0 rtol = 1e-12
        @test run2.net_time[1] ≈ 10_000 / 2.0 rtol = 1e-12
    end

    @testset "the release jump costs exactly δt/2, and converges away" begin
        # The release time is a jump in eq. (2). Heun's second stage sits at
        # tₙ + δt, so in the one step that straddles a release strictly inside it
        # the runner already moves at half weight: he advances v·δt/2 while the
        # crossing is recovered at tₙ. The official time is therefore exactly
        # δt/2 too long — the O(δt) accuracy a second-order scheme has across a
        # discontinuity. It has to shrink with δt, otherwise δt would be acting
        # as a model parameter, which is what ModelSpec/SimConfig exist to stop.
        err(dt) = begin
            pop, st = lonely(1; v = [3.0], release = [500.35])  # off every grid
            r = simulate(m, SimConfig(; dt = dt, endtime = 4_000.0), c, pop, st)
            r.net_time[1] - 10_000 / 3.0
        end
        for dt in (0.4, 0.2, 0.1, 0.05)
            @test err(dt) ≈ dt / 2 rtol = 1e-6
        end
    end

    @testset "eq. (4): the speed profile follows the slope" begin
        x = collect(range(0.0, 1_000.0; length = 11))
        ramp = Course("ramp", x, 0.02 .* x, fill(10.0, 11))   # 2 % throughout
        pop, st = lonely(1; v = [3.0])
        pop = Population(1, [3.0], [-10.0], [0.0], [0.0])
        cfg2 = SimConfig(; endtime = 2_000.0)
        run = simulate(m, cfg2, ramp, pop, st)
        # v = v̄ + m·s = 3 - 10·0.02 = 2.8 m/s over the whole 1 km
        @test run.net_time[1] ≈ 1_000 / 2.8 rtol = 1e-3
    end

    @testset "density can only slow a runner down (flat course)" begin
        # v_i ≤ v_i^P pointwise by induction: v^l = min(v(t-δ), v^G) ≤ v(t-δ),
        # so v = (1-ρ)v^P + ρ v^l ≤ v^P whenever v(t-δ) ≤ v^P, and v(0) = 0.
        # On the flat course v^P = v̄ is constant, so the official time cannot be
        # shorter than L/v̄, which is exactly the reference run's.
        rng = Xoshiro(5)
        pop = sample_population(rng, 400)
        st = mixture_start(rng, pop, reshape([400], 1, 1), [0.0], [99.0], c)
        cfgr = SimConfig(; endtime = 8_080.0)
        ref = reference_run(m, cfgr, c, pop, st)
        race = simulate(m, cfgr, c, pop, st; reference_net_time = ref.net_time)
        @test ref.n_unfinished == 0 && race.n_unfinished == 0
        # the reference run is the analytic solution, up to the O(δt) error the
        # release jump costs the runners whose first step overshoots the line
        @test maximum(abs.(ref.net_time .- 10_000 ./ pop.baseline_speed)) < cfg.dt
        @test all(race.net_time .≥ ref.net_time .- 1e-9)
        @test time_lost_per_runner(race, ref) > 0
        @test maximum(race.max_density) > 0
        # and the reference run really is density free
        @test all(ref.max_density .== 0.0)
        @test all(ref.n_congested .== 0)
    end

    @testset "finishers are frozen and stop blocking the course" begin
        pop, st = lonely(2; v = [5.0, 3.0])
        run = simulate(m, cfg, c, pop, st; track = [1, 2])
        @test maximum(run.track_pos) ≤ 10_000 + cfg.finish_margin + 5.0 * cfg.dt
        @test run.track_pos[1, end] ≈ run.track_pos[1, end - 1]      # stopped
    end

    @testset "validation" begin
        pop, st = lonely(3)
        @test_throws ArgumentError SimWorkspace(m, SimConfig(; finish_margin = 1.0), c, 3)
        @test_throws ArgumentError simulate(m, cfg, c, pop, st; track = [4])
        @test_throws ArgumentError simulate(m, cfg, c, pop, st; reference_net_time = [1.0])
        @test_throws ArgumentError simulate(m, cfg, c, pop, st; delaying_window = :nope)
        # Enriched used to throw here; it runs now, and test/enriched.jl pins
        # what it does. Asserting it RUNS keeps this list honest about the
        # model set rather than quietly dropping the line.
        @test simulate(ModelSpec(Enriched()), cfg, c, pop, st) isa RaceRun
        pop4, _ = lonely(4)
        @test_throws ArgumentError simulate(m, cfg, c, pop4, st)
    end
end

@testset "simulate — the observer" begin
    m = ModelSpec(Baseline())
    c = flat_course()

    @testset "the recorded time is the time the interpolation targets" begin
        # THE off-by-one test. The superseded observer stored the state
        # interpolated to j·Δ while labelling it (j+1)·Δ, so every trajectory was
        # reported one sample interval late. A runner at constant speed makes
        # that visible directly: x(t) = v·t exactly, for every recorded sample.
        # Δ = 0.7 s against δt = 0.4 s puts almost every sample strictly inside a
        # step, so this tests the interpolation and not just the step endpoints.
        v = 3.0
        pop = Population(1, [v], [0.0], [0.0], [0.0])
        st = StartAssignment([1], [0.0], [0.0], [99.0])
        cfg = SimConfig(; endtime = 500.0, sample_every = 0.7)
        run = simulate(m, cfg, c, pop, st; track = [1])

        @test run.times[1] == 0.0
        @test run.times == [(j - 1) * cfg.sample_every for j in 1:nsamples(cfg)]
        @test run.track_pos[1, 1] == 0.0
        for j in eachindex(run.times)
            @test run.track_pos[1, j] ≈ v * run.times[j] atol = 1e-9
        end
        @test all(run.track_speed[1, :] .≈ v)

        # the same check on a sample grid that lands on step boundaries
        cfg2 = SimConfig(; endtime = 500.0, sample_every = 2.0)
        run2 = simulate(m, cfg2, c, pop, st; track = [1])
        for j in eachindex(run2.times)
            @test run2.track_pos[1, j] ≈ v * run2.times[j] atol = 1e-9
        end
    end

    @testset "per-sample series are consistent bookkeeping" begin
        rng = Xoshiro(9)
        pop = sample_population(rng, 300)
        st = mixture_start(rng, pop, reshape([300], 1, 1), [0.0], [3.34], c)
        cfg = SimConfig(; endtime = 8_080.0)
        ref = reference_run(m, cfg, c, pop, st)
        race = simulate(m, cfg, c, pop, st; reference_net_time = ref.net_time)

        @test length(race.times) == nsamples(cfg)
        @test issorted(race.n_started) && issorted(race.n_finished)
        @test race.n_started[end] == 300
        @test race.n_finished[end] == 300
        @test issorted(race.lost_time_partial)      # |·| summands are ≥ 0
        @test issorted(race.span_partial)
        # the partial sums close on the totals
        @test race.lost_time_partial[end] / 300 ≈ time_lost_per_runner(race, ref) rtol = 1e-12
        @test race.span_partial[end] ≈ total_time(race) rtol = 1e-12
        # per-runner densities, not the field: bounded by the pack, ≥ 0
        @test all(race.max_density .≥ 0)
        @test maximum(race.max_density) > 0.375     # the pack does congest
        @test all(race.n_on_course .≥ race.n_empty_vital .+ race.n_congested)
    end

    @testset "unfinished runners are reported, not silently dropped" begin
        pop = Population(1, [3.0], [0.0], [0.0], [0.0])
        st = StartAssignment([1], [0.0], [0.0], [99.0])
        run = simulate(m, SimConfig(; endtime = 100.0), c, pop, st)
        @test run.n_unfinished == 1
        @test isnan(total_time(run))
        @test isnan(run.finish_time[1])
    end

    @testset "once every runner is frozen the loop stops, and its samples are that state" begin
        # The loop stops when every runner is past `freeze` and writes the remaining
        # samples instead of stepping to `endtime`. Stepping on would record the
        # frozen state at every one of them: positions fixed, speeds 0, nobody on
        # course. That is asserted here, under both laws; and the end time, a
        # purely numerical limit, must change nothing it does not cut off. When the
        # stop was introduced, every output of twelve races across both laws,
        # density on and off, was also checked against the full loop by hash
        # (identical, 2026-10-13).
        for mm in (ModelSpec(Baseline()), ModelSpec(Enriched(); kernel_ramp = 0.5, delay_fade = 0.01))
            rng = Xoshiro(9)
            pop = sample_population(rng, 300)
            pop.slope_down_lin .= pop.slope_up_lin
            st = mixture_start(rng, pop, reshape([300], 1, 1), [0.0], [3.34], c)
            cfg = SimConfig(; endtime = 8_080.0)
            race = simulate(mm, cfg, c, pop, st; track = collect(1:300))
            @test race.n_unfinished == 0
            freeze = racedistance(c) + cfg.finish_margin
            # the first sample at the final positions; motion is monotone, so they hold
            jf = findfirst(j -> race.track_pos[:, j] == race.track_pos[:, end], eachindex(race.times))
            @test all(≥(freeze), race.track_pos[:, jf])
            @test race.times[jf] < cfg.endtime - 1000                    # it did stop early
            later = jf:length(race.times)
            @test all(j -> race.track_pos[:, j] == race.track_pos[:, end], later)
            @test all(iszero, race.track_speed[:, later[2:end]])
            @test all(==(0), race.n_on_course[later]) && all(==(0.0), race.max_density[later])
            @test all(==(0), race.n_congested[later]) && all(==(0), race.n_empty_vital[later])
            @test all(==(300), race.n_finished[later]) && all(==(300), race.n_started[later])
            @test all(==(race.span_partial[end]), race.span_partial[later])
            @test all(==(race.lost_time_partial[end]), race.lost_time_partial[later])
            # a shorter end time that still lets everyone finish: same race, cut short
            tshort = ceil(maximum(race.finish_time)) + 60.0
            short = simulate(mm, SimConfig(; endtime = tshort), c, pop, st; track = collect(1:300))
            n = length(short.times)
            @test short.finish_time == race.finish_time
            @test short.times == race.times[1:n] && short.n_finished == race.n_finished[1:n]
            @test short.track_pos == race.track_pos[:, 1:n] && short.max_density == race.max_density[1:n]
        end
    end
end

@testset "simulate — the time loop allocates nothing" begin
    m = ModelSpec(Baseline())
    c = flat_course()
    rng = Xoshiro(3)
    N = 400
    pop = sample_population(rng, N)
    st = mixture_start(rng, pop, reshape([N], 1, 1), [0.0], [3.34], c)
    cfg = SimConfig(; dt = 0.4, endtime = 400.0, sample_every = 1.0)
    ws = SimWorkspace(m, cfg, c, N)
    nsamp = nsamples(cfg)

    @testset "the right-hand side and the density pass" begin
        x = copy(st.start_pos)
        v = zeros(N)
        vl = zeros(N)
        UrbanRaceWaves._density_pass!(ws, m, x, vl, 10_000.0)
        @test (@allocated UrbanRaceWaves._density_pass!(ws, m, x, vl, 10_000.0)) == 0
        UrbanRaceWaves._speeds!(v, ws, m, pop, st, 1.0, x, vl, 10_000.0, 10_010.0,
                            true, Val(:vital_space))
        @test (@allocated UrbanRaceWaves._speeds!(v, ws, m, pop, st, 1.0, x, vl,
                                              10_000.0, 10_010.0, true,
                                              Val(:vital_space))) == 0
    end

    @testset "the whole time loop, at 1 and at 5000 steps" begin
        # If this ever fails to compile it is because `_integrate!`'s signature
        # changed; that is a signal to re-check the loop, not to delete the test.
        args(nsteps) = (ws, m, cfg, pop, st, 10_000.0, nsteps, nsamp, true,
                        Val(:vital_space),
                        zeros(N), zeros(Int8, N), fill(NaN, N), fill(NaN, N),
                        zeros(nsamp), zeros(nsamp), zeros(Int, nsamp),
                        zeros(Int, nsamp), zeros(Int, nsamp), zeros(Int, nsamp),
                        zeros(Int, nsamp), zeros(nsamp), zeros(nsamp),
                        Int[], zeros(0, nsamp), zeros(0, nsamp), nothing)
        for nsteps in (1, 5_000)
            a = args(nsteps)
            copyto!(ws.x, st.start_pos)
            sortperm!(ws.order, ws.x)
            UrbanRaceWaves._integrate!(a...)                 # compile / warm
            copyto!(ws.x, st.start_pos)
            fill!(ws.vlag, 0.0)
            @test (@allocated UrbanRaceWaves._integrate!(a...)) == 0
        end
    end

    @testset "and the public entry point does not allocate per step" begin
        # Same containers, four times the steps: the totals must not scale.
        #
        # Asserted with a tolerance rather than as equality. `sortperm!` itself
        # allocates either 3272 or 3304 bytes on *identical* input — a 32-byte
        # jitter in Julia 1.13's adaptive sort — so `a_coarse == a_fine` is not
        # a reproducible assertion, and taking a minimum over repeats cannot
        # remove it because both sides draw from the same distribution. That
        # made this test fail roughly one run in three, on an idle machine.
        #
        # The property worth asserting is unaffected: `fine` takes four times
        # the steps, so genuine per-step allocation would put the two totals
        # megabytes apart, not kilobytes. The tolerance below would still catch
        # a leak of a single word per step, and the inner loop is separately
        # pinned at exactly zero above.
        fine = SimConfig(; dt = 0.1, endtime = 400.0, sample_every = 1.0)
        best(f) = minimum(f() for _ in 1:3)
        simulate(m, cfg, c, pop, st; workspace = ws)
        simulate(m, fine, c, pop, st; workspace = ws)
        a_coarse = best(() -> @allocated simulate(m, cfg, c, pop, st; workspace = ws))
        a_fine = best(() -> @allocated simulate(m, fine, c, pop, st; workspace = ws))
        nsteps_extra = round(Int, fine.endtime / fine.dt - cfg.endtime / cfg.dt)
        @test abs(a_fine - a_coarse) < 8 * nsteps_extra  # < 8 B per additional step
        @test a_coarse < 2^20                            # well under 1 MiB at N = 400
    end
end

@testset "simulate — mixture_start reproduces a published scenario" begin
    c = flat_course()
    rng = Xoshiro(17)
    pop = sample_population(rng, 1_000)
    M = [300 25 25; 25 300 25; 25 25 250]      # 1000 runners, 3 waves, 3 groups
    wdt = [0.0, 120.0, 250.0]
    wms = [3.34, 2.92, 2.50]
    st = mixture_start(rng, pop, M, wdt, wms, c)

    @test length(st) == 1_000
    @test sort(unique(st.wave)) == [1, 2, 3]
    for w in 1:3
        @test count(==(w), st.wave) == sum(M[w, :])
        @test all(st.max_start_speed[st.wave .== w] .== wms[w])
        @test minimum(st.release_time[st.wave .== w]) ≈ wdt[w]
    end

    @testset "ability groups are the column sums, taken fastest first" begin
        rank = sortperm(pop.baseline_speed; rev = true)
        g1 = rank[1:sum(M[:, 1])]             # the 350 fastest
        @test count(i -> st.wave[i] == 1, g1) == M[1, 1]
        @test count(i -> st.wave[i] == 2, g1) == M[2, 1]
        @test count(i -> st.wave[i] == 3, g1) == M[3, 1]
        g3 = rank[(sum(M[:, 1]) + sum(M[:, 2]) + 1):end]   # the 250 slowest
        @test count(i -> st.wave[i] == 3, g3) == M[3, 3]
    end

    @testset "rows of ⌊w(0)⌋, spaced 0.5 m, released 0.4 s apart" begin
        w1 = findall(==(1), st.wave)
        per_row = floor(Int, width(c, 0.0))
        rows = cld(length(w1), per_row)
        @test minimum(st.start_pos[w1]) ≈ -(rows - 1) * 0.5
        @test maximum(st.release_time[w1]) ≈ (rows - 1) * 0.4
        # exactly per_row runners share each row depth (bar the last row)
        depths = sort(unique(st.start_pos[w1]))
        @test count(==(depths[end]), st.start_pos[w1]) == per_row
    end

    @testset "reproducible, and validated" begin
        @test mixture_start(Xoshiro(17), pop, M, wdt, wms, c).wave ==
              mixture_start(Xoshiro(17), pop, M, wdt, wms, c).wave
        @test_throws ArgumentError mixture_start(rng, pop, [1 1; 1 1], wdt[1:2], wms[1:2], c)
        @test_throws ArgumentError mixture_start(rng, pop, M, [10.0, 120.0, 250.0], wms, c)
        @test_throws ArgumentError mixture_start(rng, pop, M, wdt, wms[1:2], c)
    end
end

@testset "simulate — the wave departure law of the published tables" begin
    # B1 must configure runs from `gap`, never from the printed `wdt`. The law
    # wdt_w(gap) = wdt_w(1) + (w-1)(gap-1) is what makes that possible, and it
    # holds in 96 of the 100 published rows; the four exceptions are Table 6's
    # rows 11 and 12, a copy error in the printed cells (fixture README).
    dir = joinpath(@__DIR__, "..", "data", "published_tables")
    exceptions = 0
    checked = 0
    for t in 2:9
        df = CSV.read(joinpath(dir, "table$(t).csv"), DataFrame)
        for blk in groupby(df, [:table, :mixture])
            rows = groupby(blk, :row)
            base = nothing
            for r in rows
                r.gap_s[1] == 1 && (base = r)
            end
            base === nothing && continue
            for r in rows
                gap = r.gap_s[1]
                for w in eachindex(r.wave)
                    checked += 1
                    predicted = base.wdt_s[w] + (r.wave[w] - 1) * (gap - 1)
                    predicted == r.wdt_s[w] || (exceptions += 1)
                end
            end
        end
    end
    @test checked ≥ 200
    @test exceptions == 4                 # Table 6 rows 11-12, waves 2 and 3
end
