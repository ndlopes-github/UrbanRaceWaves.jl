@testset "§3 the enriched speed law" begin

    c = flat_course()
    cfg = SimConfig(endtime = 9_000.0, sample_every = 8.0)

    @testset "it reduces EXACTLY to Baseline when its extras are switched off" begin
        # The correctness anchor. Uphill and downhill linear coefficients equal,
        # a steady pace (sample_population draws no pacing drift), and lambda -> 0
        # so psi -> 0 and pace is memoryless. The free speed is then
        # literally v̄ + ς s, which is the baseline profile speed, so with the
        # density coupling off the two models must agree to the last bit --
        # not approximately, identically.
        pop = sample_population(Xoshiro(1), 1_500)
        pop.slope_down_lin .= pop.slope_up_lin
        st = assign_start(Xoshiro(2), pop, WaveConfig(1), c)
        rB = simulate(ModelSpec(Baseline()), cfg, c, pop, st; density = false)
        rE = simulate(ModelSpec(Enriched(); memory_length = 1e-9), cfg, c, pop, st;
                      density = false)
        @test rB.net_time == rE.net_time
        @test rB.start_time == rE.start_time
    end

    @testset "with density on the two laws differ, which is the point" begin
        # Different weight (1/(1+βD) against the piecewise ramp) and a different
        # rule for who delays whom, so they must NOT agree here.
        pop = sample_population(Xoshiro(1), 1_500)
        pop.slope_down_lin .= pop.slope_up_lin
        st = assign_start(Xoshiro(2), pop, WaveConfig(1), c)
        rB = simulate(ModelSpec(Baseline()), cfg, c, pop, st)
        rE = simulate(ModelSpec(Enriched(); memory_length = 1e-9), cfg, c, pop, st)
        @test rB.net_time != rE.net_time
        @test rE.n_unfinished == 0
        @test median(rE.net_time) > 0
    end

    @testset "momentum retention is computed, never stored" begin
        m = ModelSpec(Enriched())
        # psi = exp(-v̄ δt / λ): it is a discretisation quantity, so it must fall
        # out of δt rather than being a model constant.
        @test momentum_retention(m, 3.0, 0.0) == 1.0          # no step, no decay
        @test momentum_retention(m, 3.0, 0.4) ≈ exp(-3.0 * 0.4 / m.memory_length)
        @test momentum_retention(m, 6.0, 0.4) < momentum_retention(m, 3.0, 0.4)
        @test momentum_retention(m, 3.0, 10.0) < momentum_retention(m, 3.0, 1.0)
        # a memoryless model, and the guard against a non-positive length
        @test momentum_retention(ModelSpec(Enriched(); memory_length = 1e-9), 3.0, 0.4) ≈ 0 atol = 1e-9
        @test momentum_retention(ModelSpec(Enriched(); memory_length = 0.0), 3.0, 0.4) == 0.0
    end

    @testset "the slope response is asymmetric and reduces to the linear form" begin
        pop = sample_population(Xoshiro(3), 4)
        pop.slope_up_lin   .= [-8.0, -8.0, -8.0, -8.0]
        pop.slope_down_lin .= [-3.0, -3.0, -3.0, -3.0]
        v̄ = pop.baseline_speed
        # uphill uses the uphill coefficient, downhill the downhill one, exactly
        @test UrbanRaceWaves._target_speed(pop, 1, 0.05) == v̄[1] - 8.0 * 0.05
        @test UrbanRaceWaves._target_speed(pop, 1, -0.05) == v̄[1] - 3.0 * -0.05
        @test UrbanRaceWaves._target_speed(pop, 1, 0.0) == v̄[1]
    end

    @testset "the pacing profile: v̄(1+δ) at the line, v̄(1−δ) at the finish" begin
        # pi(f) = 1 + delta (1 - 2f) with f = x/L clamped to [0, 1]
        pop = sample_population(Xoshiro(3), 3)
        pop.pacing .= [0.0, 0.08, -0.05]
        L = racedistance(c)
        f(x) = UrbanRaceWaves._race_fraction(x, L)
        @test (f(-3.0), f(0.0), f(L / 4), f(L), f(L + 7)) == (0.0, 0.0, 0.25, 1.0, 1.0)
        @test UrbanRaceWaves._pace_factor(pop, 2, 0.0) == 1.08
        @test UrbanRaceWaves._pace_factor(pop, 2, 1.0) ≈ 0.92
        @test UrbanRaceWaves._pace_factor(pop, 3, 0.25) ≈ 1 - 0.05 * 0.5
        # a steady runner's factor is 1.0 exactly, wherever it is
        @test all(ff -> UrbanRaceWaves._pace_factor(pop, 1, ff) === 1.0, range(0.0, 1.0; length = 101))
        # the distance average of the profile is 1, so v̄ stays the runner's average pace
        fs = range(0.0, 1.0; length = 100_001)
        @test sum(UrbanRaceWaves._pace_factor(pop, 2, x) for x in fs) / length(fs) ≈ 1.0 atol = 1e-12
    end

    @testset "alone on the flat, a paced runner's net time is (L/v̄) artanh(δ)/δ" begin
        # Density off and no memory (lambda = 0), so the speed is the profile
        # itself, x' = v̄(1 + δ(1 - 2x/L)): linear in x, solved exactly by
        # t(L) = (L/v̄) artanh(δ)/δ. Heun's error on it is O((bh)²) per unit time
        # with b = 2δv̄/L ~ 6e-5 s⁻¹, so the agreement is to rounding. All five stand
        # in the front row at the line with a start speed above every v̄(1+δ).
        pop = sample_population(Xoshiro(11), 5)
        pop.slope_down_lin .= pop.slope_up_lin
        pop.pacing .= [0.0, 0.10, -0.10, 0.039, -0.02]
        st = assign_start(Xoshiro(1), pop, WaveConfig(1), c; start_speed = 10.0)
        @test all(==(0.0), st.start_pos)
        m = ModelSpec(Enriched(); memory_length = 0.0, pace_from_line = true)
        r = simulate(m, SimConfig(endtime = 6_000.0, sample_every = 8.0), c, pop, st; density = false)
        L = racedistance(c)
        expect = [δ == 0 ? L / v : (L / v) * atanh(δ) / δ for (v, δ) in zip(pop.baseline_speed, pop.pacing)]
        @test all(isapprox.(r.net_time, expect; rtol = 1e-7))
        # a fading runner and a negative-splitter of the same |δ| take the same time
        @test (r.net_time[2] / expect[2]) ≈ (r.net_time[3] / expect[3]) rtol = 1e-7
        # and a steady runner is exactly as without the profile
        q = deepcopy(pop); q.pacing .= 0.0
        r0 = simulate(m, SimConfig(endtime = 6_000.0, sample_every = 8.0), c, q, st; density = false)
        @test r0.net_time[1] == r.net_time[1]
    end

    @testset "only the enriched law reads the profile, and its start uses v̄(1+δ)" begin
        crs = silvestre_course()
        pop = sample_population(Xoshiro(21), 600)
        pop.slope_down_lin .= pop.slope_up_lin
        draw_pacing!(Xoshiro(22), pop, published_pacing())
        @test any(>(0), pop.pacing) && any(<(0), pop.pacing)
        flat = deepcopy(pop); flat.pacing .= 0.0
        wc = WaveConfig(2, [0.5], [15.0])
        cfgs = SimConfig(endtime = 9_000.0, sample_every = 8.0)
        # the published law: a paced field races exactly as the unpaced one
        mB = ModelSpec(Baseline(); wave_start_median = true)
        kB = UrbanRaceWaves._start_speed_kw(mB)
        @test !haskey(kB, :paced)
        sB = assign_start(Xoshiro(3), pop, wc, crs; kB...)
        @test sB.max_start_speed == assign_start(Xoshiro(3), flat, wc, crs; kB...).max_start_speed
        rp = simulate(mB, cfgs, crs, pop, sB)
        rf = simulate(mB, cfgs, crs, flat, sB)
        @test rp.net_time == rf.net_time
        # the enriched law: each wave starts at the median of v̄(1+δ) over its runners
        mE = ModelSpec(Enriched(); kernel_ramp = 0.5, delay_fade = 0.01, pace_from_line = true,
                       wave_start_median = true)
        kE = UrbanRaceWaves._start_speed_kw(mE)
        @test kE.paced
        sE = assign_start(Xoshiro(3), pop, wc, crs; kE...)
        for w in 1:2
            mem = findall(==(w), sE.wave)
            @test sE.max_start_speed[mem[1]] == median(pop.baseline_speed[mem] .* (1 .+ pop.pacing[mem]))
        end
        # steady, the paced rule is the plain median, bit for bit
        @test assign_start(Xoshiro(3), flat, wc, crs; kE...).max_start_speed == sB.max_start_speed
        # and the profile changes the race
        rE = simulate(mE, cfgs, crs, pop, sE)
        rE0 = simulate(mE, cfgs, crs, flat, assign_start(Xoshiro(3), flat, wc, crs; kE...))
        @test rE.net_time != rE0.net_time
        @test rE.n_unfinished == 0
    end

    @testset "the delaying speed takes only the slower runners ahead" begin
        # §3: "v_i^l := v_i^free when no runner ahead is slower". A field in
        # strictly increasing speed order, so nobody ever has a slower runner in
        # front, must behave exactly as if uncoupled.
        n = 300
        pop = sample_population(Xoshiro(7), n)
        sort!(pop.baseline_speed)                     # slowest first, so all ahead are faster
        pop.slope_down_lin .= pop.slope_up_lin
        pop.slope_up_lin .= 0.0; pop.slope_down_lin .= 0.0
        st = assign_start(Xoshiro(8), pop, WaveConfig(1), c)
        m = ModelSpec(Enriched(); memory_length = 1e-9)
        coupled   = simulate(m, cfg, c, pop, st)
        uncoupled = simulate(m, cfg, c, pop, st; density = false)
        # Not identical -- the start grid puts some runners behind faster ones --
        # but the delaying term can only ever slow a runner, never speed one up.
        @test all(coupled.net_time .≥ uncoupled.net_time .- 1e-9)
    end
end

@testset "§3 continuity: the kernel ramp ε and the delay fade W" begin

    m0 = ModelSpec(Enriched())                        # ε = W = 0, the hard-edged law
    mε = ModelSpec(Enriched(); kernel_ramp = 0.5)
    d, ℓ, ε = mε.vital_length, mε.kernel_decay, mε.kernel_ramp
    c = flat_course()                                 # 10 m wide: A = 40 m²
    L = racedistance(c)
    cfg = SimConfig()

    @testset "K_ε is the paper's K where flat, C¹ at its four knots, zero off [-ε, d]" begin
        @test kernel(mε, 0.0) == 1.0
        @test all(z -> kernel(mε, z) == exp(-z / ℓ), range(0.0, d - ε; length = 101))
        @test kernel(mε, -ε) == 0.0 && kernel(mε, d) == 0.0
        @test kernel(mε, -ε - 1e-9) == 0.0 && kernel(mε, d + 1e-9) == 0.0
        @test kernel(mε, -ε + 1e-3) > 0.0 && kernel(mε, d - 1e-3) > 0.0
        # One-sided difference quotients agree to O(h sup|K''|) at every knot,
        # sup|K''| ≈ 35 m⁻² here. The hard-edged kernel jumps by 1 at z = 0.
        h = 1e-7
        for knot in (-ε, 0.0, d - ε, d)
            dl = (kernel(mε, knot) - kernel(mε, knot - h)) / h
            dr = (kernel(mε, knot + h) - kernel(mε, knot)) / h
            @test abs(dl - dr) ≤ 1e-5
        end
        @test (kernel(m0, 0.0) - kernel(m0, -h)) / h > 1e6
        # Lipschitz, within the bound in the docstring of `kernel`
        zs = range(-1.0, 5.0; length = 600_001)
        lip = maximum(abs.(diff(kernel.(Ref(mε), zs)))) / step(zs)
        @test lip ≤ exp(ε / ℓ) * (1 / ℓ + 3 / (2ε))
        @test lip ≈ 3.289 atol = 1e-3                   # the value quoted on 2026-10-13
        # Not monotone behind the runner: e^{-z/ℓ} > 1 there. Peak 1.0129 at -3.4 cm.
        @test maximum(kernel.(Ref(mε), range(-ε, 0.0; length = 50_001))) ≈ 1.0129 atol = 1e-4
    end

    @testset "kernel_mass is ∫K, by series, against quadrature" begin
        @test kernel_mass(m0) == ℓ * (1 - exp(-d / ℓ))          # the hard-edged law's own
        simpson(f, a, b; n = 2_000) = (hh = (b - a) / n;
            hh / 3 * (f(a) + f(b) + 4 * sum(f(a + (2k - 1) * hh) for k in 1:(n ÷ 2)) +
                      2 * sum(f(a + 2k * hh) for k in 1:(n ÷ 2 - 1))))
        for e in (0.1, 0.25, 0.5, 2.0, 4.0)                  # 4.0 = d: no flat part
            m = ModelSpec(Enriched(); kernel_ramp = e)
            K(z) = kernel(m, z)
            Zq = simpson(K, -e, 0.0) + (e < d ? simpson(K, 0.0, d - e) : 0.0) +
                 simpson(K, d - e, d)
            @test kernel_mass(m) ≈ Zq rtol = 1e-11
        end
        @test kernel_mass(mε) ≈ 1.508583098099 rtol = 1e-12    # +21.65 % on ε = 0
    end

    @testset "range checks; Baseline reads neither parameter and refuses both" begin
        @test_throws ArgumentError SimWorkspace(ModelSpec(Enriched(); kernel_ramp = d + 0.1), cfg, c, 2)
        @test_throws ArgumentError SimWorkspace(ModelSpec(Enriched(); kernel_ramp = -0.1), cfg, c, 2)
        @test_throws ArgumentError SimWorkspace(ModelSpec(Enriched(); delay_fade = -1.0), cfg, c, 2)
        @test_throws ArgumentError SimWorkspace(ModelSpec(Baseline(); kernel_ramp = 0.5), cfg, c, 2)
        @test_throws ArgumentError SimWorkspace(ModelSpec(Baseline(); delay_fade = 0.1), cfg, c, 2)
        @test SimWorkspace(ModelSpec(Enriched(); kernel_ramp = d), cfg, c, 2) isa SimWorkspace
    end

    @testset "a uniform field returns D₀, less the runner himself" begin
        # One runner every h metres on a 10 m road is D₀ = 1/(10h). The others sum
        # to (1/h)(Z + e) − K_ε(0), less the runner himself: the trapezoid rule
        # on the line, whose error e is O(h³) because K_ε is C¹ with jumps only in
        # K_ε'' (about 60 m⁻² in all), so |e| ≲ 60 h³ max|B₃|/3! ≈ 5e-7 at h = 0.01.
        # So D_i = D₀ − 1/(wZ) to a relative 1e-5 here, where the hard-edged Z
        # would be 22 % out.
        hh = 0.01
        x = collect(100.0:hh:200.0)
        N = length(x)
        ws = SimWorkspace(mε, cfg, c, N)
        ws.vfree .= 3.0
        UrbanRaceWaves._density_pass!(ws, mε, x, fill(3.0, N), L)
        D0 = 1 / (10hh)
        mid = findall(xi -> 110.0 < xi < 190.0, x)
        @test all(i -> isapprox(ws.dens[i], D0 - 1 / (10 * kernel_mass(mε)); rtol = 1e-5), mid)
    end

    @testset "a tie counts both ways under ε > 0, one way under ε = 0" begin
        x = [100.0, 100.0]
        for (m, symmetric) in ((m0, false), (mε, true))
            ws = SimWorkspace(m, cfg, c, 2)
            ws.vfree .= 3.0
            UrbanRaceWaves._density_pass!(ws, m, x, [3.0, 3.0], L)
            @test (ws.dens[1] == ws.dens[2]) == symmetric
            @test maximum(ws.dens) ≈ d / (40 * kernel_mass(m))     # one neighbour at K = 1
        end
    end

    @testset "under ε > 0, a runner not yet released is not a neighbour" begin
        # Every wave's front row starts at x = 0. A runner just past the line must
        # not count the front row of a wave still waiting.
        ws = SimWorkspace(mε, cfg, c, 2)
        ws.vfree .= 3.0
        ws.release .= [0.0, 50.0]
        x = [0.2, 0.0]
        UrbanRaceWaves._density_pass!(ws, mε, x, [3.0, 0.0], L, Val(:vital_space), 10.0)
        @test ws.dens[1] == 0.0 && ws.vG[1] == 3.0
        UrbanRaceWaves._density_pass!(ws, mε, x, [3.0, 0.0], L, Val(:vital_space), 60.0)
        @test ws.dens[1] > 0.0 && ws.vG[1] < 3.0
    end

    @testset "the delaying speed jumps under W = 0 and is continuous under W > 0" begin
        # Runner 1 at x = 100 with free speed 3; six faster runners at z = 1 keep
        # D_1 > 0 and are not slower; one slower runner (2 m/s) at offset s. As s
        # crosses an edge of the support, a fixed W = 0 holds v^l at 2 and then
        # jumps to 3; W > 0 fades it. This is the proof's case, measured.
        vl = vcat(3.0, fill(4.0, 6), 2.0)
        function v1(ws, m, s)
            x = vcat(100.0, fill(101.0, 6), 100.0 + s)
            UrbanRaceWaves._density_pass!(ws, m, x, vl, L)
            return (1 - ws.rho[1]) * 3.0 + ws.rho[1] * ws.vG[1]
        end
        mW = ModelSpec(Enriched(); kernel_ramp = 0.5, delay_fade = 1.0)
        wss = map((mε, mW)) do m
            ws = SimWorkspace(m, cfg, c, length(vl))
            ws.vfree .= vl
            ws.vfree[1] = 3.0
            ws
        end
        for edge in (d, -ε)
            @test abs(v1(wss[1], mε, edge - 1e-9) - v1(wss[1], mε, edge + 1e-9)) > 0.25  # ρ_1 (3 − 2) ≈ 0.30
            @test abs(v1(wss[2], mW, edge - 1e-9) - v1(wss[2], mW, edge + 1e-9)) < 1e-12
        end
        ss = range(-1.0, 5.0; length = 60_001)
        slope_max(ws, m) = maximum(abs.(diff([v1(ws, m, s) for s in ss]))) / step(ss)
        @test slope_max(wss[1], mε) > 1e3            # a jump, seen as a steep step
        @test slope_max(wss[2], mW) < 15.0           # Lipschitz, of order 1/W: ≈ 7 here
    end

    @testset "the fade changes nothing while the slower runners' weight is at least W" begin
        x = vcat(100.0, collect(100.5:0.25:103.5))
        N = length(x)
        vl = vcat(3.0, fill(1.0, N - 1))              # all much slower: Σw̃ ≈ 13·K e⁴·2 ≫ 1
        ws = SimWorkspace(mε, cfg, c, N)
        ws.vfree .= 3.0
        UrbanRaceWaves._density_pass!(ws, mε, x, vl, L)
        plain = ws.vG[1]
        mW = ModelSpec(Enriched(); kernel_ramp = 0.5, delay_fade = 1.0)
        wsW = SimWorkspace(mW, cfg, c, N)
        wsW.vfree .= 3.0
        UrbanRaceWaves._density_pass!(wsW, mW, x, vl, L)
        @test wsW.vG[1] ≈ plain rtol = 1e-14
        @test plain ≈ 1.0 rtol = 1e-14                # the weighted mean of equal speeds
    end

    @testset "ε = W = 0 is the pre-2026-10-13 law, bit for bit" begin
        # Pinned on main at 89baf17, before either parameter existed, by
        # scripts' own calls. Julia 1.13.0. A change here breaks every journal's
        # replay as well, which the journal's first-entry check would report.
        sc = silvestre_course()
        pop = sample_population(Xoshiro(11), 600)
        st = assign_start(Xoshiro(12), pop, WaveConfig(3, [0.3, 0.7], [15.0, 20.0]), sc;
                          start_speed = [3.34, 2.92, 2.50])
        cf = SimConfig(endtime = 9_000.0, sample_every = 8.0)
        r = simulate(m0, cf, sc, pop, st)
        @test r.n_unfinished == 0
        @test sum(r.net_time) === 2.355630474055822e6
        @test r.net_time[1:5] == [4039.9620286168397, 4371.186966297519, 4906.529889183091,
                                  4358.96303845313, 4887.185273010158]
        # and the continuous law runs the same race to the end, differently
        rW = simulate(ModelSpec(Enriched(); kernel_ramp = 0.5, delay_fade = 0.2), cf, sc, pop, st)
        @test rW.n_unfinished == 0
        @test rW.net_time != r.net_time
    end

    @testset "the journal fingerprint omits ε and W at 0, so old journals replay" begin
        fp(m) = (io = IOBuffer(); UrbanRaceWaves._fp(io, m); String(take!(io)))
        # verbatim, the model part of every enriched journal's fingerprint line
        @test fp(m0) == "ModelSpec(kind=Enriched();vital_length=4.0;kernel_decay=1.3;" *
                        "congestion_beta=2.2857142857142856;congestion_cap=1.0;rho_lo=0.375;" *
                        "rho_hi=0.625;weight_lo=0.4;weight_hi=0.8;speed_selectivity=0.5;" *
                        "n_slowest=5;memory_length=979.0;)"
        f1 = fp(ModelSpec(Enriched(); kernel_ramp = 0.5, delay_fade = 0.2))
        @test occursin("kernel_ramp=0.5;", f1) && occursin("delay_fade=0.2;", f1)
    end

    @testset "the ramped pass allocates nothing" begin
        mW = ModelSpec(Enriched(); kernel_ramp = 0.5, delay_fade = 1.0)
        N = 400
        pop = sample_population(Xoshiro(3), N)
        st = assign_start(Xoshiro(4), pop, WaveConfig(2, [0.5], [15.0]), c)
        ws = SimWorkspace(mW, cfg, c, N)
        x = collect(range(0.0, 60.0; length = N))
        v = zeros(N)
        vl = fill(2.5, N)
        UrbanRaceWaves._density_pass!(ws, mW, x, vl, L, Val(:vital_space), 1.0)
        @test (@allocated UrbanRaceWaves._density_pass!(ws, mW, x, vl, L, Val(:vital_space), 1.0)) == 0
        UrbanRaceWaves._speeds!(v, ws, mW, pop, st, 1.0, x, vl, L, L + 10.0, true, Val(:vital_space))
        @test (@allocated UrbanRaceWaves._speeds!(v, ws, mW, pop, st, 1.0, x, vl, L, L + 10.0,
                                              true, Val(:vital_space))) == 0
    end
end

@testset "§3 the start: the carried pace starts at the line" begin
    # pace_from_line = true is the paper's start since 2026-10-14. Until a
    # runner crosses, it moves at the original's start speed min(v̄, v̄₀), eq. (3), its
    # carried pace held there; the momentum law takes over at the line. false is the
    # start of every earlier run: the pace from 0 at the gun, behind the line too.
    c = flat_course()
    cfg = SimConfig(endtime = 9_000.0, sample_every = 8.0)
    law(line) = ModelSpec(Enriched(); kernel_ramp = 0.5, delay_fade = 0.01, pace_from_line = line)
    pop = sample_population(Xoshiro(21), 400)
    pop.slope_down_lin .= pop.slope_up_lin
    λ = law(true).memory_length

    @testset "a reused workspace gives the fresh workspace's race" begin
        # simulate resets the carried pace and the energy, so a race and then its
        # density-free reference on one workspace match two fresh workspaces bit for
        # bit. Before 2026-10-14 the reference inherited the race's final pace: a
        # race of 2000 on design 3 then read 266.9 s of time lost against 14.7 s.
        st = assign_start(Xoshiro(22), pop, WaveConfig(2, [0.5], [60.0]), c)
        for line in (false, true)
            m = law(line)
            fr = simulate(m, cfg, c, pop, st)
            ff = reference_run(m, cfg, c, pop, st)
            ws = SimWorkspace(m, cfg, c, pop.N)
            rr = simulate(m, cfg, c, pop, st; workspace = ws)
            rf = reference_run(m, cfg, c, pop, st; workspace = ws)
            @test isequal(rr.net_time, fr.net_time)
            @test isequal(rf.net_time, ff.net_time)
        end
    end

    @testset "within its wave's start speed, a runner is at its own pace from the line" begin
        # Flat course, density off, a start speed above every v̄: before the line
        # min(v̄, v̄₀) = v̄, and after it u = v̄ + ψ(v̄ − v̄) = v̄ exactly. So the line
        # start reproduces Baseline bit for bit at the calibrated λ, two waves and
        # their departures included. The start from rest does not, by minutes.
        st = assign_start(Xoshiro(23), pop, WaveConfig(2, [0.5], [60.0]), c; start_speed = 10.0)
        rB = simulate(ModelSpec(Baseline()), cfg, c, pop, st; density = false)
        rL = simulate(law(true), cfg, c, pop, st; density = false)
        r0 = simulate(law(false), cfg, c, pop, st; density = false)
        @test rL.net_time == rB.net_time
        @test rL.start_time == rB.start_time
        @test rL.wave_departure == rB.wave_departure
        @test minimum(r0.net_time .- rB.net_time) > 100.0      # 165 s here
    end

    @testset "a runner faster than its wave's start speed reaches its pace after the line" begin
        # Start speed 2.5 m/s, one wave. A runner at or below it crosses at its own
        # pace and matches Baseline bit for bit. A faster one crosses at 2.5 and its
        # pace relaxes in time, constant λ/v̄, so it loses λ(v̄ − v̄₀)/v̄² of net time;
        # the discrete steps and the crossing step move that by O(δt). Both laws move
        # it identically up to the step in which it crosses, so the crossing times
        # differ by less than one step.
        st = assign_start(Xoshiro(24), pop, WaveConfig(1), c; start_speed = 2.5)
        rB = simulate(ModelSpec(Baseline()), cfg, c, pop, st; density = false)
        rL = simulate(law(true), cfg, c, pop, st; density = false)
        slow = pop.baseline_speed .≤ 2.5
        @test count(slow) > 10 && count(.!slow) > 10
        @test rL.net_time[slow] == rB.net_time[slow]
        @test rL.start_time[slow] == rB.start_time[slow]
        @test maximum(abs.(rL.start_time .- rB.start_time)) < cfg.dt
        v = pop.baseline_speed[.!slow]
        excess = rL.net_time[.!slow] .- rB.net_time[.!slow]
        @test all(>(0), excess)
        @test maximum(abs.(excess .- λ .* (v .- 2.5) ./ v .^ 2)) < 1.0    # 0.30 s here
    end

    @testset "waiting changes nothing" begin
        # A second wave's net times do not depend on how long it waited. Under the
        # start from rest a waiting wave gains pace, by minutes over a long gap.
        w2 = assign_start(Xoshiro(22), pop, WaveConfig(2, [0.5], [60.0]), c).wave .== 2
        for line in (false, true)
            net(g) = simulate(law(line), cfg, c, pop,
                              assign_start(Xoshiro(22), pop, WaveConfig(2, [0.5], [g]), c);
                              density = false).net_time[w2]
            d = maximum(abs.(net(300.0) .- net(60.0)))
            if line
                @test d < 1e-6                                   # 9e-13 s here
            else
                @test d > 30.0                                   # 153 s here
            end
        end
    end

    @testset "Baseline refuses it; the fingerprint prints it only when set" begin
        @test_throws ArgumentError SimWorkspace(ModelSpec(Baseline(); pace_from_line = true), cfg, c, 2)
        fp(m) = (io = IOBuffer(); UrbanRaceWaves._fp(io, m); String(take!(io)))
        @test !occursin("pace_from_line", fp(law(false)))
        @test occursin("pace_from_line=true;", fp(law(true)))
    end

    @testset "the line start allocates nothing" begin
        m = law(true)
        N = pop.N
        st = assign_start(Xoshiro(4), pop, WaveConfig(2, [0.5], [15.0]), c)
        ws = SimWorkspace(m, cfg, c, N)
        x = collect(range(-20.0, 60.0; length = N))           # some behind the line
        v = zeros(N)
        vl = fill(2.5, N)
        L = racedistance(c)
        UrbanRaceWaves._speeds!(v, ws, m, pop, st, 1.0, x, vl, L, L + 10.0, true, Val(:vital_space))
        @test (@allocated UrbanRaceWaves._speeds!(v, ws, m, pop, st, 1.0, x, vl, L, L + 10.0,
                                              true, Val(:vital_space))) == 0
    end
end

@testset "§3 the start: each wave's start speed is the median of its runners" begin
    # wave_start_median = true is the paper's rule since 2026-10-14, for both
    # laws: a wave's maximum start speed v̄₀ʷ is the median own speed of the runners it
    # holds, after any mixing. false is 2.5 m/s for every wave, as before.
    c = flat_course()
    cfg = SimConfig(endtime = 9_000.0, sample_every = 8.0)
    field(rng, n) = (p = sample_population(rng, n); p.slope_down_lin .= p.slope_up_lin; p)
    pop = field(Xoshiro(21), 400)
    wc = WaveConfig(3, [0.3, 0.7], [15.0, 15.0])

    @testset "assign_start(; start_speed = :median)" begin
        st = assign_start(Xoshiro(25), pop, wc, c; start_speed = :median)
        first_of(s, r) = s.max_start_speed[findfirst(==(r), s.wave)]
        for r in 1:3
            mem = st.wave .== r
            @test all(==(median(pop.baseline_speed[mem])), st.max_start_speed[mem])
        end
        @test first_of(st, 1) > first_of(st, 2) > first_of(st, 3)   # a faster wave starts faster
        # with a mixture, over the runners each wave actually holds
        Π = exchange_mixture(wave_sizes(wc, pop.N), 20)
        sm = assign_start(Xoshiro(25), pop, wc, c; mixture = Π, start_speed = :median)
        @test sm.wave != st.wave
        for r in 1:3
            mem = sm.wave .== r
            @test all(==(median(pop.baseline_speed[mem])), sm.max_start_speed[mem])
        end
        @test_throws ArgumentError assign_start(Xoshiro(25), pop, wc, c; start_speed = :mean)
        @test all(==(2.5), assign_start(Xoshiro(25), pop, wc, c).max_start_speed)   # the default
    end

    @testset "the law carries it to the start that evaluate and objective_reference build" begin
        for m in (ModelSpec(Baseline(); wave_start_median = true),
                  ModelSpec(Enriched(); kernel_ramp = 0.5, delay_fade = 0.01,
                            pace_from_line = true, wave_start_median = true))
            # the enriched law takes the median over the speeds its pacing profile
            # starts the runners at; with a steady field that is the plain median
            @test UrbanRaceWaves._start_speed_kw(m) ==
                  (m isa ModelSpec{Enriched} ? (start_speed = :median, paced = true) :
                                               (start_speed = :median,))
            # objective_reference at seed 1 is the hand-built one-wave race at :median, bit for bit
            xspec, spec = CrossingSpec(), ObjectiveSpec()
            ref = objective_reference(m, cfg, c, 400, xspec, spec; seed = 1, population = field)
            p1 = field(Xoshiro(1), 400)
            st = assign_start(Xoshiro(1), p1, WaveConfig(1), c; start_speed = :median)
            @test all(==(median(p1.baseline_speed)), st.max_start_speed)
            free = simulate(m, cfg, c, p1, st; density = false)
            f = CrossingField(m, c, xspec)
            race = simulate(m, cfg, c, p1, st; reference_net_time = free.net_time, crossings = f)
            @test ref.T_lost === time_lost_per_runner(race, free)
            @test ref.T_span === total_time(race)
        end
        @test isempty(UrbanRaceWaves._start_speed_kw(ModelSpec(Enriched())))
        @test SimWorkspace(ModelSpec(Baseline(); wave_start_median = true), cfg, c, 2) isa SimWorkspace
        fp(m) = (io = IOBuffer(); UrbanRaceWaves._fp(io, m); String(take!(io)))
        @test !occursin("wave_start_median", fp(ModelSpec(Enriched())))
        @test occursin("wave_start_median=true;", fp(ModelSpec(Baseline(); wave_start_median = true)))
    end
end
