# Version 11.14 of the paper (2026-11-14/18): the plateau kernel of reach d_K,
# the start without momentum, and the harmonic window speed of the crossing counts.

@testset "11.14: the plateau kernel, no momentum, the harmonic window speed" begin

    mε = ModelSpec(Enriched(); kernel_ramp = 0.5)                       # the exponential kernel
    mP = ModelSpec(Enriched(); kernel_ramp = 0.5, kernel_reach = 5.5, kernel_taper = 2.5)
    dK, ℓf, ℓb = mP.kernel_reach, mP.kernel_taper, mP.kernel_ramp
    H(t) = t ≤ 0 ? 0.0 : (t ≥ 1 ? 1.0 : 3t^2 - 2t^3)
    c = flat_course()                                                    # 10 m wide
    L = racedistance(c)
    cfg = SimConfig()

    @testset "K is 1 on [0, d_K − ℓ_f], C¹ at its four knots, zero off [−ℓ_b, d_K]" begin
        @test kernel_reach(mP) == 5.5 && kernel_reach(mε) == mε.vital_length
        @test all(z -> kernel(mP, z) == 1.0, range(0.0, dK - ℓf; length = 101))
        @test kernel(mP, -ℓb) == 0.0 && kernel(mP, dK) == 0.0
        @test kernel(mP, -ℓb - 1e-9) == 0.0 && kernel(mP, dK + 1e-9) == 0.0
        @test kernel(mP, -ℓb + 1e-3) > 0.0 && kernel(mP, dK - 1e-3) > 0.0
        @test all(z -> kernel(mP, z) ≈ H(1 + z / ℓb) * H((dK - z) / ℓf), range(-1.0, 6.0; length = 701))
        # the two weights the paper quotes, 0.65 at 4 m and 0.10 at 5 m
        @test kernel(mP, 4.0) ≈ 0.648 atol = 1e-12
        @test kernel(mP, 5.0) ≈ 0.104 atol = 1e-12
        @test kernel(mP, -0.25) ≈ 0.5
        # One-sided difference quotients agree at every knot: K' is continuous, and
        # |K''| ≤ 6/ℓ_b² = 24 m⁻², so they differ by O(h·24).
        h = 1e-7
        for knot in (-ℓb, 0.0, dK - ℓf, dK)
            left = (kernel(mP, knot) - kernel(mP, knot - h)) / h
            right = (kernel(mP, knot + h) - kernel(mP, knot)) / h
            @test abs(left - right) < 1e-4
        end
        # |K'| ≤ 3/(2ℓ_b) = 3 m⁻¹, reached in the middle of the ramp behind
        zs = range(-1.0, 6.0; length = 70_001)
        slopes = abs.(diff(kernel.(Ref(mP), zs))) ./ step(zs)
        @test maximum(slopes) ≤ 3.0 + 1e-9
        @test maximum(slopes) ≈ 3.0 rtol = 1e-6
    end

    @testset "its mass is ℓ_b/2 + (d_K − ℓ_f) + ℓ_f/2 = 4.5 m" begin
        @test kernel_mass(mP) == 4.5
        n = 200_000
        hq = (dK + ℓb) / n
        Zq = hq * sum(kernel(mP, -ℓb + (k - 0.5) * hq) for k in 1:n)      # midpoint rule
        @test kernel_mass(mP) ≈ Zq rtol = 1e-9
    end

    @testset "without the two fields the kernel is the exponential one, bit for bit" begin
        d, ℓ, ε = mε.vital_length, mε.kernel_decay, mε.kernel_ramp
        R = UrbanRaceWaves._ramp                                 # the expression of every earlier run
        old(z) = exp(-z / ℓ) * R(1.0 + z * (1 / ε)) * R((d - z) * (1 / ε))
        @test all(z -> kernel(mε, z) === old(z), range(-ε + 1e-6, d - 1e-6; length = 2001))
        @test kernel_mass(mε) ≈ 1.508583098099 rtol = 1e-12
        fp(m) = sprint(UrbanRaceWaves._fp, m)
        @test !occursin("kernel_reach", fp(mε)) && !occursin("kernel_taper", fp(mε))
        @test occursin("kernel_reach=5.5;", fp(mP)) && occursin("kernel_taper=2.5;", fp(mP))
    end

    @testset "range checks" begin
        E(; kw...) = SimWorkspace(ModelSpec(Enriched(); kw...), cfg, c, 2)
        @test_throws ArgumentError E(kernel_reach = 5.5, kernel_ramp = 0.5)             # no taper
        @test_throws ArgumentError E(kernel_reach = 5.5, kernel_taper = 2.5)            # no ramp behind
        @test_throws ArgumentError E(kernel_reach = 2.0, kernel_taper = 2.5, kernel_ramp = 0.5)
        @test_throws ArgumentError SimWorkspace(ModelSpec(Baseline(); kernel_reach = 5.5,
                                                          kernel_taper = 2.5), cfg, c, 2)
        @test_throws ArgumentError SimWorkspace(mP, SimConfig(finish_margin = 5.0), c, 2)
        @test E(kernel_reach = 2.5, kernel_taper = 2.5, kernel_ramp = 0.5) isa SimWorkspace
    end

    @testset "a uniform field returns D₀, less the runner himself" begin
        # As for the exponential kernel (test/enriched.jl): one runner every h metres
        # on a 10 m road is D₀ = 1/(10h); the others sum to (1/h)(Z + e) − K(0), the
        # trapezoid rule with e = O(h³) since K is C¹. The window ahead has area
        # A = 10·d_K, so D_i = (d_K/(A Z))·Σ K = D₀ − 1/(10 Z).
        hh = 0.01
        x = collect(100.0:hh:200.0)
        N = length(x)
        ws = SimWorkspace(mP, cfg, c, N)
        ws.vfree .= 3.0
        UrbanRaceWaves._density_pass!(ws, mP, x, fill(3.0, N), L)
        D0 = 1 / (10hh)
        mid = findall(xi -> 110.0 < xi < 190.0, x)
        @test all(i -> isapprox(ws.dens[i], D0 - 1 / (10 * 4.5); rtol = 1e-6), mid)
    end

    @testset "neighbours: in full to 3 m, tapered to 5.5 m, none beyond" begin
        dens(z) = begin
            ws = SimWorkspace(mP, cfg, c, 2)
            ws.vfree .= 3.0
            UrbanRaceWaves._density_pass!(ws, mP, [100.0, 100.0 + z], [3.0, 3.0], L)
            ws.dens[1]
        end
        one = dK / (10 * dK * 4.5)                        # one neighbour at K = 1
        @test dens(1.0) ≈ one && dens(3.0) ≈ one
        @test dens(4.0) ≈ 0.648 * one
        @test dens(5.0) ≈ 0.104 * one
        @test dens(5.5) == 0.0 && dens(6.0) == 0.0
        @test dens(-0.25) ≈ 0.5 * one && dens(-0.5) == 0.0
        # the delaying speed reads the same kernel: a slower runner at 5 m, beyond
        # the exponential kernel's reach, now delays
        mW = ModelSpec(Enriched(); kernel_ramp = 0.5, delay_fade = 0.01,
                       kernel_reach = 5.5, kernel_taper = 2.5)
        ws = SimWorkspace(mW, cfg, c, 2)
        ws.vfree .= 3.0
        UrbanRaceWaves._density_pass!(ws, mW, [100.0, 105.0], [3.0, 2.0], L)
        @test ws.vG[1] ≈ 2.0 && ws.dens[1] > 0
        UrbanRaceWaves._density_pass!(ws, mW, [100.0, 105.5], [3.0, 2.0], L)
        @test ws.vG[1] == 3.0 && ws.dens[1] == 0.0
    end

    @testset "the plateau sweep allocates nothing" begin
        x = collect(range(0.0, 500.0; length = 2000))
        ws = SimWorkspace(mP, cfg, c, 2000)
        ws.vfree .= 3.0
        v = fill(3.0, 2000)
        UrbanRaceWaves._density_pass!(ws, mP, x, v, L)
        @test (@allocated UrbanRaceWaves._density_pass!(ws, mP, x, v, L)) == 0
    end

    @testset "no momentum: the free speed is the target from the line on" begin
        # memory_length = 0 gives ψ = 0, so u = target at every step past the line,
        # and pace_from_line holds the start speed behind it. On a flat course with
        # the density off and a start speed above every runner's, each runner runs
        # at v̄π(x/L) from release: the published law with the pacing profile.
        law = ModelSpec(Enriched(); kernel_ramp = 0.5, delay_fade = 0.01, pace_from_line = true,
                        memory_length = 0.0, kernel_reach = 5.5, kernel_taper = 2.5)
        @test UrbanRaceWaves.momentum_retention(law, 3.0, 0.4) == 0.0
        pop = sample_population(Xoshiro(7), 300)
        pop.slope_down_lin .= pop.slope_up_lin
        st = assign_start(Xoshiro(8), pop, WaveConfig(1), c; start_speed = 10.0)
        rB = simulate(ModelSpec(Baseline()), cfg, c, pop, st; density = false)
        rE = simulate(law, cfg, c, pop, st; density = false)
        @test rE.net_time == rB.net_time                 # unpaced: Baseline bit for bit
        # A runner faster than its wave's start speed: capped before the line only.
        st2 = assign_start(Xoshiro(8), pop, WaveConfig(1), c; start_speed = 2.5)
        r2B = simulate(ModelSpec(Baseline()), cfg, c, pop, st2; density = false)
        r2E = simulate(law, cfg, c, pop, st2; density = false)
        fin = findall(isfinite, r2B.net_time)
        @test maximum(abs.(r2E.net_time[fin] .- r2B.net_time[fin])) ≤ cfg.dt
    end

    @testset "the harmonic window speed" begin
        m = ModelSpec(Enriched())
        xa = CrossingSpec()
        xh = CrossingSpec(harmonic_speed = true)
        fpx(x) = sprint(UrbanRaceWaves._fp, x)
        @test !occursin("harmonic_speed", fpx(xa)) && occursin("harmonic_speed=true;", fpx(xh))
        # equal speeds: the two means agree
        fa = CrossingField(m, c, xa); fh = CrossingField(m, c, xh)
        for i in 1:36
            record_crossing!(fa, 100, 10.0 + 0.05 * i, 3.0)
            record_crossing!(fh, 100, 10.0 + 0.05 * i, 3.0)
        end
        @test fh.peak_hard[100] ≈ fa.peak_hard[100] rtol = 1e-14
        @test fh.peak_mild[100] ≈ fa.peak_mild[100] rtol = 1e-14
        # unequal speeds: B = Σ(1/v)/(ρ w Δt), at least the arithmetic one
        fa = CrossingField(m, c, xa); fh = CrossingField(m, c, xh)
        vs = [2.0, 4.0, 2.0, 4.0, 3.0, 5.0]
        for (i, v) in enumerate(vs)
            record_crossing!(fa, 50, 20.0 + 0.1 * i, v)
            record_crossing!(fh, 50, 20.0 + 0.1 * i, v)
        end
        w = width(c, fa.centres[50])
        @test fh.peak_hard[50] ≈ sum(1 ./ vs) / (xh.rho_hard * w * xh.dt_hard)
        @test fa.peak_hard[50] ≈ length(vs) / (xa.rho_hard * w * (sum(vs) / length(vs)) * xa.dt_hard)
        @test fh.peak_hard[50] > fa.peak_hard[50]
        @test fh.peak_mild[50] ≈ sum(1 ./ vs) / (xh.rho_mild * w * xh.dt_mild)
        # a whole race: window by window the harmonic ratio is at least the arithmetic
        pop = sample_population(Xoshiro(3), 400)
        st = assign_start(Xoshiro(4), pop, WaveConfig(1), c)
        ga = CrossingField(m, c, xa); gh = CrossingField(m, c, xh)
        simulate(m, cfg, c, pop, st; crossings = ga)
        simulate(m, cfg, c, pop, st; crossings = gh)
        @test all(gh.peak_hard .≥ ga.peak_hard .* (1 - 1e-12))
        @test all(gh.peak_mild .≥ ga.peak_mild .* (1 - 1e-12))
        @test bmax(gh) > bmax(ga)
    end
end
