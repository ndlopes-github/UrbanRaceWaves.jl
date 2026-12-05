@testset "pacing types (src/pacing.jl)" begin

    @testset "speed_moments are the field distribution's, exactly" begin
        # one bin, :left: every runner finishes in exactly 30 minutes
        μ, s = speed_moments(; counts = [5], first_bin = 30, bin_edge = :left)
        @test μ == 10_000 / 1800 && s == 0.0
        # one bin, :mid: Q is linear from 30 to 30.5 minutes, so E[1/Q] = 2 ln(30.5/30)
        μ, s = speed_moments(; counts = [5], first_bin = 30, bin_edge = :mid)
        @test μ ≈ (10_000 / 60) * 2 * log(30.5 / 30) rtol = 1e-14
        @test s ≈ sqrt((10_000 / 60)^2 * 2 * (1 / 30 - 1 / 30.5) - μ^2) rtol = 1e-10
        # the published field: against a large sample of the sampler itself
        μ, s = speed_moments()
        @test (round(μ; digits = 3), round(s; digits = 3)) == (2.92, 0.633)
        v = sample_population(Xoshiro(99), 400_000).baseline_speed
        @test abs(mean(v) - μ) < 4 * s / sqrt(length(v))
        @test std(v) ≈ s rtol = 0.01
        # an organizer's field standardises by its own histogram
        @test speed_moments(published_field()) == speed_moments()
        f = finish_time_field([1800.0, 2400.0, 2460.0, 3000.0]; distance_m = 8_000)
        @test speed_moments(f) == speed_moments(; distance_m = 8_000, bin_edge = :mid,
                                                counts = f.counts, first_bin = f.first_bin)
        # an empty bin inside the range is harmless
        @test all(isfinite, speed_moments(; counts = [3, 0, 4], first_bin = 40, bin_edge = :mid))
    end

    @testset "PacingSpec refuses what cannot be a pacing rule" begin
        p = published_pacing()
        @test (p.share_increasing, p.c, p.kappa, p.sigma, p.kappa_delta, p.cap) ==
              (0.10, -0.27, 1.0, 0.0275, 0.3, 0.10)
        @test (p.mean_speed, p.sd_speed) == speed_moments()
        @test_throws ArgumentError PacingSpec(mean_speed = 0.0, sd_speed = 1.0)
        @test_throws ArgumentError PacingSpec(mean_speed = 3.0, sd_speed = 0.0)
        @test_throws ArgumentError PacingSpec(mean_speed = 3.0, sd_speed = 1.0, share_increasing = 1.0)
        @test_throws ArgumentError PacingSpec(mean_speed = 3.0, sd_speed = 1.0, sigma = 0.0)
        @test_throws ArgumentError PacingSpec(mean_speed = 3.0, sd_speed = 1.0, cap = 1.0)
        @test_throws ArgumentError PacingSpec(mean_speed = 3.0, sd_speed = 1.0, kappa = Inf)
    end

    @testset "the type probabilities are the logistic rule" begin
        p = published_pacing()
        for z in (-2.0, -0.5, 0.0, 1.3)
            d, i, st = pacing_type_probabilities(p, p.mean_speed + z * p.sd_speed)
            @test d ≈ 0.90 / (1 + exp(-(-0.27 - z))) rtol = 1e-12
            @test i == 0.10
            @test d + i + st ≈ 1.0 && st ≥ 0
        end
        # faster runners are less often decreasing
        @test issorted([pacing_type_probabilities(p, v)[1] for v in 1.5:0.1:5.5]; rev = true)
        # κ = 0: the type does not depend on speed
        q = PacingSpec(; mean_speed = p.mean_speed, sd_speed = p.sd_speed, kappa = 0.0)
        @test pacing_type_probabilities(q, 1.8)[1] == pacing_type_probabilities(q, 5.0)[1]
    end

    @testset "draw_pacing! draws the shares, the cap and the median it is set to" begin
        p = published_pacing()
        pop = sample_population(Xoshiro(5), 200_000)
        draw_pacing!(Xoshiro(6), pop, p)
        δ = pop.pacing
        n = length(δ)
        # the shares the rule implies on this field: 0.406 decreasing, 0.10 increasing
        expect = mean(pacing_type_probabilities(p, v)[1] for v in pop.baseline_speed)
        @test abs(mean(δ .> 0) - expect) < 4 * sqrt(expect * (1 - expect) / n)
        @test abs(mean(δ .< 0) - 0.10) < 4 * sqrt(0.09 / n)
        @test 0.40 < mean(δ .> 0) < 0.415
        # the cap holds, with no atom on it: the draw is redrawn, not clipped
        @test maximum(abs, δ) ≤ 0.10
        @test count(==(0.10), abs.(δ)) == 0
        # the default scale, sigma_δ = 0.0275, gives a non-steady median of 0.0202 (10⁶ runners);
        # the field of the paper uses 0.031 (`paper_field`, tested in test/organizer.jl)
        @test median(abs.(filter(!iszero, δ))) ≈ 0.0202 atol = 0.0005
        # at the authors' first scale, 0.0665, the cap binds for the slowest
        # runners (scale 0.121 at z = −2): it still holds, by redrawing, with no atom
        w = draw_pacing!(Xoshiro(6), deepcopy(pop), published_pacing(; sigma = 0.0665)).pacing
        @test maximum(abs, w) ≤ 0.10 && maximum(abs, w) > 0.099
        @test count(==(0.10), abs.(w)) == 0
        @test median(abs.(filter(!iszero, w))) ≈ 0.039 atol = 0.0005
        # slower runners drift more
        nz = findall(!iszero, δ)
        slow = filter(i -> pop.baseline_speed[i] < 2.3, nz)
        fast = filter(i -> pop.baseline_speed[i] > 3.6, nz)
        @test mean(abs.(δ[slow])) > mean(abs.(δ[fast]))
        # reproducible
        q = deepcopy(pop)
        draw_pacing!(Xoshiro(6), q, p)
        @test q.pacing == δ
    end

    @testset "a PacedField has the field's runners, number for number" begin
        pf = PacedField(sample_population, published_pacing())
        a = pf(Xoshiro(17), 3_000)
        b = sample_population(Xoshiro(17), 3_000)
        @test a.baseline_speed == b.baseline_speed
        @test a.slope_up_lin == b.slope_up_lin && a.slope_down_lin == b.slope_down_lin
        @test all(iszero, b.pacing) && any(!iszero, a.pacing)
        @test pf(Xoshiro(17), 3_000).pacing == a.pacing             # the seed draws the pacing too
        @test pf(Xoshiro(18), 3_000).pacing != a.pacing
        # the journal fingerprint sees the field and every pacing setting
        io = IOBuffer(); UrbanRaceWaves._fp(io, pf); fp = String(take!(io))
        @test occursin("field=sample_population", fp) && occursin("sigma=0.0275;", fp)
        @test occursin("c=-0.27;", fp)
    end
end
