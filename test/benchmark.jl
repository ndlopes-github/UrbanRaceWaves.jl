@testset "the Table 8–9 benchmark harness" begin

    m = ModelSpec(Baseline())
    spec = ObjectiveSpec(Kmax = 5)

    @testset "published rows convert into this model's terms" begin
        for t in (8, 9)
            cs = published_configs(t)
            @test length(cs) == 8
            @test all(c -> c.table == t, cs)
            @test allunique(c.row for c in cs)
            @test issorted([c.row for c in cs])
            for c in cs
                @test c.wave.K == (t == 8 ? 3 : 4)
                @test length(c.wave.q) == c.wave.K - 1
                @test length(c.wave.g) == c.wave.K - 1
                @test issorted(c.wave.q, lt = <=)
                @test all(>(0), c.wave.g)
                @test 0 ≤ c.p ≤ 1
                @test size(c.mixture) == (c.wave.K, c.wave.K)
                @test sum(c.mixture) == 10_000          # the published field size
                @test c.tlpr > 0 && c.total_time > 0 && c.metric > 0
            end
        end
        @test_throws ArgumentError published_configs(8; dir = mktempdir())
    end

    @testset "g is the published gap, and the departures are predicted" begin
        # The paper now times g from the last runner of wave r crossing the
        # line to the first of wave r+1 starting -- the original paper's own
        # convention -- so the two are the same quantity and the conversion
        # reads g straight from the gap column.
        #
        # This inverts what used to be asserted here. The old reading took g as
        # the separation between DEPARTURES and derived it from the wdt column,
        # because a gap labelled 1 s went with departures 117 s apart. Under the
        # clearance reading the simulator produces those departures rather than
        # being told them, which turns the wdt column from an input into a check.
        c = first(published_configs(8))
        @test c.gap_label == 1.0
        @test c.wave.g == [1.0, 1.0]
        @test all(==(c.gap_label), c.wave.g)
        c300 = published_configs(8)[2]
        @test c300.gap_label == 300.0
        @test c300.wave.g == [300.0, 300.0]
        for t in (8, 9), c in published_configs(t)
            @test all(==(c.gap_label), c.wave.g)
            @test length(c.wave.g) == c.wave.K - 1
        end
    end

    @testset "q comes from the ability groups, not the wave sizes" begin
        # They coincide wherever the mixture is symmetric — 97 of the 100
        # published rows — and differ exactly at Table 9 rows 6–8, whose columns
        # are 2500 each while their rows are 2300/2400/2300/3000. Taking q from
        # the rows there would misreport the split for a reason that is an
        # artefact of the anomaly rather than a property of q.
        cs = published_configs(9)
        for c in cs
            @test vec(sum(c.mixture, dims = 1)) == fill(2500, 4)   # groups, always
            @test c.wave.q == [0.25, 0.5, 0.75]
            @test wave_shares(c.wave) ≈ fill(0.25, 4)
            @test feasible(c.wave, spec, 10_000).min_share          # quarters clear δ_q
        end
        anomalous = [c for c in cs if c.row in (6, 7, 8)]
        @test all(c -> vec(sum(c.mixture, dims = 2)) == [2300, 2400, 2300, 3000], anomalous)
        normal = [c for c in cs if c.row ≤ 5]
        @test all(c -> vec(sum(c.mixture, dims = 2)) == fill(2500, 4), normal)
    end

    @testset "the published splits are in Θ; the 1 s rows fail the gap floor" begin
        # This REVERSES what used to be asserted here, and the reversal is the
        # retraction of the lattice. q and g are continuous — the 5 % and 15 s
        # grids survive only as a documented fallback — so Table 8's thirds
        # (shares 1/3) and Table 9's quarters (shares 1/4) are both admissible,
        # being far above the floor δ_q = 0.05. Nothing about the split excludes
        # them.
        #
        # What does exclude a row is the gap floor. Under the clearance
        # definition g IS the published gap, so a row labelled 1 s carries
        # g = 1 s < gmin = 15 s. Under the old departure-separation reading it
        # carried 117 s and sat comfortably inside the range, so this bound was
        # never tested by these rows before.
        for t in (8, 9), c in published_configs(t)
            f = feasible(c.wave, spec, 10_000)
            @test f.wave_count
            @test f.quantiles_ordered
            @test f.min_share                           # the split is never the problem
            @test f.gaps_in_range == (c.gap_label ≥ spec.gmin)
            @test f.ok == (c.gap_label ≥ spec.gmin)     # and the gap always is
        end
        # Concretely: rows 1, 3 and 6 are the 1 s rows in both tables, and they
        # are exactly the inadmissible ones.
        for t in (8, 9)
            cs = published_configs(t)
            @test [c.row for c in cs if c.gap_label == 1.0] == [1, 3, 6]
            @test [c.row for c in cs if !feasible(c.wave, spec, 10_000).ok] == [1, 3, 6]
        end
    end

    @testset "project_to_theta moves only what is out of bounds" begin
        for t in (8, 9), c in published_configs(t)
            pr = project_to_theta(c.wave, spec)
            @test pr.K == c.wave.K
            @test feasible(pr, spec, 10_000).ok
            @test pr.q == c.wave.q                 # the split was admissible already
            if c.gap_label ≥ spec.gmin
                @test pr == c.wave                 # a fixed point: nothing to snap to
            else
                @test all(==(spec.gmin), pr.g)     # only the gap floor bites
            end
        end
        # gaps are clamped at both ends
        wide = WaveConfig(3, [0.3, 0.7], [spec.gmin - 5, spec.gmax + 100])
        @test project_to_theta(wide, spec).g == [spec.gmin, spec.gmax]
        @test project_to_theta(wide, spec).q == [0.3, 0.7]
        # a share below the floor is lifted by the smallest Euclidean step in the
        # SHARES: (0.01, 0.49, 0.50) -> (0.05, 0.47, 0.48), the deficient wave
        # gaining 0.04 and each of the others giving up 0.02.
        thin = WaveConfig(3, [0.01, 0.50], [60.0, 60.0])
        pt = project_to_theta(thin, spec)
        @test wave_shares(pt) ≈ [0.05, 0.47, 0.48] atol = 1e-9
        @test sum(wave_shares(pt)) ≈ 1.0
        @test minimum(wave_shares(pt)) ≥ spec.delta_q - 1e-12
        @test feasible(pt, spec, 10_000).ok
        @test pt.g == [60.0, 60.0]                 # an in-range gap is untouched
        # off-lattice values are NOT moved, because there is no lattice
        odd = WaveConfig(3, [0.3333, 0.6666], [137.0, 213.0])
        @test project_to_theta(odd, spec) == odd
        inside = WaveConfig(3, [0.25, 0.75], [120.0, 180.0])
        @test project_to_theta(inside, spec) == inside
        @test project_to_theta(WaveConfig(1), spec) == WaveConfig(1)
        # a wave count that cannot meet the floor at all is a property of the
        # spec, not something a projection can repair
        narrow = ObjectiveSpec(Kmax = 5, delta_q = 0.4)
        @test_throws ArgumentError project_to_theta(WaveConfig(3, [0.01, 0.50],
                                                              [60.0, 60.0]), narrow)
    end

    @testset "scale_mixture moves a count matrix between field sizes" begin
        # A count matrix is N-specific and a percentage matrix is not, which is
        # the paper's argument for percentages — and this is where it bites:
        # the published mixtures are counts at N = 10⁴ and mean nothing at any
        # other field size until rescaled.
        Π = [2333 500 500; 500 2333 500; 500 500 2334]
        for groups in ([667, 666, 667], [1000, 1000, 1000], [350, 300, 350])
            s = scale_mixture(Π, groups)
            @test vec(sum(s, dims = 1)) == groups     # exact, by largest remainder
            @test all(≥(0), s)
            @test sum(s) == sum(groups)
        end
        # proportions are preserved: the off-diagonal share survives rescaling
        s = scale_mixture(Π, [667, 666, 667])
        off(A) = sum(A[w, g] for w in axes(A, 1), g in axes(A, 2) if w != g) / sum(A)
        @test off(s) ≈ off(Π) atol = 0.01
        # an unmixed matrix stays unmixed
        d = scale_mixture([100 0 0; 0 100 0; 0 0 100], [7, 8, 9])
        @test d == [7 0 0; 0 8 0; 0 0 9]
        @test_throws ArgumentError scale_mixture(Π, [1, 2])
        @test_throws ArgumentError scale_mixture([1 2; 3 4; 5 6], [1, 2])
    end

    @testset "m is the scenario index, on a grid of 5 and capped at 50 % foreign" begin
        # The paper indexes the mixture sweep on the exchange count m, in
        # whole multiples of 5, capped so that no wave is more than half foreign:
        # (K−1)m ≤ n_w/2 for every w. p = mK(K−1)/N survives as the readable
        # label, which is why it is reported and not searched over.
        N = 10_000
        wc = WaveConfig(3, [1/3, 2/3], [120.0, 120.0])
        sizes = wave_sizes(wc, N)
        @test sum(sizes) == N

        mm = m_max(wc, N)
        @test mm % 5 == 0
        @test 2 * (wc.K - 1) * mm ≤ minimum(sizes)
        @test 2 * (wc.K - 1) * (mm + 5) > minimum(sizes)     # and it is the largest
        @test m_max(WaveConfig(1), N) == 0

        # at the cap no wave is more than half foreign ...
        Π = exchange_mixture(sizes, mm)
        for w in 1:wc.K
            foreign = sum(Π[w, g] for g in 1:wc.K if g != w)
            @test 2 * foreign ≤ sum(Π[w, :])
        end
        @test vec(sum(Π, dims = 1)) == sizes                 # columns: ability groups
        @test vec(sum(Π, dims = 2)) == sizes                 # rows: wave sizes
        # ... and one step past it the guard fires, while the diagonal is still
        # positive — i.e. the new guard is strictly tighter than the old one,
        # which only refused a negative diagonal.
        @test_throws ArgumentError exchange_mixture(sizes, mm + 5)
        @test minimum(sizes) - (wc.K - 1) * (mm + 5) > 0
        @test_throws ArgumentError exchange_mixture(sizes, -1)

        # mixture_at is the m-indexed constructor and rejects, rather than
        # rounds, anything off the grid of 5 or past the cap
        Πa, ma, pa = mixture_at(wc, N, 250)
        @test ma == 250
        @test pa == displaced_fraction(wc, N, 250)
        @test pa ≈ 250 * 3 * 2 / N
        @test sum(Πa[w, g] for w in 1:3, g in 1:3 if w != g) == 250 * 3 * 2
        @test vec(sum(Πa, dims = 1)) == sizes
        @test_throws ArgumentError mixture_at(wc, N, 251)
        @test_throws ArgumentError mixture_at(wc, N, mm + 5)
        @test_throws ArgumentError mixture_at(wc, N, -5)
        Πz, mz, pz = mixture_at(wc, N, 0)
        @test mz == 0 && pz == 0.0
        @test [Πz[w, w] for w in 1:3] == sizes
        @test sum(Πz) == N
        @test displaced_fraction(WaveConfig(1), N, 0) == 0.0
        @test_throws ArgumentError displaced_fraction(wc, 0, 5)

        # mixture_for converts a TARGET p to the nearest admissible m, and
        # reports what it actually realised rather than what was asked for
        step = 5 * wc.K * (wc.K - 1) / N
        for p in (0.0, 0.05, 0.1, 0.2, 0.3)
            Πp, mp, pr = mixture_for(wc, N, p)
            @test mp % 5 == 0
            @test 0 ≤ mp ≤ mm
            @test pr == displaced_fraction(wc, N, mp)
            @test abs(pr - p) ≤ step / 2 + 1e-12            # within half a step
            @test vec(sum(Πp, dims = 1)) == sizes
        end
        @test mixture_for(wc, N, 0.0)[2] == 0
        # a target past the 50 % cap is clamped, and the realised p says so
        _, mc, pc = mixture_for(wc, N, 1.0)
        @test mc == mm
        @test pc < 1.0
        @test_throws ArgumentError mixture_for(wc, N, 1.5)
        @test_throws ArgumentError mixture_for(wc, N, -0.1)
        @test mixture_for(WaveConfig(1), N, 0.0) == (reshape([N], 1, 1), 0, 0.0)
    end

    @testset "a mixture matrix preserves wave sizes; a mixing probability does not" begin
        # The published mixtures are symmetric exchanges: wave sizes come out
        # exactly as configured. The nominal `mixing` probability re-draws each
        # runner uniformly and therefore does not preserve them, which is why it
        # cannot reproduce a published row.
        N = 3_000
        course = silvestre_course()
        pop = sample_population(Xoshiro(1), N)
        c = published_configs(8)[6]                  # the p = 0.2 row
        Π = scale_mixture(c.mixture, wave_sizes(c.wave, N))
        st = assign_start(Xoshiro(2), pop, c.wave, course; mixture = Π)
        @test [count(==(w), st.wave) for w in 1:3] == vec(sum(Π, dims = 2))
        # and the displaced fraction is the matrix's own off-diagonal share
        st0 = assign_start(Xoshiro(2), pop, c.wave, course)
        moved = count(i -> st.wave[i] != st0.wave[i], 1:N) / N
        @test moved ≈ sum(Π[w, g] for w in 1:3, g in 1:3 if w != g) / N atol = 0.02
        # the probability route does not hold sizes
        stp = assign_start(Xoshiro(2), pop, c.wave, course; mixing = 0.3)
        @test [count(==(w), stp.wave) for w in 1:3] != wave_sizes(c.wave, N)
        # a mixture whose columns do not match the groups is refused rather than
        # silently reinterpreted
        @test_throws ArgumentError assign_start(Xoshiro(2), pop, c.wave, course;
                                                mixture = c.mixture)   # N = 10⁴ counts
        @test_throws ArgumentError assign_start(Xoshiro(2), pop, c.wave, course;
                                                mixture = zeros(Int, 2, 2))
    end

    @testset "nominal_mixing inverts the realised-misplacement relation" begin
        # I7: a uniform re-draw over K waves can return a runner to their own
        # wave, so realised misplacement is mixing·(1 − 1/K).
        for K in 2:6, p in (0.0, 0.05, 0.2)
            mix = nominal_mixing(p, K)
            @test mix * (1 - 1 / K) ≈ p atol = 1e-12
            @test 0 ≤ mix ≤ 1
        end
        @test nominal_mixing(0.1, 2) ≈ 0.2           # half is lost at K = 2
        @test nominal_mixing(0.0, 1) == 0.0
        @test_throws ArgumentError nominal_mixing(0.9, 2)   # above (K−1)/K
        @test_throws ArgumentError nominal_mixing(0.1, 1)   # one wave cannot mix
        @test_throws ArgumentError nominal_mixing(-0.1, 3)
    end

    @testset "published_course maps the fixture's names" begin
        @test racedistance(published_course("flat")) ≈ 10_000.0
        for n in ("flat", "variable", "silvestre", "inverted_silvestre")
            @test published_course(n) isa Course
        end
        @test_throws ArgumentError published_course("nonesuch")
    end

    @testset "scoring runs end to end and reports feasibility honestly" begin
        # A reduced field, purely to exercise the path: the sign of the mixing
        # effect inverts below the published N, so nothing here is a conclusion.
        cfg = SimConfig(sample_every = 16.0)   # the default 8080 s: a 10 km course
        xspec = CrossingSpec()
        rows = benchmark_published(m, cfg, 400, spec, xspec, 8; M = 1, seed = 1,
                                   rows = [1, 6, 8])
        @test length(rows) == 3
        for r in rows
            @test isfinite(r.terms.J) && r.terms.J > 0
            @test isfinite(r.projected_terms.J)
            @test r.projected.K == r.published.wave.K
            @test r.projected_feasible.ok          # the projection always lands in Θ
        end
        r1, r6, r8 = rows
        # rows 1 and 6 carry a 1 s gap: outside Θ, and on the gap floor alone
        for r in (r1, r6)
            @test !r.feasible.ok
            @test r.feasible.min_share
            @test !r.feasible.gaps_in_range
            @test r.projected != r.published.wave
            @test all(==(spec.gmin), r.projected.g)
        end
        # row 8 carries a 300 s gap and is admissible exactly as published, so it
        # is its own projection and is scored once rather than twice
        @test r8.feasible.ok
        @test r8.projected == r8.published.wave
        @test r8.projected_terms.J == r8.terms.J
        b = best_published(rows)
        @test b.terms.J == minimum(r.terms.J for r in rows)
        @test b in rows
        # an empty selection is an error, not an empty result silently scored
        @test_throws ArgumentError benchmark_published(m, cfg, 400, spec, xspec, 8;
                                                       M = 1, seed = 1, rows = [99])
    end
end
