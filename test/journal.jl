@testset "evaluation journal: a killed run resumes exactly" begin

    m = ModelSpec(Baseline())
    xs = collect(range(0.0, 1_500.0; length = 16))
    course = Course("small", xs, zeros(16), fill(6.0, 16))
    cfg = SimConfig(endtime = 2_400.0, sample_every = 4.0)
    xspec = CrossingSpec()
    ospec = ObjectiveSpec(Kmax = 4)
    N = 300
    ref = objective_reference(m, cfg, course, N, xspec, ospec; seed = 1)
    wc = WaveConfig(2, [0.5], [120.0])
    dir = mktempdir()

    COLS = UrbanRaceWaves._JOURNAL_COLUMNS[2]
    entries(path) = filter(l -> !startswith(l, '#') && l != COLS, readlines(path))
    sameterms(a, b) = all(f -> isequal(getfield(a, f), getfield(b, f)), fieldnames(ObjectiveTerms))

    @testset "a Float64 survives the file bit for bit" begin
        for (K, q, g) in ((1, Float64[], Float64[]),
                          (3, [0.1 + 0.2, prevfloat(0.7)], [15.000000000000002, 400.0]))
            for x in (NaN, Inf, -Inf, -0.0, 5.0e-324, 0.1 + 0.2, 1.0e300, prevfloat(1.0))
                t = ObjectiveTerms(x, -x, x / 3, 0.25, x, x, 1.0e-17, x, x, 7, -x, x / 7)
                key = (K, q, g, 12)
                line = UrbanRaceWaves._entry_line(key, t, "a tag with spaces", 2)
                @test count(==('\t'), line) == 17            # the tag cannot add a column
                k2, t2 = UrbanRaceWaves._parse_entry(chomp(line), 2)
                @test isequal(k2, key)
                @test sameterms(t2, t)
                # v1 has no diagnostics: they read back NaN, the ten fields exactly
                line1 = UrbanRaceWaves._entry_line(key, t, "a tag with spaces", 1)
                @test count(==('\t'), line1) == 15
                k1, t1 = UrbanRaceWaves._parse_entry(chomp(line1), 1)
                @test isequal(k1, key)
                @test isnan(t1.x_Bmax) && isnan(t1.Bmax_zone)
                @test UrbanRaceWaves._same_terms(t, t1)        # the ten it holds agree
                @test UrbanRaceWaves._parse_entry(chomp(line1), 2) === nothing
                @test UrbanRaceWaves._parse_entry(chomp(line), 1) === nothing
            end
        end
        @test UrbanRaceWaves._parse_entry("3\t0.2,0.6\t1", 2) === nothing
        @test UrbanRaceWaves._parse_entry("2\t0.5\t120.0\t1" * "\t0.1"^11 * "\t0\tSA\tnot-a-time", 2) === nothing
        @test UrbanRaceWaves._parse_entry("2\t0.5,0.7\t120.0\t1" * "\t0.1"^11 * "\t0\tSA\t1.0", 2) === nothing
        @test UrbanRaceWaves._parse_entry("2\t0.5\t120.0\t1" * "\t0.1"^11 * "\t0\tSA\t1.0", 2) !== nothing
        # a recomputation matches an entry on file field for field, except a
        # diagnostic the file did not record
        a = ObjectiveTerms(0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 1.0, 2.0, 3.0, 0, 607.0, 1.2)
        @test UrbanRaceWaves._same_terms(a, ObjectiveTerms(0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 1.0, 2.0, 3.0, 0))
        @test !UrbanRaceWaves._same_terms(a, ObjectiveTerms(0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 1.0, 2.0, 3.0, 0, 609.0, 1.2))
        @test !UrbanRaceWaves._same_terms(a, ObjectiveTerms(0.1, 0.2, 0.3, 0.4, 0.5, 0.7, 1.0, 2.0, 3.0, 0))
    end

    @testset "saa through a journal is saa, and a reopened journal replays it" begin
        e0 = saa(m, cfg, course, N, wc, ospec, ref, xspec; M = 2)
        p = joinpath(dir, "saa.tsv")
        j = EvalJournal(p)
        e1 = saa(m, cfg, course, N, wc, ospec, ref, xspec; M = 2, journal = j)
        @test e1.J === e0.J && e1.stderr === e0.stderr
        @test all(sameterms.(e1.terms, e0.terms))
        @test (j.recorded, j.replayed) == (2, 0)
        @test length(entries(p)) == 2
        # the same seeds again, same session: served, not simulated
        saa(m, cfg, course, N, wc, ospec, ref, xspec; M = 2, journal = j)
        @test (j.recorded, j.replayed) == (2, 2)
        @test length(entries(p)) == 2

        j2 = EvalJournal(p)
        @test length(j2.entries) == 2 && !j2.verified
        e2 = saa(m, cfg, course, N, wc, ospec, ref, xspec; M = 3, journal = j2)
        @test j2.verified                                   # the first entry re-simulated equal
        @test (j2.recorded, j2.replayed) == (1, 2)          # only seed 3 is new
        @test all(sameterms.(e2.terms[1:2], e0.terms))
        @test e2.terms[3].J === saa(m, cfg, course, N, wc, ospec, ref, xspec;
                                    M = 1, seeds = [3]).J
    end

    @testset "a journal refuses settings it was not written under" begin
        p = joinpath(dir, "saa.tsv")
        @test_throws ArgumentError saa(m, cfg, course, N, wc, ospec, ref, xspec;
                                       M = 1, journal = EvalJournal(p), mixing = 0.2)
        other = ObjectiveSpec(Kmax = 4, alpha = (0.2, 0.45, 0.15, 0.10, 0.10))
        @test_throws ArgumentError saa(m, cfg, course, N, wc, other, ref, xspec;
                                       M = 1, journal = EvalJournal(p))
        @test_throws ArgumentError saa(m, SimConfig(endtime = 2_500.0, sample_every = 4.0),
                                       course, N, wc, ospec, ref, xspec;
                                       M = 1, journal = EvalJournal(p))
        bogus = joinpath(dir, "not_a_journal.tsv")
        write(bogus, "K\tq\n")
        @test_throws ArgumentError EvalJournal(bogus)
    end

    @testset "a journal whose numbers no longer reproduce is refused" begin
        # what a code change between the crash and the restart looks like: same
        # settings, so the fingerprint passes; different numbers, so the check
        # on the first entry must not
        lines = readlines(joinpath(dir, "saa.tsv"))
        i = findfirst(l -> !startswith(l, '#') && l != COLS, lines)
        f = split(lines[i], '\t')
        f[10] = string(nextfloat(parse(Float64, f[10])))      # J, one ulp off
        lines[i] = join(f, '\t')
        p = joinpath(dir, "tampered.tsv")
        write(p, join(lines, '\n') * "\n")
        @test_throws ErrorException saa(m, cfg, course, N, wc, ospec, ref, xspec;
                                        M = 1, journal = EvalJournal(p))
    end

    @testset "a crash tail is dropped; corruption is not" begin
        good = read(joinpath(dir, "saa.tsv"), String)
        p = joinpath(dir, "tail.tsv")
        for tail in ("2\t0.5\t120.0\t4\t0.1",                     # unterminated write
                     "garbage\n",                                  # terminated, malformed
                     "2\t0.5\t120.0\t4\t0.1\ngarbage\n\0\0\0")     # several, then NULs
            write(p, good * tail)
            j = EvalJournal(p)
            @test length(j.entries) == 3
            @test read(p, String) == good                       # truncated to the last good line
        end
        # a malformed line with a good one after it is not a tail
        lines = split(chomp(good), '\n')
        i = findfirst(l -> !startswith(l, '#') && l != COLS, lines)
        write(p, join(vcat(lines[1:i], ["garbage"], lines[i+1:end]), '\n') * "\n")
        @test_throws ArgumentError EvalJournal(p)
        # torn while writing its own header: a fresh journal, not an error
        write(p, UrbanRaceWaves._JOURNAL_MAGIC[2] * "\n# fingerpr")
        j = EvalJournal(p)
        @test isempty(j.entries) && isempty(j.fingerprint)
        @test read(p, String) == UrbanRaceWaves._JOURNAL_MAGIC[2] * "\n"
        saa(m, cfg, course, N, wc, ospec, ref, xspec; M = 1, journal = j)
        @test length(EvalJournal(p).entries) == 1
    end

    @testset "annealing killed part-way resumes to the identical chain" begin
        opts = SAOptions(iterations = 10, M0 = 1, Mmax = 2, T0 = 0.05, eta = 0.8,
                         anneal_at = 0.3, seed = 5)
        same(a, b) = a.best.K == b.best.K && a.best.q == b.best.q && a.best.g == b.best.g &&
                     isequal(a.best_J, b.best_J) && sameterms(a.best_terms, b.best_terms) &&
                     (a.races, a.accepted, a.rejected_infeasible) ==
                     (b.races, b.accepted, b.rejected_infeasible) &&
                     length(a.trace) == length(b.trace) &&
                     all(((s, t),) -> all(f -> isequal(getfield(s, f), getfield(t, f)),
                                          fieldnames(SAStep)), zip(a.trace, b.trace))
        r0 = anneal(m, cfg, course, N, wc, ospec, ref, xspec; opts)
        pa = joinpath(dir, "sa.tsv")
        ja = EvalJournal(pa; tag = "SA")
        r1 = anneal(m, cfg, course, N, wc, ospec, ref, xspec; opts, journal = ja)
        @test same(r1, r0)                          # a journal does not perturb the chain
        n = length(entries(pa))
        @test n == ja.recorded && n > 4
        @test ja.replayed > 0                       # M grew, so the incumbent's seed 1 was reused

        # the crash: keep the header and the first k entries, plus a torn line
        lines = readlines(pa)
        hdr = count(l -> startswith(l, '#') || l == COLS, lines)
        for k in (1, n ÷ 2, n - 1)
            pb = joinpath(dir, "sa_killed_$k.tsv")
            write(pb, join(lines[1:hdr+k], '\n') * "\n" * "3\t0.2,0.6\t1")
            jb = EvalJournal(pb; tag = "SA")
            @test length(jb.entries) == k
            r2 = anneal(m, cfg, course, N, wc, ospec, ref, xspec; opts, journal = jb)
            @test same(r2, r0)
            @test jb.recorded == n - k              # only what was lost is recomputed
            @test jb.replayed + jb.recorded == ja.replayed + ja.recorded
            # and the file it leaves is the file the uninterrupted run left
            @test [split(l, '\t')[1:16] for l in entries(pb)] ==
                  [split(l, '\t')[1:16] for l in entries(pa)]
        end
    end

    @testset "Bayesian optimisation killed part-way resumes to the identical run" begin
        ospec3 = ObjectiveSpec(Kmax = 3)
        ref3 = objective_reference(m, cfg, course, N, xspec, ospec3; seed = 1)
        kw = (Ks = 1:3, n_init = 2, budget = 4, M = 1, n_candidates = 40, seed = 9)
        same(a, b) = a.best.K == b.best.K && a.best.q == b.best.q && a.best.g == b.best.g &&
                     isequal(a.best_J, b.best_J) &&
                     (a.races, a.pulls, a.discarded) == (b.races, b.pulls, b.discarded) &&
                     length(a.history) == length(b.history) &&
                     all(((x, y),) -> x[1] == y[1] && x[2].q == y[2].q && x[2].g == y[2].g &&
                                      isequal(x[3], y[3]), zip(a.history, b.history))
        r0 = bayesopt(m, cfg, course, N, ospec3, ref3, xspec; kw...)
        pa = joinpath(dir, "bo.tsv")
        ja = EvalJournal(pa; tag = "BO")
        r1 = bayesopt(m, cfg, course, N, ospec3, ref3, xspec; kw..., journal = ja)
        @test same(r1, r0)
        n = length(entries(pa))
        lines = readlines(pa)
        hdr = count(l -> startswith(l, '#') || l == COLS, lines)
        k = n ÷ 2
        pb = joinpath(dir, "bo_killed.tsv")
        write(pb, join(lines[1:hdr+k], '\n') * "\n")
        jb = EvalJournal(pb; tag = "BO")
        r2 = bayesopt(m, cfg, course, N, ospec3, ref3, xspec; kw..., journal = jb)
        @test same(r2, r0)
        @test jb.recorded == n - k
        @test [split(l, '\t')[1:16] for l in entries(pb)] ==
              [split(l, '\t')[1:16] for l in entries(pa)]
    end

    @testset "a v1 journal, written before the start zone, still replays" begin
        # rewrite a v2 journal as v1 did: its magic and header, and no diagnostics
        v2 = readlines(joinpath(dir, "saa.tsv"))
        v1 = map(v2) do l
            l == UrbanRaceWaves._JOURNAL_MAGIC[2] && return UrbanRaceWaves._JOURNAL_MAGIC[1]
            l == COLS && return UrbanRaceWaves._JOURNAL_COLUMNS[1]
            startswith(l, '#') && return l
            f = split(l, '\t')
            join(vcat(f[1:13], f[16:end]), '\t')
        end
        p = joinpath(dir, "v1.tsv")
        write(p, join(v1, '\n') * "\n")
        j = EvalJournal(p)
        @test j.version == 1 && length(j.entries) == 3
        @test all(t -> isnan(t.x_Bmax) && isnan(t.Bmax_zone), values(j.entries))
        e = saa(m, cfg, course, N, wc, ospec, ref, xspec; M = 4, journal = j)
        @test j.verified                       # the first entry re-simulated on its ten fields
        @test (j.recorded, j.replayed) == (1, 3)
        # the new entry went in as v1, so the file is still one format
        last = readlines(p)[end]
        @test count(==('\t'), last) == 15
        @test length(EvalJournal(p).entries) == 4
        @test e.J === saa(m, cfg, course, N, wc, ospec, ref, xspec; M = 4).J
    end

    @testset "a new journal records where B_max falls" begin
        p = joinpath(dir, "zone.tsv")
        xz = CrossingSpec(x_start = 500.0)
        refz = objective_reference(m, cfg, course, N, xz, ospec; seed = 1)
        e = saa(m, cfg, course, N, wc, ospec, refz, xz; M = 2, journal = EvalJournal(p))
        @test all(t -> t.x_Bmax ≥ 500.0 || isnan(t.x_Bmax), e.terms)
        r = EvalJournal(p)
        @test r.version == 2
        @test all(sameterms(r.entries[(wc.K, wc.q, wc.g, s)], e.terms[s]) for s in 1:2)
        @test occursin("x_start=500.0;", r.fingerprint)
    end
end
