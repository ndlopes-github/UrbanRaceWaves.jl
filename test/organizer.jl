# The two organizer-facing entry points (src/organizer.jl, src/plan_figures.jl).
# Assumes `using UrbanRaceWaves, Test, Random, Statistics, CSV, DataFrames`.
#
# The full-scale acceptance check lives outside the suite, because it needs the
# paper's journals, which are not tracked: on 2026-10-19 `compute_plan`
# replayed both chains of design 3 at p = 0.30 from copies of their journals
# without recomputing one evaluation, and returned the reported plan with
# J = 0.7132 (seeds 1:8) and 0.7206 (9:16); `simulate_plan` with every default
# then reproduced the journal's entries on seeds 1:8 bit for bit.

@testset "organizer entry points" begin

sameterms(a, b) = all(f -> isequal(getfield(a, f), getfield(b, f)), fieldnames(ObjectiveTerms))
sameest(a, b) = a.J === b.J && a.stderr === b.stderr && a.seeds == b.seeds &&
                all(sameterms.(a.terms, b.terms))
eqpop(rng, n) = (p = sample_population(rng, n); p.slope_down_lin .= p.slope_up_lin; p)

@testset "the law and the numerics" begin
    m = stated_law()
    @test m isa ModelSpec{Enriched}
    @test m.kernel_ramp == 0.5 && m.delay_fade == 0.01
    @test m.pace_from_line && m.wave_start_median
    # the defaults are NOT this law: that is why the entry points never use them
    @test ModelSpec(Enriched()).kernel_ramp == 0 && !ModelSpec(Enriched()).pace_from_line
    sp = ObjectiveSpec()
    c = organizer_config(sp)
    @test c.endtime == sp.Tmax + (sp.Kmax - 1) * sp.gmax == 18_000.0
    @test c.dt == 0.4 && c.sample_every == 4.0
end


@testset "the paper's settings, the entry points' defaults" begin
    m = paper_law()
    @test m isa ModelSpec{Enriched}
    @test m.kernel_ramp == 0.5 && m.delay_fade == 0.01 && m.pace_from_line && m.wave_start_median
    @test m.memory_length == 0 && m.kernel_reach == 5.5 && m.kernel_taper == 2.5
    sp = paper_objective()
    @test sp.alpha == (0.25, 0.15, 0.30, 0.10, 0.20) && sp.Kmax == 7 && sp.Tmax == 10_800.0
    @test sp.gmin == 15.0 && sp.gmax == 400.0
    @test organizer_config(sp).endtime == 13_200.0
    x = paper_crossings()
    @test x.x_start == 500.0 && x.harmonic_speed
    # the field: the published one with the pacing types at σ_δ = 0.031, seed for seed the
    # `paced0.031:eqpop` of the paper's scripts
    pf = paper_field()
    ref = PacedField(eqpop, published_pacing(sigma = 0.031))
    for s in 1:3
        a, b = pf(Xoshiro(s), 1_500), ref(Xoshiro(s), 1_500)
        @test all(f -> getfield(a, f) == getfield(b, f), fieldnames(Population))
        @test any(!iszero, a.pacing)
    end
end

@testset "another field's finishing times" begin
    # the published histogram is the default, operation for operation
    Q0, Q1 = finish_time_quantile(), finish_time_quantile(counts = copy(FINISH_TIME_COUNTS),
                                                          first_bin = 30.0)
    @test all(u -> Q0(u) === Q1(u), range(0.0, 1.0; length = 1001))
    for e in (:left, :mid, :right)
        a = sample_population(Xoshiro(3), 2_000; bin_edge = e)
        b = sample_population(Xoshiro(3), 2_000; bin_edge = e, counts = copy(FINISH_TIME_COUNTS),
                              first_bin = 30.0)
        @test all(f -> getfield(a, f) == getfield(b, f), fieldnames(Population))
    end
    # and published_field() is the runs' eqpop, seed for seed
    pf = published_field()
    @test pf.bin_edge === :left && pf.distance_m == 10_000.0 && sum(pf.counts) == 10_000
    for s in 1:3
        a, b = pf(Xoshiro(s), 1_500), eqpop(Xoshiro(s), 1_500)
        @test all(f -> getfield(a, f) == getfield(b, f), fieldnames(Population))
    end
    @test pf(Xoshiro(1), 10).slope_down_lin == pf(Xoshiro(1), 10).slope_up_lin

    # An empty bin is jumped over. Under :right the CDF is exact at bin edges, so
    # runners in minutes [10,11) and [12,13) only must never be drawn in (11,12).
    times = vcat(fill(10.5 * 60, 50), fill(12.5 * 60, 50))
    f = finish_time_field(times; distance_m = 3_000.0, bin_edge = :right)
    @test f.counts == [50, 0, 50] && f.first_bin == 10.0
    mins = 3_000.0 ./ f(Xoshiro(1), 20_000).baseline_speed ./ 60
    @test !any(t -> 11 + 1e-9 < t < 12 - 1e-9, mins)
    @test 10 - 1e-9 ≤ minimum(mins) && maximum(mins) ≤ 13 + 1e-9
    @test isapprox(count(<(11.5), mins) / 20_000, 0.5; atol = 0.02)

    # binning: one-minute bins from the first minute anyone finished to the last
    g = finish_time_field([61.0, 119.9, 120.0, 300.0]; distance_m = 1_000.0)
    @test g.first_bin == 1.0 && g.counts == [2, 1, 0, 0, 1] && g.bin_edge === :mid

    @test_throws ArgumentError finish_time_field(Float64[]; distance_m = 1_000.0)
    @test_throws ArgumentError finish_time_field([30.0, 600.0]; distance_m = 1_000.0)
    @test_throws ArgumentError finish_time_field([600.0]; distance_m = 0.0)
    @test_throws ArgumentError finish_time_field([600.0]; distance_m = 1_000.0, bin_edge = :top)
    @test_throws ArgumentError finish_time_quantile(counts = Int[])
    @test_throws ArgumentError finish_time_quantile(counts = [3, -1, 2])
    @test_throws ArgumentError finish_time_quantile(counts = [0, 0])
    @test_throws ArgumentError finish_time_quantile(counts = [1, 2], first_bin = 0.0)
end

@testset "plans and paired differences" begin
    w = equal_waves(3, 15.0)
    @test w.K == 3 && w.q == [1 / 3, 2 / 3] && w.g == [15.0, 15.0]
    @test equal_waves(1, 99.0) == WaveConfig(1)
    @test_throws ArgumentError equal_waves(0, 10.0)
    t(J) = ObjectiveTerms(0, 0, 0, 0, 0, J, 0, 0, 0, 0)
    a = UrbanRaceWaves._saa_estimate([t(1.0), t(2.0), t(4.0)], 1:3)
    b = UrbanRaceWaves._saa_estimate([t(0.5), t(1.0), t(1.5)], 1:3)
    d, se = paired_difference(a, b)
    @test d ≈ mean([0.5, 1.0, 2.5]) && se ≈ std([0.5, 1.0, 2.5]) / sqrt(3)
    @test_throws ArgumentError paired_difference(a, UrbanRaceWaves._saa_estimate([t(1.0), t(1.0), t(1.0)], 2:4))
end

xs = collect(range(0.0, 1_500.0; length = 16))
wd = fill(6.0, 16); wd[8:9] .= 3.0                   # a pinch at 0.7-0.8 km
course = Course("small", xs, 3 .* sin.(xs ./ 300), wd)
spec = ObjectiveSpec(Kmax = 4)
cfg = SimConfig(endtime = 2_400.0, sample_every = 4.0)
xspec = paper_crossings()      # the entry points' default
N = 300
law = paper_law()              # the entry points' default

@testset "simulate_plan is evaluate, seed for seed" begin
    plan = equal_waves(3, 30.0)
    r = simulate_plan(plan; course, N, spec, cfg, seeds = 1:3, mixing = 0.2, parallel = false)
    ref = objective_reference(law, cfg, course, N, xspec, spec; seed = 1,
                              population = paper_field(), mixing = 0.2)
    @test r.reference == ref
    for s in 1:3
        e = evaluate(law, cfg, course, N, plan, spec, ref, xspec; seed = s,
                     population = paper_field(), mixing = 0.2)
        @test sameterms(e, r.score.terms[s])
    end
    @test r.score.J ≈ mean(t.J for t in r.score.terms)
    # the kept race is the one scored on its seed
    @test r.seed == 1
    @test time_lost_per_runner(r.race, r.free) === r.score.terms[1].T_lost
    @test total_time(r.race) === r.score.terms[1].T_span
    @test bmax(r.crossings) === r.score.terms[1].Bmax
    @test length(time_lost(r)) == N
    # the scenario as it lands on this plan
    Π, mx, p = mixture_for(plan, N, 0.2)
    @test r.exchange == mx && r.realized_mixing == p && r.mixing == 0.2
    @test r.feasibility.ok
    # threads change nothing, and a kept seed outside the scored ones is allowed
    r2 = simulate_plan(plan; course, N, spec, cfg, seeds = 1:3, mixing = 0.2, parallel = true,
                       reference = ref)
    @test sameest(r.score, r2.score) && r2.race.finish_time == r.race.finish_time
    r3 = simulate_plan(plan; course, N, spec, cfg, seeds = 2:3, detail_seed = 1, mixing = 0.2,
                       reference = ref)
    @test r3.seed == 1 && r3.score.seeds == [2, 3]
    @test r3.race.finish_time == r.race.finish_time
    # per wave
    ws = wave_summary(r)
    @test sum(ws.runners) == N && ws.departure[1] == 0 && isnan(ws.gap_before[1])
    @test ws.gap_before[2:end] == plan.g && sum(ws.share) ≈ 1
    @test ws.mean_time_lost[1] ≈ mean(time_lost(r)[r.start.wave .== 1])
    txt = sprint(show, MIME"text/plain"(), r)
    @test occursin("Plan of 3 waves", txt) && occursin("objective J", txt)
    @test occursin("asked", txt) && occursin("realized", txt)
    # a plan outside the search domain is simulated all the same, and says so
    r4 = simulate_plan(WaveConfig(2, [0.5], [1.0]); course, N, spec, cfg, seeds = 1:2, reference = ref)
    @test !r4.feasibility.ok && occursin("no (", sprint(show, MIME"text/plain"(), r4))

    @test_throws ArgumentError simulate_plan(plan; course, N, spec, cfg, seeds = Int[])
    @test_throws ArgumentError simulate_plan(plan; course, N, spec, cfg, seeds = [1, 1])
    @test_throws ArgumentError simulate_plan(plan; course, N, spec, cfg, mixing = 1.0)
    @test_throws ArgumentError simulate_plan(plan; course, N = 200, spec, cfg, reference = ref)
    # a horizon too short for the reference
    @test_throws ArgumentError simulate_plan(plan; course, N, spec, seeds = 1:2,
                                             cfg = SimConfig(endtime = 300.0, sample_every = 4.0))
end

@testset "compute_plan is anneal from several starts" begin
    opts = (M0 = 1, Mmax = 2, T0 = 0.05, eta = 0.9, anneal_at = 0.3)
    starts = ["closed" => equal_waves(3, 15.0), "long" => equal_waves(3, 300.0)]
    kw = (; course, N, spec, cfg, mixing = 0.1, starts, chain_seeds = [3, 4], iterations = 6,
          anneal_options = opts, selection_seeds = 1:3, fresh_seeds = 4:5, progress = nothing)
    s = compute_plan(; kw..., parallel = false)
    @test length(s.chains) == 4
    @test issorted([c.selection.J for c in s.chains])
    @test best_plan(s) == s.chains[1].anneal.best
    # each chain is anneal, then saa on the two seed sets
    ref = objective_reference(law, cfg, course, N, xspec, spec; seed = 1,
                              population = paper_field(), mixing = 0.1)
    @test s.reference == ref
    for c in s.chains
        sa = anneal(law, cfg, course, N, c.start, spec, ref, xspec; population = paper_field(),
                    mixing = 0.1, opts = SAOptions(; iterations = 6, opts..., seed = c.seed))
        @test sa.best == c.anneal.best && sa.best_J === c.anneal.best_J
        @test [t.accepted for t in sa.trace] == [t.accepted for t in c.anneal.trace]
        sel = saa(law, cfg, course, N, sa.best, spec, ref, xspec; M = 3, seeds = 1:3,
                  population = paper_field(), mixing = 0.1)
        @test sameest(sel, c.selection)
        @test c.fresh.seeds == [4, 5]
    end
    # the plans the selection seeds cannot tell from the best: |Δ| ≤ 2 se
    eq = equivalent_plans(s)
    byhand = [c for c in s.chains[2:end]
              if (d = paired_difference(c.selection, s.chains[1].selection); abs(d[1]) ≤ 2d[2])]
    @test length(eq) == length(byhand) && all(c -> any(x -> x === c, byhand), eq)
    # the starts are the comparators, scored in the same scenario
    @test [x[1] for x in s.comparators] == ["closed (start)", "long (start)"]
    @test sameest(s.comparators[1][3],
                  saa(law, cfg, course, N, starts[1][2], spec, ref, xspec; M = 3, seeds = 1:3,
                      population = paper_field(), mixing = 0.1))
    txt = sprint(show, MIME"text/plain"(), s)
    @test occursin("The plan to use is rank 1", txt) && occursin("(start)", txt)

    # threads change nothing
    s2 = compute_plan(; kw..., parallel = true)
    @test all(i -> s2.chains[i].anneal.best == s.chains[i].anneal.best &&
                   sameest(s2.chains[i].selection, s.chains[i].selection) &&
                   sameest(s2.chains[i].fresh, s.chains[i].fresh), eachindex(s.chains))

    # a journal changes nothing, and a second run on it replays without simulating
    dir = mktempdir()
    s3 = compute_plan(; kw..., journal_dir = dir, compare = ["mine" => equal_waves(2, 60.0)])
    @test all(i -> sameest(s3.chains[i].selection, s.chains[i].selection), eachindex(s.chains))
    files = sort(readdir(dir))
    @test "chain_closed_s3.tsv" in files && "compare_mine.tsv" in files && length(files) == 7
    sizes = [filesize(joinpath(dir, f)) for f in files]
    s4 = compute_plan(; kw..., journal_dir = dir, compare = ["mine" => equal_waves(2, 60.0)])
    @test [filesize(joinpath(dir, f)) for f in files] == sizes
    @test all(i -> sameest(s4.chains[i].selection, s3.chains[i].selection), eachindex(s.chains))
    @test s4.comparators[3][1] == "mine"

    # refusals
    @test_throws ArgumentError compute_plan(; kw..., selection_seeds = 1:3, fresh_seeds = 3:4)
    @test_throws ArgumentError compute_plan(; kw..., starts = ["a" => WaveConfig(2, [0.01], [15.0])])
    @test_throws ArgumentError compute_plan(; kw..., starts = ["a" => equal_waves(2, 15.0),
                                                              "a" => equal_waves(3, 15.0)])
    @test_throws ArgumentError compute_plan(; kw..., starts = Pair{String,WaveConfig}[])
    @test_throws ArgumentError compute_plan(; kw..., chain_seeds = Int[])
    # a horizon the gaps could overrun: the reference fits, the search would not
    @test_throws ArgumentError compute_plan(; kw..., cfg = SimConfig(endtime = 1_500.0,
                                                                    sample_every = 4.0))
end

@testset "the report warns when the search did not improve on a comparison" begin
    ref = objective_reference(law, cfg, course, N, xspec, spec; seed = 1, population = paper_field())
    t(J) = ObjectiveTerms(0, 0, 0, 0, 0, J, 0, 0, 0, 0)
    est(Js) = UrbanRaceWaves._saa_estimate(t.(Js), 1:length(Js))
    sa = SAResult(equal_waves(2, 15.0), 0.7, t(0.7), SAStep[], 0, 0, 0)
    ch = ChainResult("c", equal_waves(2, 15.0), 1, sa, est([0.70, 0.71, 0.72]), est([0.70, 0.71]))
    mk(cJ) = PlanSearch([ch], [("start", equal_waves(3, 15.0), est(cJ), est([0.6, 0.6]))], ref,
                        course, N, 0.0, paper_field(), law, cfg, spec, xspec)
    @test occursin("WARNING", sprint(show, MIME"text/plain"(), mk([0.60, 0.605, 0.61])))
    @test !occursin("WARNING", sprint(show, MIME"text/plain"(), mk([0.80, 0.805, 0.81])))
end

@testset "inputs from plain files" begin
    dir = mktempdir()
    p = joinpath(dir, "course.csv")
    CSV.write(p, DataFrame(distance_m = xs, elevation_m = 3 .* sin.(xs ./ 300), width_m = fill(6.0, 16)))
    c = read_course(p)
    el = 3 .* sin.(xs ./ 300)
    @test c.name == "course" && racedistance(c) == 1_500.0
    # the samples are kept exactly, and between them the profile is the straight
    # line, read every 10 m (where the spline is exact, at its knots)
    @test all(i -> isapprox(elevation(c, xs[i]), el[i]; atol = 1e-9), 1:16)
    @test isapprox(elevation(c, 150.0), (el[2] + el[3]) / 2; atol = 1e-9)
    @test all(x -> UrbanRaceWaves.width(c, x) ≈ 6.0, 0.0:37.0:1_500.0)
    @test read_course(p; nlaps = 2).nlaps == 2
    # the published design sampled every 10 m reads back as itself
    sv = silvestre_course()
    g10 = collect(0.0:10.0:10_000.0)
    CSV.write(joinpath(dir, "silvestre.csv"),
              DataFrame(distance_m = g10, elevation_m = [elevation(sv, x) for x in g10],
                        width_m = [UrbanRaceWaves.width(sv, x) for x in g10]))
    sr = read_course(joinpath(dir, "silvestre.csv"))
    @test maximum(abs(UrbanRaceWaves.width(sr, x) - UrbanRaceWaves.width(sv, x)) for x in 0.0:7.0:9_999.0) < 1e-9
    @test maximum(abs(elevation(sr, x) - elevation(sv, x)) for x in 0.0:7.0:9_999.0) < 1e-9
    # refusals
    CSV.write(joinpath(dir, "bad1.csv"), DataFrame(distance_m = xs, elevation_m = zeros(16)))
    @test_throws ArgumentError read_course(joinpath(dir, "bad1.csv"))
    CSV.write(joinpath(dir, "bad2.csv"), DataFrame(distance_m = xs .+ 5, elevation_m = zeros(16),
                                                   width_m = fill(6.0, 16)))
    @test_throws ArgumentError read_course(joinpath(dir, "bad2.csv"))
    CSV.write(joinpath(dir, "bad3.csv"), DataFrame(distance_m = xs, elevation_m = zeros(16),
                                                   width_m = [fill(6.0, 15); 0.0]))
    @test_throws ArgumentError read_course(joinpath(dir, "bad3.csv"))
    # A step sampled coarsely is a straight ramp between its samples, so it no
    # longer rings: 10 m to 2 m over 100 m dips only to 1.93 m, and nothing is said.
    step = [x < 700 ? 10.0 : 2.0 for x in xs]
    CSV.write(joinpath(dir, "step.csv"), DataFrame(distance_m = xs, elevation_m = zeros(16), width_m = step))
    cs = @test_logs read_course(joinpath(dir, "step.csv"))
    @test minimum(x -> UrbanRaceWaves.width(cs, x), 0.0:1.0:1_500.0) ≥ 0.95 * 2.0
    # a 1 m notch between 16 m stretches still dips 13 % at its corners: reported
    notch = [x in (700.0, 800.0) ? 1.0 : 16.0 for x in xs]
    CSV.write(joinpath(dir, "notch.csv"), DataFrame(distance_m = xs, elevation_m = zeros(16), width_m = notch))
    @test_logs (:warn, r"dips") read_course(joinpath(dir, "notch.csv"))
    # and a width that drops 9 m within one metre sends the spline negative: refused
    xa = [0.0, 100, 200, 300, 301, 400, 500, 600]
    CSV.write(joinpath(dir, "abrupt.csv"), DataFrame(distance_m = xa, elevation_m = zeros(8),
                                                     width_m = [10.0, 10, 10, 10, 1, 1, 1, 1]))
    @test_throws ArgumentError read_course(joinpath(dir, "abrupt.csv"))

    q = joinpath(dir, "results.csv")
    write(q, "bib,time\n1,3725\n2,1:02:05\n3,62:05\n4,DNF\n5,\n6,3725.5\n")
    tt = @test_logs (:warn, r"skipped 2") read_finish_times(q)
    @test tt == [3725.0, 3725.0, 3725.0, 3725.5]
    write(joinpath(dir, "one.csv"), "t\n600\n0:11:00\n")
    @test read_finish_times(joinpath(dir, "one.csv")) == [600.0, 660.0]
    write(joinpath(dir, "two.csv"), "a,b\n1,600\n2,700\n")
    @test_throws ArgumentError read_finish_times(joinpath(dir, "two.csv"))
    @test read_finish_times(joinpath(dir, "two.csv"); column = "b") == [600.0, 700.0]
    pc = UrbanRaceWaves._parse_clock
    @test pc("3725") == 3725 && pc("1:02:05") == 3725 && pc("62:05") == 3725
    @test pc("1:60:00") === nothing && pc("abc") === nothing && pc("") === nothing
    @test pc("-5") === nothing && pc("1:2:3:4") === nothing
end

@testset "figures and the animation" begin
    r = simulate_plan(equal_waves(2, 30.0); course, N = 200, spec, cfg, seeds = 1:2, mixing = 0.1)
    fig = plot_plan(r)
    @test fig isa UrbanRaceWaves.Figure
    dir = mktempdir()
    png = joinpath(dir, "plan.png")
    UrbanRaceWaves.save(png, fig)
    @test filesize(png) > 1_000
    mp4 = joinpath(dir, "race.mp4")
    @test animate_plan(r, mp4; every = 10) == mp4
    @test filesize(mp4) > 1_000
end

end
