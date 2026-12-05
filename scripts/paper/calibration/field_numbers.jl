#!/usr/bin/env julia
#
# The calibrated runner field of the paper, `paced0.031:centred33`, in numbers: the
# per-runner fits it is drawn from, and the field itself on the replicates of the runs.
#
#     julia --project=. scripts/paper/calibration/field_numbers.jl [N=10000] [seeds=1:8]
#
# Nothing is written. A replicate of a run draws its field as `POP(Xoshiro(seed), N)`
# (`src/objective.jl`), and so does this script, so the fields printed are the runs' own.
#
# UNITS. A fitted coefficient is in per cent of speed per metre climbed or descended
# over the kilometre. The speed law takes a coefficient a in m/s per unit slope, and
# a = 10 v̄ α for a runner of speed v̄ (`slope_up_lin`): a slope s is 1000 s metres over
# the kilometre, a fractional change of speed of 10 α s. Both are printed.
#
# WHAT THE FIELD DOES OUTSIDE THE DATA. The 33 runners' speeds cover a range; the field's
# speeds, drawn from the finish times of the 2015 São Silvestre de Lisboa, reach below
# and above it. Outside the range the conditional mean of a coefficient is held at its
# value at the nearest end, and a draw of the wrong sign is drawn again. The share of
# first draws refused is measured here on a field drawn with the redraws switched off.
# The field of the records made before 2026-12-04, `paced0.031:calibrated33`, and the
# field of the original paper, `eqpop`, are printed beside it.

using UrbanRaceWaves, Random, Statistics, Printf

include(joinpath(@__DIR__, "..", "populations.jl"))

argval(key, default) = (i = findfirst(a -> startswith(a, key * "="), ARGS);
                        i === nothing ? default : split(ARGS[i], '='; limit = 2)[2])
const N = parse(Int, argval("N", "10000"))
const SEEDS = (r = split(argval("seeds", "1:8"), ':'); parse(Int, r[1]):parse(Int, r[end]))

fits = fit_runners(load_splits(SPLITS33); spec = :centred)
v = [f.vbar for f in fits]; a = [f.alpha for f in fits]; e = [f.eta for f in fits]
const VLO, VHI = extrema(v)

println("="^100)
@printf("the per-runner fits of the stated model (climb, descent and race fraction, by race): %d runners\n", length(fits))
println("="^100)
@printf("speeds %.3f to %.3f m/s, mean %.3f\n", VLO, VHI, mean(v))
for (label, sel) in (("all", trues(length(fits))),
                     ("measured", [occursin(r"^[MT]", f.runner) for f in fits]),
                     ("constructed", [occursin(r"^S", f.runner) for f in fits]))
    @printf("%-12s %2d runners: mean uphill %.4f, downhill %.4f %%/m; corr(speed, uphill) %+.3f, corr(speed, downhill) %+.3f; uphill ≥ 0: %d, downhill ≥ 0: %d\n",
            label, count(sel), mean(a[sel]), mean(e[sel]), cor(v[sel], a[sel]), cor(v[sel], e[sel]),
            count(≥(0), a[sel]), count(≥(0), e[sel]))
end
@printf("at the runners' own speeds, in the law's units: mean uphill %.2f, downhill %.2f m/s per unit slope\n",
        mean(slope_up_lin(f) for f in fits), mean(slope_down_lin(f) for f in fits))
# the line of each coefficient on the speed, by least squares over the 33
line(y) = (b = cov(v, y) / var(v); (mean(y) - b * mean(v), b))
for (label, y) in (("uphill", a), ("downhill", e))
    c0, c1 = line(y)
    @printf("line of the %s coefficient on the speed: %.4f %+.4f v̄; at the ends of the range %.4f and %.4f %%/m\n",
            label, c0, c1, c0 + c1 * VLO, c0 + c1 * VHI)
end

function describe(label, pop)
    s = pop.baseline_speed; u = pop.slope_up_lin; d = pop.slope_down_lin
    slow = s .< VLO; fast = s .> VHI; mid = .!slow .& .!fast
    m(x, w) = any(w) ? mean(x[w]) : NaN
    @printf("  %-28s up %6.2f down %6.2f | slower %.3f: %6.2f %6.2f | inside: %6.2f %6.2f | faster %.3f: %6.2f %6.2f | down ≥ 0: %.2f %% | up ≥ 0: %.2f %%\n",
            label, mean(u), mean(d), mean(slow), m(u, slow), m(d, slow), m(u, mid), m(d, mid), mean(fast), m(u, fast), m(d, fast),
            100 * mean(d .≥ 0), 100 * mean(u .≥ 0))
    return (mean(u), mean(d), mean(slow), m(u, slow), m(d, slow), m(u, mid), m(d, mid), mean(fast), m(u, fast), m(d, fast),
            mean(u ./ (10 .* s)), mean(d ./ (10 .* s)))
end

println()
println("="^100)
@printf("the field, N = %d, seeds %d to %d: coefficients in m/s per unit slope\n", N, first(SEEDS), last(SEEDS))
@printf("columns: all runners | those slower than %.3f m/s | inside the range | those faster than %.3f m/s\n", VLO, VHI)
println("="^100)
samplers = ("paced0.031:centred33" => population_sampler("paced0.031:centred33"),
            "paced0.031:calibrated33" => population_sampler("paced0.031:calibrated33"),
            "paced0.031:eqpop" => population_sampler("paced0.031:eqpop"))
acc = Dict(k => NTuple{12,Float64}[] for (k, _) in samplers)
refused = NTuple{2,Float64}[]
for seed in SEEDS
    @printf("seed %d\n", seed)
    for (k, pop) in samplers
        push!(acc[k], describe(k, pop(Xoshiro(seed), N)))
    end
    # first draws of the wrong sign under the clamp, the redraws switched off
    raw = bootstrap_population(Xoshiro(seed), fits, N; clamp_speed = true, truncate_uphill = false)
    push!(refused, (mean(raw.slope_up_lin .≥ 0), mean(raw.slope_down_lin .≥ 0)))
end

println()
println("="^100)
@printf("means over the %d seeds (and the range of the seeds' values)\n", length(SEEDS))
println("="^100)
names = ("uphill, all", "downhill, all", "share slower", "uphill, slower", "downhill, slower", "uphill, inside",
         "downhill, inside", "share faster", "uphill, faster", "downhill, faster", "uphill in %/m, all", "downhill in %/m, all")
for (k, _) in samplers
    println(k)
    for j in eachindex(names)
        x = [t[j] for t in acc[k]]
        @printf("  %-22s %8.4f  (%.4f to %.4f)\n", names[j], mean(x), extrema(x)...)
    end
    @printf("  %-22s %8.4f\n", "uphill / downhill, all", mean(t[1] for t in acc[k]) / mean(t[2] for t in acc[k]))
end
@printf("first draws refused under the clamp: uphill %.2f %% (%.2f to %.2f), downhill %.2f %% (%.2f to %.2f)\n",
        100 * mean(first, refused), 100 .* extrema(first.(refused))..., 100 * mean(last, refused), 100 .* extrema(last.(refused))...)
