# Shared by scripts/simulate.jl and scripts/optimize.jl: reading the command line,
# the course and the field, and writing a plan's report.

using UrbanRaceWaves, CairoMakie, CSV, DataFrames, Printf

const COMMON_OPTIONS = ("--course", "--laps", "--runners", "--distance", "--n", "--mixing", "--out", "--animate")

function parse_args(args, own, usage)
    flags = ("--animate",)
    opts = Dict{String,String}()
    i = 1
    while i ≤ length(args)
        a = args[i]
        startswith(a, "--") || error("unexpected argument $(repr(a))\n" * usage)
        a in COMMON_OPTIONS || a in own || error("unknown option $a\n" * usage)
        if a in flags
            opts[a] = "true"
            i += 1
        else
            i < length(args) || error("$a needs a value\n" * usage)
            opts[a] = args[i + 1]
            i += 2
        end
    end
    return opts
end

numbers(s) = parse.(Float64, split(s, ','; keepempty = false))

# shares in any units, fastest wave first, and one gap fewer than the waves
function plan_from(shares::AbstractString, gaps::AbstractString)
    Δ = numbers(shares)
    g = isempty(gaps) ? Float64[] : numbers(gaps)
    length(g) == length(Δ) - 1 ||
        error("$(length(Δ)) waves need $(length(Δ) - 1) gaps, got $(length(g))")
    return length(Δ) == 1 ? WaveConfig(1) : from_fractions(Δ, g)
end

function seeds_from(s::AbstractString)
    occursin(':', s) || return parse.(Int, split(s, ','))
    a, b = parse.(Int, split(s, ':'))
    return collect(a:b)
end

# the course, the field, the number of runners and the mixing a command line asks for
function setting(o)
    course = haskey(o, "--course") ?
             read_course(o["--course"]; nlaps = parse(Int, get(o, "--laps", "1"))) :
             silvestre_course()
    field, N = if haskey(o, "--runners")
        times = read_finish_times(o["--runners"])
        dist = parse(Float64, get(o, "--distance", string(racedistance(course))))
        paper_field(finish_time_field(times; distance_m = dist)), parse(Int, get(o, "--n", string(length(times))))
    else
        paper_field(), parse(Int, get(o, "--n", "10000"))
    end
    mixing = parse(Float64, get(o, "--mixing", "0"))
    return course, field, N, mixing
end

function plan_table(r::PlanReport)
    w = wave_summary(r)
    return DataFrame(wave = w.wave, share_percent = round.(100 .* w.share; digits = 2),
                     runners = w.runners,
                     gap_before_s = [isnan(g) ? missing : round(g; digits = 1) for g in w.gap_before],
                     start_speed_m_s = round.(w.start_speed; digits = 3),
                     departs_s = round.(w.departure; digits = 1),
                     mean_time_lost_s = round.(w.mean_time_lost; digits = 1))
end

terms_table(r::PlanReport) =
    DataFrame(seed = r.score.seeds,
              time_lost_s = [t.T_lost for t in r.score.terms],
              span_s = [t.T_span for t in r.score.terms],
              Bmax = [t.Bmax for t in r.score.terms],
              J = [t.J for t in r.score.terms],
              lost = [t.lost for t in r.score.terms], span = [t.span for t in r.score.terms],
              safety = [t.safety for t in r.score.terms], waves = [t.waves for t in r.score.terms],
              proximity = [t.proximity for t in r.score.terms])

# <stem>.txt, <stem>_waves.csv, <stem>_seeds.csv, <stem>.png and, if asked, <stem>.mp4
function write_report(r::PlanReport, out::AbstractString, stem::AbstractString, animate::Bool)
    open(joinpath(out, "$stem.txt"), "w") do io
        show(io, MIME"text/plain"(), r)
        println(io)
    end
    CSV.write(joinpath(out, "$(stem)_waves.csv"), plan_table(r))
    CSV.write(joinpath(out, "$(stem)_seeds.csv"), terms_table(r))
    save(joinpath(out, "$stem.png"), plot_plan(r))
    animate && animate_plan(r, joinpath(out, "$stem.mp4"))
    return nothing
end
