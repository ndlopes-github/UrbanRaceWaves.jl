#!/usr/bin/env julia
#
# Compute a departure plan: how many waves, what share of the field in each, and how
# long between them, for a course, a field and a mixing scenario.
#
#     julia -t 2 --project=. scripts/optimize.jl [options]
#
# The search is simulated annealing run as independent chains from two starts, three
# equal waves with closed gaps and with 300 s gaps. Each chain's best plan is scored
# on draws of the field that no chain saw, and the best plan is then simulated and
# drawn as scripts/simulate.jl would.
#
#   --chains N        chains per start, each with its own seed (default 1: two chains)
#   --iterations N    proposals per chain (default 200, as in the paper)
#   --compare A,../G,..  a plan to measure the result against, such as last year's, as
#                     shares/gaps, e.g. 40,35,25/60,60
#   --course, --laps, --runners, --distance, --n, --mixing, --out, --animate
#                     as in scripts/simulate.jl
#
# It writes search.txt and search_plans.csv (one row per chain), and for the best plan
# best_plan.txt, best_plan_waves.csv, best_plan_seeds.csv, best_plan.png and, with
# --animate, best_plan.mp4.
#
# COST. At 10 000 runners a chain of 200 proposals takes 11 to 21 h on one core. Give
# Julia one thread per chain (-t 2 for the default) and the chains run side by side.
# Every evaluation is kept in DIR/journals: killed part-way, the same command resumes
# where it stopped. For a first trial in minutes, use a small field and few proposals,
# e.g. --n 1000 --iterations 10; such a result says nothing about the full race.

include("common.jl")

const USAGE = "usage: optimize.jl [options]; see the header of scripts/optimize.jl"

function main(args)
    o = parse_args(args, ("--chains", "--iterations", "--compare"), USAGE)
    out = mkpath(get(o, "--out", "out"))
    course, field, N, mixing = setting(o)
    animate = haskey(o, "--animate")
    nchains = parse(Int, get(o, "--chains", "1"))
    nchains ≥ 1 || error("--chains must be at least 1")
    seeds = [[20260928, 20261016, 20261017]; 20261018 .+ (0:max(0, nchains - 4))][1:nchains]
    compare = if haskey(o, "--compare")
        parts = split(o["--compare"], '/'; limit = 2)
        ["your plan" => plan_from(parts[1], length(parts) == 2 ? parts[2] : "")]
    else
        Pair{String,WaveConfig}[]
    end
    println("course: $(course.name), $(racedistance(course) / 1000) km; $N runners; mixing $(100mixing) %; " *
            "$(Threads.nthreads()) thread(s); results in $out")
    t0 = time()
    s = compute_plan(; course, field, N, mixing, chain_seeds = seeds, compare,
                     iterations = parse(Int, get(o, "--iterations", "200")),
                     journal_dir = joinpath(out, "journals"))
    show(stdout, MIME"text/plain"(), s)
    println()
    open(io -> (show(io, MIME"text/plain"(), s); println(io)), joinpath(out, "search.txt"), "w")
    CSV.write(joinpath(out, "search_plans.csv"),
              DataFrame(rank = 1:length(s.chains), chain = [c.name for c in s.chains],
                        chain_seed = [c.seed for c in s.chains],
                        K = [c.anneal.best.K for c in s.chains],
                        shares_percent = [join(round.(100 .* wave_shares(c.anneal.best); digits = 2), ";")
                                          for c in s.chains],
                        gaps_s = [join(round.(c.anneal.best.g; digits = 1), ";") for c in s.chains],
                        J_selection = [c.selection.J for c in s.chains],
                        se_selection = [c.selection.stderr for c in s.chains],
                        J_fresh = [c.fresh.J for c in s.chains],
                        se_fresh = [c.fresh.stderr for c in s.chains]))
    println("\nthe best plan, simulated and drawn:")
    r = simulate_plan(best_plan(s); course, field, N, mixing, reference = s.reference)
    show(stdout, MIME"text/plain"(), r)
    println()
    write_report(r, out, "best_plan", animate)
    @printf("done in %.1f h; wrote search.txt, search_plans.csv, best_plan.txt, best_plan_waves.csv, best_plan_seeds.csv, best_plan.png%s\n",
            (time() - t0) / 3600, animate ? ", best_plan.mp4" : "")
end

main(ARGS)
