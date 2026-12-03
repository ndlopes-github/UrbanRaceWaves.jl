#!/usr/bin/env julia
#
# Simulate a departure plan you give, and score it.
#
#     julia -t 8 --project=. scripts/simulate.jl --shares 1,1,1 --gaps 300,300 [options]
#
#   --shares A,B,..   the waves' shares of the field, fastest wave first, in any units:
#                     1,1,1 is three equal waves, 40,35,25 is 40 %, 35 % and 25 %
#   --gaps G,..       the gaps in seconds, one fewer than the waves (none for one wave).
#                     A gap runs from the last runner of a wave crossing the start line
#                     to the next wave's start
#   --seeds 1:8       the draws of the field to average over (default 1:8)
#   --course FILE     the course, a CSV with columns distance_m, elevation_m, width_m
#                     from the start line (default: the 10 km São Silvestre de Lisboa)
#   --laps N          laps of that course (default 1)
#   --runners FILE    who runs: a CSV of finishing times, in seconds or as h:mm:ss, such
#                     as last year's results (default: the 10 000 finishing times of the
#                     2015 São Silvestre de Lisboa)
#   --distance M      the distance those finishing times are for, in metres (default:
#                     the course's length)
#   --n N             runners to simulate (default: as many as the finishing times)
#   --mixing P        share of runners who start in a wave other than their own, e.g.
#                     0.1 (default 0)
#   --out DIR         where the results go (default: out)
#   --animate         also write a video of the race
#
# It writes plan.txt (the scores), plan_waves.csv (one row per wave), plan_seeds.csv
# (one row per draw of the field), plan.png and, with --animate, plan.mp4.
#
# COST. One draw of the field is two races, with and without crowding, about 65 s
# together on one core at 10 000 runners. Eight draws and the one-wave reference take
# about 10 min on one core and about 2 min with -t 8.

include("common.jl")

const USAGE = "usage: simulate.jl --shares A,B,.. [--gaps G,..] [options]; see the header of scripts/simulate.jl"

function main(args)
    o = parse_args(args, ("--shares", "--gaps", "--seeds"), USAGE)
    haskey(o, "--shares") || error("--shares is needed\n" * USAGE)
    out = mkpath(get(o, "--out", "out"))
    course, field, N, mixing = setting(o)
    plan = plan_from(o["--shares"], get(o, "--gaps", ""))
    seeds = seeds_from(get(o, "--seeds", "1:8"))
    animate = haskey(o, "--animate")
    println("course: $(course.name), $(racedistance(course) / 1000) km; $N runners; mixing $(100mixing) %; " *
            "$(Threads.nthreads()) thread(s); results in $out")
    t0 = time()
    r = simulate_plan(plan; course, field, N, mixing, seeds)
    show(stdout, MIME"text/plain"(), r)
    println()
    write_report(r, out, "plan", animate)
    @printf("done in %.1f min; wrote plan.txt, plan_waves.csv, plan_seeds.csv, plan.png%s\n",
            (time() - t0) / 60, animate ? ", plan.mp4" : "")
end

main(ARGS)
