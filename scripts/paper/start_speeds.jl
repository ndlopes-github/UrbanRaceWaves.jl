#!/usr/bin/env julia
#
# The waves' start speeds under the paper's rule, for the original's runner field with the
# pacing types, on the first eight replicates: the field started as one wave, and three
# equal waves. No race is simulated.
#
#     julia --project=. scripts/paper/start_speeds.jl
#
# A wave's start speed is the median of the speeds at which its runners start: v̄ᵢ(1 + δᵢ)
# under the enriched law, which reads the pacing profile, and v̄ᵢ under the original law,
# which has none (`assign_start(; start_speed = :median, paced)`, as `evaluate` passes
# it). Without mixing a wave's runners are fixed by the ranking of the speeds, so the start
# speeds depend on the replicate's field alone. A replicate of a run draws its field as
# `POP(Xoshiro(seed), N)`, and so does this script.
#
# Output: records/start_speeds.txt, also printed.

using UrbanRaceWaves, Random, Statistics, Printf

include("populations.jl")

const OUT = joinpath(@__DIR__, "..", "..", "records", "start_speeds.txt")
const POP = population_sampler("paced0.031:eqpop")
const N = 10_000
const SEEDS = 1:8
rm(OUT; force = true)
say(s...) = (open(io -> println(io, s...), OUT, "a"); println(s...))

course = silvestre_course()
plans = (("one wave", WaveConfig(1)), ("three equal waves", WaveConfig(3, [1 / 3, 2 / 3], [1.0, 1.0])))
speeds(st, K) = [st.max_start_speed[findfirst(==(w), st.wave)] for w in 1:K]

say("The waves' start speeds (m/s), the original's field with the pacing types, N = $N, no mixing")
for (name, wc) in plans
    say("\n", name)
    paced = Vector{Float64}[]; plain = Vector{Float64}[]
    for seed in SEEDS
        pop = POP(Xoshiro(seed), N)
        push!(paced, speeds(assign_start(Xoshiro(seed), pop, wc, course; start_speed = :median, paced = true), wc.K))
        push!(plain, speeds(assign_start(Xoshiro(seed), pop, wc, course; start_speed = :median), wc.K))
        say(@sprintf("  seed %d   enriched law: %s   original law: %s", seed,
                     join((@sprintf("%.4f", s) for s in paced[end]), " "), join((@sprintf("%.4f", s) for s in plain[end]), " ")))
    end
    for (law, v) in (("enriched law", paced), ("original law", plain))
        say(@sprintf("  %s, first replicate: %s; largest difference from it over the eight: %.3f", law,
                     join((@sprintf("%.2f", s) for s in v[1]), ", "), maximum(maximum(abs.(x .- v[1])) for x in v)))
    end
end
