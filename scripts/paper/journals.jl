# Reading the evaluation journals (format v2) for the scripts that print numbers from the
# records. Nothing here simulates a race.
#
#   journal(path) -> nothing when the file is absent, otherwise (d, order, fin):
#       d      a configuration (K, q, g) => seed => Rec,
#       order  the configurations in the order first met,
#       fin    the configuration of the last line tagged FINAL (the plan a chain returned),
#              or nothing.
#
# Every line read is checked: 18 fields, and J = Σ α_k t_k to 1e-12 at the weights ALPHA.
# A configuration is identified by the floats the journal prints, which round-trip, so a
# plan given to score_configs.jl at the journal's own precision (RAW) has the same key.

using Printf, Statistics

const ALPHA = (0.25, 0.15, 0.30, 0.10, 0.20)
const Key = Tuple{Int,Vector{Float64},Vector{Float64}}

struct Rec
    t::NTuple{5,Float64}        # normalized terms: time lost, span, safety, waves, proximity
    J::Float64
    Tlost::Float64              # s
    Tspan::Float64              # s
    Bmax::Float64               # beyond the start zone
    xB::Float64                 # where B_max falls, m
    tag::String
end

const RAW = Dict{Key,String}()  # a configuration as its journal writes it, a `wc:` argument

floats(s) = isempty(s) ? Float64[] : parse.(Float64, split(s, ','))

"The key of a `wc:K/q/g` argument."
function wckey(arg::AbstractString)
    startswith(arg, "wc:") || error("not a wc: argument: $arg")
    f = split(arg[4:end], '/'; keepempty = true)
    length(f) == 3 || error("not a wc: argument: $arg")
    return (parse(Int, f[1]), floats(f[2]), floats(f[3]))::Key
end

function journal(path)
    isfile(path) || return nothing
    d = Dict{Key,Dict{Int,Rec}}()
    order = Key[]
    fin = nothing
    for l in eachline(path)
        (startswith(l, '#') || startswith(l, "K\t")) && continue
        f = split(l, '\t')
        length(f) == 18 || error("$path: not a v2 journal line")
        key = (parse(Int, f[1]), floats(f[2]), floats(f[3]))
        RAW[key] = "wc:$(f[1])/$(f[2])/$(f[3])"
        t = ntuple(i -> parse(Float64, f[4 + i]), 5)
        J = parse(Float64, f[10])
        abs(sum(ALPHA .* t) - J) ≤ 1e-12 || error("$path: J is not Σ α t")
        r = Rec(t, J, parse(Float64, f[11]), parse(Float64, f[12]), parse(Float64, f[13]),
                parse(Float64, f[14]), String(f[17]))
        haskey(d, key) || push!(order, key)
        get!(d, key, Dict{Int,Rec}())[parse(Int, f[4])] = r
        r.tag == "FINAL" && (fin = key)
    end
    return (d = d, order = order, fin = fin)
end

has(c, ss) = c !== nothing && all(s -> haskey(c, s), ss)
Js(c, ss) = [c[s].J for s in ss]
ms(x) = (mean(x), length(x) > 1 ? std(x) / sqrt(length(x)) : NaN)
pm(x) = (a = ms(x); @sprintf("%.4f ± %.4f", a...))

"a − b on the seeds ss, paired by seed; an asterisk when it exceeds twice its standard error."
function paired(a, b, ss)
    (has(a, ss) && has(b, ss)) || return "(missing)"
    d = Js(a, ss) .- Js(b, ss)
    μ, se = ms(d)
    return @sprintf("%+.4f ± %.4f%s (%d/%d below)", μ, se, abs(μ) > 2se ? " *" : "  ",
                    count(<(0), d), length(d))
end
"+1 or −1 when a − b is resolved on the seeds ss, 0 otherwise."
resolved(a, b, ss) = (d = Js(a, ss) .- Js(b, ss); μ = mean(d); abs(μ) > 2std(d) / sqrt(length(d)) ? sign(μ) : 0.0)

"""
The plans reported, `id => wc: argument`: records/selection_plans.tsv, which
scripts/paper/selection_numbers.jl writes for the scenarios whose selection is final. The
environment variable SELECTION_PLANS names another file (a provisional one, for tests).
"""
function selected_plans(records)
    path = get(ENV, "SELECTION_PLANS", joinpath(records, "selection_plans.tsv"))
    out = Dict{String,String}()
    isfile(path) || return out
    for l in eachline(path)
        f = split(l, '\t')
        length(f) >= 2 && (out[String(f[1])] = String(f[2]))
    end
    return out
end

gaps(k::Key) = isempty(k[3]) ? "-" : join((@sprintf("%.0f", g) for g in k[3]), "/")
shares(k::Key) = join((@sprintf("%.0f", 100x) for x in diff(vcat(0.0, k[2], 1.0))), "/")
"The weighted terms of a − b, mean over the seeds ss."
termdiff(a, b, ss) = join((@sprintf("%+.4f", ALPHA[k] * (mean(a[s].t[k] for s in ss) - mean(b[s].t[k] for s in ss))) for k in 1:5), " ")
