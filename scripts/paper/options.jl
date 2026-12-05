# The optional settings the run scripts share, given after their positional
# arguments as KEY=VALUE (2026-11-03).
#
#   zone=X      the start zone of the crossing criterion, CrossingSpec(x_start = X):
#               B_max and the bottleneck tests of both levels read only the
#               candidates at x ≥ X m. The final model's is zone=500. Absent, X = 0,
#               which excludes nothing: every run before 3 November.
#   weights=kS  the objective weights with α_k multiplied by 1.5 (S = +) or by 0.5
#               (S = -), and the other four rescaled to keep Σ α = 1. That is the
#               convention of Section 8's re-weighting. The ten
#               ±50 % vectors of the sensitivity re-optimizations are weights=1+ to
#               weights=5-.
#   kloop=K     the loop-closure zone's capacity factor κ_loop of §9, on a course of
#               several laps: CrossingSpec(kappa_loop = K). Absent, K = 1, which
#               changes nothing. Appendix A's value is 0.7 (2026-11-12).
#   obj=1114    the objective of version 11.14: α = (0.25, 0.15, 0.30, 0.10, 0.20),
#               K_max = 7 and T_max = 10 800 s. Absent: the earlier objective.
#               weights=kS then perturbs this α. Tag `_o1114`.
#   hmean=1     the window speed of the crossing criterion is the harmonic mean of
#               the crossing speeds (CrossingSpec(harmonic_speed = true)), the
#               authors' choice of 2026-11-18. Absent: the arithmetic mean. Tag `_hmean`.
#   tord=1      the time-ordered recorder, CrossingSpec(time_ordered = true): a step's
#               crossings are evaluated in time order, so B_max and R_safety are the
#               sliding-window maxima themselves. Absent: the recorder of the paper's
#               tables, which takes a step's crossings runner by runner and is a lower
#               bound of them (2026-12-04). Tag `_tord`.
#
#     include("options.jl"); XSPEC, SPEC, OPTTAG = run_options(opts)
#
# OPTTAG names a run's journal and log: `_zone500`, `_kloop0.7`, `_w3p` for weights=3+,
# `_w3m` for weights=3-. It is empty when none is given, so a run without them finds
# the journals of the runs before. The journals' fingerprints record x_start, κ_loop
# (when not 1) and α as well, so a journal written under other settings refuses the run.

using UrbanRaceWaves, Printf

const RUN_OPTION_KEYS = ("zone", "weights", "kloop", "obj", "hmean", "kmax", "tord")

# The objective of version 11.14: danger first, then delay, then total time.
const OBJ_1114 = (alpha = (0.25, 0.15, 0.30, 0.10, 0.20), Kmax = 7, Tmax = 10_800.0)

is_run_option(a) = any(k -> startswith(a, k * "="), RUN_OPTION_KEYS)

# α′ with α′_k = a and the other four rescaled to keep Σ α′ = 1
function reweighted_alpha(alpha::NTuple{5,Float64}, k::Integer, a::Real)
    return ntuple(j -> j == k ? Float64(a) : alpha[j] * (1 - a) / (1 - alpha[k]), 5)
end

function run_options(opts)
    kv = Dict{String,String}()
    for o in opts
        is_run_option(o) || error("unknown option $o; the options are zone=X, weights=kS, " *
                                  "kloop=K, obj=1114, hmean=1, kmax=N and tord=1")
        k, v = split(o, '='; limit = 2)
        haskey(kv, k) && error("$k= given more than once")
        kv[k] = v
    end
    x0 = haskey(kv, "zone") ? parse(Float64, kv["zone"]) : 0.0
    kl = haskey(kv, "kloop") ? parse(Float64, kv["kloop"]) : 1.0
    hm = haskey(kv, "hmean") && (kv["hmean"] == "1" || error("hmean= takes 1, got $(kv["hmean"])"))
    to = haskey(kv, "tord") && (kv["tord"] == "1" || error("tord= takes 1, got $(kv["tord"])"))
    xspec = CrossingSpec(x_start = x0, kappa_loop = kl, harmonic_speed = hm, time_ordered = to)
    o14 = haskey(kv, "obj") && (kv["obj"] == "1114" || error("obj= takes 1114, got $(kv["obj"])"))
    base = o14 ? ObjectiveSpec(; OBJ_1114...) : ObjectiveSpec()
    alpha = base.alpha
    wtag = ""
    if haskey(kv, "weights")
        w = match(r"^([1-5])([+-])$", kv["weights"])
        w === nothing && error("weights= takes k+ or k- with k in 1:5, got $(kv["weights"])")
        k = parse(Int, w[1])
        up = w[2] == "+"
        alpha = reweighted_alpha(alpha, k, (up ? 1.5 : 0.5) * alpha[k])
        wtag = "_w$(k)$(up ? 'p' : 'm')"
    end
    # kmax=N: the bound on the number of waves, which is also the denominator of the wave
    # term, so the price of a wave changes with it (alpha_4 / (N - 1)). Tag `_kmaxN`.
    km = haskey(kv, "kmax") ? parse(Int, kv["kmax"]) : base.Kmax
    spec = ObjectiveSpec(alpha = alpha, Kmax = km, Tmax = base.Tmax)
    ztag = x0 == 0 ? "" : "_zone" * (isinteger(x0) ? string(Int(x0)) : string(x0))
    ktag = kl == 1 ? "" : "_kloop" * string(kl)
    kmtag = km == base.Kmax ? "" : "_kmax$km"
    return xspec, spec, ztag * ktag * (o14 ? "_o1114" : "") * (hm ? "_hmean" : "") *
                        (to ? "_tord" : "") * kmtag * wtag
end

describe_options(xspec, spec) =
    @sprintf("start zone x_start = %g m; κ_loop = %g; window speed %s%s; α = (%s); K_max = %d; T_max = %g s",
             xspec.x_start, xspec.kappa_loop, xspec.harmonic_speed ? "harmonic" : "arithmetic",
             xspec.time_ordered ? ", windows in time order" : "",
             join((@sprintf("%.4f", a) for a in spec.alpha), ", "), spec.Kmax, spec.Tmax)
