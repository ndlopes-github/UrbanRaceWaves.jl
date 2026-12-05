#!/usr/bin/env julia
#
# A Julia port of the authors' `calibration.py` (version 11.14 of the paper,
# 14 November 2026), written to check its numbers and to fit subsets of the runners.
#
#     julia --project=. scripts/paper/calibration/pooled_fit.jl SPLITS.csv [label=regex ...]
#
# Each `label=regex` fits the runners whose name matches the regex; with none, all
# runners are fitted. The splits file needs the columns runner, race_id, lap, elev_up,
# elev_down, frac_race, speed_dev_pct, baseline_speed, cum_km. Nothing is written.
#
# THE MODEL, as in calibration.py. One row per kilometre split, y = the split speed's
# percent deviation from the runner's mean speed in that race,
#
#     y = (α + aᵢ) up + (η + eᵢ) down + (θ + tᵢ) f + c_race + ε,
#
# with runner effects (aᵢ, eᵢ, tᵢ) of diagonal covariance diag(τ²), residuals
# correlated as σ² ρ^|Δlap| within a race, and an intercept c_race per race.
#
# THE ONE DIFFERENCE FROM calibration.py. It gives c_race a random effect of variance
# 10⁶, a diffuse prior standing for a fixed intercept, inside V. Here the intercepts
# ARE fixed effects, profiled out of each runner's block (`project`): that is the
# limit of calibration.py's criterion as its 10⁶ → ∞, up to a constant in η, and it
# keeps V at its natural scale (σ² ≈ 30) instead of a condition number near 10⁸.
# With the 10⁶ inside V, a central-difference gradient was too noisy for BFGS to
# converge (observed: no result in 10 minutes). So agreement with calibration.py is
# expected to about 1e-6 relative in the estimates, not bit for bit. With
#
#     V = X diag(τ²) Xᵀ + [same race] σ² ρ^|Δlap|,   P = V⁻¹ − V⁻¹Z (ZᵀV⁻¹Z)⁻¹ ZᵀV⁻¹,
#
# and Z a runner's race indicators, REML over η = (log τ₁, log τ₂, log τ₃, log σ,
# logit ρ) minimizes
#
#     ℓ(η) = ½ [ Σ (log det Vᵢ + log det ZᵢᵀVᵢ⁻¹Zᵢ) + log det(Σ XᵢᵀPᵢXᵢ) + Σ yᵢᵀPᵢyᵢ − bᵀβ̂ ].
#
# NUMERICS, each a choice of this port:
# - the minimizer is BFGS with a central-difference gradient (step 1e-5 in η) and a
#   backtracking Armijo search, no step longer than 2 in η. It stops when the
#   gradient's sup norm is below 1e-5. calibration.py uses L-BFGS-B inside bounds;
#   the port has no bounds and reports η, so a run to a bound shows;
# - starts: calibration.py's centre (τ = 0.05, 0.05, 2; σ = 4.5; logit ρ = −0.8) and
#   four fixed displacements of it. The spread of ℓ across starts is printed. That
#   the lowest is the global minimum is observed, not proved;
# - the Hessian (step 1e-3) and the Satterthwaite gradients (step 1e-4) use
#   calibration.py's steps, so the degrees of freedom are comparable with its;
# - p-values come from Student's t by quadrature (the environment has no
#   Distributions.jl): Simpson's rule on u = atan(x), 20 001 nodes.
#
# The pacing drift is δᵢ = −(θ + tᵢ)/200.
#
# ALSO PRINTED, for the statistics the paper states of the model it writes: the per-runner
# least-squares fits under two specifications, the two slopes alone and the two slopes
# with the trend in the race fraction (every regressor a deviation from its race mean),
# each with its in-sample R², its R² leaving one race out, the number of runners whose
# uphill coefficient exceeds the downhill one, the numbers of p-values below 0.05
# clustered by race, and the correlations of the coefficients with the speed; and the
# pooled R² with no trend, with one common trend and with a trend per runner.

using CSV, DataFrames, Statistics, LinearAlgebra, Printf

# ---- Student's t, two-sided p-value, by quadrature in u = atan(x) -----------------
function tdist_p(t, ν)
    f(u) = (x = tan(u); (1 + x^2 / ν)^(-(ν + 1) / 2) / cos(u)^2)
    simpson(a, b, n = 20_000) = (h = (b - a) / n;
        h / 3 * (f(a) + f(b) + 4 * sum(f(a + (2i - 1) * h) for i in 1:n÷2) + 2 * sum(f(a + 2i * h) for i in 1:n÷2-1; init = 0.0)))
    hi = π / 2 - 1e-9          # the integrand → 0 there for every ν > 0
    return min(1.0, 2 * simpson(atan(abs(t)), hi) / simpson(-hi, hi))
end
function pearson(x, y)
    r = cor(x, y); n = length(x)
    return r, tdist_p(r * sqrt((n - 2) / (1 - r^2)), n - 2)
end

# ---- per-runner least squares --------------------------------------------------
function add_deviations!(df)
    g = groupindices(groupby(df, [:runner, :race_id]))
    for c in ("elev_up", "elev_down", "frac_race")
        m = [mean(df[g .== k, c]) for k in 1:maximum(g)]
        df[!, "d_" * c] = df[!, c] .- m[g]
    end
    return df
end
function cr1(X, e, cl)             # cluster-robust covariance, CR1 as in calibration.py
    n, p = size(X); u = unique(cl); G = length(u)
    B = inv(X'X); M = zeros(p, p)
    for c in u
        s = X[cl .== c, :]' * e[cl .== c]; M += s * s'
    end
    return B * M * B * (G / (G - 1)) * ((n - 1) / (n - p)), G
end
function per_runner(df)
    rows = NamedTuple[]
    for g in groupby(df, :runner)
        y = g.speed_dev_pct; X = hcat(g.d_elev_up, g.d_elev_down); n = length(y); nr = length(unique(g.race_id))
        b = X \ y; e = y - X * b
        V, G = cr1(X, e, g.race_id); sec = sqrt.(diag(V))
        pc = [tdist_p(b[k] / sec[k], G - 1) for k in 1:2]
        θ = (hcat(X, g.d_frac_race) \ y)[3]
        push!(rows, (runner = g.runner[1], n = n, races = nr, vbar = mean(g.baseline_speed), b_up = b[1], b_dn = b[2],
                     pc_up = pc[1], pc_dn = pc[2], r2 = 1 - dot(e, e) / dot(y, y), theta = θ))
    end
    return DataFrame(rows)
end

# The two per-runner specifications side by side, and the pooled fits (2026-12-04).
# `cols` are the regressors, each a deviation from its race mean; the first two are the
# climb and the descent. Per runner: the coefficients, the race-clustered p-values, the
# in-sample R² (1 − e'e/y'y, y as in the file) and the leave-one-race-out R²: every race
# predicted from the runner's other races, the squared errors summed over the runner's
# races, against the same y'y.
function per_runner_spec(df, cols)
    rows = NamedTuple[]
    for g in groupby(df, :runner)
        y = Vector{Float64}(g.speed_dev_pct); X = Matrix{Float64}(g[:, cols])
        b = X \ y; e = y - X * b
        V, G = cr1(X, e, g.race_id); sec = sqrt.(diag(V))
        sse = 0.0
        for r in unique(g.race_id)
            te = g.race_id .== r
            sse += sum(abs2, y[te] - X[te, :] * (X[.!te, :] \ y[.!te]))
        end
        push!(rows, (runner = g.runner[1], vbar = mean(g.baseline_speed), b_up = b[1], b_dn = b[2],
                     pc_up = tdist_p(b[1] / sec[1], G - 1), pc_dn = tdist_p(b[2] / sec[2], G - 1),
                     r2 = 1 - dot(e, e) / dot(y, y), r2_out = 1 - sse / dot(y, y)))
    end
    return DataFrame(rows)
end
# Pooled least squares with the two slopes common to all runners: R² with no trend,
# with one trend common to all runners, and with a trend per runner.
function pooled_r2(df)
    y = Vector{Float64}(df.speed_dev_pct)
    r2(X) = (e = y - X * (X \ y); 1 - dot(e, e) / dot(y, y))
    S = hcat(df.d_elev_up, df.d_elev_down)
    runners = unique(df.runner); T = zeros(nrow(df), length(runners))
    for (j, r) in enumerate(runners)
        m = df.runner .== r; T[m, j] = df.d_frac_race[m]
    end
    return r2(S), r2(hcat(S, df.d_frac_race)), r2(hcat(S, T))
end

# ---- the mixed model -------------------------------------------------------------
struct Block
    X::Matrix{Float64}; y::Vector{Float64}; same::BitMatrix; dist::Matrix{Float64}; Z::Matrix{Float64}
end
function blocks(df)
    [Block(hcat(g.elev_up, g.elev_down, g.frac_race), Vector{Float64}(g.speed_dev_pct),
           g.race_id .== g.race_id', abs.(Float64.(g.lap) .- Float64.(g.lap)'),
           Float64.(g.race_id .== permutedims(unique(g.race_id)))) for g in groupby(df, :runner)]
end
unpack(η) = (exp.(η[1:3]), exp(η[4]), 1 / (1 + exp(-η[5])))
function Vmat(η, b::Block)
    τ, σ, ρ = unpack(η)
    return (b.X .* (τ .^ 2)') * b.X' .+ b.same .* (σ^2 .* ρ .^ b.dist)
end
# The race intercepts profiled out of one runner's block. With C = chol(V) and
# Zw = L⁻¹Z, the projector is P = V⁻¹ − V⁻¹Z (ZᵀV⁻¹Z)⁻¹ ZᵀV⁻¹, and for any M,
# MᵀPM = MwᵀMw − (ZwᵀMw)ᵀ G⁻¹ (ZwᵀMw) with G = ZwᵀZw. Returns the whitened and
# projected M, so that MᵀPM = RᵀR: R = (I − Q Qᵀ) Mw with Q an orthonormal basis of Zw.
function project(η, b::Block)
    C = cholesky(Symmetric(Vmat(η, b)))
    F = qr(C.L \ b.Z)
    Q = Matrix(F.Q)[:, 1:size(b.Z, 2)]
    proj(M) = (Mw = C.L \ M; Mw - Q * (Q' * Mw))
    return proj, logdet(C) + 2 * sum(log ∘ abs, diag(F.R))      # log det V + log det ZᵀV⁻¹Z
end
function parts(η, bl)
    A = zeros(3, 3); B = zeros(3); q = 0.0; ld = 0.0
    for b in bl
        proj, l = project(η, b)
        Xw = proj(b.X); yw = proj(b.y)
        A += Xw'Xw; B += Xw'yw; q += dot(yw, yw); ld += l
    end
    return A, B, q, ld
end
function nreml(η, bl)
    local A, B, q, ld
    try
        A, B, q, ld = parts(η, bl)
    catch err
        err isa PosDefException || rethrow()
        return Inf
    end
    (all(isfinite, A) && all(isfinite, B) && isfinite(q) && isfinite(ld) && isposdef(Symmetric(A))) || return Inf   # a step out of range
    return 0.5 * (ld + logdet(Symmetric(A)) + q - dot(B, A \ B))
end
grad(f, x; h = 1e-5) = [(f(x .+ h .* (1:length(x) .== i)) - f(x .- h .* (1:length(x) .== i))) / 2h for i in eachindex(x)]
function hessian(f, x; h = 1e-3)
    n = length(x); H = zeros(n, n); e(i) = h .* (1:n .== i)
    for i in 1:n, j in i:n
        H[i, j] = H[j, i] = (f(x .+ e(i) .+ e(j)) - f(x .+ e(i) .- e(j)) - f(x .- e(i) .+ e(j)) + f(x .- e(i) .- e(j))) / (4h^2)
    end
    return H
end
function bfgs(f, x0; gtol = 1e-5, maxit = 500)
    x = copy(x0); fx = f(x); g = grad(f, x); Hi = Matrix{Float64}(I, length(x), length(x))
    for it in 1:maxit
        norm(g, Inf) < gtol && return x, fx, it, true
        d = -Hi * g
        dot(d, g) < 0 || (Hi .= I(length(x)); d = -g)        # not a descent direction: reset
        t = min(1.0, 2 / norm(d)); xn = x; fn = Inf            # no step longer than 2 in η: e² in a scale
        while t > 1e-12
            xn = x .+ t .* d; fn = f(xn)
            fn ≤ fx + 1e-4 * t * dot(g, d) && break
            t /= 2
        end
        t > 1e-12 || return x, fx, it, false
        gn = grad(f, xn); s = xn - x; yv = gn - g; sy = dot(s, yv)
        if sy > 1e-12
            ρ = 1 / sy; E = I - ρ * s * yv'
            Hi = E * Hi * E' + ρ * s * s'
        end
        x, fx, g = xn, fn, gn
    end
    return x, fx, maxit, false
end
const START = [log(0.05), log(0.05), log(2.0), log(4.5), -0.8]
const SHIFTS = ([0, 0, 0, 0, 0], [0.5, -0.5, 0.5, 0.2, 0.5], [-0.5, 0.5, -0.5, -0.2, -0.5], [1, 1, -1, 0, 1], [-1, -1, 1, 0.3, -1])

function fit(df, label)
    println("\n", "="^100, "\n", label, "\n", "="^100)
    df = add_deviations!(sort(df, [:runner, :race_id, :lap]))
    nrun = length(unique(df.runner)); nrace = nrow(unique(df[:, [:runner, :race_id]]))
    @printf("%d runners, %d races, %d splits; races of %d to %d splits\n", nrun, nrace, nrow(df),
            extrema(combine(groupby(df, [:runner, :race_id]), nrow => :n).n)...)
    S = per_runner(df)
    @printf("per-runner least squares: mean R² %.3f; mean uphill %.3f, downhill %.3f; |uphill| > |downhill| for %d of %d\n",
            mean(S.r2), mean(S.b_up), mean(S.b_dn), count(abs.(S.b_up) .> abs.(S.b_dn)), nrun)
    @printf("  clustered by race, p < 0.05: uphill %d, downhill %d of %d\n", count(S.pc_up .< 0.05), count(S.pc_dn .< 0.05), nrun)
    @printf("  own least-squares drift: decreasing %d, increasing %d\n", count(S.theta .< 0), count(S.theta .> 0))
    for (nm, v) in (("uphill", S.b_up), ("downhill", S.b_dn), ("|drift|", abs.(S.theta ./ 200)))
        r, p = pearson(S.vbar, v)
        @printf("  corr(speed, %s) = %+.3f (p = %.3f)\n", nm, r, p)
    end
    # negative splits: second half faster than the first
    h = combine(groupby(df, [:runner, :race_id]),
                [:frac_race, :speed_dev_pct] => ((f, y) -> any(f .≤ 0.5) && any(f .> 0.5) ? mean(y[f .> 0.5]) - mean(y[f .≤ 0.5]) : missing) => :d)
    @printf("  negative splits: %d of %d races\n", count(skipmissing(h.d) .> 0), count(!ismissing, h.d))
    # the two specifications side by side: the lines above are the first
    for (nm, cols) in (("the two slopes alone", ["d_elev_up", "d_elev_down"]),
                       ("the two slopes and the trend", ["d_elev_up", "d_elev_down", "d_frac_race"]))
        P = per_runner_spec(df, cols)
        @printf("per runner, %s: mean R² %.3f in sample, %.3f leaving one race out; mean uphill %.4f, downhill %.4f\n",
                nm, mean(P.r2), mean(P.r2_out), mean(P.b_up), mean(P.b_dn))
        ru, pu = pearson(P.vbar, P.b_up); rd, pd = pearson(P.vbar, P.b_dn)
        @printf("  |uphill| > |downhill| for %d of %d; clustered by race, p < 0.05: uphill %d, downhill %d; corr(speed, uphill) = %+.3f (p = %.4f), corr(speed, downhill) = %+.3f (p = %.4f)\n",
                count(abs.(P.b_up) .> abs.(P.b_dn)), nrun, count(P.pc_up .< 0.05), count(P.pc_dn .< 0.05), ru, pu, rd, pd)
    end
    @printf("pooled, slopes common to all runners: R² %.3f with no trend, %.3f with one common trend, %.3f with a trend per runner\n", pooled_r2(df)...)
    # The mixed model estimates the spread of the runners' coefficients, three variances, so
    # it is not fitted to one or two runners: their own least squares above are all there is.
    if nrun < 3
        println("fewer than three runners: the mixed model is not fitted")
        return nothing
    end

    bl = blocks(df); f = η -> nreml(η, bl)
    fits = [bfgs(f, START .+ s) for s in SHIFTS]
    vals = [r[2] for r in fits]
    best = fits[argmin(vals)]; η = best[1]
    @printf("REML: ℓ at the five starts %s; converged %s\n", join((@sprintf("%.4f", v) for v in vals), ", "), string([r[4] for r in fits]))
    @printf("  η = (%s); |∇ℓ|∞ = %.1e\n", join((@sprintf("%.3f", x) for x in η), ", "), norm(grad(f, η), Inf))
    H = hessian(f, η); ev = eigvals(Symmetric(H))
    @printf("  Hessian eigenvalues %.3g to %.3g (%s)\n", ev[1], ev[end], ev[1] > 0 ? "a strict local minimum" : "NOT positive definite")
    Acov = inv(H)
    A, B, _, _ = parts(η, bl); β = A \ B
    varL(e, L) = (Ae = parts(e, bl)[1]; dot(L, Ae \ L))
    function satt(L)
        v = varL(η, L)
        g = [(varL(η .+ 1e-4 .* (1:5 .== j), L) - varL(η .- 1e-4 .* (1:5 .== j), L)) / 2e-4 for j in 1:5]
        return v, 2v^2 / dot(g, Acov * g)
    end
    τ, σ, ρ = unpack(η)
    for (k, nm) in enumerate(("uphill α", "downhill η", "trend θ"))
        v, ν = satt(Float64.(1:3 .== k))
        @printf("  %-11s %+.4f ± %.4f (df %.1f, p = %.4f); runner SD %.4f\n", nm, β[k], sqrt(v), ν, tdist_p(β[k] / sqrt(v), ν), τ[k])
    end
    L = [-1.0, 1.0, 0.0]; v, ν = satt(L)
    @printf("  |α| − |η| = %+.4f ± %.4f (df %.1f, p = %.4f)\n", dot(L, β), sqrt(v), ν, tdist_p(dot(L, β) / sqrt(v), ν))
    @printf("  σ = %.3f, ρ = %.3f per km\n", σ, ρ)
    v3, ν3 = satt([0.0, 0.0, 1.0])
    # BLUP of the runner's trend: τ₃² (XᵀP(y − Xβ))₃, with P the projector of `project`
    δ = [(proj = project(η, b)[1]; -(β[3] + τ[3]^2 * dot(proj(b.X)[:, 3], proj(b.y - b.X * β))) / 200) for b in bl]
    @printf("  mean drift δ = %+.4f ± %.4f (p = %.3f); SD of the runner effect %.4f; SD of the shrunken δᵢ %.4f\n",
            -β[3] / 200, sqrt(v3) / 200, tdist_p(β[3] / sqrt(v3), ν3), τ[3] / 200, std(δ))
    @printf("  shrunken δᵢ: median |δᵢ| = %.4f; decreasing %d, increasing %d; max |δᵢ| = %.3f\n",
            median(abs.(δ)), count(δ .> 0), count(δ .< 0), maximum(abs.(δ)))
    # the pacing scale: σ_δ is linear in the median it is matched to (0.0275 ↔ 0.0202)
    @printf("  σ_δ matched to that median, by the ratio 0.0275/0.0202 measured on the published field: %.4f\n", median(abs.(δ)) * 0.0275 / 0.0202)
    # likelihood ratio for a trend per runner against a common one (τ₃ → e⁻¹², as in calibration.py)
    f0 = e4 -> nreml([e4[1], e4[2], -12.0, e4[3], e4[4]], bl)
    r0 = bfgs(f0, [η[1], η[2], η[4], η[5]])
    @printf("  likelihood ratio, trend per runner against a common one: χ² = %.1f (restricted fit converged: %s)\n", 2 * (r0[2] - best[2]), r0[4])
    return nothing
end

length(ARGS) ≥ 1 || error("usage: pooled_fit.jl SPLITS.csv [label=regex ...]")
df0 = CSV.read(ARGS[1], DataFrame); df0.runner = String.(df0.runner)
sets = length(ARGS) == 1 ? ["all runners" => r""] : [String(split(a, '='; limit = 2)[1]) => Regex(split(a, '='; limit = 2)[2]) for a in ARGS[2:end]]
for (label, re) in sets
    sub = df0[occursin.(re, df0.runner), :]
    nrow(sub) > 0 || error("no runner matches $re")
    fit(sub, "$label  [$(basename(ARGS[1]))]")
end
