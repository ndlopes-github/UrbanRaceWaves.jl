#!/usr/bin/env julia
#
# The test of Appendix D of the paper: is the persistence of pace between
# kilometres a lag in the response to the slope, or a correlation of the residuals?
#
#     julia --project=. scripts/paper/calibration/momentum_test.jl SPLITS.csv [label=regex ...]
#
# Each `label=regex` tests the runners whose name matches; with none, all runners.
# Nothing is written.
#
# THE MODELS, by pooled least squares on the pairs of consecutive splits (lap k−1 and
# lap k of one race, laps differing by exactly one), y the speed deviation in percent,
# u and d the metres climbed and descended over the kilometre, with an intercept:
#
#   U  unrestricted   y_k = c + φ y_{k−1} + a_u u_k + a_d d_k + b_u u_{k−1} + b_d d_{k−1}
#   1  momentum       b_u = b_d = 0: the runner relaxes towards the slope target, and
#                     the previous kilometre's elevation has no effect of its own
#   2  AR residuals   b_u = −φ a_u, b_d = −φ a_d: an instantaneous response with
#                     residuals correlated as φ
#
# Model 2 is linear in (c, a_u, a_d) for a fixed φ, so it is fitted by a scan of φ
# on [−0.5, 0.95] in steps of 5e-4 followed by a golden-section search on the
# bracketing interval, to 1e-10 in φ.
#
# REPORTED. Akaike's criterion as n log(RSS/n) + 2k; the F test of each restriction
# against U, two restrictions each, whose p-value is exact for two numerator degrees
# of freedom, P(F_{2,ν} > f) = (1 + 2f/ν)^{−ν/2}; and the Wald test of b_u = b_d = 0
# in U with a covariance clustered by runner (CR1), referred to F_{2,G−1} for G
# runners. For model 2 the F test treats the nonlinear restriction as if linear,
# which is asymptotic.
#
# THIS IS A PORT FROM THE TEXT of version 11.14, not from the authors' code, which
# the rerun package does not hold. On the fourteen measured runners of
# data/exp_raw/section5_clean_splits.csv it gives 1146 pairs and criteria 4312, 4271
# and 4271, where the paper printed 4309, 4272 and 4271: the specification is
# close to the authors' and not identical to it.

using CSV, DataFrames, Statistics, LinearAlgebra, Printf

pF2(f, ν) = (1 + 2f / ν)^(-ν / 2)

function pairs_of(df)
    Y = Float64[]; L = Float64[]; U = Float64[]; D = Float64[]; U1 = Float64[]; D1 = Float64[]
    who = String[]
    for g in groupby(df, [:runner, :race_id])
        for k in 2:nrow(g)
            g.lap[k] == g.lap[k-1] + 1 || continue
            push!(Y, g.speed_dev_pct[k]); push!(L, g.speed_dev_pct[k-1])
            push!(U, g.elev_up[k]); push!(D, g.elev_down[k])
            push!(U1, g.elev_up[k-1]); push!(D1, g.elev_down[k-1])
            push!(who, g.runner[k])
        end
    end
    return Y, L, U, D, U1, D1, who
end

function golden(f, a, b; tol = 1e-10)
    r = (sqrt(5) - 1) / 2
    c, d = b - r * (b - a), a + r * (b - a)
    fc, fd = f(c), f(d)
    while b - a > tol
        if fc < fd
            b, d, fd = d, c, fc; c = b - r * (b - a); fc = f(c)
        else
            a, c, fc = c, d, fd; d = a + r * (b - a); fd = f(d)
        end
    end
    return (a + b) / 2
end

function test(df, label)
    Y, L, U, D, U1, D1, who = pairs_of(df)
    n = length(Y); o = ones(n)
    G = length(unique(who))
    XU = [o L U D U1 D1]; X1 = [o L U D]
    bU = XU \ Y; eU = Y - XU * bU; rU = sum(abs2, eU)
    b1 = X1 \ Y; r1 = sum(abs2, Y - X1 * b1)
    fit2(φ) = (X = [o U .- φ .* U1 D .- φ .* D1]; y = Y .- φ .* L; b = X \ y; (sum(abs2, y - X * b), b))
    φs = range(-0.5, 0.95; step = 5e-4)
    i = argmin([fit2(φ)[1] for φ in φs])
    φ = golden(x -> fit2(x)[1], φs[max(i - 1, 1)], φs[min(i + 1, length(φs))])
    r2, b2 = fit2(φ)
    aic(r, k) = n * log(r / n) + 2k
    ν = n - 6
    F1 = ((r1 - rU) / 2) / (rU / ν); F2 = ((r2 - rU) / 2) / (rU / ν)
    # CR1 by runner, and the Wald test of the two lagged-elevation coefficients
    B = inv(XU'XU); M = zeros(6, 6)
    for w in unique(who)
        s = XU[who .== w, :]' * eU[who .== w]
        M += s * s'
    end
    V = B * M * B * (G / (G - 1)) * ((n - 1) / (n - 6))
    b = bU[5:6]; W = (b' * (V[5:6, 5:6] \ b)) / 2
    @printf("\n%s: %d runners, %d pairs of consecutive splits\n", label, G, n)
    @printf("  Akaike: momentum %.0f, AR residuals %.0f, unrestricted %.0f\n", aic(r1, 4), aic(r2, 4), aic(rU, 6))
    @printf("  restriction of the momentum model:  F = %.2f, p = %.4f\n", F1, pF2(F1, ν))
    @printf("  restriction of the AR model:        F = %.2f, p = %.4f\n", F2, pF2(F2, ν))
    @printf("  unrestricted: φ = %.3f, a = (%+.3f, %+.3f), on the previous kilometre's elevation (%+.3f, %+.3f)\n", bU[2:6]...)
    @printf("  AR model: φ = %.3f, a = (%+.3f, %+.3f), so −φ a = (%+.3f, %+.3f)\n", φ, b2[2], b2[3], -φ * b2[2], -φ * b2[3])
    @printf("  previous kilometre's elevation has no effect, clustered by runner: F = %.2f, p = %.4f (F with 2 and %d d.f.)\n",
            W, pF2(W, G - 1), G - 1)
end

df0 = CSV.read(ARGS[1], DataFrame); df0.runner = String.(df0.runner)
sort!(df0, [:runner, :race_id, :lap])
sel = ARGS[2:end]
isempty(sel) && test(df0, "all runners")
for a in sel
    label, re = split(a, '='; limit = 2)
    test(filter(r -> occursin(Regex(re), r.runner), df0), label)
end
