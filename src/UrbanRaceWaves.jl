"""
    UrbanRaceWaves

Microscopic simulation and wave-start optimisation for mass-participation urban
running races.

Successor to the model of Enguiça & Lopes, *J. Math. Ind.* **13**:8 (2023),
extended as in the follow-up paper: kernel-smoothed
density interaction, asymmetric slope response, pacing types and momentum, bottleneck
detection, multi-loop courses, and simulation-based optimisation of the
wave-start configuration.

The published model is retained as [`Baseline`](@ref) so that optimiser results
can be compared against the published tables on identical footing.
"""
module UrbanRaceWaves

using CairoMakie
using CSV
using DataFrames
using DataInterpolations
using Distributions
using LinearAlgebra
using Printf
using Random
using Statistics
using StatsBase

# --- course geometry ------------------------------------------------------
export Course, flat_course
export variable_course, silvestre_course, inverted_silvestre_course, silvestre_loop_course
export racedistance, wrap, laps, elevation, slope, width, vital_area

# --- model specification --------------------------------------------------
export ModelKind, Baseline, Enriched
export ModelSpec, SimConfig, nsamples, congestion_weight, kernel, kernel_mass, kernel_reach
export memory_time, momentum_persistence

# --- wave configuration ---------------------------------------------------
export WaveConfig, nwaves, wave_fractions, from_fractions
export departure_times, wave_sizes, scheduled

# --- runners --------------------------------------------------------------
export Population, StartAssignment
export sample_population, assign_start, finish_time_quantile, speed_moments
export PacingSpec, published_pacing, pacing_type_probabilities, draw_pacing!, PacedField
export FINISH_TIME_COUNTS

# --- figures --------------------------------------------------------------
export plot_course, plot_start, plot_speed_distribution

# --- simulation -----------------------------------------------------------
export SimWorkspace, GeometryTable, RaceRun, loop_diagnostics
export simulate, reference_run, mixture_start
export total_time, time_lost_per_runner

# --- congestion as a crossing count (§5) ----------------------------------
export momentum_retention, advance_state!
export CrossingSpec, CrossingField, crossing_threshold, record_crossing!, sweep_crossings!
export flush_crossings!
export congested, bottleneck_positions, proximity_ratio, safety_excess, ncandidates, mean_density
export bmax, bmax_location, bmax_zone

# --- remediation sweep and the chance constraints (§5-§6) -----------------
export proximity_at, bmax_at_gap
export ThresholdGap, threshold_gap
export ExceedanceEstimate, exceedance_probability, wilson_interval
export RunnerFit, ConditionalFit, load_splits, fit_runners,
       momentum_length, conditional_fit, bootstrap_population,
       slope_up_lin, slope_down_lin
export LOROScore, LOROSummary, loro_r2, loro_summary

# --- quality metric -------------------------------------------------------
export delay_weight, MetricTerms, metric_breakdown, quality_metric

# --- the organiser's objective and feasible set (§6, R2a) ---------------
export ObjectiveSpec, ObjectiveReference, ObjectiveTerms, Feasibility, wave_shares,
       stick_breaking, from_stick_breaking, gap_slack, from_gap_slack, random_waveconfig
export term_vector, feasible, satisfies_horizon, within_horizon, admissible, cap_admissible
export objective_reference, evaluate, saa, SAAEstimate, rescore, nominal_mixing
export EvalJournal

# --- simulated annealing (§6, R2b) ----------------------------------------
export SAOptions, SAStep, SAResult, anneal, acceptance_rate

# --- Bayesian optimisation (§6, R2c) --------------------------------------
export GPSpec, GPFit, BOResult
export fit_gp, posterior, expected_improvement, matern52, random_config, bayesopt

# --- the Table 8-9 benchmark ----------------------------------------------
export PublishedConfig, BenchmarkRow, PUBLISHED_DIR
export published_configs, published_course, project_to_theta
export benchmark_published, best_published, scale_mixture
export exchange_mixture, mixture_at, mixture_for, m_max, displaced_fraction

# --- the two uses for a race organizer: simulate a plan, compute a plan ---
export stated_law, paper_law, paper_objective, paper_crossings, paper_field, organizer_config, FinishTimeField, published_field, finish_time_field
export equal_waves, paired_difference
export PlanReport, simulate_plan, time_lost, wave_summary
export ChainResult, PlanSearch, compute_plan, best_plan, equivalent_plans
export read_course, read_finish_times
export plot_plan, animate_plan

include("course.jl")
include("course_fixtures.jl")
include("model.jl")
include("waves.jl")
include("population.jl")
include("pacing.jl")
include("visualize.jl")
include("crossings.jl")
include("remediation.jl")
include("simulate.jl")
include("enriched.jl")
include("metric.jl")
include("objective.jl")
include("journal.jl")
include("anneal.jl")
include("bayesopt.jl")
include("benchmark.jl")
include("calibration.jl")
include("organizer.jl")
include("plan_figures.jl")

end # module
