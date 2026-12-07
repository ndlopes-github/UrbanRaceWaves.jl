# UrbanRaceWaves.jl

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24926197.svg)](https://doi.org/10.5281/zenodo.24926197)

Simulation and optimization of wave starts for mass-participation urban running races, in Julia.

An organizer of a large road race must decide how many waves to start, how to split the field
among them and how long to wait between them. This package does two things with one model of
the race:

1. **Simulate a plan.** Given a course, a field of runners and a start plan, it simulates the
   race runner by runner and reports the time lost to crowding, the duration of the event and
   where and how badly the course is congested.
2. **Compute a plan.** Given a course and a field, it searches for the plan (number of waves,
   share of the field in each, gaps between them) that minimizes one objective combining those
   quantities.

It is the code of

> R. Enguiça and N. D. Lopes, *Simulation-based optimization of wave-start configurations for
> urban running races* (submitted),

and extends the model of

> R. Enguiça and N. D. Lopes, *The modelling of urban running races*,
> Journal of Mathematics in Industry **13**:8 (2023).
> [doi:10.1186/s13362-023-00136-3](https://doi.org/10.1186/s13362-023-00136-3)

whose code is at [`ndlopes-github/BoostRace`](https://github.com/ndlopes-github/BoostRace).

![A race of 10 000 runners started in seven waves](examples/seven_waves/plan.gif)

## Install

Julia 1.11 or later (the paper's runs used 1.13.0).

```bash
git clone https://github.com/ndlopes-github/UrbanRaceWaves.jl
cd UrbanRaceWaves.jl
julia --project=. -e 'using Pkg; Pkg.instantiate()'
```

`Manifest.toml` pins the versions of every dependency used for the paper.

## 1. Simulate a plan

```bash
julia -t 8 --project=. scripts/simulate.jl --shares 1,1,1 --gaps 300,300 --out out/three --animate
```

This starts the 10 000 runners of the default field on the default course, the 10 km São
Silvestre de Lisboa, in three equal waves five minutes apart. `--shares` gives the waves' shares
of the field, fastest wave first, in any units; `--gaps` gives the gaps in seconds, each from
the last runner of a wave crossing the start line to the next wave's start.

The run takes about 4 minutes on 8 threads, video included (about 10 minutes on one), and writes
to `out/three`:

| file | content |
| --- | --- |
| `plan.txt` | the scores, as below |
| `plan_waves.csv` | one row per wave: size, start speed, departure, mean time lost |
| `plan_seeds.csv` | one row per draw of the field: every term of the objective |
| `plan.png` | the figure below |
| `plan.mp4` | a video of the race (with `--animate`) |

```text
Plan of 3 waves on "silvestre" (10.0 km), 10000 runners
  wave    share   runners   start speed   departs (seed 1)
  1      33.3 %      3333     3.52 m/s         0:00
  2      33.3 %      3333     2.87 m/s         6:56
  3      33.3 %      3334     2.34 m/s        13:58

Mean over 8 draws of the field (± standard error):
  time lost to crowding, per runner     104.8 ± 0.3 s
  event span, gun to last finisher    1:58:22 ± 12 s
  worst crowding B_max                   3.18 ± 0.04   (1 = the danger density; seed 1: worst at 0.82 km)
  objective J                          0.7505 ± 0.0042
```

![Three equal waves, five minutes apart](examples/three_waves/plan.png)

The top panel shows the worst crowding reached at each point of the course, against the
discomfort and danger thresholds; the road narrows from 16 m to 6 m in the first kilometre and
that is where the peak falls. The first 500 m, the start zone, are not tested for danger. Below
are the runners on the course over time, the arrivals at the finish and the time each wave
loses to crowding.

![The race in three waves](examples/three_waves/plan.gif)

### A second example: the plan computed in the paper

```bash
julia -t 8 --project=. scripts/simulate.jl --shares 26.6,18.8,16.8,9.4,10.1,10.1,8.2 \
      --gaps 15,15,15,15,15,15 --out out/seven --animate
```

Seven unequal waves with the shortest gaps allowed, which is what the search of section 2
returns for this course when every runner starts in their own wave:

| | three equal waves, 300 s | seven waves, 15 s |
| --- | --- | --- |
| time lost to crowding, per runner | 104.8 s | 58.1 s |
| event span | 1:58:22 | 1:50:10 |
| worst crowding B_max | 3.18 | 2.39 |
| objective J | 0.7505 | 0.6317 |

![Seven waves with closed gaps](examples/seven_waves/plan.png)

The outputs of both examples are in [`examples/`](examples).

### Misplaced runners

Runners who start in a wave other than their own change the picture, and an organizer should
expect some. `--mixing 0.1` misplaces 10 % of the field. With closed gaps a few percent of
misplaced runners are enough to raise the time lost markedly; with long gaps a plan is robust
to them. Mixing is an input to both uses, never something the search chooses.

### From Julia

```julia
using UrbanRaceWaves, CairoMakie

plan = from_fractions([1, 1, 1], [300.0, 300.0])     # or equal_waves(3, 300.0)
r = simulate_plan(plan; seeds = 1:8, mixing = 0.0)
r                                    # prints the report
wave_summary(r)                      # the table of waves
save("plan.png", plot_plan(r))
animate_plan(r, "plan.mp4")
```

## 2. Compute a plan

```bash
julia -t 2 --project=. scripts/optimize.jl --out out/search --animate
```

The search is simulated annealing over the number of waves, the shares and the gaps. It runs as
independent chains from two starts, three equal waves with closed gaps and with 300 s gaps,
because with misplaced runners the two starts lead to different plans. Each chain's best plan is
then scored again on draws of the field that no chain saw, and the best plan is simulated and
drawn as in section 1.

It writes `search.txt` and `search_plans.csv` (one row per chain: its plan, its score on the
selection draws and on the fresh ones), then `best_plan.txt`, `best_plan_waves.csv`,
`best_plan_seeds.csv`, `best_plan.png` and, with `--animate`, `best_plan.mp4`.

| option | meaning |
| --- | --- |
| `--mixing P` | share of misplaced runners, e.g. `0.1` |
| `--chains N` | chains per start, each with its own seed (default 1, so two chains) |
| `--iterations N` | proposals per chain (default 200, as in the paper) |
| `--compare A,../G,..` | a plan to measure the result against, as shares/gaps, e.g. `40,35,25/60,60` |

**Cost.** At 10 000 runners one evaluation of a plan (a race and its reference without crowding)
takes about 65 s, and a chain of 200 proposals took 11 to 21 hours on one core in the paper's
runs. Give Julia one thread per chain. Every evaluation is written to `out/search/journals`, so
a run that is killed resumes where it stopped when the same command is given again.

**A first trial.** To see the whole procedure work in minutes, use a small field and a few
proposals:

```bash
julia -t 2 --project=. scripts/optimize.jl --n 1000 --iterations 10 --out out/trial
```

A thousand runners do not crowd a road as ten thousand do, so the plan such a trial returns says
nothing about the full race.

**Reading the result.** Plans with different numbers of waves often score alike; `search.txt`
lists those not separated from the best. With misplaced runners, chains from the same start can
end at different plans, so run several (`--chains 3`). The plan to use is the best on the selection draws (seeds 1 to 8); the score to quote is the one on the fresh draws (seeds 9 to 16), which did not take part in the choice. The
number of waves is bounded by `K_max = 7`; without misplaced runners the search goes to that
bound, so set the bound to what you can operate.

The paper takes one step that `compute_plan` does not. It also scores 24 simple rules, `K`
equal waves with one common gap (`K` from 2 to 7, gaps of 15, 120, 300 and 400 s), and chooses
among the chains' plans and the best rule on fresh draws. With misplaced runners a rule with
long gaps can beat the plan a chain returns, so score a few of them with `simulate_plan`
beside the plan before adopting it.

### From Julia

```julia
s = compute_plan(; mixing = 0.1, chain_seeds = [20260928, 20261016], journal_dir = "journals")
best_plan(s)                # the plan
equivalent_plans(s)         # those not separated from it
r = simulate_plan(best_plan(s); mixing = 0.1)
```

## Your own race

Both scripts take the same options for the course and the field:

| option | meaning |
| --- | --- |
| `--course FILE` | a CSV with columns `distance_m`, `elevation_m`, `width_m`, measured from the start line |
| `--laps N` | laps of that course |
| `--runners FILE` | a CSV of finishing times, in seconds or as `h:mm:ss`, such as last year's results |
| `--distance M` | the distance those times are for, in metres (default: the course's length) |
| `--n N` | runners to simulate (default: as many as the finishing times) |

In Julia these are `read_course`, `read_finish_times`, `finish_time_field` and `paper_field`.
The 500 m start zone suits a 10 km course; for a much shorter one pass your own
`CrossingSpec(x_start = ..., harmonic_speed = true)` to `simulate_plan` and `compute_plan`.

## The model in brief

Each runner has a pace of their own, drawn from a distribution of finishing times, which
responds to the slope (differently uphill and downhill) and drifts over the race according to a
pacing type. A runner is slowed by the density of runners within a few metres ahead and takes
the speed of the slower ones in front. Waves leave when the previous wave has cleared the start
line and the gap has elapsed.

A plan is scored by `J`, a weighted sum of five terms, each relative to the same field started
as one wave: time lost to crowding (weight 0.25), the event's span (0.15), the extent of
discomfort along the course (0.30), the number of waves (0.10) and the peak of dangerous
crowding beyond the start zone (0.20). The conclusions drawn from `J` depend on these weights;
pass `spec = ObjectiveSpec(alpha = ..., Kmax = ..., Tmax = ...)` for others.

`paper_law()`, `paper_objective()`, `paper_crossings()` and `paper_field()` return the settings
of the paper and are the defaults of `simulate_plan` and `compute_plan`. `Baseline()` is the
speed law of the first paper, kept so that results can be compared on the same footing.

## Reproducing the paper

| path | content |
| --- | --- |
| `data/courses`, `data/published_tables` | the courses and the tables of the first paper |
| `data/runners/splits_33_runners.csv` | the split times behind the calibration, runners' names replaced by codes |
| `scripts/paper/runs.tsv` | the command of each job of the paper's programme, one per line: the job's name, then its command |
| `records/journal_*.tsv` | every evaluation behind the paper's tables: one file per job, one line per plan and draw, with the five terms of `J` |
| `records/*.txt`, `records/*.tsv` | the paper's numbers as the scripts below print them from those evaluations |
| `scripts/paper/` | the programme's scripts: the two that run the jobs (`sa_chains.jl`, `score_configs.jl`) and those that print the paper's numbers and draw its figures from the records |
| `supplementary/urban_races_supplementary.pdf` | the paper's supplementary material: the tables its text summarizes (source alongside) |

To print the numbers and redraw the figures from the stored records, without simulating:

```bash
julia --project=. scripts/paper/r2_numbers.jl      # the tables of the results, into records/r2_numbers.txt
julia --project=. scripts/paper/review_numbers.jl  # simple rules, the window recorder, better visited plans, the count of the chains
julia --project=. scripts/paper/selection_numbers.jl  # each scenario's candidates, the plan reported and its margins
julia --project=. scripts/paper/checks_numbers.jl  # the checks: time step, window speed, kernel, two-lap course
julia --project=. scripts/paper/envelope_numbers.jl  # the largest spans and the range of each term of J over the records
julia --project=. scripts/paper/sve_analysis.jl    # the two speed laws on the same plans
julia --project=. scripts/paper/more_chains.jl     # the further chains and K_max = 10
julia --project=. scripts/paper/reweight_1114.jl   # the plans under perturbed weights
julia --project=. scripts/paper/jmix_figure.jl     # the objective against the mixture
julia --project=. scripts/paper/regime_figure.jl   # the objective over the number of waves and the gap
julia --project=. scripts/paper/plans_figure.jl    # the reported plans
```

They write their numbers into `records/` and their figures into `figures/`. `review_numbers.jl` and
`selection_numbers.jl` also write Tables S4, S5 and S10 to S14 of the supplementary material,
as `records/*_table_*.tex`, and `julia scripts/paper/supplement_tables.jl` puts them into its
source (`... supplement_tables.jl check` tells whether the source agrees with the records). Four more compute what
they print from the data, with no race, in seconds to minutes:

```bash
julia --project=. scripts/paper/start_speeds.jl               # the waves' start speeds
julia --project=. scripts/paper/calibration/field_numbers.jl  # the calibrated runner field
julia --project=. scripts/paper/calibration/pooled_fit.jl data/runners/splits_33_runners.csv
julia --project=. scripts/paper/calibration/momentum_test.jl data/runners/splits_33_runners.csv
```

The last two take `label=regex` arguments and then fit the runners whose code matches. What the
paper and the supplementary material state for the measured runners alone (codes `M` and `T`),
for the constructed profiles alone (`S`) and for the constructed runner of the paper's figure
of the slopes comes from:

```bash
julia --project=. scripts/paper/calibration/pooled_fit.jl data/runners/splits_33_runners.csv 'measured=^[MT]' 'constructed=^S'
julia --project=. scripts/paper/calibration/momentum_test.jl data/runners/splits_33_runners.csv 'measured=^[MT]' 'constructed=^S'
julia --project=. scripts/paper/calibration/pooled_fit.jl data/runners/splits_33_runners.csv 'S12=^S12$'
```

To run a job again, give Julia its line of `runs.tsv` (the first column is the job's name, the second its command):

```bash
julia --project=. $(grep -m1 ' m32check_d3_m0 ' scripts/paper/runs.tsv | cut -f2)
```

The jobs whose runner field reads `paced0.031:calibrated33` used the calibrated field as it was
before its per-runner fits were centred on each race's means. `paced0.031:centred33` superseded
it, and the paper's calibrated scenarios are those of `centred33`; the records of the earlier
field are kept. The jobs with `tord=1` score plans again with the crossings of a step taken in
time order (Section S7 of the supplementary material).

A job whose record is present first checks it: the settings must match the record's
fingerprint, and its first entry is simulated again and must agree bit for bit. It then
computes only what the record lacks. Delete the record to compute the job from nothing; the
whole programme took about a week on eight cores. Results are deterministic given the seeds,
and were obtained with Julia 1.13.0 on Linux (x86-64) with the versions of `Manifest.toml`.

## Tests

```bash
julia --project=. -e 'using Pkg; Pkg.test()'
```

About 18 300 tests, 5 minutes. They include the original speed law against the tables of the
first paper.

## Use of generative AI

During the preparation of this work, the authors used Claude (Anthropic; Claude Opus 5.5 and
Claude Fable 5.2) to assist with the development of the Julia code of this repository, which
implements the model, runs the simulations and the optimizations and produces the tables and
figures of the paper, and with the writing of its documentation. The authors reviewed and
edited the code and the text as needed and take full responsibility for them.

## Licence and citation

MIT, see [`LICENSE`](LICENSE). If you use this software, please cite the two papers above and
the software itself, as [`CITATION.cff`](CITATION.cff) gives it ("Cite this repository" on
GitHub). Version 1.0.0, the version of the second paper, is archived at Zenodo:
[doi:10.5281/zenodo.24926197](https://doi.org/10.5281/zenodo.24926197).
