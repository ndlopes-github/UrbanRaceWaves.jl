# Supplementary material

`urban_races_supplementary.pdf` is the supplementary material of the paper: the tables that its
text summarizes (S1 to S14) and the notes behind some of its one-sentence statements.
`urban_races_supplementary.tex` is its source.

The numbers of those tables are printed from the evaluation records by the scripts of
`scripts/paper`, into files kept with the records:

| file | printed by | tables |
| --- | --- | --- |
| `records/r2_numbers.txt` | `scripts/paper/r2_numbers.jl` | S1 to S3 and S6 |
| `records/r2_plans.tsv` | `scripts/paper/r2_numbers.jl` | the plans of the best chains and their comparators (S3) |
| `records/selection_numbers.txt` | `scripts/paper/selection_numbers.jl` | S4, S5 and S11 to S13: the candidates, the plans reported and their margins |
| `records/selection_plans.tsv` | `scripts/paper/selection_numbers.jl` | the plans reported, at full precision (S4) |
| `records/reweight_1114.txt` | `scripts/paper/reweight_1114.jl` | S7 |
| `records/more_chains.txt` | `scripts/paper/more_chains.jl` | S8 and S9 |
| `records/review_numbers.txt` | `scripts/paper/review_numbers.jl` | S10 and S14: the simple rules and the plans a chain visited |
| `records/envelope_numbers.txt` | `scripts/paper/envelope_numbers.jl` | the spans and the ranges of the terms quoted in Section S9 |

Tables S4, S5 and S10 to S14 are not typed by hand. The two scripts write them as
`records/*_table_*.tex`, and `julia scripts/paper/supplement_tables.jl` copies each into the
source, between its two marker lines (`%%GENERATED <file>` and `%%END GENERATED`). With `check`
the script changes nothing and tells whether the source still agrees with the records.
