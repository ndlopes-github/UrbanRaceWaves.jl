# Courses

Control points of the four course designs of R. Enguiça and N. D. Lopes, *The modelling of
urban running races*, J. Math. Ind. **13**:8 (2023): position along the course, elevation
and road width, with the expression each number comes from in the first paper's code.

| file | course |
| --- | --- |
| `track1_imaginary1.csv` | design 1, flat |
| `track2_imaginary2.csv` | design 2, the course with a pinch near 4000 m |
| `track3_silvestre.csv` | design 3, the 10 km São Silvestre de Lisboa |
| `track4_invsilvestre.csv` | design 4, the same run in the opposite direction |

The package builds its courses from these values (`silvestre_course()`, `variable_course()`,
`inverted_silvestre_course()`, `flat_course()`); the files are the record of where the
values come from. Do not fit a cubic spline straight through the points of designs 3 and
4: the width has three 40 m steps and the spline overshoots them. The package resamples
first, as `read_course` does for a course of your own.

A course of your own is a CSV with the columns `distance_m`, `elevation_m`, `width_m`,
measured from the start line; pass it with `--course`.
