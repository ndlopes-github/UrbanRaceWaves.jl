# Runner profiles

`splits_33_runners.csv` holds the kilometre splits used to calibrate the runners' response
to slope and their pacing: 2187 splits of 33 runners.

- `M01` to `M12` and `T13` are 13 measured runners. Their names are replaced by codes.
- `S01` to `S20` are 20 constructed profiles, built to reflect empirical situations; they
  are not measured data.

The codes keep the alphabetical order of the original identifiers. The calibrated field
takes the runners in sorted order, so that order is part of what reproduces the paper's
numbers; this is why one measured runner has the prefix `T`.

Columns: `lap` (the kilometre within the race), `race_id`, `runner`, `elev_up` and
`elev_down` (metres climbed and descended in the split), `frac_race` (position of the
split in the race, 0 to 1), `speed_dev_pct` (the split speed's deviation from the runner's
mean speed in that race, in percent), `baseline_speed` (that mean speed, km/h), `cum_km`,
`race_len` (km), `pace_seconds`, `speed_kmh`.
