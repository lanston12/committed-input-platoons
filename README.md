# Committed-input certificate feasibility for truck platoons

Minimal MATLAB reproduction for *Committed-Input Certificate Feasibility Limits for Heavy-Duty Truck Platoons With Brake Fade and Actuation Delays*, by Jianbo Feng, Bingying Guo, and Zepeng Gao.

## Run the examples

Download `TITS_MINIMAL_REPRODUCTION.zip` from [release v1.0.0](https://github.com/lanston12/committed-input-platoons/releases/tag/v1.0.0) or check out that tag. Extract the files into one folder, open that folder in MATLAB, and run

```matlab
out = run_minimal;
```

MATLAB R2022b with Optimization Toolbox is the reference environment. The history certificates use `linprog`. The command writes the computed CSVs to a new temporary folder and prints its location. To choose the output folder, use `run_minimal('core', fullfile(pwd,'results'))`.

| Example | Operation performed by the default run | Result to check |
| --- | --- | --- |
| D16, two history pairs | Replay both command packets from each common seed, recompute the sufficient and necessary future bounds, and solve for the fleet interval. | For the wider pair the common reserve is 0.389711, between the upper bound 0.387449 and lower bound 0.391974. The common initial-reserve interval is [0.891341, 0.895866). At this opening the online observation bounds leave the two-sided decision unresolved. |
| Path 833, pair 315 | Replay both packets from the common state and reserve. Recompute the four-follower joint certificate and the exclusion bound. | The two exact reserves are 0.478454 and 0.508353 for follower 1. The online bounds also separate the two histories. |
| Fleet opening regions | Evaluate the interval formula for all 702 designs from their stored cumulative debits, future bounds and guard flags. | At capacity 2, the opening limits 1 and 2 yield 29 and 76 positive intervals. The excluded fleet has a componentwise reserve advantage in 27 of the first 29. |
| Full-execution frontiers | Compare the fleet corner of each stored frontier with the stored road summary for six certification rules on sixteen 120-s executions. | Mode consistency alone accounts for a 65.82% capacity reduction on D07. Adding interval cancellation saves more than 0.000001 on D01, D03, D05 and D08. |
| Scalar interval check | Rerun the 2,000 fixed-seed scalar tests on the archived coefficients. | 1,352 nonempty and 648 empty cases, with zero endpoint failures, false exclusions on the test grid, or minimum-debit failures. |

Paper reserves and capacities use square metres times seconds. The D16 common openings refer to the specified reachable pasts. The number of fleet examples counts oriented history pairs.

## Recompute the road frontiers

```matlab
out = run_minimal('smoke');   % core checks plus 3 s each on D07 and D10
out = run_minimal('full');    % core checks plus 120 s on all 16 roads
```

The full run starts from the sixteen scenario inputs, advances the plant on fixed commands, constructs the stagewise and interval receipts, and runs the backward frontier recursion. It checks the recomputed breakpoints and road thresholds against the archived tables. Both simulation modes write their outputs under `simulated_frontiers`. The short smoke trajectories exercise the same code. The published thresholds are for the full 120 seconds.

## Files

- `inputs/` contains the sixteen road configurations and frozen controller parameters.
- `records/` contains the D16 seed states and command packets, the Path 833 inputs for pair 315, the debit histories and future bounds used in the fleet formula, and the two published road-frontier tables.
- The top-level MATLAB functions implement the same plant, certificate tests and backward recursion as the paper's full reproduction archive. `run_minimal.m` selects the cases and checks the results.
- For the original interval-reference calculations, run `out = run_tits_strong_reference('full'); reproduce_interval_unit_checks(out);` in base MATLAB. The scalar check can also be run separately with `reproduce_interval_unit_checks(tempname)`. `records/reference_csv_sha256.csv` lists the reference hashes for the legacy Windows R2022b CSVs.
