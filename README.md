# Intelligent Energy Management Systems for Smart Grids

MathWorks Challenge Project 250 · Hao Hu · North China University of Technology

The study schedules four batteries and flexible demand on an IEEE 33-bus feeder with three PV units and two wind units. It trains day-ahead demand and PV forecasters, optimises the next day's schedule, then applies that schedule to realised profiles in Simulink. The case runs at hourly resolution for 24 hours.

## Run the study

Open this folder in MATLAB R2023b and run:

```matlab
run_all                   % Reproduce the figures and results/summary.json
run_all(true)             % Also show the figures
addpath tests
run_tests
```

The study uses Optimization Toolbox, Statistics and Machine Learning Toolbox, and Simulink. The first Simulink compile and figure export contribute to runtime. The JSON summary records the elapsed time on each run. The earlier dispatch-only run took about 2 seconds.

## Day-ahead forecasting

`data/forecast_history.m` generates 100 reproducible synthetic days of demand, PV production, temperature, and cloud-dependent solar resource. The calendar and noisy day-ahead temperature and irradiance estimates are the model inputs. Days 1–80 train two least-squares boosted regression-tree ensembles using [fitrensemble](https://www.mathworks.com/help/stats/fitrensemble.html). Days 81–100 form the chronological test set, and day 100 is the dispatch case. Wind follows the same deterministic profile in planning and replay.

| Held-out metric | RMSE |
|---|---:|
| Aggregate demand | 0.070 MW |
| Aggregate PV power | 0.079 MW |

The compact trained models are saved in `data/forecast_models.mat`. To retrain explicitly, run `addpath data src; forecast_profiles(ieee33_data(), true)`. The unmodified reference load profile peaks near 5.02 MW. Daily peak demand varies in the synthetic case.

## Dispatch and demand response

`vpp_dispatch.m` solves an LP with power balance, battery power and state-of-charge bounds, a cyclic terminal state of charge, and branch flow constraints. The objective includes energy purchases and sales, battery throughput cost, and a daily import demand charge. The study uses 2 CNY/kW for the demand charge. The optional carbon charge defaults to off and is applied consistently by dispatch and cost evaluation when enabled.

Demand can move out of hours at or above 0.90 CNY/kWh into hours at or below 0.40 CNY/kWh. The shift is limited by a 20% participating load share and an elasticity parameter of 0.8 per CNY/kWh of tariff spread, capped at full participation. Daily shifted-in energy equals shifted-out energy. Demand changes are distributed by rated bus demand and affect both system power balance and branch flows inside the LP. The ESS-only control uses the same tariff, demand charge, battery and realised profiles with shifting disabled.

### Results

In the day-ahead plan, cost fell from 70,420.76 CNY without storage or shifting to 49,267.03 CNY with storage and shifting (30.0%). The Simulink replay isolates the effect of shifting by comparing ESS-only and ESS-plus-demand-response schedules on the same realised day.

| Realised Simulink metric | ESS only | ESS + demand response |
|---|---:|---:|
| Shifted demand | 0.000 MWh | 5.223 MWh |
| Peak demand | 4.827 MW | 4.463 MW |
| Peak grid import | 4.644 MW | 5.185 MW |
| Daily operating cost | 51,812.46 CNY | 48,137.76 CNY |

Demand response reduced peak customer demand by 0.364 MW and cost by 3,674.69 CNY. Grid import peaked 0.542 MW higher because shifted-in load and battery charging coincided in cheap hours. The combined schedule recorded 90.25% battery efficiency, 18.40% direct renewable share, and 0.000 MWh of unserved load.

The corrected fixed-schedule mean, p95 and CVaR were 49,799.91 CNY, 50,714.28 CNY and 51,138.90 CNY. The degraded-forecast schedule had a mean cost of 49,850.48 CNY on the same scenarios. Planned branch loading peaked at 74.2% of rating and passed the network check.

The full pipeline took 25.7 seconds on the verification run, including Simulink and figure export. The MATLAB R2023b test suite passed all 22 tests.

## Simulink validation

`models/smart_grid_ems.slx` is an hourly aggregate power-and-energy model built in Simulink. `run_all` calls `simulate_microgrid` to run the model with the realised load after the scheduled shift, realised PV, wind, and the day-ahead battery commands. The battery state feeds back to the plant controller, which enforces power and SOC limits. The grid intertie is capped at the substation rating, and the controller reduces charging when necessary to prioritise load. The model logs import, export, charge, discharge, unserved demand, direct renewable use, battery energy and spilled power.

The reported battery efficiency is discharged energy plus the change in stored energy, divided by charged energy. The renewable share measures direct renewable supply to served demand. The reliability metrics are unserved energy and loss-of-load hours over the study day. This hourly model represents aggregate dispatch and reliability. Bus-level DC flow validation is separate. The model does not include Simscape Electrical components, switching transients, AC frequency dynamics, or reliability statistics across many days.

## Network and uncertainty checks

- `network_build.m` assembles a sparse reduced susceptance matrix and reuses its LU decomposition. The LP uses the resulting PTDF matrix. `dc_powerflow.m` solves the bus angles and computes branch flow from their differences. The branch check allows a relative numerical tolerance of `1e-9` at the rating. The voltage check uses a first-order drop approximation and bounds of 0.90–1.10 p.u.
- `renewable_uncertainty.m` applies 200 Student-t renewable realisations to the fixed deterministic schedule and to a schedule planned against a degraded renewable forecast. Both strategies use the same samples. Each reevaluation includes scheduled charging, discharging and shifted demand, as well as cycling, energy and demand charges. The RNG state is restored on exit. The nominal scenario cost is checked against the LP objective by the test suite.
- `self_healing.m` evaluates 32 single-bus faults with branch and tie ratings. Its restoration score measures the fraction of isolated load restored for each faulted-bus case.

## Outputs

`results/summary.json` records forecast errors, day-ahead costs, realised fixed-schedule costs, demand-response comparisons, Simulink metrics, contingency scores and runtime. Figures 1–4 show planned dispatch, state of charge, cost and grid import. Figure 5 shows corrected scenario costs. Figure 6 shows the single-fault restoration scores.

The feeder uses a DC power-flow approximation and aggregate battery dispatch allocated in proportion to unit power ratings. Forecast errors come from synthetic data, and the uncertainty module evaluates fixed schedules through grid rebalancing without solving a new network dispatch in each scenario.

## AI assistance

OpenAI Codex assisted with the resubmission changes, including the forecasting and demand-response implementation, the Simulink plant and integration, fixes to scenario costing and network validation, regression tests, and documentation. The weather, demand, and solar training records are reproducible synthetic data, and the reported results were produced by executing the MATLAB and Simulink project in MATLAB R2023b.

MIT license. See [LICENSE](LICENSE).
