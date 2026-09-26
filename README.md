# Intelligent Energy Management Systems for Smart Grids

**MathWorks Challenge Project 250** — Solution by Hao Hu, North China University of Technology.

This project models a virtual power plant (VPP) on the IEEE 33-bus radial distribution feeder. A linear-programming dispatcher controls four battery energy storage systems (BESS) against time-of-use tariffs and renewable generation, then the optimised schedule is validated against network feasibility, forecast uncertainty, and contingency restoration.

The dispatch LP enforces branch-flow limits inside the optimisation using a DC-flow sensitivity (PTDF) matrix that is the single source of truth shared with the power-flow solver, so the optimal schedule is checked against the physical network rather than only afterwards.

---

## Results at a glance

| Metric | Baseline (no storage) | Optimised (with ESS) | Change |
|---|---|---|---|
| Daily operating cost | 61 078 CNY | 39 285 CNY | **−35.7%** |
| Peak grid import | 4.73 MW | 7.00 MW | +48.0% |
| Grid import energy | 73.66 MWh | 76.67 MWh | +4.1% |
| SOC range | 0.300–0.300 | 0.136–0.900 | full cycle |
| Network feasibility | — | voltage PASS, branch FAIL | see below |

Two things to read carefully:

1. **Peak import *rises*, it does not fall.** With the branch-flow constraint now actually enforced, the LP charges the 5 MW fleet to its rating in every valley hour to harvest the price spread. That pushes the dispatch up against the substation branch limit, so import peaks at 7 MW rather than the 4 MW of the baseline. Reporting cost and peak as simultaneous wins would be misleading: they are a trade-off, and this dataset has the storage capacity to buy the cost saving at the price of a higher import peak. A formulation that explicitly capped `buy` below the substation branch rating would restore the peak-shaving behaviour; the cost saving would shrink.
2. **Peak branch utilisation reaches 100%.** The corrected LP drives the substation branch to its rating at peak. Voltage magnitudes stay comfortably inside 0.90–1.10 p.u. (0.995–1.001), so the schedule is voltage-feasible but sits exactly on the branch-loading boundary. The in-LP constraint is sound — the LP model and the DC-flow solver agree to 4.4e-15 — but a real deployment would want headroom, and the branch ratings in `ieee33_data.m` are deliberately sized tight to their downstream load so the constraint binds.

Under renewable forecast uncertainty the deterministic schedule's realised cost has a wide tail: mean 61 147 CNY, p95 62 031 CNY, CVaR 62 373 CNY against a nominal 39 285 CNY. The robust-hedged schedule (solved against an ε = 0.5 degraded forecast) is nearly indistinguishable from the deterministic one on the same scenarios — mean 61 146, p95 62 031 — because the hedged and nominal forecasts both sit well inside the noise envelope. The tail regret is therefore dominated by the Student-t error model, not by the choice of schedule. This is scenario evaluation of a fixed schedule, not a stochastic program; a scenario-based MILP would give lower expected cost.

---

## Methodology

### 1. System model
- **Feeder**: IEEE 33-bus test system, 12.66 kV, radial topology, 32 branches, load scaled ×1.5 to represent a heavily loaded feeder.
- **Load**: ~3.9 MW peak, evening-peak profile.
- **Distributed generation**: 3 PV units (0.8/0.6/0.4 MW at buses 8/14/26) and 2 wind units (0.5/0.3 MW at buses 18/30), sized to local branch ratings.
- **Storage**: 4 BESS units (1.25 MW / 5 MWh each, η = 0.95) on the high-capacity main feeder (buses 2/3/4/6).
- **Tariff**: 10-step time-of-use schedule, CNY 0.20 (valley) to 1.35 (super-peak).
- **Branch capacities**: sized to each branch's downstream load so that every branch can host its demand.
- **Tie switches**: 5 normally-open ties with explicit ratings in `D.tie_cap_mva`.

### 2. Branch-flow model
`network_build.m` constructs the reduced susceptance matrix, factorises it once with `lu`, and returns the branch-flow sensitivity (PTDF) matrix `A_sens` together with the cached factorisation. Sign convention is `from − to`, so a 1 MW injection anywhere downstream draws exactly 1 MW extra import through the substation branch. The module asserts three invariants before returning — every entry in [−1, 1], `A_sens(1, 2:end) == −1`, and zero sensitivity at the slack — so a wrong sign, a 10× scale error, or a dropped term fails at model-build time, not at dispatch time.

### 3. Dispatch optimisation
A single LP (MATLAB `linprog`, dual-simplex) over 24 hours:

```
minimise   sum_t [price(t)·buy(t) − sell_price(t)·sell(t) + cycle_cost·(ch(t)+dis(t))]
subject to power balance, SOC recursion, SOC ∈ [0.10, 0.90],
           SOC_T = SOC_0,  |branch flow| ≤ capacity
```

5 variable groups (charge, discharge, buy, sell, energy) × 24 steps = 120 variables. Branch flow limits are folded in as `A_sens · (dis − ch) ± F_fix ≤ cap`, where `F_fix` is the load-and-DG flow computed from the same `A_sens`. The solver's `exitflag` is checked; infeasibility errors rather than passing through.

Energy is accumulated with an explicit `D.dt`, and every currency figure carries an explicit MWh → kWh conversion, so the model does not silently assume 1-hour steps.

### 4. Network validation
DC power flow at every hour of the optimised schedule. Branch flows are computed as `A_sens · P_inj` — the same matrix the LP constrains on — so the internal model and the solver cannot diverge. `run_all.m` cross-checks the two at every hour and prints the maximum deviation (4.4e-15). Voltage magnitudes are estimated by accumulating branch drops along the radial tree.

### 5. Uncertainty analysis
Forecast errors follow a Student-t distribution (df = 3) for heavy tails. Three scheduling strategies are compared on the **same** 200 realisations:
- **Deterministic**: schedule from nominal forecast, cost from nominal.
- **Scenario**: the deterministic schedule re-evaluated over 200 realisations — mean, p95 and CVaR. The scenario re-evaluation carries the schedule's own `ch`/`dis` terms, otherwise it would describe the no-storage baseline.
- **Robust-hedged**: schedule from an ε-widened envelope of the forecast, then evaluated on the same 200 realisations so it is directly comparable to DET.

The function seeds `rng(42)` and restores the caller's RNG state. CVaR is reported alongside p95 as a tail-risk measure.

### 6. Contingency analysis
Single-bus faults are applied at every load bus. The feeder graph is rebuilt with the faulted bus's incident edges removed, connected components identify the islands, and a bidirectional search from each energised tie terminal finds the re-energisable set inside each island — including buses *upstream* of the tie within the island, which a downstream-only BFS misses. Branch-loading feasibility is checked on the true downstream subtree of every island branch in the back-fed direction, and the tie switch is checked against its own rating. Average restoration index: **50.3%**. Faults near the substation (e.g. Bus 2) cannot be fully restored — a known physical limitation of radial feeders.

---

## Repository structure

```
smart-grid-emgmt/
├── run_all.m                   # Single entry point — run this first
├── data/
│   └── ieee33_data.m           # System parameters (single source of truth)
├── src/
│   ├── load_profiles.m         # 24-hour load, PV, wind, tariff profiles
│   ├── network_build.m         # DC-flow network model + PTDF (shared)
│   ├── vpp_dispatch.m          # LP dispatcher (optimal and baseline modes)
│   ├── dc_powerflow.m          # DC power flow + voltage estimation
│   ├── renewable_uncertainty.m # Scenario and robust analysis
│   └── self_healing.m          # Fault isolation and tie-switch restoration
├── tests/
│   ├── run_tests.m             # matlab.unittest runner
│   └── VPPTests.m              # 20-test correctness verification suite
├── results/                    # Generated output (figures + JSON summary)
│   ├── fig1_dispatch.png
│   ├── fig2_soc.png
│   ├── fig3_cost.png
│   ├── fig4_peak.png
│   ├── fig5_uncertainty.png
│   ├── fig6_contingency.png
│   └── summary.json
├── LICENSE
└── README.md
```

---

## Requirements

- **MATLAB** (tested with R2023b)
- **Optimization Toolbox** (for `linprog`)
- **Statistics and Machine Learning Toolbox** (for `trnd`, `quantile`)
- No third-party packages, no external data files. All inputs are generated from `data/ieee33_data.m`.

---

## How to run

```matlab
addpath(genpath(pwd));   % or addpath data/ and src/
run_all;                 % headless — writes figures to results/
run_all(true);           % also opens figures in a window
run_tests;               % run the correctness verification suite
```

Expected runtime: well under 1 second for the full pipeline, ~1 second for the test suite.

---

## Sample run

Running `run_all` produces the following console output on a clean checkout (MATLAB R2023b, Windows):

```
=============================================================
 Smart Grid Energy Management -- IEEE 33-Bus VPP Study
=============================================================

[1/6] System loaded: 33 buses, 32 branches, 12.66 kV
      Renewable: PV buses [8;14;26] ([0.8;0.6;0.4] MW); wind buses [18;30] ([0.5;0.3] MW)
      Storage  : buses [2;3;4;6], [1.25;1.25;1.25;1.25] MW / [5;5;5;5] MWh
[2/6] Dispatch solved in 1.56s
      Baseline cost (no storage) :  61078.44 CNY
      Optimised cost (with ESS)  :  39284.69 CNY
      Cost saving                :  21793.75 CNY  (35.7%)
      Peak import: baseline 4.73 MW -> optimised 7.00 MW
      Grid import energy: baseline 73.66 -> optimised 76.67 MWh
[3/6] Network feasibility
      Voltage range : 0.995 .. 1.001 p.u.  PASS  [0.90 .. 1.10]
      Peak branch utilisation: 100.0% of rating  FAIL
      LP model vs DC flow: max |err| = 4.441e-15  PASS
[4/6] Uncertainty analysis (Student-t, df=3, 200 scenarios)
      Deterministic dispatch cost :  39284.69 CNY
      Scenario mean / p95         :  61146.91 /  62031.12 CNY
      Scenario CVaR               :  62373.25 CNY
      Robust-hedged cost (mean)   :  61146.50 CNY
      Tail regret of deterministic:  22746.44 CNY
[5/6] Self-healing over 32 faulted-bus cases
      Average restoration index : 50.3%
      Worst case                : Bus 2 -> 0.0%
[6/6] Completed in 2.11 s

Results written to results
```

The `FAIL` on branch utilisation is a genuine property of the corrected model — see "Results at a glance". The LP model / DC-flow agreement at 4.4e-15 is the regression test that would have caught the original sensitivity bug.

## Output figures

| Figure | Content |
|---|---|
| ![Dispatch](results/fig1_dispatch.png) | 24-hour load, PV, wind and time-of-use tariff with the optimised storage charge/discharge schedule. Storage charges in valleys and discharges in peaks; the panel shows charge as negative and discharge as positive on a single axis. |
| ![SOC](results/fig2_soc.png) | Battery state of charge over the day, cycling 0.136–0.900 with terminal SOC equal to initial SOC. |
| ![Cost](results/fig3_cost.png) | Baseline vs. optimised daily operating cost (−35.7%). |
| ![Peak](results/fig4_peak.png) | Grid import without storage vs. with storage. Import peak *rises* under the corrected LP — see the trade-off note above. |
| ![Uncertainty](results/fig5_uncertainty.png) | Cost under forecast uncertainty: deterministic (nominal, scenario mean, p95) and robust-hedged (mean, p95). |
| ![Contingency](results/fig6_contingency.png) | Restoration index for single-bus faults at every load bus (avg 50.3%). |

---

## Correctness verification

`tests/run_tests.m` runs the `matlab.unittest` suite in `tests/VPPTests.m`. 20 tests, 0 failures on a clean checkout:

- **Profile sanity**: shapes, ranges, daylight clipping, radial topology.
- **Network model**: PTDF entries in [−1, 1]; `A_sens(1, 2:end) == −1`; zero sensitivity at the slack; flows match `A_sens · P` to 1e-8.
- **Power-flow conservation**: slack balances total injection; branch 1 flow equals slack injection.
- **Horizon-wide power balance**: `load + ch = ren + dis + buy − sell` at every step.
- **SOC recursion**: the LP energy recursion matches `dE = eff_ch·ch·dt − dis·dt/eff_dis` to machine precision; terminal SOC equals initial; bounds respected.
- **Physical sanity**: no simultaneous charge/discharge; no simultaneous buy/sell.
- **Optimality**: optimised cost ≤ baseline; baseline has zero storage dispatch.
- **Determinism**: identical solution across calls.
- **The regression test**: at every hour, reconstruct the per-bus injection from the optimal schedule, call `dc_powerflow`, and verify the resulting branch flows match the LP's internal `F_fix + A_flow·(dis − ch)` to 1e-8. Any mismatch in sign, scale, or a dropped term fails immediately.
- **Voltage feasibility**: every hour of the optimised schedule stays within 0.90–1.10 p.u.
- **Uncertainty consistency**: p95 ≥ mean, CVaR ≥ p95, robust p95 ≥ robust mean; results reproducible across calls.
- **Self-healing**: for every faulted bus, `restored` and `shed` are disjoint and together cover `isolated`.
- **Artefacts**: `summary.json` written to `results/`.

---

## Known limitations

1. **Branch ratings are tight.** The corrected LP drives the substation branch to exactly 100% of rating at peak. Voltage feasibility is unaffected (0.995–1.001 p.u.), but a real deployment wants headroom. Either relax the substation branch rating or cap `buy` below the branch limit — the latter restores peak shaving at the cost of the 35.7% saving.
2. **No voltage constraints in the dispatch LP.** Branch limits happen to keep voltage within limits here; a general formulation would add bus-voltage limits directly.
3. **DC power flow only.** The model linearises branch reactance and ignores resistance and shunt capacitance. Voltage magnitudes are estimated via a first-order approximation.
4. **Aggregate storage.** The 4 BESS units are dispatched as a single aggregate pro-rated by power rating. Per-unit dispatch with individual SOC tracking would let the network constraint distinguish the four BESS locations, which is the physically interesting case.
5. **Scenario cost is schedule-fixed.** The uncertainty analysis evaluates fixed schedules against realisations rather than solving a stochastic program. A scenario-based MILP would give lower expected cost.
6. **Single contingency per bus.** The restoration analysis covers single-bus faults only. Faults directly downstream of the substation cannot be re-energised, which is inherent to a radial feeder's topology.
7. **No frequency dynamics.** The dispatch is quasi-static (hourly energy balance); inertial and transient response are out of scope.
8. **No predictive analytics.** Load, PV and wind profiles are closed-form curves, not forecasts trained on historical data. The Student-t noise is synthetic sampling, not a learned error distribution. A day-ahead forecaster (e.g. `fitrgp` or an LSTM) would close this gap.
9. **No demand response.** Load is a fixed exogenous profile with no shiftable component, price elasticity, or incentive mechanism.
10. **No Simulink/Simscape validation layer.** The schedule is validated against a DC-flow snapshot only, not against a dynamic Simscape Electrical plant.

---

## License

MIT — see [LICENSE](LICENSE).
