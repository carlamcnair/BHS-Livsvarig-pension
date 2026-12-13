# BHS-Livsvarig-pension
R simulation code for a master's thesis on the Buy-Hold-Sell (BHS) pension strategy: tuning switch age and assumed interest rates, 
benchmarking against the optimal strategy by backward recursion, and evaluating payout cash flows.

Simulation code for the master's thesis
**"De-risking a Self-Invested Pension: A Buy-Hold-Sell Strategy for Livsvarig Pension"**.

The thesis studies how a self-invested pension saver can reduce risk on the
way into retirement with a **Buy-Hold-Sell (BHS)** strategy: equities are
held until a switch age, after which contributions move to a risk-free
account, and the payout is made through a guarantee period and a lifelong
annuity.

The code simulates a pension account that invests in equities and a risk-free
asset before retirement and then pays out through a guarantee period and a
lifelong annuity. It covers:

- **Death sum weight and risk-aversion scenarios**: how the bequest strength and the
  risk aversion γ change the payout.
- **Parameter search**: switch age and assumed interest rates, found by
  differential evolution under a certainty-equivalent-consumption (CEC)
  criterion.
- **Optimal benchmark**: the loss of the BHS strategy against the optimal
  strategy, computed by backward recursion.
- **Cash flow criterion**: tuning the assumed interest rates to a criterion for
  the payout cash flow, and comparing the full BHS with a savings-only BHS.
- **A practical strategy** for a lifelong pension product, with
  age-dependent contributions.
- **Sensitivity checks** for the interest rate r and the assumed interest rate i.

## Contents

| File | Purpose |
|---|---|
| `Simulating-BHS-strategy.Rmd` | Main analysis; produces all figures and tables |
| `bhs_1_model.R` | Model and simulation |
| `bhs_2_parameter_search.R` | Parameter search |
| `bhs_3_optimal_benchmark.R` | Backward-recursion benchmark |
| `cashflow_criterion_functions_de.R`, `cashflow_tuning_functions_de.R` | Cash flow criterion and tuning |

## Running

Run from the repository root. Run the chunks top to bottom, since later
sections reuse objects from earlier ones. The full run takes several hours;
lower `n_paths_*` in the settings chunk for a quick test.

## Data

The mortality matrix used in the thesis is proprietary and is not included, so the
code does not run out of the box. To reproduce the analysis, supply your own file
`Data/Mortality 2026.xlsx` laid out as follows:

- one row per age and one column per calendar year, with the year as the column
  name (for example `2026`);
- values are death rates (mortality intensities) by age and year.

Any mortality matrix, such as a public Danish or other national life table, will
work. Results will differ from those in the thesis, since they depend on the
mortality basis.

The average yearly contribution by age used in the practical strategy is included
in `Premiums per age.xlsx` (sheet `Data for R`).
