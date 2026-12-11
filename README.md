# Group sequential design of a Phase III oncology trial in SAS

A simulated, event-driven Phase III trial with overall survival (OS) as the primary endpoint, one interim analysis with an O'Brien-Fleming boundary, and progression-free survival (PFS) as a secondary endpoint. Everything is written in SAS (SAS OnDemand for Academics): sample size, group sequential design, data simulation, interim decision, survival analysis, model checks, and a simulation study of the design's operating characteristics.

All data are simulated. No patient data are used.

## Design

| Item | Value |
|---|---|
| Patients | 480, randomized 1:1, uniform accrual over 24 months |
| Primary endpoint | OS; control median 12 months; target hazard ratio 0.70 |
| Secondary endpoint | PFS (progression or death); progression HR 0.65 |
| Error rates | One-sided alpha 0.025, power 90% |
| Fixed-design deaths (Schoenfeld) | 4(z<sub>0.975</sub> + z<sub>0.90</sub>)<sup>2</sup> / (log 0.70)<sup>2</sup> = 330.4 |
| Group sequential design | Two looks, O'Brien-Fleming boundary (PROC SEQDESIGN) |
| Interim analysis | 224 deaths (2/3 of the information), boundary z = 2.453 (nominal one-sided p = 0.0071) |
| Final analysis | 336 deaths, boundary z = 2.003 (nominal one-sided p = 0.0226) |
| Cost of the interim | Maximum information 101.6% of the fixed design |
| Expected deaths if HR = 0.70 | 81.8% of the fixed design |

## Results from one simulated trial (seed 20270101)

**Interim analysis** at month 25.8, after 224 deaths (130 control, 94 experimental).

| Endpoint | Control | Experimental | Hazard ratio (95% CI) | Log-rank p |
|---|---|---|---|---|
| OS median (months) | 11.8 | 18.0 | 0.625 (0.479, 0.815) | 0.0005 |
| OS at 12 months | 49.4% | 61.2% | | |
| PFS median (months) | 3.7 | 5.5 | 0.616 (0.502, 0.756) | < 0.0001 |

**Group sequential decision (PROC SEQTEST).** The observed information was 54.4 (65% of the maximum rather than exactly 2/3), so the boundary was adjusted to z = 2.463. The observed statistic was z = 3.47, which crosses the boundary: the trial stops for efficacy at the interim (stagewise one-sided p = 0.0003). PFS is then tested in a fixed sequence after OS.

**Checks.**
* Proportional hazards: treatment x log(time) interaction p = 0.88 (OS) and p = 0.26 (PFS); supremum test of cumulative martingale residuals p = 0.95 (OS).
* Restricted mean survival time to 18 months: 10.81 vs 12.83 months from the Kaplan-Meier curves (difference 2.0 months); PROC RMSTREG with IPCW gives a difference of 1.53 months (95% CI -0.05, 3.11). RMST at 18 months uses less of the follow-up than the log-rank test, which is why it is less significant here.

## Figures

![Overall survival at the interim](results/fig1_km_os.png)

![Progression-free survival at the interim](results/fig2_km_pfs.png)

![Interim test statistic and O'Brien-Fleming boundary](results/fig3_seqtest.png)

## Operating characteristics (1,000 simulated trials per scenario)

| Scenario | Rejected H0 | Stopped at interim | Mean deaths | Mean duration (months) |
|---|---|---|---|---|
| True HR 0.70 | 0.899 (power) | 0.592 | 269.7 | 32.3 |
| True HR 1.00 | 0.020 (type I error) | 0.003 | 335.7 | 35.9 |

Monte Carlo standard errors are about 0.010 for power and 0.004 for the type I error. The simulated mean number of deaths under HR 0.70 (269.7) matches the design's expected value (81.8% of 330.4 = 270.1).

**Stopping early overstates the effect.** With a true HR of 0.70, trials that stopped at the interim reported a mean HR of 0.639 (median 0.645), while trials that continued to the final analysis reported 0.763. The trial above, which stopped with HR 0.625, is a typical example.

![Reported hazard ratio in 1,000 simulated trials](results/fig4_reported_hr.png)

## Delayed treatment effect (program 07)

Immunotherapies often show no benefit for the first few months, which breaks the proportional hazards assumption behind the design. Program 07 simulates 1,000 trials in each of four scenarios (one analysis at 336 deaths, no interim) and compares four one-sided tests at alpha 0.025:

* **Log-rank.**
* **Fleming-Harrington FH(0,1):** a weighted log-rank that gives more weight to late deaths.
* **Max-combo:** the larger of the two standardized statistics, with its p-value from the bivariate normal distribution (the two statistics have correlation 0.86).
* **RMST difference** up to 24 months, from the Kaplan-Meier curves.

The test statistics are computed in a DATA step from the risk sets. On a check trial they match PROC LIFETEST to four decimals (log-rank chi-square 10.0578, FH(0,1) 14.2354).

![True overall survival under each scenario](results/fig5_true_os_curves.png)

Proportion of trials rejecting H0 (best test in each scenario in bold):

| Scenario | Log-rank | FH(0,1) | Max-combo | RMST | Mean Cox HR |
|---|---|---|---|---|---|
| PH, HR 0.70 | **0.901** | 0.776 | 0.873 | 0.833 | 0.705 |
| 3-month delay, then HR 0.70 | 0.712 | 0.747 | **0.764** | 0.562 | 0.762 |
| 6-month delay, then HR 0.70 | 0.497 | **0.669** | 0.640 | 0.302 | 0.814 |
| Null, HR 1.00 | 0.024 | 0.026 | 0.023 | 0.027 | 1.005 |

Monte Carlo standard errors are 0.009 to 0.016 for power and 0.005 for the type I error.

* All four tests keep the type I error near 0.025.
* The design is fragile: a 6-month delay cuts the log-rank power from 90% to 50%.
* FH(0,1) does best under a long delay but loses 12 points when hazards are proportional. Max-combo gives up 3 points under proportional hazards and gains 5 and 14 points under the 3- and 6-month delays. It is a reasonable prespecified choice when a delay is plausible.
* The Cox HR is hard to interpret: the HR is 0.70 after the delay in both delay scenarios, but the average estimate drifts to 0.76 and 0.81.
* The RMST difference has a direct meaning (months of life gained up to 24 months) and is estimated without bias (within 0.02 months of the true values 2.38, 1.67 and 1.13). It has the least power here, because the first months add nothing to the difference and the benefit after 24 months is not counted.

![Power of each test under a delayed effect](results/fig6_power_by_test.png)

## Programs

| File | What it does |
|---|---|
| `sas/00_setup.sas` | Project library and design constants. Run first in every session. |
| `sas/01_design.sas` | Schoenfeld sample size and the O'Brien-Fleming design (PROC SEQDESIGN); saves the boundary data set. |
| `sas/02_simulate.sas` | Simulates one trial (DATA step) and cuts the data at the 224th and 336th deaths. |
| `sas/03_interim.sas` | Kaplan-Meier, log-rank and Cox models for OS and PFS; group sequential decision (PROC SEQTEST). |
| `sas/04_checks.sas` | Proportional hazards checks and restricted mean survival time (PROC LIFETEST, PHREG, RMSTREG). |
| `sas/05_operating_characteristics.sas` | Simulates 1,000 trials under HR 0.70 and HR 1.00 to estimate power, type I error, early stopping and estimation bias. |
| `sas/06_export_results.sas` | Saves the figures (PNG) and summary tables (CSV) in `results/`. |
| `sas/07_delayed_effect.sas` | Delayed treatment effect: power of the log-rank, Fleming-Harrington, max-combo and RMST tests over 1,000 trials per scenario, with the DATA step statistics checked against PROC LIFETEST. Saves figures 5 and 6. |

The `results/` folder holds the six figures shown above. Program 06 also writes the design boundaries, operating characteristics and interim hazard ratios as CSV files in the SAS project folder.

## How to run

1. In SAS Studio (SAS OnDemand for Academics), create the folder `sas-oncology-phase3` in Files (Home) and upload the `sas` programs.
2. Run `00_setup.sas`, then the other programs in order. Programs 05 and 07 take a few minutes each; 07 needs only 00.
3. Data sets are written to `sas-oncology-phase3/data` and figures and tables to `sas-oncology-phase3/results`; both folders are created automatically.

## Limitations

* Survival and progression times are exponential, and progression is observed continuously rather than at scheduled scans.
* No stratification factors, and no futility boundary.
* The operating-characteristics simulation uses the design boundaries without information adjustment.
* The delayed-effect study (07) uses a single analysis at 336 deaths, without the interim look.
* Survival data are simulated; results illustrate the methods, not a real treatment.

## Roadmap

* Deaths needed to recover 90% power under a delayed effect, and how the interim analysis behaves when the benefit starts late.
* Lan-DeMets alpha spending with a non-binding futility boundary.
* PFS and OS multiplicity: hierarchical testing, with the familywise error checked by simulation.
* Subgroup analyses with a forest plot.
* Independent check of the key results in R.
* Submission-style tables with PROC REPORT.
