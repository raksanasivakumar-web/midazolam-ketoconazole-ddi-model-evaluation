# Protocol (written 7 December 2026, before the final R run)

**Question.** A reversible-inhibition model of the ketoconazole-midazolam interaction is calibrated to single-dose, dose-escalation data. Does that calibration fix its predictions for (a) the time of ketoconazole dosing relative to midazolam and (b) repeated ketoconazole dosing? How much do the answers depend on the assumed structure?

**Published observations used** (oral midazolam, AUC ratio with / without ketoconazole):
- Liu et al. 2017 (PMID 28004396): ketoconazole 100, 200, 400 mg with 5 mg midazolam: 2.3, 2.7, 4.2. Ketoconazole 400 mg at -12, -2, 0, +2, +4 h relative to midazolam: 3.9, 4.9, 5.4, 2.0, 1.2.
- Lam et al. 2003 (PMID 14551182): 200 mg/day for 12 days: ratio 8.72.
- Greenblatt and Harmatz 2015 (PMID 25923589): pooled mean 11.5 (SE 1.2), reference only.

**Calibration set (3 points):** the dose-escalation ratios. **Held-out set (6 points):** the five dosing-time ratios and the 12-day ratio. The held-out data are not used to fit anything.

**Structures.** A: gut wall and liver see unbound systemic ketoconazole; ketoconazole clearance falls with dose as measured by Huang et al. B: A plus enterocyte exposure to ketoconazole from the gut lumen. C: A with a constant ketoconazole clearance. D: A with Ki fixed at the literature value of 14.9 nM (Gibbs et al. 1999).
Fitted: ketoconazole absorption rate, and Ki for A to C.

**Outcomes (fixed in advance).** Fold error (predicted / observed) for each held-out condition and structure; 5th to 95th percentile of individual ratios in 500 virtual subjects; sensitivity to the fraction of midazolam cleared by CYP3A4 (0.80-0.95).

**Assumptions to state.** (1) Pharmacokinetic values come from the papers listed in `outputs/parameters_and_sources.csv`; midazolam absorption rate, enterocyte blood flow and the CYP3A4 fraction (fm) are assumed. Ketoconazole constants for a two-compartment model were derived from the half-lives, clearance and volume in Huang et al. 1986, which used a solution dose. (2) Typical-value calibration, individual variability added afterwards. (3) Non-linear ketoconazole clearance is taken from the three doses of Huang et al.; the 100 mg dose uses the 200 mg value. (4) The 12-day study is assumed to give midazolam with the last ketoconazole dose. (5) No residual error. (6) Simulation only; not a dosing or prescribing recommendation.

**Disclosure.** Structure A was tried and refitted in exploratory runs before this protocol was written; structures B, C and D were added after seeing that A failed some held-out conditions; the earlier runs used author-chosen ketoconazole parameters, which were replaced by literature values on 7 December 2026 at the user's request. The study is not registered.

Seed 2026. R, tidyverse only.
