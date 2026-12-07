# Ketoconazole-midazolam interaction: does single-dose calibration constrain timing and repeated-dose predictions?

Simulation study. A reversible CYP3A4 inhibition model of oral midazolam with ketoconazole is calibrated to published single-dose AUC ratios, then used to predict published dosing-time and 12-day ratios that were not used for fitting. Four structural assumptions are compared. No patient data.

Run: open `ddi_midazolam_ketoconazole_evaluation.R` in RStudio and Source (about 5-10 minutes, tidyverse only). The script writes its results to an `outputs/` folder; in this repository the same files are in the top folder. Protocol: `PROTOCOL.md`. All parameters and their sources: `parameters_and_sources.csv`.

Ketoconazole two-compartment constants (V1 50.87 L, k12 0.0993, k21 0.1349 per h) were solved so that the distribution half-life (1.6 h), elimination half-life (7.7 h), clearance at 200 mg (14.7 L/h) and apparent volume (88.3 L) of Huang et al. 1986 are reproduced.

Not clinical advice.

Author: Raksana Sivakumar (ORCID 0009-0001-0282-2521). License: MIT.

## References

1. Liu B, Crewe HK, Ozdemir M, Rowland Yeo K, Tucker G, Rostami-Hodjegan A. The absorption kinetics of ketoconazole plays a major role in explaining the reported variability in the level of interaction with midazolam: interplay between formulation and inhibition of gut wall and liver metabolism. Biopharm Drug Dispos. 2017. doi:10.1002/bdd.2058 (observed dose-escalation and dosing-time ratios)
2. Lam YWF, Alfaro CL, Ereshefsky L, Miller M. Pharmacokinetic and pharmacodynamic interactions of oral midazolam with ketoconazole, fluoxetine, fluvoxamine, and nefazodone. J Clin Pharmacol. 2003;43(11). doi:10.1177/0091270003259216 (observed 12-day ratio)
3. Greenblatt DJ, Harmatz JS. Ritonavir is the best alternative to ketoconazole as an index inhibitor of cytochrome P450-3A in drug-drug interaction studies. Br J Clin Pharmacol. 2015. doi:10.1111/bcp.12668 (pooled ratio, reference only)
4. Thummel KE, O'Shea D, Paine MF, et al. Oral first-pass elimination of midazolam involves both gastrointestinal and hepatic CYP3A-mediated metabolism. Clin Pharmacol Ther. 1996;59(5):491-502. doi:10.1016/S0009-9236(96)90177-0 (midazolam clearance and extraction)
5. Malacrida R, Fritz ME, Suter PM, Crevoisier C. Pharmacokinetics of midazolam administered by continuous intravenous infusion to intensive care patients. Crit Care Med. 1992;20(8):1123-1126. doi:10.1097/00003246-199208000-00010 (midazolam volume in healthy volunteers)
6. Huang YC, Colaizzi JL, Bierman RH, Woestenborghs R, Heykants J. Pharmacokinetics and dose proportionality of ketoconazole in normal volunteers. Antimicrob Agents Chemother. 1986;30(2):206-210. doi:10.1128/AAC.30.2.206 (ketoconazole kinetics)
7. Korting HC, Ollert M, Georgii A, Fröschl M. Skin blister fluid levels of ketoconazole during repetitive administration in healthy man. Mycoses. 1989;32(1):39-45. doi:10.1111/j.1439-0507.1989.tb02168.x (plasma protein binding)
8. Gibbs MA, Thummel KE, Shen DD, Kunze KL. Inhibition of cytochrome P-450 3A (CYP3A) in human intestinal and liver microsomes: comparison of Ki values and impact of CYP3A5 expression. Drug Metab Dispos. 1999;27(2):180-187. (ketoconazole Ki)
9. Greenblatt DJ, Venkatakrishnan K, Harmatz JS, Parent SJ, von Moltke LL. Sources of variability in ketoconazole inhibition of human cytochrome P450 3A in vitro. Xenobiotica. 2010;40(10):713-720. doi:10.3109/00498254.2010.506224 (range of reported Ki)
