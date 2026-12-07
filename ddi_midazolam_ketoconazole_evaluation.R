# ==============================================================================
# Does calibrating a ketoconazole-midazolam interaction model to single-dose data
# fix its predictions for dosing time and repeated dosing?
# Author: Raksana Sivakumar. All data are simulated; observed ratios and model
# parameters come from the published studies listed below. See PROTOCOL.md.
# Needs: R and the tidyverse. No other packages. Seed 2026.
# Run the whole file (Source in RStudio). It writes files to ./outputs
#
# Observed midazolam AUC ratios (oral midazolam, with / without ketoconazole):
#  Liu B et al. Biopharm Drug Dispos 2017 (PMID 28004396). Single ketoconazole doses of
#    100, 200, 400 mg with 5 mg midazolam: 2.3, 2.7, 4.2 (AUC0-12h). Ketoconazole 400 mg
#    given -12, -2, 0, +2, +4 h relative to midazolam: 3.9, 4.9, 5.4, 2.0, 1.2.
#  Lam YWF et al. J Clin Pharmacol 2003 (PMID 14551182). Ketoconazole 200 mg/day
#    for 12 days: midazolam AUC +771.9% (ratio 8.72).
#  Greenblatt DJ, Harmatz JS. Br J Clin Pharmacol 2015 (PMID 25923589): pooled mean 11.5
#    (SE 1.2), 15 studies; reference only.
# Model parameters:
#  Midazolam: Thummel KE et al. Clin Pharmacol Ther 1996 (PMID 8646820): systemic
#    clearance 370 mL/min, gut extraction 0.43, liver extraction 0.44. Volume: Malacrida R et al.
#    Crit Care Med 1992 (PMID 1643892), 0.9 L/kg in healthy volunteers, times 70 kg.
#  Ketoconazole: Huang YC et al. Antimicrob Agents Chemother 1986 (PMID 3767339):
#    distribution and elimination half-lives about 1.6 and 7.7 h, apparent volume 88.3 L, oral
#    clearance 245, 124, 80 mL/min at 200, 400, 800 mg. Plasma protein binding 99.0%: Korting HC
#    et al. Mycoses 1989 (PMID 2747741).
#  Ki: Gibbs MA et al. Drug Metab Dispos 1999 (PMID 9929500): 14.9 nM (liver
#    microsomes, CYP3A4); range for midazolam alpha-hydroxylation 4-180 nM: Greenblatt DJ et al.
#    Xenobiotica 2010 (PMID 20712450).
# ==============================================================================
suppressPackageStartupMessages(library(tidyverse))
set.seed(2026)
dir.create("outputs", showWarnings = FALSE)

# ---- parameters -----------------------------------------------------------------------
dt <- 0.02                       # Euler step (h)
MW_k <- 531.4                    # ketoconazole molecular weight (g/mol)
# midazolam
CL_m <- 22.2                     # systemic clearance, 370 mL/min (Thummel 1996)
Qh <- CL_m / 0.44                # hepatic plasma flow implied by CL and liver extraction 0.44 (50.5 L/h)
Fg0 <- 0.57                      # gut availability = 1 - 0.43 (Thummel 1996)
V_m <- 0.9 * 70                  # 63 L
ka_m <- 2.1                      # assumed; AUC is not sensitive to it
Qg <- 18                         # enterocyte blood flow (L/h), assumed; used only in structure B
# ketoconazole: two-compartment constants derived from Huang 1986 (half-lives 1.6 and 7.7 h,
# apparent volume 88.3 L, clearance 14.7 L/h at 200 mg), see the derivation in the README
fu_k <- 0.01
V1_k <- 50.87; k12 <- 0.0993; k21 <- 0.1349
clk_tab <- tibble(dose = c(200, 400, 800), cl = c(14.7, 7.42, 4.80))   # Huang 1986, L/h
clk_fun <- function(dose, linear = FALSE)
  if (linear || dose <= 200) 14.7 else exp(approx(log(clk_tab$dose), log(clk_tab$cl), xout = log(dose))$y)
empty <- tibble(time = numeric(0), dose = numeric(0))

literature <- tribble(~parameter, ~value, ~source,
  "Midazolam systemic clearance (L/h)", "22.2", "Thummel 1996, PMID 8646820",
  "Midazolam gut availability Fg", "0.57", "Thummel 1996 (gut extraction 0.43)",
  "Midazolam liver extraction", "0.44", "Thummel 1996",
  "Midazolam volume (L)", "63", "Malacrida 1992, PMID 1643892 (0.9 L/kg x 70 kg)",
  "Midazolam oral absorption rate (1/h)", "2.1", "Assumed",
  "Fraction of midazolam clearance by CYP3A4 (fm)", "0.92", "Assumed; varied 0.80-0.95",
  "Ketoconazole unbound fraction", "0.01", "Korting 1989, PMID 2747741 (99.0% bound)",
  "Ketoconazole apparent clearance 200/400/800 mg (L/h)", "14.7 / 7.42 / 4.80", "Huang 1986, PMID 3767339",
  "Ketoconazole half-lives, distribution / elimination (h)", "1.6 / 7.7", "Huang 1986",
  "Ketoconazole apparent volume (L)", "88.3", "Huang 1986",
  "Ketoconazole Ki, structure D (nM)", "14.9", "Gibbs 1999, PMID 9929500",
  "Ketoconazole Ki, plausible range (nM)", "4-180", "Greenblatt 2010, PMID 20712450",
  "Enterocyte blood flow (L/h), structure B only", "18", "Assumed")
write_csv(literature, "outputs/parameters_and_sources.csv")

# ---- observed data ---------------------------------------------------------------------
obs_dose <- tibble(condition = c("100 mg with MDZ", "200 mg with MDZ", "400 mg with MDZ"),
                   ket_dose = c(100, 200, 400), observed = c(2.3, 2.7, 4.2))
obs_stag <- tibble(condition = paste0("400 mg at ", c(-12, -2, 0, 2, 4), " h"),
                   offset = c(-12, -2, 0, 2, 4), observed = c(3.9, 4.9, 5.4, 2.0, 1.2))
obs_multi <- tibble(condition = "200 mg/day x12 d", observed = 8.72)

# ---- model ------------------------------------------------------------------------------
# struct "A_systemic": gut wall and liver see unbound systemic ketoconazole.
# struct "B_enterocyte": the gut wall also sees ketoconazole arriving from the gut lumen.
typ <- function(ka, Ki, fm = 0.92)
  list(Fg = Fg0, CLiv = CL_m, CLmult = 1, V1 = V1_k, kak = ka, Ki = Ki, fm = fm)

sim_auc <- function(ket, tm, p, struct, linear = FALSE) {
  n <- length(p$Fg)
  start <- min(c(ket$time, tm))
  nst <- round((tm + 12 - start) / dt)
  ev_k <- round((ket$time - start) / dt); ev_m <- round((tm - start) / dt)
  CLk <- clk_fun(if (nrow(ket)) max(ket$dose) else 200, linear) * p$CLmult
  k10 <- CLk / p$V1
  Ag <- Ck <- Pk <- Am <- Cm <- numeric(n); auc <- numeric(n); cprev <- numeric(n)
  CLu0 <- p$CLiv * Qh / (Qh - p$CLiv)
  for (i in 0:(nst - 1)) {
    k <- which(ev_k == i); if (length(k)) Ag <- Ag + sum(ket$dose[k])
    if (i == ev_m) Am <- Am + 5
    Iu <- Ck / p$V1 * fu_k
    Ig <- if (struct == "B_enterocyte") Iu + p$kak * Ag / Qg else Iu
    Fg_i <- 1 / (1 + (1 / p$Fg - 1) / (1 + Ig / p$Ki))
    CLu_i <- CLu0 * (p$fm / (1 + Iu / p$Ki) + (1 - p$fm))
    CLh <- Qh * CLu_i / (Qh + CLu_i); Fh <- 1 - CLh / Qh
    dAg <- -p$kak * Ag
    dCk <- p$kak * Ag - (k10 + k12) * Ck + k21 * Pk
    dPk <- k12 * Ck - k21 * Pk
    dAm <- -ka_m * Am; dCm <- ka_m * Am * Fg_i * Fh - CLh / V_m * Cm
    Ag <- Ag + dAg * dt; Ck <- Ck + dCk * dt; Pk <- Pk + dPk * dt
    Am <- Am + dAm * dt; Cm <- Cm + dCm * dt
    if (i >= ev_m) { cc <- Cm / V_m; auc <- auc + (cprev + cc) / 2 * dt; cprev <- cc }
  }
  auc
}
ket_pk <- function(dose, ka, linear = FALSE) {      # ketoconazole plasma profile, one dose
  k10 <- clk_fun(dose, linear) / V1_k; Ag <- dose; Ck <- 0; Pk <- 0; out <- numeric(round(24 / dt))
  for (i in seq_along(out)) {
    Ag2 <- Ag - ka * Ag * dt; Ck2 <- Ck + (ka * Ag - (k10 + k12) * Ck + k21 * Pk) * dt; Pk2 <- Pk + (k12 * Ck - k21 * Pk) * dt
    Ag <- Ag2; Ck <- Ck2; Pk <- Pk2; out[i] <- Ck / V1_k
  }
  tibble(Cmax_mg_per_L = max(out), Tmax_h = which.max(out) * dt)
}

# ---- calibration to the three single-dose points -------------------------------------------
calibrate <- function(struct, linear = FALSE, Ki_fixed = NA, fm = 0.92) {
  base <- sim_auc(empty, 0, typ(1, 1, fm), struct, linear)
  obj <- function(lp) {
    p <- typ(exp(lp[1]), exp(lp[2]), fm)
    r <- sapply(obs_dose$ket_dose, function(D) sim_auc(tibble(time = 0, dose = D), 0, p, struct, linear) / base)
    sum((log(r) - log(obs_dose$observed))^2)
  }
  if (!is.na(Ki_fixed)) {
    o <- optimize(function(x) obj(c(x, log(Ki_fixed))), log(c(0.05, 10)))
    return(list(ka = exp(o$minimum), Ki = Ki_fixed, cost = o$objective))
  }
  best <- NULL
  for (ka0 in c(0.3, 1, 3)) for (Ki0 in c(0.003, 0.03, 0.3)) {
    o <- optim(log(c(ka0, Ki0)), obj, method = "L-BFGS-B", lower = log(c(0.05, 1e-4)), upper = log(c(10, 5)))
    if (is.null(best) || o$value < best$value) best <- o
  }
  list(ka = exp(best$par[1]), Ki = exp(best$par[2]), cost = best$value)
}
predict_all <- function(struct, cal, linear = FALSE, fm = 0.92, p = NULL) {
  if (is.null(p)) p <- typ(cal$ka, cal$Ki, fm)
  base <- mean(sim_auc(empty, 0, p, struct, linear))
  d <- map_dbl(obs_dose$ket_dose, ~ mean(sim_auc(tibble(time = 0, dose = .x), 0, p, struct, linear)) / base)
  s <- map_dbl(obs_stag$offset, ~ mean(sim_auc(tibble(time = .x, dose = 400), 0, p, struct, linear)) / base)
  m <- mean(sim_auc(tibble(time = 24 * (0:11), dose = 200), 24 * 11, p, struct, linear)) / base
  bind_rows(mutate(obs_dose, set = "calibration", predicted = d),
            mutate(obs_stag, set = "held out: dosing time", predicted = s),
            mutate(obs_multi, set = "held out: repeated dosing", predicted = m))
}

cat("1. Calibration and held-out predictions\n")
structs <- tribble(~name, ~struct, ~linear, ~Ki_fixed,
  "A: systemic exposure", "A_systemic", FALSE, NA_real_,
  "B: plus gut-wall exposure", "B_enterocyte", FALSE, NA_real_,
  "C: linear ketoconazole clearance", "A_systemic", TRUE, NA_real_,
  "D: Ki fixed at literature value", "A_systemic", FALSE, 14.9e-9 * MW_k * 1000)
cals <- list(); preds <- list()
for (i in seq_len(nrow(structs))) {
  cals[[i]] <- calibrate(structs$struct[i], structs$linear[i], structs$Ki_fixed[i])
  preds[[i]] <- predict_all(structs$struct[i], cals[[i]], structs$linear[i]) %>% mutate(structure = structs$name[i])
}
calibration <- tibble(structure = structs$name, ka_ketoconazole_per_h = map_dbl(cals, "ka"),
  Ki_nM = map_dbl(cals, "Ki") / MW_k * 1e6, sum_sq_log_error = map_dbl(cals, "cost"))
predictions <- bind_rows(preds) %>% mutate(predicted = round(predicted, 3), fold_error = predicted / observed)
print(calibration); print(predictions %>% select(structure, set, condition, observed, predicted, fold_error), n = 60)
write_csv(calibration, "outputs/calibration.csv"); write_csv(predictions, "outputs/predictions.csv")

# ---- 2. check of the ketoconazole sub-model against Huang 1986 (200 mg solution: Cmax 4.2-6.2 mg/L at 1.0-1.7 h) ----
kpk <- map_dfr(seq_len(nrow(structs)), function(i) ket_pk(200, cals[[i]]$ka, structs$linear[i]) %>% mutate(structure = structs$name[i]))
write_csv(kpk, "outputs/ketoconazole_pk_check.csv"); print(kpk)

# ---- 3. between-patient variability (500 virtual subjects) -------------------------------------
cat("3. Population variability\n")
N <- 500
lnm <- function(n, cv) { s2 <- log(1 + cv^2); exp(sqrt(s2) * rnorm(n) - s2 / 2) }
pop_rows <- list()
for (i in seq_len(nrow(structs))) {
  cal <- cals[[i]]
  p <- list(Fg = plogis(qlogis(Fg0) + 0.4 * rnorm(N)), CLiv = pmin(CL_m * lnm(N, 0.3), 0.95 * Qh),
            CLmult = lnm(N, 0.3), V1 = V1_k * lnm(N, 0.2), kak = cal$ka * lnm(N, 0.5), Ki = cal$Ki, fm = 0.92)
  base <- sim_auc(empty, 0, p, structs$struct[i], structs$linear[i])
  conds <- bind_rows(mutate(obs_dose, kind = "dose"), mutate(obs_stag, kind = "stag"), mutate(obs_multi, kind = "multi"))
  for (j in seq_len(nrow(conds))) {
    k <- conds[j, ]
    a <- if (k$kind == "dose") {
      sim_auc(tibble(time = 0, dose = k$ket_dose), 0, p, structs$struct[i], structs$linear[i])
    } else if (k$kind == "stag") {
      sim_auc(tibble(time = k$offset, dose = 400), 0, p, structs$struct[i], structs$linear[i])
    } else {
      sim_auc(tibble(time = 24 * (0:11), dose = 200), 24 * 11, p, structs$struct[i], structs$linear[i])
    }
    r <- a / base
    pop_rows[[length(pop_rows) + 1]] <- tibble(structure = structs$name[i], condition = k$condition, observed = k$observed,
      ratio_of_means = mean(a) / mean(base), median_ratio = median(r), p5 = quantile(r, .05), p95 = quantile(r, .95))
  }
}
population <- bind_rows(pop_rows); write_csv(population, "outputs/population.csv")
print(population %>% mutate(across(where(is.numeric), ~ round(.x, 2))), n = 60)

# ---- 4. sensitivity to the fraction of midazolam cleared by CYP3A4 (structure D) -----------------
cat("4. Sensitivity to fm\n")
sens <- map_dfr(c(0.80, 0.90, 0.92, 0.95), function(fm_i) {
  cal <- calibrate("A_systemic", FALSE, structs$Ki_fixed[4], fm_i)
  predict_all("A_systemic", cal, FALSE, fm_i) %>% mutate(fm = fm_i, ka = cal$ka)
})
write_csv(sens, "outputs/fm_sensitivity.csv")
print(sens %>% filter(condition %in% c("400 mg with MDZ", "400 mg at 0 h", "200 mg/day x12 d")) %>%
        select(fm, condition, observed, predicted, ka) %>% mutate(across(where(is.numeric), ~ round(.x, 3))), n = 20)

# ---- 5. figure ----------------------------------------------------------------------------------
cond_levels <- c(obs_dose$condition, obs_stag$condition, obs_multi$condition)
fig <- predictions %>% mutate(condition = factor(condition, cond_levels)) %>%
  ggplot(aes(condition)) +
  geom_point(aes(y = predicted, colour = structure, shape = structure), size = 2.6, position = position_dodge(0.6)) +
  geom_point(aes(y = observed), shape = 4, size = 3.2, stroke = 1.2) +
  scale_y_log10(breaks = c(1, 2, 3, 5, 10)) +
  labs(x = NULL, y = "Midazolam AUC ratio (log scale)", colour = NULL, shape = NULL,
       title = "Fitted to the first three conditions; the rest are held out", subtitle = "Crosses: published observations") +
  theme_minimal(base_size = 11) + theme(axis.text.x = element_text(angle = 40, hjust = 1), legend.position = "top")
ggsave("outputs/figure1_predictions.png", fig, width = 7.2, height = 4.4, dpi = 300)

sink("outputs/sessionInfo_ddi.txt"); print(sessionInfo()); sink()
cat("Done. Files are in ./outputs\n")
