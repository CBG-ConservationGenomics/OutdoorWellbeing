# =============================================================================
# 02_models.R  -  Model building, comparison, diagnostics, sensitivity
#
# Philosophy (small repeated-measures study, ~30 visits, 12 people):
#   * The model STRUCTURE is set by the design, not by searching many models.
#   * A small, pre-specified candidate set is compared with AICc (ML fits).
#   * The final model is refit with REML; inference uses Kenward-Roger df.
#   * Robustness is shown with diagnostics, leave-one-participant-out refits,
#     parametric bootstrap intervals, and sensitivity models.
# =============================================================================
suppressPackageStartupMessages({
  library(dplyr); library(readr); library(tidyr); library(purrr)
  library(lme4); library(lmerTest); library(emmeans); library(performance)
  library(pbkrtest)
})
mod_dir <- "output/models"; dir.create(mod_dir, recursive = TRUE, showWarnings = FALSE)
emm_options(lmer.df = "kenward-roger")

SITE_LEVELS <- c("Winnemac Park", "Uptown Natural Area", "Dixon Prairie")  # low -> high NDVI

dat_all <- read_csv("output/analysis_table.csv", show_col_types = FALSE) |>
  mutate(site_label  = site,
         site        = factor(site, levels = SITE_LEVELS),
         participant = factor(participant),
         temp_c      = temperature_c - mean(temperature_c, na.rm = TRUE),
         visit_c     = visit_number - 2,                 # 1,2,3 -> -1,0,1
         hour_c      = hour - mean(hour, na.rm = TRUE),
         activity_c  = mean_activity - mean(mean_activity, na.rm = TRUE),
         br_c        = mean_br - mean(mean_br, na.rm = TRUE),
         walked      = as.integer(travel_group == "Walked")) |>
  # Past-week stress (PSS-8) split into a person's usual level (between) and
  # that week's deviation from it (within). Only the within part can explain
  # visit-to-visit differences in HRV or mood.
  group_by(participant) |>
  mutate(pss_w = pss_score - mean(pss_score, na.rm = TRUE),
         pss_b = mean(pss_score, na.rm = TRUE)) |>
  ungroup() |>
  mutate(pss_b = pss_b - mean(pss_b, na.rm = TRUE))
# The pre-specified model and figures are for the three study sites. A visit
# whose site is not in SITE_LEVELS (factor becomes NA) cannot enter those models.
n_other_site <- sum(is.na(dat_all$site))
if (n_other_site) {
  message("Excluding ", n_other_site, " visits outside SITE_LEVELS (",
          paste(unique(dat_all$site_label[is.na(dat_all$site)]), collapse = ", "),
          ") from the models")
  dat_all <- dat_all |> filter(!is.na(site))
}
dat <- dat_all |> filter(!exclude_hrv, !is.na(ln_hrv), !is.na(temp_c), !is.na(visit_c))
meta <- read_csv("output/qc/hrv_metric.csv", show_col_types = FALSE)
cat("HRV outcome:", meta$metric, "(mode:", meta$mode, ")\n")
cat("Primary analysis:", nrow(dat), "visits,", n_distinct(dat$participant), "participants\n")

# ---------------------------------------------------------------------------
# Step 1. Outcome scale: RMSSD/SDNN are right-skewed, their logs usually are not
# ---------------------------------------------------------------------------
skew <- function(x) { x <- x[!is.na(x)]; mean((x - mean(x))^3) / sd(x)^3 }
outcome_scale <- tibble(variable = c(meta$metric, paste0("ln(", meta$metric, ")")),
                        skewness = c(skew(dat$hrv_ms), skew(dat$ln_hrv)))
write_csv(outcome_scale, file.path(mod_dir, "1_outcome_skewness.csv"))

# ---------------------------------------------------------------------------
# Step 2. Candidate fixed-effect structures (ML, same data for all)
# ---------------------------------------------------------------------------
aicc <- function(m) { k <- attr(logLik(m), "df"); n <- nobs(m)
  AIC(m) + 2 * k * (k + 1) / (n - k - 1) }

cands <- list(
  "M0: participant only"            = ln_hrv ~ 1 + (1 | participant),
  "M1: site"                        = ln_hrv ~ site + (1 | participant),
  "M2: site + order"                = ln_hrv ~ site + visit_c + (1 | participant),
  "M3: site + order + temp"         = ln_hrv ~ site + visit_c + temp_c + (1 | participant),
  "M4: site + order + temp + hour"  = ln_hrv ~ site + visit_c + temp_c + hour_c + (1 | participant),
  "M5: order + temp (no site)"      = ln_hrv ~ visit_c + temp_c + (1 | participant)
)
fits_ml <- map(cands, \(f) lmer(f, data = dat, REML = FALSE))
cmp <- tibble(model = names(fits_ml),
              k      = map_dbl(fits_ml, \(m) attr(logLik(m), "df")),
              logLik = map_dbl(fits_ml, \(m) as.numeric(logLik(m))),
              AICc   = map_dbl(fits_ml, aicc)) |>
  mutate(delta_AICc = AICc - min(AICc),
         weight     = exp(-delta_AICc / 2) / sum(exp(-delta_AICc / 2))) |>
  arrange(AICc)
write_csv(cmp, file.path(mod_dir, "2_model_comparison_AICc.csv"))
print(cmp, width = 120)

# Collinearity among predictors in the fullest model
vif_tab <- as.data.frame(check_collinearity(lm(ln_hrv ~ site + visit_c + temp_c + hour_c, data = dat)))
write_csv(vif_tab, file.path(mod_dir, "2_collinearity_VIF.csv"))

# ---------------------------------------------------------------------------
# Step 3. Random-effects structure
#   Random intercept for participant is required by the design.
#   Random slopes are tested but rarely supported with 2-3 visits per person.
# ---------------------------------------------------------------------------
m_ri  <- lmer(ln_hrv ~ site + visit_c + temp_c + (1 | participant), data = dat, REML = TRUE)
m_rs  <- suppressWarnings(suppressMessages(
  lmer(ln_hrv ~ site + visit_c + temp_c + (1 + temp_c || participant), data = dat, REML = TRUE)))
re_check <- tibble(
  model    = c("random intercept", "random intercept + uncorrelated temp slope"),
  singular = c(isSingular(m_ri), isSingular(m_rs)),
  AIC_REML = c(AIC(m_ri), AIC(m_rs)))
write_csv(re_check, file.path(mod_dir, "3_random_effects_check.csv"))

# ---------------------------------------------------------------------------
# Step 4. Final (primary) model, REML + Kenward-Roger
#   Design-justified: site (question), order (period effect), temperature.
# ---------------------------------------------------------------------------
final <- m_ri
saveRDS(final, file.path(mod_dir, "final_model.rds"))
coefs <- as.data.frame(coef(summary(final, ddf = "Kenward-Roger"))) |>
  tibble::rownames_to_column("term")
ci <- as.data.frame(confint(final, method = "Wald", parm = "beta_")) |>
  tibble::rownames_to_column("term")
names(ci)[2:3] <- c("ci_low", "ci_high")
coefs <- left_join(coefs, ci, by = "term")
write_csv(coefs, file.path(mod_dir, "4_final_fixed_effects.csv"))

# Overall test of site (KR F-test)
site_F <- as.data.frame(anova(final, ddf = "Kenward-Roger")) |> tibble::rownames_to_column("term")
write_csv(site_F, file.path(mod_dir, "4_final_anova_KR.csv"))

# Variance partitioning
icc_val <- icc(final); r2_val <- r2(final)
fit_stats <- tibble(ICC_adjusted = icc_val$ICC_adjusted,
                    R2_marginal = r2_val$R2_marginal, R2_conditional = r2_val$R2_conditional,
                    n_visits = nobs(final), n_participants = ngrps(final))
write_csv(fit_stats, file.path(mod_dir, "4_final_fit_stats.csv"))

# Estimated marginal means (back-transformed to ms) and pairwise contrasts
emm <- emmeans(final, ~ site)
emm_tab <- as.data.frame(emm) |>
  mutate(hrv_ms = exp(emmean), lo_ms = exp(lower.CL), hi_ms = exp(upper.CL))
write_csv(emm_tab, file.path(mod_dir, "4_emmeans_by_site.csv"))
contr <- as.data.frame(confint(pairs(emm, adjust = "tukey"))) |>
  left_join(as.data.frame(pairs(emm, adjust = "tukey")) |> select(contrast, p.value), by = "contrast") |>
  mutate(pct_diff = 100 * (exp(estimate) - 1),
         pct_lo = 100 * (exp(lower.CL) - 1), pct_hi = 100 * (exp(upper.CL) - 1))
write_csv(contr, file.path(mod_dir, "4_pairwise_site_contrasts.csv"))

# ---------------------------------------------------------------------------
# Step 5. Diagnostics
# ---------------------------------------------------------------------------
diag <- dat |> mutate(fitted = fitted(final), resid = resid(final, type = "pearson"))
write_csv(diag, file.path(mod_dir, "5_residuals.csv"))
re <- as.data.frame(ranef(final)$participant) |> tibble::rownames_to_column("participant")
names(re)[2] <- "intercept"
write_csv(re, file.path(mod_dir, "5_random_intercepts.csv"))
sw <- shapiro.test(diag$resid)
cat("Shapiro-Wilk on residuals: W =", round(sw$statistic, 3), "p =", signif(sw$p.value, 3), "\n")

# Leave-one-participant-out: do site contrasts depend on one person?
loo <- map_dfr(levels(dat$participant), function(p) {
  m <- lmer(formula(final), data = filter(dat, participant != p), REML = TRUE)
  as.data.frame(pairs(emmeans(m, ~ site), adjust = "none")) |>
    transmute(dropped = p, contrast, estimate)
})
write_csv(loo, file.path(mod_dir, "5_leave_one_participant_out.csv"))

# Parametric bootstrap CIs for site contrasts (robust to small-sample df issues)
set.seed(1)
boot_fun <- function(m) { e <- fixef(m)
  c(`Uptown - Winnemac` = unname(e["siteUptown Natural Area"]),
    `Dixon - Winnemac`  = unname(e["siteDixon Prairie"]),
    `Dixon - Uptown`    = unname(e["siteDixon Prairie"] - e["siteUptown Natural Area"])) }
bt <- bootMer(final, boot_fun, nsim = 1000, type = "parametric", use.u = FALSE)
boot_ci <- tibble(contrast = names(bt$t0), estimate = bt$t0,
                  lo = apply(bt$t, 2, quantile, 0.025, na.rm = TRUE),
                  hi = apply(bt$t, 2, quantile, 0.975, na.rm = TRUE))
write_csv(boot_ci, file.path(mod_dir, "5_bootstrap_contrasts.csv"))

# ---------------------------------------------------------------------------
# Step 6. Sensitivity analyses: does the site conclusion change?
# ---------------------------------------------------------------------------
site_contrasts <- function(m, label) {
  as.data.frame(confint(pairs(emmeans(m, ~ site), adjust = "none"))) |>
    transmute(analysis = label, contrast, estimate, lower.CL, upper.CL)
}
sens <- bind_rows(
  site_contrasts(final, "Primary: site + order + temp"),
  site_contrasts(lmer(ln_hrv ~ site + (1 | participant), dat), "Site only"),
  site_contrasts(lmer(ln_hrv ~ site + visit_c + (1 | participant), dat), "No temperature"),
  site_contrasts(lmer(ln_hrv ~ site + visit_c + temp_c + hour_c + (1 | participant), dat), "+ time of day"),
  site_contrasts(lmer(ln_hrv ~ site + visit_c + temp_c + activity_c + br_c + (1 | participant), dat),
                 "+ activity + breathing rate"),
  site_contrasts(lmer(ln_hrv ~ site + visit_c + temp_c + walked + (1 | participant),
                      filter(dat, !is.na(walked))), "+ walked to site"),
  site_contrasts(lmer(ln_hrv ~ site + visit_c + temp_c + pss_w + pss_b + (1 | participant),
                      filter(dat, !is.na(pss_w))), "+ past-week stress (PSS)"),
  site_contrasts(lmer(ln_hrv ~ site + visit_c + temp_c + (1 | participant),
                      filter(dat_all, !is.na(ln_hrv))), "Including QC-flagged visits"),
  site_contrasts(lmer(ln_hrv_alt ~ site + visit_c + temp_c + (1 | participant),
                      filter(dat, !is.na(ln_hrv_alt))), meta$alt_label)
)

# Walk binning. AICc is only compared across visit-level outcomes on the same
# visits: one row per walk. The chunk model has several rows per walk, so its
# likelihood is not on that scale. Its checks are the bin term, adjacent-bin
# residual correlation, the site contrast averaged over bins, and site x bin.
bin_file <- "output/qc/B_hrv_walk_bins.csv"
if (all(c("ln_hrv_bins", "ln_hrv_late15") %in% names(dat)) && file.exists(bin_file)) {
  common <- dat |> filter(!is.na(ln_hrv_bins), !is.na(ln_hrv_late15))
  visit_f <- function(y) as.formula(paste(y, "~ site + visit_c + temp_c + (1 | participant)"))
  outcomes <- c(ln_hrv = "Whole walk median",
                ln_hrv_bins = "After 10 min, mean of 5-min bins",
                ln_hrv_late15 = "After 15 min, median")
  visit_cmp <- imap_dfr(outcomes, function(label, y) {
    m <- lmer(visit_f(y), common, REML = FALSE)
    tibble(outcome = label, n_visits = nrow(common),
           k = attr(logLik(m), "df"), logLik = as.numeric(logLik(m)), AICc = aicc(m))
  }) |>
    mutate(delta_AICc = AICc - min(AICc),
           weight = exp(-delta_AICc / 2) / sum(exp(-delta_AICc / 2))) |>
    arrange(AICc)
  write_csv(visit_cmp, file.path(mod_dir, "10_walk_bin_visit_AICc.csv"))
  sens <- bind_rows(
    sens,
    site_contrasts(lmer(visit_f("ln_hrv"), common), "Whole walk, visits with bins"),
    site_contrasts(lmer(visit_f("ln_hrv_bins"), common), "After 10 min, mean of 5-min bins"),
    site_contrasts(lmer(visit_f("ln_hrv_late15"), common), "After 15 min, median"))

  wb <- read_csv(bin_file, show_col_types = FALSE) |>
    inner_join(dat |> select(visit_id, participant, site, visit_c, temp_c), by = "visit_id") |>
    filter(!is.na(hrv_ms), hrv_ms > 0)
  lev <- wb |> distinct(bin, bin_label) |> arrange(bin)
  keep <- wb |> distinct(visit_id, bin) |> count(bin) |> filter(n >= 10) |> pull(bin)
  wb <- wb |> filter(bin %in% keep) |>
    mutate(ln_hrv = log(hrv_ms),
           bin_label = factor(bin_label, levels = lev$bin_label[lev$bin %in% keep]))
  bin_re <- "(1 | participant) + (1 | visit_id)"
  m_bin <- lmer(as.formula(paste("ln_hrv ~ site + bin_label + visit_c + temp_c +", bin_re)),
                wb, REML = TRUE)
  m_bin_ml <- lmer(as.formula(paste("ln_hrv ~ site + bin_label + visit_c + temp_c +", bin_re)),
                   wb, REML = FALSE)
  m_int <- tryCatch(
    lmer(as.formula(paste("ln_hrv ~ site * bin_label + visit_c + temp_c +", bin_re)),
         wb, REML = FALSE),
    error = function(e) NULL)
  write_csv(as.data.frame(coef(summary(m_bin, ddf = "Kenward-Roger"))) |>
              tibble::rownames_to_column("term"),
            file.path(mod_dir, "10_walk_bin_fixed_effects.csv"))
  write_csv(as.data.frame(emmeans(m_bin, ~ bin_label)) |>
              mutate(hrv_ms = exp(emmean), lo_ms = exp(lower.CL), hi_ms = exp(upper.CL)),
            file.path(mod_dir, "10_walk_bin_emmeans.csv"))
  bin_vs_first <- as.data.frame(confint(contrast(emmeans(m_bin, ~ bin_label), "trt.vs.ctrl", ref = 1)))
  write_csv(bin_vs_first, file.path(mod_dir, "10_walk_bin_vs_first.csv"))
  sens <- bind_rows(sens, site_contrasts(m_bin, "5-min bins, site averaged over bins"))

  adj_r <- function(resid) {
    d <- wb |> mutate(resid = resid) |> arrange(visit_id, bin) |>
      group_by(visit_id) |>
      mutate(resid_next = lead(resid), bin_next = lead(bin)) |>
      ungroup() |> filter(bin_next == bin + 1)
    ct <- cor.test(d$resid, d$resid_next)
    tibble(n_pairs = nrow(d), r = unname(ct$estimate), p = ct$p.value)
  }
  m_novis <- lmer(ln_hrv ~ site + bin_label + visit_c + temp_c + (1 | participant), wb, REML = TRUE)
  int_p <- if (is.null(m_int)) NA_real_ else {
    tab <- suppressWarnings(anova(m_bin_ml, m_int))
    pcol <- grep("^Pr", names(tab), value = TRUE)[1]
    tab[[pcol]][nrow(tab)]
  }
  pack <- function(label, x) tibble(check = label, n = x$n_pairs, r = x$r, p = x$p)
  checks <- bind_rows(
    tibble(check = "bins kept (at least 10 visits)", n = nlevels(wb$bin_label)),
    tibble(check = "bin rows", n = nrow(wb)),
    tibble(check = "visits in the binned model", n = n_distinct(wb$visit_id)),
    pack("adjacent bins, raw ln SDNN", adj_r(wb$ln_hrv)),
    pack("adjacent bins, residuals without a visit intercept", adj_r(residuals(m_novis))),
    pack("adjacent bins, residuals with a visit intercept", adj_r(residuals(m_bin))),
    tibble(check = "site x bin likelihood-ratio p", p = int_p),
    tibble(check = "binned model singular", n = as.integer(isSingular(m_bin))),
    tibble(check = "site x bin model singular",
           n = if (is.null(m_int)) NA_integer_ else as.integer(isSingular(m_int)))
  )
  write_csv(checks, file.path(mod_dir, "10_walk_bin_checks.csv"))
  cat("Walk bins: ", nlevels(wb$bin_label), " chunks, ", n_distinct(wb$visit_id),
      " visits. Site x bin p = ", signif(int_p, 3), "\n", sep = "")
}
write_csv(sens, file.path(mod_dir, "6_sensitivity_contrasts.csv"))

# ---------------------------------------------------------------------------
# Step 7. Vegetation gradients (EXPLORATORY)
#   With 3 sites, a vegetation model replaces the 2-df site factor with a
#   1-df linear gradient. The likelihood-ratio test asks whether the site
#   pattern departs from that gradient. NDVI, Shannon and native richness
#   CANNOT be separated - they are three spacings of the same 3 points.
# ---------------------------------------------------------------------------
m_site_ml <- lmer(ln_hrv ~ site + visit_c + temp_c + (1 | participant), dat, REML = FALSE)
veg <- map_dfr(c("ndvi", "shannon", "native_richness"), function(v) {
  dd <- dat |> mutate(x = as.numeric(scale(.data[[v]])))
  m  <- lmer(ln_hrv ~ x + visit_c + temp_c + (1 | participant), dd, REML = FALSE)
  ms <- lmer(ln_hrv ~ site + visit_c + temp_c + (1 | participant), dd, REML = FALSE)
  lrt <- anova(m, ms)
  mr <- lmer(ln_hrv ~ x + visit_c + temp_c + (1 | participant), dd, REML = TRUE)
  cc <- coef(summary(mr, ddf = "Kenward-Roger"))["x", ]
  tibble(predictor = v, slope_per_SD = cc["Estimate"], SE = cc["Std. Error"],
         df = cc["df"], p_slope = cc["Pr(>|t|)"],
         AICc_gradient = aicc(m), AICc_site = aicc(m_site_ml),
         p_departure_from_gradient = lrt$`Pr(>Chisq)`[2])
})
write_csv(veg, file.path(mod_dir, "7_vegetation_gradient_models.csv"))

# ---------------------------------------------------------------------------
# Step 8. Survey outcomes
#   The only item asked BEFORE and AFTER each visit is "At this moment, how do
#   you feel" (1-10). Primary survey model: post mood adjusted for pre mood
#   (ANCOVA-style LMM). Sensitivity: ordinal model (clmm), and adding
#   past-week stress and travel mode. PSS is asked only pre-visit about the
#   past week, so it cannot respond to the site - it is a covariate.
# ---------------------------------------------------------------------------
sdat <- dat_all |> filter(!is.na(mood_post), !is.na(mood_pre)) |>
  mutate(mood_pre_c = mood_pre - mean(mood_pre))
m_mood <- lmer(mood_post ~ mood_pre_c + site + visit_c + temp_c + (1 | participant),
               data = sdat, REML = TRUE)
saveRDS(m_mood, file.path(mod_dir, "survey_model_mood.rds"))
write_csv(as.data.frame(coef(summary(m_mood, ddf = "Kenward-Roger"))) |> tibble::rownames_to_column("term"),
          file.path(mod_dir, "8_mood_fixed_effects.csv"))
write_csv(as.data.frame(anova(m_mood, ddf = "Kenward-Roger")) |> tibble::rownames_to_column("term"),
          file.path(mod_dir, "8_mood_anova_KR.csv"))
write_csv(as.data.frame(emmeans(m_mood, ~ site)), file.path(mod_dir, "8_mood_emmeans.csv"))
write_csv(as.data.frame(confint(pairs(emmeans(m_mood, ~ site), adjust = "tukey"))) |>
            left_join(as.data.frame(pairs(emmeans(m_mood, ~ site), adjust = "tukey")) |>
                        select(contrast, p.value), by = "contrast"),
          file.path(mod_dir, "8_mood_contrasts.csv"))

# Average pre-to-post change at each site (raw, before modelling)
write_csv(sdat |> group_by(site) |>
            summarise(n = n(), mean_pre = mean(mood_pre), mean_post = mean(mood_post),
                      mean_change = mean(mood_change), sd_change = sd(mood_change),
                      pct_pre_9_10 = 100 * mean(mood_pre >= 9), .groups = "drop"),
          file.path(mod_dir, "8_mood_change_by_site.csv"))

mood_sens <- function(m, label) as.data.frame(confint(pairs(emmeans(m, ~ site), adjust = "none"))) |>
  transmute(analysis = label, contrast, estimate, lower.CL, upper.CL)
ms <- list(mood_sens(m_mood, "Primary: pre mood + site + order + temp"))
ms[[2]] <- mood_sens(lmer(mood_post ~ mood_pre_c + site + visit_c + temp_c + pss_w + pss_b + (1 | participant),
                          filter(sdat, !is.na(pss_w)), REML = TRUE), "+ past-week stress (PSS)")
ms[[3]] <- mood_sens(lmer(mood_post ~ mood_pre_c + site + visit_c + temp_c + walked + (1 | participant),
                          filter(sdat, !is.na(walked)), REML = TRUE), "+ walked to site")
ms[[4]] <- mood_sens(lmer(mood_post ~ mood_pre_c + site + visit_c + temp_c + mood_normal + (1 | participant),
                          filter(sdat, !is.na(mood_normal)), REML = TRUE), "+ mood on a normal day")
write_csv(bind_rows(ms), file.path(mod_dir, "8_mood_sensitivity.csv"))

# Ordinal check: treats 1-10 as ordered categories, not equal intervals.
# With ~30 visits most of the 10 categories are sparse, so adjacent
# categories are merged until each holds at least MIN_PER_CAT visits.
MIN_PER_CAT <- 4
unlink(file.path(mod_dir, "8_mood_ordinal_clmm.csv"))
merge_sparse <- function(x, k = MIN_PER_CAT) {
  lv <- sort(unique(x)); grp <- integer(length(lv)); g <- 1; n <- 0
  for (i in seq_along(lv)) { grp[i] <- g; n <- n + sum(x == lv[i]); if (n >= k) { g <- g + 1; n <- 0 } }
  if (n > 0 && n < k && g > 1) grp[grp == g] <- g - 1           # fold a sparse top group down
  lab <- tapply(lv, grp, \(v) if (length(v) > 1) paste0(min(v), "-", max(v)) else as.character(v))
  factor(lab[as.character(grp[match(x, lv)])], levels = lab, ordered = TRUE)
}
if (requireNamespace("ordinal", quietly = TRUE)) {
  odat <- sdat |> mutate(mood_post_o = merge_sparse(mood_post))
  cat("Ordinal mood categories used:", paste(levels(odat$mood_post_o), collapse = ", "), "\n")
  m_ord <- tryCatch(ordinal::clmm(mood_post_o ~ mood_pre_c + site + visit_c + temp_c + (1 | participant),
                                  data = odat), error = function(e) NULL)
  ord_tab <- if (!is.null(m_ord)) as.data.frame(suppressWarnings(coef(summary(m_ord)))) else NULL
  if (!is.null(ord_tab) && !any(is.na(ord_tab[grepl("^site", rownames(ord_tab)), 2]))) {
    write_csv(ord_tab |> tibble::rownames_to_column("term") |>
                mutate(categories = paste(levels(odat$mood_post_o), collapse = ", ")),
              file.path(mod_dir, "8_mood_ordinal_clmm.csv"))
  } else cat("Ordinal mood model not estimable with these data - report the LMM only\n")
}

# Does the physiological response track the felt response? (within-person)
link <- dat |> filter(!is.na(mood_change)) |>
  group_by(participant) |>
  mutate(ln_hrv_w = ln_hrv - mean(ln_hrv),
         mood_change_w = mood_change - mean(mood_change)) |>
  ungroup()
link_cor <- cor.test(link$ln_hrv_w, link$mood_change_w)
write_csv(tibble(within_person_r = link_cor$estimate, p = link_cor$p.value, n = nrow(link)),
          file.path(mod_dir, "8_hrv_vs_mood_within_person.csv"))

# Protocol phases from HRV_Full_Dataset.csv. hrv_during_ms is the median
# on-board SDNN while that phase was happening (it can look back 300 beats).
phase_file <- "output/qc/B_hrv_by_phase.csv"
if (file.exists(phase_file)) {
  ph <- read_csv(phase_file, show_col_types = FALSE) |>
    filter(n_seconds >= 30, !is.na(hrv_during_ms), hrv_during_ms > 0) |>
    mutate(ln_hrv = log(hrv_during_ms),
           phase = factor(phase, c("meditation", "run_in", "walk", "post_rest", "post_meditation")),
           participant = factor(participant))
  ph <- ph |> filter(!is.na(phase))
  if (n_distinct(ph$phase) >= 2 && n_distinct(ph$participant) >= 3) {
    m_ph <- lmer(ln_hrv ~ phase + (1 | participant), data = ph, REML = TRUE)
    saveRDS(m_ph, file.path(mod_dir, "phase_model.rds"))
    write_csv(as.data.frame(coef(summary(m_ph, ddf = "Kenward-Roger"))) |>
                tibble::rownames_to_column("term"),
              file.path(mod_dir, "9_phase_fixed_effects.csv"))
    write_csv(as.data.frame(emmeans(m_ph, ~ phase)) |>
                mutate(hrv_ms = exp(emmean), lo_ms = exp(lower.CL), hi_ms = exp(upper.CL)),
              file.path(mod_dir, "9_phase_emmeans.csv"))
    write_csv(as.data.frame(confint(pairs(emmeans(m_ph, ~ phase), adjust = "tukey"))) |>
                left_join(as.data.frame(pairs(emmeans(m_ph, ~ phase), adjust = "tukey")) |>
                            select(contrast, p.value), by = "contrast"),
              file.path(mod_dir, "9_phase_contrasts.csv"))
    write_csv(ph |> group_by(phase, site) |>
                summarise(n = n(), mean_hrv_ms = mean(hrv_during_ms),
                          median_hrv_ms = median(hrv_during_ms),
                          mean_activity = mean(mean_activity), .groups = "drop"),
              file.path(mod_dir, "9_phase_by_site.csv"))
    cat("Phase model:", nrow(ph), "phase-visits,", n_distinct(ph$participant), "participants\n")

    # Phases from the same visit share a session, and adjacent phases share
    # beats through the 300-beat look-back. Refit with a visit random intercept
    # and compare the meditation-versus-walk contrast.
    ph <- ph |> mutate(visit_id = factor(visit_id))
    m_ph_vis <- lmer(ln_hrv ~ phase + (1 | participant) + (1 | visit_id), data = ph, REML = TRUE)
    walk_med <- function(m, label) {
      em <- emmeans(m, ~ phase)
      pr <- as.data.frame(pairs(em, adjust = "none"))
      ci <- as.data.frame(confint(pairs(em, adjust = "none")))
      tab <- left_join(ci, pr |> select(contrast, p.value), by = "contrast")
      hit <- tab[as.character(tab$contrast) %in% c("walk - meditation", "meditation - walk"), ]
      re <- as.data.frame(VarCorr(m))
      visit_sd <- re$sdcor[re$grp == "visit_id"]
      hit |> transmute(model = label, contrast = as.character(contrast),
                       estimate, SE, df, lower.CL, upper.CL, p.value,
                       visit_sd = if (length(visit_sd)) visit_sd else NA_real_,
                       singular = isSingular(m, tol = 1e-4))
    }
    within_r <- function(m) {
      d <- ph |> mutate(resid = resid(m)) |>
        filter(phase %in% c("meditation", "walk")) |>
        select(visit_id, phase, resid) |>
        pivot_wider(names_from = phase, values_from = resid) |>
        filter(!is.na(meditation), !is.na(walk))
      ct <- cor.test(d$meditation, d$walk)
      tibble(within_visit_r = unname(ct$estimate), p = ct$p.value, n_visits = nrow(d))
    }
    clus <- bind_rows(walk_med(m_ph, "participant only"),
                      walk_med(m_ph_vis, "participant + visit"))
    clus <- bind_cols(clus, bind_rows(within_r(m_ph), within_r(m_ph_vis)))
    write_csv(clus, file.path(mod_dir, "9_phase_visit_clustering.csv"))
    cat("Walk vs meditation, participant only:", round(clus$estimate[1], 3),
        "; with visit intercept:", round(clus$estimate[2], 3),
        "; within-visit residual r:", round(clus$within_visit_r[1], 2),
        "->", round(clus$within_visit_r[2], 2), "\n")

    # Publication table uses the visit-clustered phase model. Intervals are
    # Tukey-adjusted and use Kenward-Roger degrees of freedom.
    write_csv(as.data.frame(anova(m_ph_vis, ddf = "Kenward-Roger")) |>
                tibble::rownames_to_column("term"),
              file.path(mod_dir, "9_phase_anova_visit.csv"))
    ph_pairs <- pairs(emmeans(m_ph_vis, ~ phase), adjust = "tukey")
    write_csv(as.data.frame(confint(ph_pairs)) |>
                left_join(as.data.frame(ph_pairs) |> select(contrast, p.value), by = "contrast"),
              file.path(mod_dir, "9_phase_contrasts_visit.csv"))

    # Pre-meditation versus post-walk meditation, and whether that shift
    # differs by park. hrv_pure_ms drops the 300-beat look-back so the
    # post-walk value is not filled with the preceding rest. A visit enters
    # only when both meditations have a pure value.
    med <- ph |>
      filter(phase %in% c("meditation", "post_meditation"),
             !is.na(hrv_pure_ms), hrv_pure_ms > 0) |>
      mutate(ln_hrv = log(hrv_pure_ms),
             site = factor(site, levels = SITE_LEVELS),
             phase = factor(phase, c("meditation", "post_meditation")),
             visit_id = factor(visit_id),
             participant = factor(participant)) |>
      filter(!is.na(site))
    both_med <- med |> count(visit_id) |> filter(n == 2) |> pull(visit_id)
    med <- med |> filter(visit_id %in% both_med)
    if (n_distinct(med$site) == 3 && nrow(med) >= 12) {
      m_med <- lmer(ln_hrv ~ site * phase + (1 | participant) + (1 | visit_id),
                    med, REML = TRUE)
      m_med_ml <- lmer(ln_hrv ~ site * phase + (1 | participant) + (1 | visit_id),
                       med, REML = FALSE)
      m_med_add <- lmer(ln_hrv ~ site + phase + (1 | participant) + (1 | visit_id),
                        med, REML = FALSE)
      lrt <- suppressWarnings(anova(m_med_add, m_med_ml))
      pcol <- grep("^Pr", names(lrt), value = TRUE)[1]
      lrt_p <- lrt[[pcol]][nrow(lrt)]
      n_by <- med |> filter(phase == "meditation") |> count(site, name = "n_visits")
      within <- as.data.frame(confint(
        contrast(emmeans(m_med, ~ phase | site),
                 method = list("post - pre" = c(-1, 1)), adjust = "none")))
      within_p <- as.data.frame(
        contrast(emmeans(m_med, ~ phase | site),
                 method = list("post - pre" = c(-1, 1)), adjust = "none"))
      within <- within |>
        left_join(within_p |> select(site, p.value), by = "site") |>
        left_join(n_by, by = "site") |>
        mutate(pct = 100 * (exp(estimate) - 1),
               pct_lo = 100 * (exp(lower.CL) - 1),
               pct_hi = 100 * (exp(upper.CL) - 1))
      write_csv(within, file.path(mod_dir, "9_meditation_change_by_site.csv"))
      chg <- contrast(emmeans(m_med, ~ phase | site),
                      method = list("post - pre" = c(-1, 1)))
      site_diff <- as.data.frame(confint(pairs(chg, by = NULL, adjust = "none")))
      site_p <- as.data.frame(pairs(chg, by = NULL, adjust = "none"))
      site_diff <- site_diff |>
        left_join(site_p |> select(contrast, p.value), by = "contrast") |>
        mutate(pct = 100 * (exp(estimate) - 1),
               pct_lo = 100 * (exp(lower.CL) - 1),
               pct_hi = 100 * (exp(upper.CL) - 1),
               site_by_phase_p = lrt_p,
               singular = isSingular(m_med))
      write_csv(site_diff, file.path(mod_dir, "9_meditation_change_site_diff.csv"))
      cat("Meditation post - pre by park, site x phase p =", signif(lrt_p, 3),
          "(", nrow(med) / 2, "visits )\n")
    } else cat("Meditation-by-park test skipped: not enough visits with both pure meditations\n")
  } else cat("Phase model skipped: not enough phases or participants\n")
}

cat("\nModels complete. Tables in", mod_dir, "\n")
