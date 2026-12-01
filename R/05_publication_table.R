# =============================================================================
# 05_publication_table.R
# One manuscript table (plus model-comparison and sensitivity companions)
# built from the CSVs written by 02_models.R. No models are refit here.
#
# Log-SDNN results are percent differences, 100 * (exp(estimate) - 1).
# Linear mixed-model intervals use the Kenward-Roger df and a t critical
# value, so each interval agrees with its p-value. Park pairwise intervals
# are Tukey-adjusted. The sensitivity table is unadjusted.
# =============================================================================
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(tidyr)
})

mod_dir <- "output/models"
tab_dir <- "output/tables"
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)

fmt_p <- function(p) {
  ifelse(is.na(p), "", ifelse(p < 0.001, "< 0.001", sprintf("%.3f", p)))
}
fmt_df <- function(num, den) {
  num_txt <- ifelse(abs(num - round(num)) < 1e-6, sprintf("%.0f", num), sprintf("%.1f", num))
  sprintf("%s, %s", num_txt, sprintf("%.1f", den))
}
t_bounds <- function(est, se, df) {
  crit <- ifelse(is.na(df) | is.infinite(df), qnorm(0.975), qt(0.975, df))
  tibble(lo = est - crit * se, hi = est + crit * se)
}
pct <- function(x) 100 * (exp(x) - 1)
cell_pct <- function(est, lo, hi) {
  ifelse(is.na(est), "",
         sprintf("%+.1f%% (%+.1f%% to %+.1f%%)", pct(est), pct(lo), pct(hi)))
}
cell_pts <- function(est, lo, hi, digits = 2) {
  pat <- paste0("%+.", digits, "f (%+.", digits, "f to %+.", digits, "f)")
  ifelse(is.na(est), "", sprintf(pat, est, lo, hi))
}
cell_f <- function(f, num, den) sprintf("F(%s) = %.2f", fmt_df(num, den), f)

# Flip an emmeans contrast so the reported estimate is `left` minus `right`.
orient <- function(d, left, right) {
  d <- d |> mutate(contrast = as.character(contrast))
  forward <- paste(left, "-", right)
  backward <- paste(right, "-", left)
  bind_rows(
    d |> filter(contrast == forward),
    d |> filter(contrast == backward) |>
      mutate(estimate = -estimate, tmp = lower.CL,
             lower.CL = -upper.CL, upper.CL = -tmp) |>
      select(-tmp)
  )
}

blank_row <- function(table, group, term) {
  tibble(table = table, group = group, term = term, scale = NA_character_,
         estimate = NA_real_, ci_low = NA_real_, ci_high = NA_real_,
         statistic = NA_character_, df_num = NA_real_, df_den = NA_real_,
         p = NA_real_, n = NA_character_, display = "")
}

# ---- primary walk model -------------------------------------------------------
coefs <- read_csv(file.path(mod_dir, "4_final_fixed_effects.csv"), show_col_types = FALSE)
anova_hrv <- read_csv(file.path(mod_dir, "4_final_anova_KR.csv"), show_col_types = FALSE)
pairs_hrv <- read_csv(file.path(mod_dir, "4_pairwise_site_contrasts.csv"), show_col_types = FALSE)
fit <- read_csv(file.path(mod_dir, "4_final_fit_stats.csv"), show_col_types = FALSE)
n_hrv <- sprintf("%d visits, %d participants", fit$n_visits, fit$n_participants)

cov_terms <- c(
  visit_c = "Visit number, per step",
  temp_c = "Temperature, per degree C"
)
cov_rows <- lapply(names(cov_terms), function(nm) {
  r <- coefs |> filter(term == nm)
  b <- t_bounds(r$Estimate, r$`Std. Error`, r$df)
  tibble(table = "Table 2", group = "Walk SDNN", term = unname(cov_terms[nm]),
         scale = "percent difference in SDNN",
         estimate = pct(r$Estimate), ci_low = pct(b$lo), ci_high = pct(b$hi),
         statistic = sprintf("t = %.2f", r$`t value`),
         df_num = NA_real_, df_den = r$df, p = r$`Pr(>|t|)`, n = n_hrv,
         display = cell_pct(r$Estimate, b$lo, b$hi))
})

site_row <- anova_hrv |> filter(term == "site") |>
  transmute(table = "Table 2", group = "Walk SDNN", term = "Park (overall)",
            scale = "Kenward-Roger F", estimate = NA_real_,
            ci_low = NA_real_, ci_high = NA_real_,
            statistic = cell_f(`F value`, NumDF, DenDF),
            df_num = NumDF, df_den = DenDF, p = `Pr(>F)`, n = n_hrv,
            display = statistic)

park_specs <- list(
  c("Uptown Natural Area", "Winnemac Park", "Uptown vs Winnemac"),
  c("Dixon Prairie", "Winnemac Park", "Dixon vs Winnemac"),
  c("Dixon Prairie", "Uptown Natural Area", "Dixon vs Uptown")
)
park_rows <- lapply(park_specs, function(sp) {
  r <- orient(pairs_hrv, sp[1], sp[2])
  tibble(table = "Table 2", group = "Walk SDNN", term = sp[3],
         scale = "percent difference in SDNN, Tukey",
         estimate = pct(r$estimate), ci_low = pct(r$lower.CL), ci_high = pct(r$upper.CL),
         statistic = "Tukey", df_num = NA_real_, df_den = r$df,
         p = r$p.value, n = n_hrv,
         display = cell_pct(r$estimate, r$lower.CL, r$upper.CL))
})

# ---- protocol phase -----------------------------------------------------------
phase_rows <- list()
phase_contrast_file <- file.path(mod_dir, "9_phase_contrasts_visit.csv")
phase_anova_file <- file.path(mod_dir, "9_phase_anova_visit.csv")
if (file.exists(phase_contrast_file)) {
  ph_c <- read_csv(phase_contrast_file, show_col_types = FALSE)
  ph_n <- if (file.exists("output/qc/B_hrv_by_phase.csv")) {
    ph_raw <- read_csv("output/qc/B_hrv_by_phase.csv", show_col_types = FALSE) |>
      filter(n_seconds >= 30, !is.na(hrv_during_ms), hrv_during_ms > 0)
    sprintf("%d phase-visits, %d participants", nrow(ph_raw), n_distinct(ph_raw$participant))
  } else "phase model"
  if (file.exists(phase_anova_file)) {
    ph_a <- read_csv(phase_anova_file, show_col_types = FALSE) |> filter(term == "phase")
    phase_rows <- c(phase_rows, list(
      ph_a |> transmute(table = "Table 2", group = "Protocol phase",
                        term = "Phase (overall)", scale = "Kenward-Roger F",
                        estimate = NA_real_, ci_low = NA_real_, ci_high = NA_real_,
                        statistic = cell_f(`F value`, NumDF, DenDF),
                        df_num = NumDF, df_den = DenDF, p = `Pr(>F)`, n = ph_n,
                        display = statistic)
    ))
  }
  phase_specs <- list(
    c("walk", "meditation", "Walk minus pre-walk meditation"),
    c("run_in", "walk", "Run-in minus walk"),
    c("post_rest", "walk", "Post-walk rest minus walk"),
    c("post_meditation", "meditation", "Post-walk meditation minus pre-walk meditation")
  )
  phase_rows <- c(phase_rows, lapply(phase_specs, function(sp) {
    r <- orient(ph_c, sp[1], sp[2])
    if (!nrow(r)) return(blank_row("Table 2", "Protocol phase", sp[3]))
    tibble(table = "Table 2", group = "Protocol phase", term = sp[3],
           scale = "percent difference in SDNN, Tukey",
           estimate = pct(r$estimate), ci_low = pct(r$lower.CL), ci_high = pct(r$upper.CL),
           statistic = "Tukey", df_num = NA_real_, df_den = r$df,
           p = r$p.value, n = ph_n,
           display = cell_pct(r$estimate, r$lower.CL, r$upper.CL))
  }))
}

# ---- meditation change by park ------------------------------------------------
med_rows <- list()
med_file <- file.path(mod_dir, "9_meditation_change_by_site.csv")
if (file.exists(med_file)) {
  med <- read_csv(med_file, show_col_types = FALSE)
  med_n <- sprintf("%d visits with both meditations", sum(med$n_visits))
  inter_p <- if (file.exists(file.path(mod_dir, "9_meditation_change_site_diff.csv"))) {
    read_csv(file.path(mod_dir, "9_meditation_change_site_diff.csv"), show_col_types = FALSE)$site_by_phase_p[1]
  } else NA_real_
  med_rows <- c(
    list(tibble(table = "Table 2", group = "Meditation change by park",
                term = "Park by phase", scale = "likelihood-ratio test",
                estimate = NA_real_, ci_low = NA_real_, ci_high = NA_real_,
                statistic = "likelihood-ratio test", df_num = NA_real_, df_den = NA_real_,
                p = inter_p, n = med_n, display = "")),
    lapply(seq_len(nrow(med)), function(i) {
      r <- med[i, ]
      tibble(table = "Table 2", group = "Meditation change by park",
             term = paste0(r$site, ", post minus pre"),
             scale = "percent difference in SDNN",
             estimate = r$pct, ci_low = r$pct_lo, ci_high = r$pct_hi,
             statistic = "unadjusted", df_num = NA_real_, df_den = r$df,
             p = r$p.value, n = sprintf("%d visits", r$n_visits),
             display = cell_pct(r$estimate, r$lower.CL, r$upper.CL))
    })
  )
}

# ---- vegetation ---------------------------------------------------------------
veg <- read_csv(file.path(mod_dir, "7_vegetation_gradient_models.csv"), show_col_types = FALSE)
if (!"df" %in% names(veg)) veg$df <- NA_real_
veg_labels <- c(ndvi = "NDVI, per SD",
                shannon = "Shannon diversity, per SD",
                native_richness = "Native species richness, per SD")
veg_rows <- lapply(seq_len(nrow(veg)), function(i) {
  r <- veg[i, ]
  b <- t_bounds(r$slope_per_SD, r$SE, r$df)
  lab <- unname(veg_labels[r$predictor])
  if (is.na(lab)) lab <- r$predictor
  bind_rows(
    tibble(table = "Table 2", group = "Vegetation gradient", term = lab,
           scale = "percent difference in SDNN per SD",
           estimate = pct(r$slope_per_SD), ci_low = pct(b$lo), ci_high = pct(b$hi),
           statistic = "t interval from Kenward-Roger SE",
           df_num = NA_real_, df_den = r$df, p = r$p_slope, n = n_hrv,
           display = cell_pct(r$slope_per_SD, b$lo, b$hi)),
    tibble(table = "Table 2", group = "Vegetation gradient",
           term = paste0(lab, ": park departure from the line"),
           scale = "likelihood-ratio p",
           estimate = NA_real_, ci_low = NA_real_, ci_high = NA_real_,
           statistic = "likelihood-ratio test",
           df_num = NA_real_, df_den = NA_real_, p = r$p_departure_from_gradient,
           n = n_hrv, display = "")
  )
})

# ---- mood ---------------------------------------------------------------------
mood_coef <- read_csv(file.path(mod_dir, "8_mood_fixed_effects.csv"), show_col_types = FALSE)
mood_anova <- read_csv(file.path(mod_dir, "8_mood_anova_KR.csv"), show_col_types = FALSE)
mood_pairs <- read_csv(file.path(mod_dir, "8_mood_contrasts.csv"), show_col_types = FALSE)
mood_n_tab <- read_csv(file.path(mod_dir, "8_mood_change_by_site.csv"), show_col_types = FALSE)
mood_n <- sprintf("%d visits", sum(mood_n_tab$n))
mood_cov <- c(
  mood_pre_c = "Pre-walk mood, per point",
  visit_c = "Visit number, per step",
  temp_c = "Temperature, per degree C"
)
mood_site <- mood_anova |> filter(term == "site") |>
  transmute(table = "Table 2", group = "Post-walk mood", term = "Park (overall)",
            scale = "Kenward-Roger F, mood points",
            estimate = NA_real_, ci_low = NA_real_, ci_high = NA_real_,
            statistic = cell_f(`F value`, NumDF, DenDF),
            df_num = NumDF, df_den = DenDF, p = `Pr(>F)`, n = mood_n,
            display = statistic)
mood_cov_rows <- lapply(names(mood_cov), function(nm) {
  r <- mood_coef |> filter(term == nm)
  b <- t_bounds(r$Estimate, r$`Std. Error`, r$df)
  tibble(table = "Table 2", group = "Post-walk mood", term = unname(mood_cov[nm]),
         scale = "mood points (1-10)",
         estimate = r$Estimate, ci_low = b$lo, ci_high = b$hi,
         statistic = sprintf("t = %.2f", r$`t value`),
         df_num = NA_real_, df_den = r$df, p = r$`Pr(>|t|)`, n = mood_n,
         display = cell_pts(r$Estimate, b$lo, b$hi))
})
mood_park_rows <- lapply(park_specs, function(sp) {
  r <- orient(mood_pairs, sp[1], sp[2])
  tibble(table = "Table 2", group = "Post-walk mood", term = sp[3],
         scale = "mood points, Tukey",
         estimate = r$estimate, ci_low = r$lower.CL, ci_high = r$upper.CL,
         statistic = "Tukey", df_num = NA_real_, df_den = r$df,
         p = r$p.value, n = mood_n,
         display = cell_pts(r$estimate, r$lower.CL, r$upper.CL))
})

ord_rows <- list()
ord_file <- file.path(mod_dir, "8_mood_ordinal_clmm.csv")
if (file.exists(ord_file)) {
  ord <- read_csv(ord_file, show_col_types = FALSE)
  ord_rows <- lapply(seq_len(nrow(ord)), function(i) {
    r <- ord[i, ]
    lo <- r$Estimate - qnorm(0.975) * r$`Std. Error`
    hi <- r$Estimate + qnorm(0.975) * r$`Std. Error`
    lab <- r$term
    if (grepl("^site", lab)) lab <- sub("^site", "", lab)
    else if (lab == "mood_pre_c") lab <- "Pre-walk mood, per point"
    else if (lab == "visit_c") lab <- "Visit number, per step"
    else if (lab == "temp_c") lab <- "Temperature, per degree C"
    else lab <- paste("Cutpoint:", lab)
    tibble(table = "Table 2", group = "Ordinal post-walk mood", term = lab,
           scale = "log odds",
           estimate = r$Estimate, ci_low = lo, ci_high = hi,
           statistic = sprintf("z = %.2f", r$`z value`),
           df_num = NA_real_, df_den = NA_real_, p = r$`Pr(>|z|)`, n = mood_n,
           display = cell_pts(r$Estimate, lo, hi))
  })
}

table2 <- bind_rows(
  site_row, park_rows, cov_rows, phase_rows, med_rows, veg_rows,
  mood_site, mood_park_rows, mood_cov_rows, ord_rows
)

# ---- AICc comparison ----------------------------------------------------------
cmp <- read_csv(file.path(mod_dir, "2_model_comparison_AICc.csv"), show_col_types = FALSE) |>
  transmute(table = "Table 3", group = "Walk SDNN candidate models",
            term = model, scale = "AICc (ML)",
            estimate = AICc, ci_low = NA_real_, ci_high = NA_real_,
            statistic = sprintf("k = %.0f", k),
            df_num = k, df_den = NA_real_, p = NA_real_, n = n_hrv,
            display = sprintf("%.1f", AICc),
            delta = delta_AICc, weight = weight, k = k)
bin_file <- file.path(mod_dir, "10_walk_bin_visit_AICc.csv")
bin_cmp <- if (file.exists(bin_file)) {
  read_csv(bin_file, show_col_types = FALSE) |>
    transmute(table = "Table 3", group = "Walk summary, same visits",
              term = outcome, scale = "AICc (ML)",
              estimate = AICc, ci_low = NA_real_, ci_high = NA_real_,
              statistic = sprintf("k = %.0f", k),
              df_num = k, df_den = NA_real_, p = NA_real_,
              n = sprintf("%d visits", n_visits),
              display = sprintf("%.1f", AICc),
              delta = delta_AICc, weight = weight, k = k)
} else cmp[0, ]

# ---- sensitivity of Dixon vs Winnemac ----------------------------------------
sens <- read_csv(file.path(mod_dir, "6_sensitivity_contrasts.csv"), show_col_types = FALSE) |>
  filter(contrast == "Winnemac Park - Dixon Prairie") |>
  mutate(estimate = -estimate, tmp = lower.CL, lower.CL = -upper.CL, upper.CL = -tmp)
sens_tab <- sens |>
  mutate(display = cell_pct(estimate, lower.CL, upper.CL),
         excludes = lower.CL > 0 | upper.CL < 0) |>
  transmute(table = "Table S1", group = "Dixon vs Winnemac",
            term = analysis, scale = "percent difference in SDNN, unadjusted",
            estimate = pct(estimate), ci_low = pct(lower.CL), ci_high = pct(upper.CL),
            statistic = ifelse(excludes, "interval excludes zero", "interval includes zero"),
            df_num = NA_real_, df_den = NA_real_, p = NA_real_, n = NA_character_,
            display = display)

pub <- bind_rows(table2, cmp, bin_cmp, sens_tab)
write_csv(pub, file.path(tab_dir, "statistical_models.csv"))

# ---- formatted tables ---------------------------------------------------------
show2 <- table2 |>
  transmute(Group = group, Term = term,
            `Estimate (95% CI)` = display, p = fmt_p(p))
note2 <- sprintf(paste(
  "Walk SDNN is the natural log of the median on-board SDNN during the walk.",
  "Percent differences are 100 x (exp(estimate) - 1).",
  "The reference park is Winnemac.",
  "Visit number is centered at visit 2, and temperature is centered at its mean.",
  "Park pairwise intervals are Tukey-adjusted.",
  "Covariate intervals use Kenward-Roger degrees of freedom.",
  "The unadjusted Dixon coefficient test is p = %s.",
  "Random-intercept ICC = %.2f. Marginal R2 = %.2f. Conditional R2 = %.2f.",
  "N for the walk model: %s.",
  "Phase estimates use a participant intercept and a visit intercept.",
  "Vegetation slopes replace park with a line through the three parks.",
  "Mood is points on a 1-10 scale, adjusted for pre-walk mood.",
  "The ordinal model is a cumulative logit after merging sparse scores;",
  "its intervals are Wald z intervals. Cutpoints are the category thresholds.",
  "Mood models include visits that failed the HRV quality screen, so their N is larger than 25."
), fmt_p(coefs$`Pr(>|t|)`[coefs$term == "siteDixon Prairie"]),
   fit$ICC_adjusted, fit$R2_marginal, fit$R2_conditional, n_hrv)

show3 <- bind_rows(cmp, bin_cmp) |>
  transmute(Group = group, Model = term, k = sprintf("%.0f", k),
            AICc = sprintf("%.1f", estimate),
            `Delta AICc` = sprintf("%.2f", delta),
            Weight = sprintf("%.2f", weight))
note3 <- paste(
  "AICc is compared only among models with the same rows.",
  "The candidate set is fit by maximum likelihood.",
  "The walk-summary comparison uses the visits that have a whole-walk median,",
  "a post-10-minute mean of 5-minute bins, and a post-15-minute median.",
  "Lower AICc is the better description of that sample."
)

showS <- sens_tab |>
  transmute(Analysis = term, `Dixon vs Winnemac (95% CI)` = display,
            Interval = statistic)

checks <- if (file.exists(file.path(mod_dir, "10_walk_bin_checks.csv"))) {
  read_csv(file.path(mod_dir, "10_walk_bin_checks.csv"), show_col_types = FALSE)
} else NULL
bin_p <- if (!is.null(checks)) checks$p[checks$check == "site x bin likelihood-ratio p"] else NA_real_
noteS <- sprintf(paste(
  "Each row refits the walk model and reports the unadjusted Dixon minus Winnemac contrast.",
  "A positive value means Dixon's SDNN is higher.",
  "The 5-minute-bin rows are a different likelihood and are not an AICc comparison.",
  "Site x 5-minute-bin likelihood-ratio p = %s.",
  "The past-week stress row uses the recorded PSS total.",
  "Item-level PSS answers are placeholders, so that row is not an item analysis."
), fmt_p(bin_p))

write_publication <- function(show2, show3, showS, note2, note3, noteS) {
  if (!requireNamespace("gt", quietly = TRUE)) {
    message("The gt package is not installed. Wrote the CSV only.")
    return(invisible(FALSE))
  }
  journal <- function(data, title, note, rowname) {
    gt::gt(data, groupname_col = "Group", rowname_col = rowname) |>
      gt::tab_header(title = title) |>
      gt::tab_stubhead(label = rowname) |>
      gt::tab_source_note(source_note = note) |>
      gt::cols_align(align = "right", columns = everything()) |>
      gt::tab_style(style = gt::cell_text(align = "left"),
                    locations = gt::cells_stub()) |>
      gt::tab_style(style = gt::cell_text(align = "left", weight = "bold"),
                    locations = gt::cells_row_groups()) |>
      gt::tab_style(style = gt::cell_text(weight = "bold"),
                    locations = gt::cells_column_labels()) |>
      gt::tab_options(
        table.font.size = gt::px(13),
        heading.align = "left",
        heading.title.font.size = gt::px(14),
        source_notes.font.size = gt::px(11),
        data_row.padding = gt::px(3),
        table.border.top.width = gt::px(2),
        table.border.bottom.width = gt::px(2),
        column_labels.border.bottom.width = gt::px(1),
        table_body.hlines.width = gt::px(0)
      )
  }
  t2 <- journal(show2, "Table 2. Mixed-model estimates", note2, "Term")
  t3 <- journal(show3, "Table 3. Model comparison", note3, "Model")
  tS <- gt::gt(showS, rowname_col = "Analysis") |>
    gt::tab_header(title = "Table S1. Sensitivity of the Dixon versus Winnemac contrast") |>
    gt::tab_source_note(source_note = noteS) |>
    gt::cols_align(align = "right", columns = c("Dixon vs Winnemac (95% CI)", "Interval")) |>
    gt::tab_style(style = gt::cell_text(align = "left"),
                  locations = gt::cells_stub()) |>
    gt::tab_style(style = gt::cell_text(weight = "bold"),
                  locations = gt::cells_column_labels()) |>
    gt::tab_options(
      table.font.size = gt::px(13),
      heading.align = "left",
      heading.title.font.size = gt::px(14),
      source_notes.font.size = gt::px(11),
      data_row.padding = gt::px(3),
      table.border.top.width = gt::px(2),
      table.border.bottom.width = gt::px(2),
      column_labels.border.bottom.width = gt::px(1),
      table_body.hlines.width = gt::px(0)
    )

  html_path <- file.path(tab_dir, "statistical_models.html")
  rtf_dir <- tab_dir
  page <- c(
    "<!DOCTYPE html>",
    "<html lang='en'><head><meta charset='utf-8'>",
    "<title>Statistical models</title>",
    "<style>",
    "body{font-family:Palatino,Georgia,'Times New Roman',serif;max-width:980px;margin:2.5rem auto;padding:0 1.25rem;color:#1a1a1a;}",
    "h1{font-size:1.4rem;font-weight:600;margin-bottom:0.4rem;}",
    "p.lead{font-size:0.98rem;line-height:1.45;margin-top:0;}",
    "h2{font-size:1.05rem;margin-top:2.2rem;font-weight:600;}",
    "</style></head><body>",
    "<h1>Statistical models</h1>",
    "<p class='lead'>Green space and wellbeing study. Winnemac Park, Uptown Natural Area, and Dixon Prairie. Estimates below are taken from the model files written by this pipeline.</p>",
    as.character(gt::as_raw_html(t2, inline_css = TRUE)),
    as.character(gt::as_raw_html(t3, inline_css = TRUE)),
    as.character(gt::as_raw_html(tS, inline_css = TRUE)),
    "</body></html>"
  )
  writeLines(page, html_path)
  suppressWarnings({
    gt::gtsave(t2, file.path(rtf_dir, "table2_mixed_model_estimates.rtf"))
    gt::gtsave(t3, file.path(rtf_dir, "table3_model_comparison.rtf"))
    gt::gtsave(tS, file.path(rtf_dir, "tableS1_sensitivity.rtf"))
  })
  message("Publication tables written to ", normalizePath(tab_dir))
  invisible(TRUE)
}

write_publication(show2, show3, showS, note2, note3, noteS)
