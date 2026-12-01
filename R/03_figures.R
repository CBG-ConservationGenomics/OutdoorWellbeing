# =============================================================================
# 03_figures.R  -  Thesis figures (300-dpi PNG + vector PDF)
# Figure widths are 6.5 in (full text width for a 1-inch-margin page).
# =============================================================================
suppressPackageStartupMessages({
  library(dplyr); library(readr); library(tidyr); library(ggplot2); library(patchwork)
  library(lme4); library(emmeans)
})
fig_dir <- "output/figures"; dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

SITE_LEVELS <- c("Winnemac Park", "Uptown Natural Area", "Dixon Prairie")
SITE_COLS   <- setNames(c("#8DB07A", "#3F8050", "#1B4428"), SITE_LEVELS)  # low -> high greenness
ACCENT <- "#01696F"; MUTED <- "#7A7974"; FLAG <- "#A13544"

theme_thesis <- function(base = 10) {
  theme_classic(base_size = base, base_family = "sans") +
    theme(axis.text = element_text(colour = "#28251D"),
          strip.background = element_blank(), strip.text = element_text(face = "bold"),
          plot.tag = element_text(face = "bold"), legend.position = "bottom",
          panel.grid.major.y = element_line(colour = "#ECEAE4", linewidth = 0.3))
}
theme_set(theme_thesis())
# cairo_pdf is reported as available but its DLL does not load without X11.
# Quartz PDF on macOS keeps the en-dashes in the axis labels.
pdf_device <- function(filename, width, height, ...) {
  if (capabilities("aqua")) {
    grDevices::quartz(file = filename, type = "pdf", width = width, height = height)
  } else if (capabilities("cairo")) {
    grDevices::cairo_pdf(filename, width = width, height = height)
  } else {
    grDevices::pdf(file = filename, width = width, height = height)
  }
}
# ggplot2::mean_cl_normal needs Hmisc, which is not installed here.
mean_cl_normal <- function(x) {
  x <- x[is.finite(x)]
  n <- length(x)
  m <- if (n) mean(x) else NA_real_
  if (n < 2) return(data.frame(y = m, ymin = m, ymax = m))
  half <- qt(0.975, n - 1) * stats::sd(x) / sqrt(n)
  data.frame(y = m, ymin = m - half, ymax = m + half)
}
save_fig <- function(p, name, w = 6.5, h = 4) {
  ggsave(file.path(fig_dir, paste0(name, ".png")), p, width = w, height = h, dpi = 300, bg = "white")
  ggsave(file.path(fig_dir, paste0(name, ".pdf")), p, width = w, height = h, bg = "white",
         device = pdf_device)
}
short <- function(x) factor(recode(as.character(x), "Winnemac Park" = "Winnemac",
                                   "Uptown Natural Area" = "Uptown", "Dixon Prairie" = "Dixon"),
                            levels = c("Winnemac", "Uptown", "Dixon"))

dat_all <- read_csv("output/analysis_table.csv", show_col_types = FALSE) |>
  mutate(site = factor(site, levels = SITE_LEVELS))
dat   <- dat_all |> filter(!exclude_hrv)
final <- readRDS("output/models/final_model.rds")
sites <- dat_all |> distinct(site, ndvi, shannon, native_richness)
meta  <- read_csv("output/qc/hrv_metric.csv", show_col_types = FALSE)
MET   <- meta$metric

# ---------------- Figure 1. Site vegetation characteristics -----------------
f1 <- sites |>
  pivot_longer(c(ndvi, shannon, native_richness)) |>
  mutate(name = factor(name, c("ndvi", "shannon", "native_richness"),
                       c("Mean NDVI", "Shannon diversity (H')", "Native species richness"))) |>
  ggplot(aes(short(site), value, fill = site)) +
  geom_col(width = 0.6) +
  geom_text(aes(label = signif(value, 2)), vjust = -0.4, size = 3) +
  facet_wrap(~ name, scales = "free_y") +
  scale_fill_manual(values = SITE_COLS, guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(x = NULL, y = NULL)
save_fig(f1, "Fig1_site_vegetation", h = 2.8)

# ---------------- Figure 2. Design balance and visit conditions --------------
f2a <- dat_all |> count(site, visit_number) |>
  complete(site, visit_number = 1:3, fill = list(n = 0)) |>
  ggplot(aes(factor(visit_number), short(site), fill = n)) +
  geom_tile(colour = "white", linewidth = 1) +
  geom_text(aes(label = n, colour = n > 2.5), size = 3.5, show.legend = FALSE) +
  scale_colour_manual(values = c(`FALSE` = "#28251D", `TRUE` = "white")) +
  scale_fill_gradient(low = "#E6F0F0", high = ACCENT, guide = "none") +
  labs(x = "Visit number (order)", y = NULL, tag = "A") +
  theme(panel.grid.major.y = element_blank(), axis.line = element_blank())
f2b <- dat_all |>
  ggplot(aes(short(site), temperature_c)) +
  geom_boxplot(width = 0.5, outlier.shape = NA, colour = MUTED) +
  geom_jitter(aes(fill = hour), shape = 21, width = 0.12, size = 2.2, colour = "white", stroke = 0.3) +
  scale_fill_viridis_c(option = "cividis", name = "Start hour") +
  labs(x = NULL, y = "Air temperature (\u00b0C)", tag = "B") +
  theme(legend.position = "right")
f2 <- f2a + f2b + plot_layout(widths = c(1, 1.3))
save_fig(f2, "Fig2_design_and_conditions", h = 3)

# ---------------- Figure 3. HRV quality control ------------------------------
# Panel A keeps one trace so the composite figure stays readable. Every visit
# is a page of Fig3_hrv_by_visit.pdf and a PNG in figures/hrv_by_visit/.
series_file <- "output/qc/B_hrv_series_by_visit.csv"
if (file.exists(series_file)) {
  series <- read_csv(series_file, show_col_types = FALSE)
} else {
  series <- read_csv("output/qc/B_example_series.csv", show_col_types = FALSE) |>
    mutate(visit_id = "example", participant = "example", site = NA_character_,
           visit_number = NA_real_, exclude_hrv = NA, time_origin = "exposure start")
}
trace_plot <- function(d) {
  status <- if (isTRUE(d$exclude_hrv[1])) "Excluded from the primary model" else "Retained"
  who <- if (!is.na(d$participant[1]) && d$participant[1] != "example") {
    paste0(d$participant[1], ", ", d$site[1], ", visit ", d$visit_number[1], " — ", status)
  } else NULL
  ggplot(d, aes(minute, value)) +
    annotate("rect", xmin = d$win_start_min[1], xmax = d$win_end_min[1],
             ymin = -Inf, ymax = Inf, fill = "#E6F0F0") +
    geom_line(colour = MUTED, linewidth = 0.25) +
    geom_point(data = filter(d, bad), colour = FLAG, size = 0.9) +
    labs(title = who, x = paste("Minutes from", d$time_origin[1]), y = meta$series_label,
         subtitle = meta$series_subtitle)
}
visit_ids <- unique(series$visit_id)
trace_dir <- file.path(fig_dir, "hrv_by_visit")
dir.create(trace_dir, recursive = TRUE, showWarnings = FALSE)
old_png <- list.files(trace_dir, pattern = "\\.png$", full.names = TRUE)
if (length(old_png)) unlink(old_png)
traces <- lapply(visit_ids, function(id) {
  d <- series |> filter(visit_id == id)
  p <- trace_plot(d)
  fname <- paste0(gsub("[^A-Za-z0-9]+", "_", paste(d$participant[1], d$site[1], d$visit_number[1], sep = "_")),
                  ".png")
  ggsave(file.path(trace_dir, fname), p, width = 6.5, height = 3.2, dpi = 150, bg = "white")
  p
})
pdf_path <- file.path(fig_dir, "Fig3_hrv_by_visit.pdf")
pdf_device(pdf_path, width = 6.5, height = 3.2)
for (p in traces) print(p)
dev.off()

ex <- series |> filter(visit_id == visit_ids[1])
f3a <- trace_plot(ex) +
  labs(tag = "A",
       subtitle = paste0(meta$series_subtitle, ". Every visit: Fig3_hrv_by_visit.pdf"))
f3b <- dat_all |> arrange(pct_artifact) |>
  mutate(visit_id = factor(visit_id, visit_id)) |>
  ggplot(aes(pct_artifact, visit_id, colour = exclude_hrv)) +
  geom_vline(xintercept = meta$max_artifact_pct, linetype = 2, colour = MUTED) +
  geom_point(size = 1.6) +
  scale_colour_manual(values = c(`FALSE` = ACCENT, `TRUE` = FLAG), labels = c("Retained", "Excluded"), name = NULL) +
  labs(x = meta$artifact_label, y = NULL, tag = "B") +
  theme(axis.text.y = element_text(size = 5.5), panel.grid.major.y = element_blank())
f3c <- if (meta$mode == "rr") {
  ggplot(dat_all, aes(zephyr_hrv_mean, sdnn)) +
    geom_abline(linetype = 2, colour = MUTED) +
    geom_point(aes(colour = exclude_hrv), size = 1.8, show.legend = FALSE) +
    scale_colour_manual(values = c(`FALSE` = ACCENT, `TRUE` = FLAG)) +
    labs(x = "Zephyr on-board HRV (ms)", y = "RR-derived SDNN (ms)", tag = "C")
} else {
  # Movement check: SDNN rises with physical activity, so activity is a key covariate
  ggplot(dat_all, aes(mean_activity, hrv_ms)) +
    geom_point(aes(colour = exclude_hrv), size = 1.8, show.legend = FALSE) +
    scale_colour_manual(values = c(`FALSE` = ACCENT, `TRUE` = FLAG)) +
    scale_y_log10() +
    labs(x = "Mean Zephyr activity (g)", y = "Visit SDNN (ms, log scale)", tag = "C")
}
f3 <- (f3a / (f3b + f3c)) + plot_layout(heights = c(1, 1.4), guides = "collect")
save_fig(f3, "Fig3_hrv_quality_control", h = 6)

# ---------------- Figure 4. Main result: HRV by site -------------------------
emm <- as.data.frame(emmeans(final, ~ site)) |>
  mutate(across(c(emmean, lower.CL, upper.CL), exp))
f4 <- ggplot(dat, aes(short(site), hrv_ms)) +
  geom_line(aes(group = participant), colour = "#BAB9B4", linewidth = 0.4) +
  geom_point(aes(group = participant), colour = "#BAB9B4", size = 1.4) +
  geom_errorbar(data = emm, aes(y = emmean, ymin = lower.CL, ymax = upper.CL, colour = site),
                width = 0.12, linewidth = 0.9, position = position_nudge(x = 0.18)) +
  geom_point(data = emm, aes(y = emmean, colour = site), size = 3.2,
             position = position_nudge(x = 0.18)) +
  scale_colour_manual(values = SITE_COLS, guide = "none") +
  scale_y_log10() +
  labs(x = NULL, y = paste0(MET, " (ms, log scale)"),
       caption = "Grey: individual participants. Coloured: model-adjusted mean \u00b1 95% CI\n(adjusted for visit order and temperature; participant random intercept).")
save_fig(f4, "Fig4_hrv_by_site", w = 4.5, h = 4)

# ---------------- Figure 5. Robustness of site contrasts ---------------------
sens <- read_csv("output/models/6_sensitivity_contrasts.csv", show_col_types = FALSE) |>
  mutate(across(c(estimate, lower.CL, upper.CL), \(x) 100 * (exp(-x) - 1)),  # flip to B - A
         contrast = recode(contrast,
                           "Winnemac Park - Uptown Natural Area" = "Uptown vs Winnemac",
                           "Winnemac Park - Dixon Prairie"       = "Dixon vs Winnemac",
                           "Uptown Natural Area - Dixon Prairie" = "Dixon vs Uptown"),
         contrast = factor(contrast, c("Uptown vs Winnemac", "Dixon vs Winnemac", "Dixon vs Uptown")),
         analysis = factor(analysis, rev(unique(analysis))),
         primary = grepl("^Primary", analysis))
f5 <- ggplot(sens, aes(estimate, analysis, colour = primary)) +
  geom_vline(xintercept = 0, colour = MUTED) +
  geom_errorbar(aes(xmin = lower.CL, xmax = upper.CL), width = 0.25, orientation = "y") +
  geom_point(size = 2) +
  facet_wrap(~ contrast) +
  scale_colour_manual(values = c(`TRUE` = ACCENT, `FALSE` = "#28251D"), guide = "none") +
  labs(x = paste0("Difference in ", MET, " (%) with 95% CI"), y = NULL)
save_fig(f5, "Fig5_sensitivity_forest", h = 5.4)

# ---------------- Figure 6. Temperature association --------------------------
tmean <- mean(dat_all$temperature_c, na.rm = TRUE)
grid <- tibble(temp_c = seq(min(dat$temperature_c), max(dat$temperature_c), length.out = 50) - tmean)
emt <- as.data.frame(emmeans(final, ~ temp_c, at = list(temp_c = grid$temp_c))) |>
  mutate(temperature_c = temp_c + tmean, across(c(emmean, lower.CL, upper.CL), exp))
# partial residuals: remove participant intercepts, order and site effects
b <- fixef(final)
pr <- dat |> mutate(
  adj = ln_hrv - ranef(final)$participant[as.character(participant), 1] -
    b["visit_c"] * (visit_number - 2) -
    ifelse(site == SITE_LEVELS[2], b[paste0("site", SITE_LEVELS[2])], 0) -
    ifelse(site == SITE_LEVELS[3], b[paste0("site", SITE_LEVELS[3])], 0) +
    mean(c(0, b[paste0("site", SITE_LEVELS[2:3])])))
f6 <- ggplot() +
  geom_ribbon(data = emt, aes(temperature_c, ymin = lower.CL, ymax = upper.CL), fill = "#E6F0F0") +
  geom_line(data = emt, aes(temperature_c, emmean), colour = ACCENT, linewidth = 0.9) +
  geom_point(data = pr, aes(temperature_c, exp(adj), colour = site), size = 1.8) +
  scale_colour_manual(values = SITE_COLS, name = NULL) +
  scale_y_log10() +
  labs(x = "Air temperature (\u00b0C)", y = paste0("Adjusted ", MET, " (ms, log scale)"))
save_fig(f6, "Fig6_temperature_partial", w = 5, h = 3.8)

# ---------------- Figure 7. Self-reported mood before and after --------------
m_mood <- readRDS("output/models/survey_model_mood.rds")
sv <- dat_all |> select(participant, site, mood_pre, mood_post) |>
  pivot_longer(c(mood_pre, mood_post), names_to = "phase", values_to = "score") |>
  mutate(phase = factor(sub("mood_", "", phase), c("pre", "post"), c("Pre", "Post")))
f7a <- ggplot(sv, aes(phase, score)) +
  geom_line(aes(group = participant), colour = "#BAB9B4", linewidth = 0.4,
            position = position_jitter(width = 0, height = 0.08, seed = 1)) +
  stat_summary(aes(group = 1, colour = site), fun = mean, geom = "line", linewidth = 1) +
  stat_summary(aes(colour = site), fun.data = mean_cl_normal, geom = "pointrange", size = 0.3) +
  facet_wrap(~ short(site)) +
  scale_colour_manual(values = SITE_COLS, guide = "none") +
  scale_y_continuous(limits = c(0.5, 10.5), breaks = c(1, 4, 7, 10)) +
  labs(x = NULL, y = "\"How do you feel right now?\" (1\u201310)", tag = "A")
eS <- as.data.frame(emmeans(m_mood, ~ site))
f7b <- ggplot(eS, aes(short(site), emmean, colour = site)) +
  geom_errorbar(aes(ymin = lower.CL, ymax = upper.CL), width = 0.12, linewidth = 0.8) +
  geom_point(size = 3) +
  scale_colour_manual(values = SITE_COLS, guide = "none") +
  labs(x = NULL, y = "Adjusted post-visit mood", tag = "B")
f7 <- f7a + f7b + plot_layout(widths = c(2, 1.25))
save_fig(f7, "Fig7_mood_pre_post", h = 3.2)

# ---------------- Figure S2. Survey quality control --------------------------
s2a <- sv |> count(phase, score) |>
  ggplot(aes(score, n, fill = phase)) +
  geom_col(position = position_dodge(preserve = "single"), width = 0.8) +
  scale_fill_manual(values = c(Pre = "#BAB9B4", Post = ACCENT), name = NULL) +
  scale_x_continuous(breaks = 1:10, limits = c(0.5, 10.5)) +
  labs(x = "Mood right now (1\u201310)", y = "Visits", tag = "A")
s2b <- dat_all |> filter(!is.na(pss_score)) |>
  mutate(participant = reorder(participant, pss_score)) |>
  ggplot(aes(pss_score, participant)) +
  geom_line(aes(group = participant), colour = "#BAB9B4") +
  geom_point(aes(colour = site), size = 2) +
  scale_colour_manual(values = SITE_COLS, name = NULL) +
  labs(x = "Past-week perceived stress (PSS-8, 0\u201332)", y = NULL, tag = "B") +
  theme(panel.grid.major.y = element_blank())
sS2 <- (s2a + s2b) + plot_layout(guides = "collect")
save_fig(sS2, "FigS2_survey_qc", h = 3.4)

# ---------------- Figure S1. Model diagnostics -------------------------------
rd <- read_csv("output/models/5_residuals.csv", show_col_types = FALSE) |>
  mutate(site = factor(site, SITE_LEVELS))
re <- read_csv("output/models/5_random_intercepts.csv", show_col_types = FALSE)
loo <- read_csv("output/models/5_leave_one_participant_out.csv", show_col_types = FALSE)
s1a <- ggplot(rd, aes(fitted, resid)) + geom_hline(yintercept = 0, colour = MUTED) +
  geom_point(colour = ACCENT) + geom_smooth(se = FALSE, method = "loess", formula = y ~ x, span = 1, colour = FLAG, linewidth = 0.5) +
  labs(x = paste0("Fitted ln(", MET, ")"), y = "Pearson residual", tag = "A")
s1b <- ggplot(rd, aes(sample = resid)) + stat_qq(colour = ACCENT) + stat_qq_line(colour = MUTED) +
  labs(x = "Theoretical quantiles", y = "Residual quantiles", tag = "B")
s1c <- ggplot(rd, aes(short(site), resid)) + geom_hline(yintercept = 0, colour = MUTED) +
  geom_jitter(width = 0.1, colour = ACCENT) + labs(x = NULL, y = "Pearson residual", tag = "C")
s1d <- ggplot(re, aes(sample = intercept)) + stat_qq(colour = ACCENT) + stat_qq_line(colour = MUTED) +
  labs(x = "Theoretical quantiles", y = "Participant intercepts", tag = "D")
s1e <- ggplot(loo, aes(-estimate, contrast)) +
  geom_vline(xintercept = 0, colour = MUTED) +
  geom_jitter(height = 0.1, colour = ACCENT, size = 1.3) +
  scale_y_discrete(labels = c("Dixon vs Uptown", "Dixon vs Winnemac", "Uptown vs Winnemac")) +
  labs(x = paste0("Site contrast (ln ", MET, "), each point drops one participant"), y = NULL, tag = "E")
s1 <- (s1a + s1b) / (s1c + s1d) / s1e
save_fig(s1, "FigS1_model_diagnostics", h = 8)

# Protocol phases (run-in, meditation, walk, post-walk rest, post-walk meditation)
phase_path <- "output/qc/B_hrv_by_phase.csv"
if (file.exists(phase_path)) {
  ph <- read_csv(phase_path, show_col_types = FALSE) |>
    filter(n_seconds >= 30, !is.na(hrv_during_ms)) |>
    mutate(phase = factor(phase, c("run_in", "meditation", "walk", "post_rest", "post_meditation"),
                          c("Run-in", "Meditation", "Walk", "Post-walk rest", "Post-walk meditation")))
  f9 <- ggplot(ph, aes(phase, hrv_during_ms, group = visit_id)) +
    geom_line(colour = "#BAB9B4", linewidth = 0.3) +
    geom_point(colour = "#BAB9B4", size = 1.3) +
    stat_summary(aes(group = 1), fun = mean, geom = "line", colour = ACCENT, linewidth = 1) +
    stat_summary(aes(group = 1), fun.data = mean_cl_normal, geom = "pointrange",
                 colour = ACCENT, size = 0.35) +
    scale_y_log10() +
    labs(x = NULL, y = paste0(MET, " during phase (ms, log scale)"),
         caption = "Grey: one visit. Teal: mean \u00b1 95% CI.\nOn-board SDNN can include up to 300 beats from before the phase.")
  save_fig(f9, "Fig9_hrv_by_phase", h = 4.2)
}

message("Figures written to ", fig_dir)
