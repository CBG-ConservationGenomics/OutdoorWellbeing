# =============================================================================
# 04_joint_display.R  -  Integrate qualitative themes with HRV and survey data
#
# Workflow for the open-ended responses (done by people, not by this script):
#   1. Two coders independently read all responses and draft a codebook.
#   2. Agree the codebook, then both code every response (0/1 per theme).
#   3. Report agreement (Cohen's kappa per theme), resolve disagreements.
#   4. Save the consensus coding as data/open_responses_coded.csv with
#      columns: visit_id, participant, site, response, <one 0/1 column per theme>
#      (one row per VISIT: a theme is 1 if it appears in any of the four
#      open post-survey answers. The QC step writes all answers to
#      output/qc/D_open_responses_for_coding.csv to code from.)
# For the simulated example, themes are assigned by keyword so the script runs.
# =============================================================================
suppressPackageStartupMessages({library(dplyr); library(readr); library(tidyr); library(ggplot2)})
data_dir <- Sys.getenv("HRV_DATA_DIR", "data_example")
fig_dir <- "output/figures"; tab_dir <- "output/tables"
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)
SITE_LEVELS <- c("Winnemac Park", "Uptown Natural Area", "Dixon Prairie")

coded_file <- file.path(data_dir, "open_responses_coded.csv")
if (file.exists(coded_file)) {
  coded <- read_csv(coded_file, show_col_types = FALSE)
} else {
  message("No coded file found - using keyword demo coding (example data only)")
  kw <- c(calm = "calm|quiet|relax", heat = "hot|sunny", wildlife = "bird",
          noise = "traffic|noise", plants = "flower|grass|plant", safety = "safe", insects = "bug")
  coded <- read_csv("output/qc/D_open_responses_for_coding.csv", show_col_types = FALSE) |>
    group_by(visit_id, participant, site) |>
    summarise(response = paste(response, collapse = " | "), .groups = "drop")
  for (k in names(kw)) coded[[k]] <- as.integer(grepl(kw[[k]], coded$response, ignore.case = TRUE))
}
theme_cols <- setdiff(names(coded), c("visit_id", "participant", "site", "response"))

# Cohen's kappa helper for two coders' 0/1 vectors (use on the double-coded files)
cohen_kappa <- function(a, b) { po <- mean(a == b)
  pe <- mean(a) * mean(b) + (1 - mean(a)) * (1 - mean(b)); (po - pe) / (1 - pe) }

# Theme prevalence by site
prev <- coded |> pivot_longer(all_of(theme_cols), names_to = "theme", values_to = "present") |>
  group_by(site, theme) |> summarise(pct = 100 * mean(present), n = sum(present), .groups = "drop") |>
  mutate(site = factor(site, SITE_LEVELS))
write_csv(prev, file.path(tab_dir, "theme_prevalence_by_site.csv"))

f8 <- ggplot(prev, aes(factor(sub(" .*", "", site), c("Winnemac", "Uptown", "Dixon")),
                       reorder(theme, pct), fill = pct)) +
  geom_tile(colour = "white", linewidth = 1) +
  geom_text(aes(label = n, colour = pct >= 40), size = 3.3, show.legend = FALSE) +
  scale_colour_manual(values = c(`FALSE` = "#28251D", `TRUE` = "white")) +
  scale_fill_gradient(low = "#F2F7F7", high = "#01696F", name = "% of visits") +
  labs(x = NULL, y = NULL, caption = "Cell label = number of visits mentioning the theme") +
  theme_classic(base_size = 10) + theme(axis.line = element_blank(), legend.position = "right")
pdf_device <- function(filename, width, height, ...) {
  if (capabilities("aqua")) {
    grDevices::quartz(file = filename, type = "pdf", width = width, height = height)
  } else if (capabilities("cairo")) {
    grDevices::cairo_pdf(filename, width = width, height = height)
  } else {
    grDevices::pdf(file = filename, width = width, height = height)
  }
}
ggsave(file.path(fig_dir, "Fig8_theme_prevalence.png"), f8, width = 5, height = 3.5, dpi = 300, bg = "white")
ggsave(file.path(fig_dir, "Fig8_theme_prevalence.pdf"), f8, width = 5, height = 3.5, bg = "white",
       device = pdf_device)

# Visit-level joint display: within-person HRV deviation, survey change, themes
an <- read_csv("output/analysis_table.csv", show_col_types = FALSE) |>
  group_by(participant) |>
  mutate(hrv_vs_own_mean_pct = 100 * (exp(ln_hrv - mean(ln_hrv, na.rm = TRUE)) - 1)) |>
  ungroup() |>
  mutate(mood_change = mood_post - mood_pre)
joint <- an |>
  select(visit_id, participant, site, temperature_c, hrv_vs_own_mean_pct, mood_change, visit_again, exclude_hrv) |>
  left_join(coded |> select(visit_id, response, all_of(theme_cols)), by = "visit_id") |>
  mutate(agreement = case_when(
    is.na(hrv_vs_own_mean_pct) | is.na(mood_change) | mood_change == 0 ~ "incomplete / no change",
    sign(hrv_vs_own_mean_pct) == sign(mood_change)         ~ "convergent",
    TRUE                                                     ~ "divergent"))
write_csv(joint, file.path(tab_dir, "joint_display_visit_level.csv"))

site_joint <- an |> filter(!exclude_hrv) |>
  group_by(site) |>
  summarise(hrv_vs_own_mean_pct = mean(hrv_vs_own_mean_pct), mood_change = mean(mood_change, na.rm = TRUE),
            pct_visit_again_yes = 100 * mean(visit_again == "Yes", na.rm = TRUE),
            mean_temp = mean(temperature_c), .groups = "drop") |>
  left_join(prev |> group_by(site) |> slice_max(pct, n = 2, with_ties = FALSE) |>
              summarise(top_themes = paste0(theme, " (", round(pct), "%)", collapse = "; ")) |>
              mutate(site = as.character(site)), by = "site")
write_csv(site_joint, file.path(tab_dir, "joint_display_site_level.csv"))
message("Joint display tables written to ", tab_dir)
