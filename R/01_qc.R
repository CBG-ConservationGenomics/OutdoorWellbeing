# =============================================================================
# 01_qc.R  -  Data quality control
#   Part A: table structure and design checks
#   Part B: Zephyr BioHarness HRV QC (RR file or Summary-only) and per-visit HRV
#   Part C: environmental (temperature) checks
#   Part D: survey QC and scoring (PSS-8, mood items, travel, open answers, Table 1)
# Outputs go to output/qc/. Every exclusion is written to a log file so it can
# be reported in the thesis methods.
# =============================================================================
suppressPackageStartupMessages({
  library(dplyr); library(readr); library(tidyr); library(purrr); library(ggplot2)
})

# ---------------------------- settings ---------------------------------------
data_dir   <- Sys.getenv("HRV_DATA_DIR", "data_example")
zephyr_dir <- file.path(data_dir, "zephyr")
# Real exports in this study live in hrv_files/, named as the visit_id itself.
if (!dir.exists(zephyr_dir) && dir.exists(file.path(data_dir, "hrv_files")))
  zephyr_dir <- file.path(data_dir, "hrv_files")
qc_dir     <- "output/qc"; dir.create(qc_dir, recursive = TRUE, showWarnings = FALSE)

SETTLE_MIN       <- 2      # minutes discarded after exposure start (settling)
RR_MIN_MS        <- 300    # physiologically plausible RR range (ms)
RR_MAX_MS        <- 2000
REL_DEV_MAX      <- 0.20   # flag beat if > 20% from local median of 11 beats
HRCONF_MIN       <- 80     # Zephyr HR confidence (%) below this = poor signal
MAX_ARTIFACT_PCT <- 5      # visit exclusion: % beats flagged (RR) or % low-confidence seconds (Summary)
MIN_CLEAN_MIN    <- 5      # minimum minutes of clean (usable) data per visit
TZ               <- "UTC"  # keep the same tz for Zephyr and visit sheet
HRV_SOURCE       <- Sys.getenv("HRV_SOURCE", "auto")  # "auto", "rr" or "summary"
# Summary-only (on-board HRV column) settings
ZEPHYR_HRV_BEATS <- 300    # Zephyr HRV = SDNN of the previous 300 beats
HR_MIN_BPM       <- 30     # plausible heart rate range
HR_MAX_BPM       <- 220
HRV_MIN_MS       <- 5      # plausible range for the HRV (SDNN) column
HRV_MAX_MS       <- 300
MIN_CLEAN_WINDOW_SEC <- 60 # sensitivity value needs >= 60 s with a clean look-back
# Walk binning: the first 10 minutes are set aside (the 15-minute cut is a
# second visit-level summary). What remains is split into 5-minute chunks.
WALK_DROP_MIN     <- 10
WALK_DROP_ALT_MIN <- 15
WALK_BIN_MIN      <- 5

log_lines <- character()
logit <- function(...) { msg <- paste0(...); log_lines <<- c(log_lines, msg); message(msg) }

# Visit sheets may store a full datetime or a clock time plus visit_date
# (for example "11-Jul-25" and "14:18:40").
parse_flexible_date <- function(x) {
  x <- as.character(x)
  # An explicit format returns NA instead of stopping on "11-Jul-25".
  d <- suppressWarnings(as.Date(x, format = "%Y-%m-%d"))
  bad <- is.na(d) & !is.na(x) & nzchar(x)
  if (any(bad)) d[bad] <- suppressWarnings(as.Date(x[bad], format = "%d-%b-%y"))
  d
}
parse_exposure <- function(date, clock) {
  clock <- as.character(clock)
  # A format string returns NA for non-matches. The default parser errors
  # when any element is a clock time with no date.
  parsed <- suppressWarnings(as.POSIXct(clock, format = "%Y-%m-%d %H:%M:%OS", tz = TZ))
  need <- is.na(parsed) & !is.na(clock) & nzchar(clock)
  if (any(need)) {
    d <- parse_flexible_date(date)
    parsed[need] <- suppressWarnings(
      as.POSIXct(paste(d[need], clock[need]), format = "%Y-%m-%d %H:%M:%OS", tz = TZ))
  }
  parsed
}
# HRV_Full_Dataset.csv gives the protocol clocks (run-in, meditation, walk,
# post-walk rest, post-walk meditation). They are 12-hour times of day.
PHASE_CLOCKS <- c(
  "Run-In Start", "Run-In End", "Meditation Start", "Meditation End",
  "Walk Start", "Walk End", "Post-Walk_Rest Start", "Post-Walk_Rest End",
  "Post-Walk_Meditation Start", "Post-Walk_Meditation End")
PHASE_LABELS <- c("run_in", "meditation", "walk", "post_rest", "post_meditation")
norm_id <- function(x) {
  x <- tolower(as.character(x))
  x <- sub("\\.csv$", "", x)
  x <- gsub("\\bsummary\\b", "", x)
  gsub("[^a-z0-9]+", "", x)
}
hms_seconds <- function(x) {
  x <- trimws(as.character(x))
  out <- rep(NA_real_, length(x))
  ok <- !is.na(x) & nzchar(x)
  if (!any(ok)) return(out)
  out[ok] <- vapply(strsplit(x[ok], ":", fixed = TRUE), function(z) {
    z <- as.numeric(z)
    if (length(z) < 3 || anyNA(z)) NA_real_ else z[1] * 3600 + z[2] * 60 + z[3]
  }, numeric(1))
  out
}
# Put one 12-hour clock on the recording's date, choosing AM/PM by proximity
# to the middle of the file.
place_one_clock <- function(sec, t0, t1) {
  if (is.na(sec)) return(as.POSIXct(NA_real_, origin = "1970-01-01", tz = TZ))
  h <- sec %/% 3600
  rem <- sec %% 3600
  hours <- if (h >= 13) h else if (h == 12) c(0, 12) else c(h, h + 12)
  day <- as.Date(t0, tz = TZ)
  mid <- t0 + as.numeric(difftime(t1, t0, units = "secs")) / 2
  best <- as.POSIXct(NA_real_, origin = "1970-01-01", tz = TZ)
  best_d <- Inf
  for (hh in hours) {
    stamp <- sprintf("%s %02d:%02d:%02d", as.character(day), hh, rem %/% 60, rem %% 60)
    cand <- as.POSIXct(stamp, format = "%Y-%m-%d %H:%M:%S", tz = TZ)
    d <- abs(as.numeric(cand) - as.numeric(mid))
    if (!is.na(d) && d < best_d) { best <- cand; best_d <- d }
  }
  best
}
phase_row_for <- function(visit_id) {
  if (is.null(phases_raw)) return(NULL)
  hit <- which(norm_id(phases_raw$HRV_file) == norm_id(visit_id))
  if (length(hit) != 1) return(NULL)
  phases_raw[hit, , drop = FALSE]
}
phase_intervals <- function(visit_id, t0, t1) {
  row <- phase_row_for(visit_id)
  if (is.null(row)) return(NULL)
  clocks <- as.character(unlist(row[1, PHASE_CLOCKS], use.names = FALSE))
  placed <- as.POSIXct(vapply(hms_seconds(clocks), function(s) {
    as.numeric(place_one_clock(s, t0, t1))
  }, numeric(1)), origin = "1970-01-01", tz = TZ)
  iv <- tibble(phase = PHASE_LABELS,
               start = placed[c(1, 3, 5, 7, 9)],
               end   = placed[c(2, 4, 6, 8, 10)])
  # A 12-hour sheet can roll past noon (12:39 then 1:40). Move an end forward
  # 12 hours only when that makes a short protocol block, not a 12-hour gap.
  flip <- which(!is.na(iv$start) & !is.na(iv$end) & iv$end <= iv$start)
  if (length(flip)) {
    bumped <- iv$end[flip] + 12 * 3600
    dur <- as.numeric(difftime(bumped, iv$start[flip], units = "secs"))
    keep <- !is.na(dur) & dur > 0 & dur < 3 * 3600
    iv$end[flip[keep]] <- bumped[keep]
  }
  iv$ok <- !is.na(iv$start) & !is.na(iv$end) & iv$end > iv$start
  iv
}

# <visit_id>_Summary.csv, or the visit_id used as the file name. "Summary" in
# the export name is optional so a visit_id that omitted that word still matches.
zephyr_file <- function(visit_id, kind = c("Summary", "RR")) {
  kind <- match.arg(kind)
  direct <- file.path(zephyr_dir, paste0(visit_id, "_", kind, ".csv"))
  if (file.exists(direct)) return(direct)
  if (kind == "Summary") {
    as_named <- file.path(zephyr_dir, visit_id)
    if (file.exists(as_named)) return(as_named)
  }
  if (!dir.exists(zephyr_dir)) return(NA_character_)
  norm <- function(x) {
    x <- tolower(x)
    x <- sub("\\.csv$", "", x)
    x <- gsub("\\bsummary\\b", "", x)
    gsub("[^a-z0-9]+", "", x)
  }
  files <- list.files(zephyr_dir, pattern = "\\.[Cc][Ss][Vv]$", full.names = TRUE)
  if (kind == "Summary") files <- files[!grepl("_RR\\.csv$", basename(files), ignore.case = TRUE)]
  else files <- files[grepl("_RR\\.csv$", basename(files), ignore.case = TRUE)]
  m <- files[vapply(files, function(f) norm(basename(f)) == norm(visit_id), logical(1))]
  if (!length(m)) return(NA_character_)
  if (length(m) > 1) logit("  multiple ", kind, " files for ", visit_id, "; using ", basename(m[1]))
  else if (basename(m) != visit_id)
    logit("  ", kind, " file name differs from visit_id; using ", basename(m), " for ", visit_id)
  m[1]
}

# ---------------------------- read tables ------------------------------------
sites   <- read_csv(file.path(data_dir, "sites.csv"), show_col_types = FALSE)
visits  <- read_csv(file.path(data_dir, "visits.csv"), show_col_types = FALSE,
                    col_types = cols(exposure_start = col_character(),
                                     exposure_end = col_character()))
screen  <- read_csv(file.path(data_dir, "screening.csv"), show_col_types = FALSE)
pre     <- read_csv(file.path(data_dir, "pre_survey.csv"), show_col_types = FALSE)
post    <- read_csv(file.path(data_dir, "post_survey.csv"), show_col_types = FALSE)
visits <- visits |>
  mutate(exposure_start = parse_exposure(visit_date, exposure_start),
         exposure_end   = parse_exposure(visit_date, exposure_end))
n_bad_t <- sum(is.na(visits$exposure_start) | is.na(visits$exposure_end))
if (n_bad_t) logit("Could not parse exposure start/end for ", n_bad_t, " visits")
# Dvorak Park is outside the three-site design and has no vegetation row.
drop_sites <- "Dvorak Park"
n_drop <- sum(visits$site %in% drop_sites)
if (n_drop) {
  drop_ids <- visits$visit_id[visits$site %in% drop_sites]
  logit("Excluding ", n_drop, " ", paste(drop_sites, collapse = ", "),
        " visits from the analysis: ", paste(drop_ids, collapse = ", "))
  visits <- visits |> filter(!site %in% drop_sites)
  pre <- pre |> filter(!visit_id %in% drop_ids)
  post <- post |> filter(!visit_id %in% drop_ids)
}
phase_file <- file.path(data_dir, "HRV_Full_Dataset.csv")
phases_raw <- if (file.exists(phase_file)) read_csv(phase_file, show_col_types = FALSE) else NULL
if (!is.null(phases_raw) && !all(PHASE_CLOCKS %in% names(phases_raw))) {
  logit("HRV_Full_Dataset.csv is missing phase clock columns; not using it")
  phases_raw <- NULL
}
if (!is.null(phases_raw)) {
  phases_raw <- phases_raw |>
    mutate(across(all_of(PHASE_CLOCKS), \(x) sub(".* ", "", as.character(x))))
}
phase_acc <- list()
bin_acc <- list()
window_used <- list()

# =============================================================================
# PART A. Structure and design checks
# =============================================================================
logit("== PART A: structure ==")
dups <- visits |> count(participant, site) |> filter(n > 1)
if (nrow(dups)) logit("DUPLICATE participant-site rows: ", nrow(dups)) else logit("No duplicate participant-site visits")
miss_site <- setdiff(unique(visits$site), sites$site)
if (length(miss_site)) logit("Sites in visits but not in sites.csv: ", paste(miss_site, collapse = ", "))
for (nm in c("pre", "post")) {
  tb <- get(nm); miss <- setdiff(visits$visit_id, tb$visit_id); extra <- setdiff(tb$visit_id, visits$visit_id)
  if (length(miss))  logit("Visits without a ", nm, "-survey: ", paste(miss, collapse = ", "))
  if (length(extra)) logit(nm, "-survey rows with no matching visit: ", paste(extra, collapse = ", "))
  if (any(duplicated(tb$visit_id))) logit("DUPLICATE ", nm, "-survey rows: ",
                                          paste(unique(tb$visit_id[duplicated(tb$visit_id)]), collapse = ", "))
}
miss_scr <- setdiff(unique(visits$participant), screen$participant)
if (length(miss_scr)) logit("Participants without a screening questionnaire: ", paste(miss_scr, collapse = ", "))

visits_per_p <- visits |> count(participant, name = "n_visits")
logit("Visits: ", nrow(visits), " | participants: ", n_distinct(visits$participant),
      " | participants with all 3 sites: ", sum(visits_per_p$n_visits == 3))

# Design balance: how often was each site visited 1st, 2nd, 3rd?
design_tab <- visits |> count(site, visit_number) |>
  pivot_wider(names_from = visit_number, values_from = n, values_fill = 0,
              names_prefix = "visit_")
write_csv(design_tab, file.path(qc_dir, "A_design_site_by_order.csv"))
chi <- suppressWarnings(chisq.test(table(visits$site, visits$visit_number)))
logit("Site x visit order association (Cramer's V): ",
      round(sqrt(chi$statistic / (nrow(visits) * 2)), 2),
      "  [near 0 = balanced; near 1 = order confounded with site]")

# =============================================================================
# PART B. Zephyr HRV QC
#   Two input modes (set HRV_SOURCE, or leave "auto"):
#   * "rr"      : beat-to-beat RR file (<visit_id>_RR.csv) -> RMSSD (preferred)
#   * "summary" : only the 1 Hz Summary file (<visit_id>_Summary.csv). Its HRV
#                 column is Zephyr's on-board SDNN over the previous 300 beats,
#                 updated every second (65535 = not yet valid). Outcome = SDNN.
#   "auto" uses "rr" only if EVERY visit has an RR file, so that one metric is
#   used for the whole study.
# =============================================================================
logit("== PART B: HRV signal QC ==")
logit("Zephyr directory: ", zephyr_dir)

parse_zephyr_time <- function(x) {
  t <- as.POSIXct(x, format = "%d/%m/%Y %H:%M:%OS", tz = TZ)
  if (all(is.na(t))) t <- as.POSIXct(x, tz = TZ)   # fallback ISO format
  t
}

rr_files_exist <- !is.na(vapply(visits$visit_id, function(id) zephyr_file(id, "RR"), character(1)))
HRV_MODE <- if (HRV_SOURCE == "auto") { if (all(rr_files_exist)) "rr" else "summary" } else HRV_SOURCE
logit("HRV input mode: ", HRV_MODE,
      if (HRV_MODE == "summary") " (Zephyr on-board 300-beat SDNN from Summary file)" else " (RR intervals)")

read_summary <- function(file) {
  read_csv(file, show_col_types = FALSE) |>
    mutate(time = parse_zephyr_time(Time)) |> arrange(time)
}

# ---------------------------- RR mode ----------------------------------------
read_rr <- function(file) {
  d <- read_csv(file, show_col_types = FALSE)
  names(d) <- tolower(names(d))
  rrcol <- intersect(c("rtor", "rr", "r-r", "rr_ms"), names(d))[1]
  d <- tibble(time = parse_zephyr_time(d$time), rr = abs(as.numeric(d[[rrcol]])))
  # Units: Zephyr exports are ms, but some exports are in seconds
  if (median(d$rr, na.rm = TRUE) < 10) d$rr <- d$rr * 1000
  # The 'General' log samples RR at 18 Hz, repeating each value until the next
  # beat. Collapse runs of identical values so each row is one heartbeat.
  if (mean(diff(d$rr) == 0, na.rm = TRUE) > 0.5) {
    d <- d[c(TRUE, diff(d$rr) != 0), ]
    logit("  ", basename(file), ": 18 Hz stream detected, collapsed to beats")
  }
  d
}

flag_beats <- function(rr) {
  local_med <- stats::runmed(rr, k = 11, endrule = "median")
  out_range <- rr < RR_MIN_MS | rr > RR_MAX_MS
  rel_dev   <- abs(rr - local_med) / local_med > REL_DEV_MAX
  out_range | rel_dev
}

# RMSSD using only successive differences where BOTH beats are clean.
rmssd_clean <- function(rr, bad) {
  d <- diff(rr); ok <- !bad[-1] & !bad[-length(bad)]
  sqrt(mean(d[ok]^2))
}

summary_covariates <- function(sm) {
  # Zephyr writes 6553.5 / 65535 when breathing rate is not valid.
  br_ok <- sm$BR[!is.na(sm$BR) & sm$BR > 0 & sm$BR < 60]
  tibble(
    mean_activity = mean(sm$Activity, na.rm = TRUE),
    mean_br       = if (length(br_ok)) mean(br_ok) else NA_real_,
    pct_upright   = 100 * mean(abs(sm$Posture) < 30, na.rm = TRUE))
}

qc_one_visit_rr <- function(v) {
  rr_file <- zephyr_file(v$visit_id, "RR")
  sm_file <- zephyr_file(v$visit_id, "Summary")
  if (is.na(rr_file)) { logit("  MISSING RR file for ", v$visit_id); return(NULL) }
  rr <- read_rr(rr_file)
  w0 <- as.POSIXct(v$exposure_start, tz = TZ) + SETTLE_MIN * 60
  w1 <- as.POSIXct(v$exposure_end, tz = TZ)
  rr <- rr |> filter(time >= w0, time <= w1)
  if (nrow(rr) < 50) { logit("  <50 beats in exposure window: ", v$visit_id); return(NULL) }
  rr$bad <- flag_beats(rr$rr)
  sm <- NULL
  if (!is.na(sm_file) && file.exists(sm_file)) {
    sm <- read_summary(sm_file) |> filter(time >= w0, time <= w1)
    low_conf_sec <- sm$time[sm$HRConfidence < HRCONF_MIN]
    rr$bad <- rr$bad | floor(as.numeric(rr$time)) %in% floor(as.numeric(low_conf_sec))
  }
  rmssd <- rmssd_clean(rr$rr, rr$bad); sdnn <- sd(rr$rr[!rr$bad])
  bind_cols(tibble(
    visit_id      = v$visit_id,
    n_units       = nrow(rr),
    pct_artifact  = 100 * mean(rr$bad),
    clean_minutes = sum(rr$rr[!rr$bad]) / 60000,
    mean_hr       = 60000 / mean(rr$rr[!rr$bad]),
    rmssd = rmssd, sdnn = sdnn,
    hrv_ms = rmssd, hrv_alt_ms = sdnn,
    zephyr_hrv_mean = if (!is.null(sm)) mean(sm$HRV[sm$HRV > 0 & sm$HRV < 65535], na.rm = TRUE) else NA),
    if (!is.null(sm)) summary_covariates(sm) else tibble(mean_activity = NA, mean_br = NA, pct_upright = NA))
}

# ---------------------------- Summary-only mode -------------------------------
# Per second, the HRV value is the SDNN of the previous ~300 beats. Therefore:
#  (1) values are only "pure exposure" once 300 beats have passed since the
#      start of the analysis window (exposure start + settling);
#  (2) a poor-signal second (missed/extra beat) inflates every HRV value for
#      the next 300 beats and cannot be removed afterwards. The PRIMARY value
#      is therefore the MEDIAN over all valid post-warm-up seconds, which is
#      robust while fewer than half of the 300-beat windows contain an
#      artifact. A sensitivity value uses only seconds whose whole 300-beat
#      look-back had good signal ("clean-window SDNN");
#  (3) consecutive values overlap almost completely, so they are summarised to
#      ONE value per visit, never analysed second-by-second.
flag_summary <- function(sm) {
  hr_ok   <- !is.na(sm$HR) & sm$HR >= HR_MIN_BPM & sm$HR <= HR_MAX_BPM
  hr_fill <- ifelse(hr_ok, sm$HR, median(sm$HR[hr_ok]))
  beats   <- cumsum(hr_fill / 60)                           # beats since window start
  lowconf <- is.na(sm$HRConfidence) | sm$HRConfidence < HRCONF_MIN | !hr_ok
  lookback_s <- max(1, round(ZEPHYR_HRV_BEATS * 60 / median(hr_fill)))
  cs <- cumsum(lowconf)
  contaminated <- (cs - dplyr::lag(cs, lookback_s, default = 0)) > 0
  invalid <- is.na(sm$HRV) | sm$HRV <= 0 | sm$HRV == 65535 |
             sm$HRV < HRV_MIN_MS | sm$HRV > HRV_MAX_MS
  sm |> mutate(warmup = beats < ZEPHYR_HRV_BEATS, lowconf = lowconf,
               contaminated = contaminated, invalid = invalid,
               usable = !warmup & !invalid,
               clean  = usable & !contaminated)
}

# On-board SDNN during a protocol phase. Short phases (about 2-5 min) are
# reported as the median of valid seconds. That value still looks back up to
# 300 beats, so it can include the previous phase. hrv_pure_ms drops those
# warm-up seconds and is only filled when enough of them remain.
summarise_phase <- function(sl) {
  if (is.null(sl) || nrow(sl) == 0)
    return(tibble(n_seconds = 0L, pct_lowconf = NA_real_, mean_hr = NA_real_,
                  mean_activity = NA_real_, hrv_during_ms = NA_real_,
                  hrv_pure_ms = NA_real_, pure_seconds = 0L))
  lowconf <- is.na(sl$HRConfidence) | sl$HRConfidence < HRCONF_MIN |
    is.na(sl$HR) | sl$HR < HR_MIN_BPM | sl$HR > HR_MAX_BPM
  valid <- !is.na(sl$HRV) & sl$HRV > 0 & sl$HRV != 65535 &
    sl$HRV >= HRV_MIN_MS & sl$HRV <= HRV_MAX_MS
  pure <- NA_real_
  pure_n <- 0L
  if (nrow(sl) >= 60 && any(!lowconf & !is.na(sl$HR))) {
    fl <- flag_summary(sl)
    pure_n <- sum(fl$usable)
    if (pure_n >= 30) pure <- median(fl$HRV[fl$usable])
  }
  tibble(
    n_seconds = nrow(sl),
    pct_lowconf = 100 * mean(lowconf),
    mean_hr = if (any(valid)) mean(sl$HR[valid], na.rm = TRUE) else NA_real_,
    mean_activity = mean(sl$Activity, na.rm = TRUE),
    hrv_during_ms = if (any(valid)) median(sl$HRV[valid]) else NA_real_,
    hrv_pure_ms = pure,
    pure_seconds = pure_n)
}

qc_one_visit_summary <- function(v) {
  sm_file <- zephyr_file(v$visit_id, "Summary")
  if (is.na(sm_file)) { logit("  MISSING Summary file for ", v$visit_id); return(NULL) }
  sm_all <- read_summary(sm_file)
  t_ok <- sm_all$time[!is.na(sm_all$time)]
  if (!length(t_ok)) { logit("  no parseable Summary times: ", v$visit_id); return(NULL) }
  iv <- phase_intervals(v$visit_id, min(t_ok), max(t_ok))
  # One sheet has a post-walk rest end earlier than its start (MQ Lincoln,
  # 1:17:45). The next column, post-walk meditation start, is the boundary
  # the other visits use, and it falls about 2 minutes later.
  if (!is.null(iv)) {
    rest <- iv$phase == "post_rest"
    med <- iv$phase == "post_meditation"
    if (any(rest) && !isTRUE(iv$ok[rest]) && any(med) && isTRUE(iv$ok[med])) {
      gap <- as.numeric(difftime(iv$start[med], iv$start[rest], units = "secs"))
      if (!is.na(gap) && gap > 0 && gap < 15 * 60) {
        iv$end[rest] <- iv$start[med]
        iv$ok[rest] <- TRUE
        logit("  post_rest end is before its start for ", v$visit_id,
              "; using post-walk meditation start (", round(gap / 60, 1), " min later)")
      }
    }
  }
  walk <- if (!is.null(iv)) iv[iv$phase == "walk", ] else NULL
  if (!is.null(walk) && isTRUE(walk$ok[[1]])) {
    w0 <- walk$start[[1]]
    w1 <- walk$end[[1]]
    src <- "HRV_Full_Dataset walk"
    exp0 <- as.POSIXct(v$exposure_start, tz = TZ)
    exp1 <- as.POSIXct(v$exposure_end, tz = TZ)
    if (!is.na(exp0) && !is.na(exp1) &&
        (abs(as.numeric(w0 - exp0)) > 60 || abs(as.numeric(w1 - exp1)) > 60))
      logit("  walk window differs from visits.csv by >1 min: ", v$visit_id)
  } else {
    w0 <- as.POSIXct(v$exposure_start, tz = TZ) + SETTLE_MIN * 60
    w1 <- as.POSIXct(v$exposure_end, tz = TZ)
    src <- "visits.csv exposure"
  }
  window_used[[length(window_used) + 1]] <<- tibble(
    visit_id = v$visit_id, w0 = w0, w1 = w1, src = src)
  if (!is.null(iv)) {
    for (k in seq_len(nrow(iv))) {
      if (!isTRUE(iv$ok[k])) {
        logit("  phase interval ", iv$phase[k], " is not usable for ", v$visit_id)
        sl <- sm_all[0, ]
      } else {
        sl <- sm_all |> filter(time >= iv$start[k], time <= iv$end[k])
      }
      phase_acc[[length(phase_acc) + 1]] <<- bind_cols(
        tibble(visit_id = v$visit_id, participant = v$participant, site = v$site,
               phase = iv$phase[k], start = iv$start[k], end = iv$end[k]),
        summarise_phase(sl))
    }
  }
  sm <- sm_all |> filter(time >= w0, time <= w1)
  if (nrow(sm) < 60) {
    logit("  <60 s of Summary data in ", src, ": ", v$visit_id)
    return(NULL)
  }
  gaps <- sum(diff(as.numeric(sm$time)) > 1.5)
  if (gaps > 0) logit("  ", v$visit_id, ": ", gaps, " gap(s) in the 1 Hz Summary record")
  sm <- flag_summary(sm)
  u <- sm$usable; cl <- sm$clean
  elapsed_min <- as.numeric(difftime(sm$time, w0, units = "mins"))
  late_median <- function(cut) {
    keep <- u & elapsed_min >= cut
    if (sum(keep) < MIN_CLEAN_WINDOW_SEC) return(NA_real_)
    median(sm$HRV[keep])
  }
  bin_rows <- sm |>
    mutate(elapsed_min = elapsed_min,
           bin = floor((elapsed_min - WALK_DROP_MIN) / WALK_BIN_MIN) + 1) |>
    filter(usable, elapsed_min >= WALK_DROP_MIN, bin >= 1) |>
    group_by(bin) |>
    summarise(n_seconds = n(), hrv_ms = median(HRV), .groups = "drop") |>
    filter(n_seconds >= MIN_CLEAN_WINDOW_SEC) |>
    mutate(visit_id = v$visit_id,
           bin_start_min = WALK_DROP_MIN + (bin - 1) * WALK_BIN_MIN,
           bin_end_min = bin_start_min + WALK_BIN_MIN,
           bin_label = sprintf("%02d-%02d min", bin_start_min, bin_end_min))
  if (nrow(bin_rows)) bin_acc[[length(bin_acc) + 1]] <<- bin_rows
  bind_cols(tibble(
    visit_id      = v$visit_id,
    window_source = src,
    n_units       = nrow(sm),                                   # seconds
    pct_artifact  = 100 * mean(sm$lowconf),                     # % low-confidence seconds
    pct_contaminated = if (any(u)) 100 * mean(sm$contaminated[u]) else NA,  # % values with an artifact in look-back
    clean_minutes = sum(u) / 60,                                # valid post-warm-up minutes
    clean_window_minutes = sum(cl) / 60,
    mean_hr       = mean(sm$HR[u], na.rm = TRUE),
    rmssd = NA_real_, sdnn = NA_real_,
    hrv_ms        = if (any(u)) median(sm$HRV[u]) else NA,       # primary
    hrv_alt_ms    = if (sum(cl) >= MIN_CLEAN_WINDOW_SEC) median(sm$HRV[cl]) else NA,  # sensitivity
    hrv_late10_ms = late_median(WALK_DROP_MIN),              # median after minute 10
    hrv_late15_ms = late_median(WALK_DROP_ALT_MIN),          # median after minute 15
    hrv_bins_ms   = if (nrow(bin_rows)) mean(bin_rows$hrv_ms) else NA_real_,  # mean of 5-min medians
    n_bins        = nrow(bin_rows),
    zephyr_hrv_mean = if (any(u)) mean(sm$HRV[u]) else NA),
    summary_covariates(sm))
}

qc_one_visit <- if (HRV_MODE == "rr") qc_one_visit_rr else qc_one_visit_summary

hrv <- map_dfr(seq_len(nrow(visits)), \(i) qc_one_visit(visits[i, ])) |>
  mutate(exclude_hrv = pct_artifact > MAX_ARTIFACT_PCT | clean_minutes < MIN_CLEAN_MIN | is.na(hrv_ms),
         ln_hrv = log(hrv_ms), ln_hrv_alt = log(hrv_alt_ms))
if ("hrv_bins_ms" %in% names(hrv))
  hrv <- hrv |> mutate(ln_hrv_late10 = log(hrv_late10_ms),
                       ln_hrv_late15 = log(hrv_late15_ms),
                       ln_hrv_bins = log(hrv_bins_ms))

unit_word <- if (HRV_MODE == "rr") "% beats flagged, " else "% low-confidence seconds, "
for (id in hrv$visit_id[hrv$exclude_hrv])
  logit("  EXCLUDE (primary analysis) ", id, ": ",
        round(hrv$pct_artifact[hrv$visit_id == id], 1), unit_word,
        round(hrv$clean_minutes[hrv$visit_id == id], 1), " usable min")
logit("HRV visits retained: ", sum(!hrv$exclude_hrv), " of ", nrow(hrv))
if (HRV_MODE == "summary") {
  hi <- hrv$visit_id[!is.na(hrv$pct_contaminated) & hrv$pct_contaminated > 50]
  logit("Visits where >50% of 300-beat windows contain a low-confidence second: ",
        length(hi), " of ", nrow(hrv),
        "  [median may be inflated; compare with clean-window sensitivity]")
  logit("Correlation primary vs clean-window SDNN: ",
        round(cor(hrv$ln_hrv, hrv$ln_hrv_alt, use = "complete.obs"), 2),
        " (n = ", sum(!is.na(hrv$ln_hrv_alt)), " visits with >= 1 min clean windows)")
}
write_csv(hrv, file.path(qc_dir, "B_hrv_per_visit.csv"))
walk_bins <- bind_rows(bin_acc)
if (nrow(walk_bins)) {
  write_csv(walk_bins, file.path(qc_dir, "B_hrv_walk_bins.csv"))
  bins_per <- walk_bins |> count(visit_id)
  logit("Walk bins: first ", WALK_DROP_MIN, " min set aside, then ", WALK_BIN_MIN,
        "-min medians. Visits with at least one bin: ", nrow(bins_per),
        "; bins per visit ", paste(range(bins_per$n), collapse = "-"))
  if ("hrv_late15_ms" %in% names(hrv))
    logit("Visits with a post-15-min median: ", sum(!is.na(hrv$hrv_late15_ms)),
          " of ", nrow(hrv))
}
phase_hrv <- bind_rows(phase_acc)
if (nrow(phase_hrv)) {
  write_csv(phase_hrv, file.path(qc_dir, "B_hrv_by_phase.csv"))
  n_walk <- sum(phase_hrv$phase == "walk" & phase_hrv$n_seconds >= 60)
  logit("Phase windows from HRV_Full_Dataset.csv: ",
        n_distinct(phase_hrv$visit_id), " visits, ",
        n_walk, " with at least 60 s of the walk in the Summary file")
  logit("Primary HRV uses the walk (Walk Start to Walk End). The 300-beat warm-up is still dropped so that SDNN does not include pre-walk beats. Protocol phases are in B_hrv_by_phase.csv; hrv_during_ms can look back up to 300 beats.")
} else if (!is.null(phases_raw)) {
  logit("HRV_Full_Dataset.csv was read but no visit matched a phase row")
}

# Labels used by the model and figure scripts
meta <- if (HRV_MODE == "rr") {
  tibble(mode = "rr", metric = "RMSSD", alt_metric = "SDNN",
         alt_label = "Outcome: ln(SDNN)", artifact_label = "Beats flagged (%)",
         series_label = "RR interval (ms)",
         series_subtitle = "Shaded: analysed window; red: flagged beats")
} else {
  tibble(mode = "summary", metric = "SDNN", alt_metric = "SDNN (clean 300-beat windows)",
         alt_label = "Clean-window SDNN only", artifact_label = "Low-confidence seconds (%)",
         series_label = "Zephyr HRV (300-beat SDNN, ms)",
         series_subtitle = "Shaded: analysed values; red: low-confidence seconds")
}
meta$max_artifact_pct <- MAX_ARTIFACT_PCT
write_csv(meta, file.path(qc_dir, "hrv_metric.csv"))

# One trace per visit for Figure 3. Minute 0 is the start of the analysed
# walk when HRV_Full_Dataset.csv supplied that window.
wu <- bind_rows(window_used)
series_one <- function(id) {
  ex <- visits |> filter(visit_id == id)
  wrow <- wu |> filter(visit_id == id)
  if (!nrow(ex) || !nrow(wrow)) return(NULL)
  from_walk <- wrow$src[1] == "HRV_Full_Dataset walk"
  if (from_walk) {
    t_start <- wrow$w0[1]
    w0_ex <- wrow$w0[1]
    w1_ex <- wrow$w1[1]
  } else {
    t_start <- as.POSIXct(ex$exposure_start[1], tz = TZ)
    w0_ex <- t_start + SETTLE_MIN * 60
    w1_ex <- as.POSIXct(ex$exposure_end[1], tz = TZ)
  }
  win_end <- as.numeric(difftime(w1_ex, t_start, units = "mins"))
  if (HRV_MODE == "rr") {
    rr_file <- zephyr_file(id, "RR")
    if (is.na(rr_file)) return(NULL)
    out <- read_rr(rr_file) |>
      transmute(minute = as.numeric(difftime(time, t_start, units = "mins")),
                value = rr, bad = flag_beats(rr),
                win_start_min = as.numeric(difftime(w0_ex, t_start, units = "mins")),
                win_end_min = win_end)
  } else {
    sm_file <- zephyr_file(id, "Summary")
    if (is.na(sm_file)) return(NULL)
    sm_ex <- read_summary(sm_file) |>
      filter(time >= t_start - 5 * 60, time <= w1_ex + 5 * 60)
    if (!nrow(sm_ex)) return(NULL)
    inwin <- sm_ex$time >= w0_ex & sm_ex$time <= w1_ex
    fl <- flag_summary(sm_ex[inwin, ])
    first_ok <- if (any(!fl$warmup)) min(fl$time[!fl$warmup]) else w0_ex
    sm_ex$bad <- FALSE
    sm_ex$bad[inwin] <- fl$lowconf
    out <- sm_ex |>
      filter(HRV > 0, HRV < 65535) |>
      transmute(minute = as.numeric(difftime(time, t_start, units = "mins")),
                value = HRV, bad,
                win_start_min = as.numeric(difftime(first_ok, t_start, units = "mins")),
                win_end_min = win_end)
  }
  if (!nrow(out)) return(NULL)
  out |> mutate(visit_id = id, time_origin = if (from_walk) "walk start" else "exposure start",
                .before = 1)
}
all_series <- bind_rows(lapply(hrv$visit_id, series_one)) |>
  left_join(visits |> select(visit_id, participant, site, visit_number), by = "visit_id") |>
  left_join(hrv |> select(visit_id, exclude_hrv), by = "visit_id") |>
  arrange(participant, visit_number, minute)
if (HRV_MODE == "rr") {
  logit("Correlation RR-derived SDNN vs Zephyr HRV column: ",
        round(cor(hrv$sdnn, hrv$zephyr_hrv_mean, use = "complete.obs"), 2))
} else if (nrow(all_series)) {
  warm <- all_series |> distinct(visit_id, win_start_min)
  logit("Summary mode: usable values begin a median of ",
        round(median(warm$win_start_min), 1),
        " min after the analysis window opens (300-beat warm-up); ",
        n_distinct(all_series$visit_id), " visit traces saved")
}
write_csv(all_series, file.path(qc_dir, "B_hrv_series_by_visit.csv"))
ex_series <- all_series |> filter(visit_id == hrv$visit_id[1]) |>
  select(minute, value, bad, win_start_min, win_end_min)
write_csv(ex_series, file.path(qc_dir, "B_example_series.csv"))

# =============================================================================
# PART C. Environmental checks
# =============================================================================
logit("== PART C: temperature ==")
visits <- visits |>
  mutate(hour = as.numeric(format(as.POSIXct(exposure_start, tz = TZ), "%H")) +
                as.numeric(format(as.POSIXct(exposure_start, tz = TZ), "%M")) / 60)
rng <- range(visits$temperature_c, na.rm = TRUE)
logit("Temperature range: ", rng[1], " to ", rng[2], " C (check units / sensor errors)")
temp_by_site <- visits |> group_by(site) |>
  summarise(n = n(), mean_temp = mean(temperature_c), sd_temp = sd(temperature_c),
            min = min(temperature_c), max = max(temperature_c),
            mean_hour = mean(hour), .groups = "drop")
write_csv(temp_by_site, file.path(qc_dir, "C_temperature_by_site.csv"))
# How much of temperature variance is BETWEEN sites? If close to 1, temperature
# and site cannot be separated.
r2_temp_site <- summary(lm(temperature_c ~ site, data = visits))$r.squared
logit("Share of temperature variance explained by site (R2): ", round(r2_temp_site, 2))
logit("Correlation temperature vs time of day: ",
      round(cor(visits$temperature_c, visits$hour), 2))

# =============================================================================
# PART D. Survey QC and scoring
#   Pre-survey : park name; 8 Perceived Stress Scale items (PSS-10 items 1-8,
#                "in the past week"); mood on a normal day (1-10); mood right
#                now (1-10); confidence in biological knowledge (1-10).
#   Post-survey: mood right now (1-10); travel mode; El line; 4 open questions.
#   Screening  : demographics (one row per participant) -> Table 1 only.
# =============================================================================
logit("== PART D: surveys ==")
if (!"mood_normal" %in% names(pre) && "moon_normal" %in% names(pre)) {
  pre <- rename(pre, mood_normal = moon_normal)
  logit("Renamed pre-survey column moon_normal to mood_normal")
}
PSS_ITEMS    <- paste0("pss_", 1:8)
PSS_REVERSE  <- paste0("pss_", c(4, 5, 7, 8))   # positively worded items
PSS_LEVELS   <- c("Never" = 0, "Almost never" = 1, "Sometimes" = 2, "Fairly often" = 3, "Very often" = 4)
MOOD_ITEMS   <- c("mood_normal", "mood_pre", "bio_confidence")
as_1to10 <- function(x) {
  x <- trimws(as.character(x))
  x[tolower(x) %in% c("n/a", "na", "nan", "")] <- NA_character_
  suppressWarnings(as.numeric(x))
}
OPEN_ITEMS   <- c("q_area", "q_senses", "q_visit_again", "q_additional")

# Consistency between survey and visit sheet: date and park name
chk <- visits |> select(visit_id, site, visit_date) |>
  left_join(pre |> select(visit_id, date, park_reported), by = "visit_id") |>
  mutate(date_mismatch = !is.na(date) & parse_flexible_date(date) != parse_flexible_date(visit_date),
         park_mismatch = !is.na(park_reported) &
           !mapply(\(r, s) grepl(tolower(strsplit(r, " ")[[1]][1]), tolower(s), fixed = TRUE),
                   park_reported, site))
logit("Pre-survey date differs from visit date: ", sum(chk$date_mismatch, na.rm = TRUE), " visits")
logit("Park name written on pre-survey does not match visit sheet: ", sum(chk$park_mismatch, na.rm = TRUE),
      " visits (check by hand)")
write_csv(filter(chk, date_mismatch | park_mismatch), file.path(qc_dir, "D_survey_visit_mismatches.csv"))

# PSS items: accept text labels or numbers 0-4. If the sheet has only a
# precomputed total (column such as "pss_1 to pss_8"), use that as pss_score.
has_pss_items <- all(PSS_ITEMS %in% names(pre))
if (has_pss_items) {
  to_pss <- function(x) {
    if (is.numeric(x)) return(x)
    unname(PSS_LEVELS[trimws(x)])
  }
  pre_s <- pre |> mutate(across(all_of(PSS_ITEMS), to_pss))
  bad_pss <- sum(sapply(PSS_ITEMS, \(i) sum(!is.na(pre_s[[i]]) & !pre_s[[i]] %in% 0:4)) +
                 sapply(PSS_ITEMS, \(i) sum(is.na(pre_s[[i]]) & !is.na(pre[[i]]))))
  logit("PSS responses not matching Never..Very often (0-4): ", bad_pss)
  write_csv(pre_s |> summarise(across(all_of(PSS_ITEMS), \(x) round(100 * mean(is.na(x)), 1))),
            file.path(qc_dir, "D_pss_item_missing_pct.csv"))

  pss_items <- pre_s |> mutate(across(all_of(PSS_REVERSE), \(x) 4 - x)) |> select(all_of(PSS_ITEMS)) |> as.matrix()
  n_ans <- rowSums(!is.na(pss_items))
  # Prorate: if at most 1 of 8 items is missing, use mean of answered items x 8
  pre_s$pss_score <- ifelse(n_ans >= 7, rowMeans(pss_items, na.rm = TRUE) * 8, NA)
  logit("PSS-8 score (0-32): mean ", round(mean(pre_s$pss_score, na.rm = TRUE), 1),
        ", range ", paste(range(pre_s$pss_score, na.rm = TRUE), collapse = "-"),
        "; prorated for ", sum(n_ans == 7), " visits; missing for ", sum(n_ans < 7))

  cronbach <- function(m) { m <- m[complete.cases(m), ]; k <- ncol(m)
    k / (k - 1) * (1 - sum(apply(m, 2, var)) / var(rowSums(m))) }
  logit("PSS-8 Cronbach alpha (after reverse coding): ", round(cronbach(pss_items), 2),
        "  [repeated visits per person inflate this; also check first visit only]")
  first_visit <- pre_s$visit_id %in% visits$visit_id[visits$visit_number == min(visits$visit_number)]
  if (sum(first_visit) > 8)
    logit("PSS-8 alpha, first visit only: ", round(cronbach(pss_items[first_visit, ]), 2))
  itc <- sapply(PSS_ITEMS, \(it) cor(pss_items[, it], rowMeans(pss_items[, setdiff(PSS_ITEMS, it)], na.rm = TRUE),
                                     use = "complete.obs"))
  logit("Corrected item-total correlations: ", paste(names(itc), round(itc, 2), collapse = "; "))
  if (any(itc < 0.2)) logit("  WARNING: item(s) with r < 0.2 - check reverse coding of pss_4, 5, 7, 8")
  if ("pss_item_source" %in% names(pre_s) &&
      any(grepl("PLACEHOLDER", pre_s$pss_item_source, ignore.case = TRUE)))
    logit("WARNING: pss_1..pss_8 are PLACEHOLDER values for a pipeline test. ",
          "The alpha above is not a study result. Replace the eight items with the ",
          "survey answers and delete pss_item_source.")
} else {
  tot_col <- grep("pss", names(pre), ignore.case = TRUE, value = TRUE)[1]
  if (is.na(tot_col) || !nzchar(tot_col))
    stop("pre_survey.csv has neither pss_1..pss_8 nor a PSS total column")
  pre_s <- pre
  pre_s$pss_score <- suppressWarnings(as.numeric(as.character(pre[[tot_col]])))
  logit("PSS item columns pss_1..pss_8 are not in pre_survey; using precomputed total '",
        tot_col, "' as pss_score (item-level alpha not computed)")
  logit("PSS-8 score (0-32): mean ", round(mean(pre_s$pss_score, na.rm = TRUE), 1),
        ", range ", paste(range(pre_s$pss_score, na.rm = TRUE), collapse = "-"),
        "; missing for ", sum(is.na(pre_s$pss_score)))
  write_csv(tibble(source_column = tot_col,
                   missing_pct = round(100 * mean(is.na(pre_s$pss_score)), 1)),
            file.path(qc_dir, "D_pss_item_missing_pct.csv"))
}
# How much does weekly stress vary within a person across visits?
icc_pss <- {
  d <- pre_s |> filter(!is.na(pss_score))
  v_b <- var(tapply(d$pss_score, d$participant, mean)); v_t <- var(d$pss_score); v_b / v_t }
logit("Share of PSS variance between participants (approx.): ", round(icc_pss, 2))

# 1-10 items: range and ceiling. Sheets sometimes store a skipped item as "n/a".
##Replaced "post_s <- post |> mutate(mood_post = as_1to10(mood_post))" with 
##"   post_s <- post |> select(-any_of("site")) |> mutate(mood_post = as_1to10(mood_post))"
pre_s <- pre_s |> mutate(across(all_of(MOOD_ITEMS), as_1to10))
post_s <- post |> select(-any_of("site")) |> mutate(mood_post = as_1to10(mood_post))
all10 <- c(pre_s[MOOD_ITEMS], post_s["mood_post"])
for (nm in names(all10)) {
  x <- all10[[nm]]
  logit(sprintf("%-15s out of range: %d | missing: %d | at 9-10: %.0f%%", nm,
                sum(!is.na(x) & (x < 1 | x > 10)), sum(is.na(x)), 100 * mean(x >= 9, na.rm = TRUE)))
}
logit("  [a large share at 9-10 limits how much mood can rise: a ceiling effect]")

# Travel mode is multi-select, stored as parts separated by ";".
# Any Walk part is Walked, because that arrival included walking.
# All-transit parts stay Public transit; all-car parts stay Car.
# Transit mixed with a car is Mixed, since the last leg is unknown.
assign_travel_group <- function(x) {
  vapply(x, function(one) {
    if (is.na(one) || !nzchar(trimws(one))) return(NA_character_)
    parts <- trimws(strsplit(one, "\\s*;\\s*")[[1]])
    parts <- parts[nzchar(parts)]
    if (any(parts == "Walk")) return("Walked")
    if (all(parts %in% c("CTA El", "CTA Bus", "Metra Train"))) return("Public transit")
    if (all(parts %in% c("Personal Vehicle", "Rideshare"))) return("Car")
    "Mixed"
  }, character(1))
}
post_s <- post_s |> mutate(travel_group = assign_travel_group(travel_mode))
write_csv(post_s |> left_join(visits |> select(visit_id, site), by = "visit_id") |>
            count(site, travel_group), file.path(qc_dir, "D_travel_by_site.csv"))
logit("Travel mode: ", paste(names(table(post_s$travel_group)), table(post_s$travel_group), collapse = "; "))

# Open-ended answers: one long table for coding, plus a provisional
# "would visit again" code (CHECK BY HAND - keyword rule only)
open_long <- post_s |> select(visit_id, participant, all_of(OPEN_ITEMS)) |>
  pivot_longer(all_of(OPEN_ITEMS), names_to = "question", values_to = "response") |>
  filter(!is.na(response), nchar(trimws(response)) > 0) |>
  left_join(visits |> select(visit_id, site), by = "visit_id")
write_csv(open_long, file.path(qc_dir, "D_open_responses_for_coding.csv"))
post_s <- post_s |> mutate(visit_again = case_when(
  grepl("^\\s*(yes|yeah|definitely|absolutely)", q_visit_again, ignore.case = TRUE) ~ "Yes",
  grepl("^\\s*no\\b", q_visit_again, ignore.case = TRUE) ~ "No",
  is.na(q_visit_again) ~ NA_character_, TRUE ~ "Unsure"))
logit("Would visit again (provisional keyword code - verify): ",
      paste(names(table(post_s$visit_again)), table(post_s$visit_again), collapse = "; "))

survey_visit <- pre_s |>
  select(visit_id, pss_score, mood_normal, mood_pre, bio_confidence) |>
  full_join(post_s |> select(visit_id, mood_post, travel_mode, travel_group, visit_again), by = "visit_id") |>
  mutate(mood_change = mood_post - mood_pre)
write_csv(survey_visit, file.path(qc_dir, "D_survey_scores.csv"))

# Table 1: participant characteristics (screening). With 12 people, small
# cells can identify individuals - collapse categories before publishing.
tab_dir <- "output/tables"; dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)
cat_rows <- function(var, label, multi = FALSE) {
  x <- screen[[var]]
  if (multi) x <- trimws(unlist(strsplit(x, ";")))
  tb <- sort(table(x), decreasing = TRUE)
  tibble(characteristic = label, level = names(tb),
         value = sprintf("%d (%.0f%%)", as.integer(tb), 100 * as.integer(tb) / nrow(screen)))
}
table1 <- bind_rows(
  tibble(characteristic = "Participants", level = "", value = as.character(nrow(screen))),
  tibble(characteristic = "Age (years)", level = "mean (SD); range",
         value = sprintf("%.1f (%.1f); %d-%d", mean(screen$age, na.rm = TRUE), sd(screen$age, na.rm = TRUE),
                         min(screen$age, na.rm = TRUE), max(screen$age, na.rm = TRUE))),
  cat_rows("gender", "Gender identity"),
  cat_rows("income", "Household income"),
  cat_rows("financial_situation", "Financial situation"),
  cat_rows("race", "Race/ethnicity (multiple allowed)", multi = TRUE),
  cat_rows("midwest_years", "Years in the Midwest"),
  tibble(characteristic = "Visits completed", level = "per participant, median (range)",
         value = with(visits_per_p, sprintf("%g (%d-%d)", median(n_visits), min(n_visits), max(n_visits)))),
  tibble(characteristic = "PSS-8, past week (0-32)", level = "mean of visits (SD)",
         value = sprintf("%.1f (%.1f)", mean(pre_s$pss_score, na.rm = TRUE), sd(pre_s$pss_score, na.rm = TRUE))),
  tibble(characteristic = "Mood on a normal day (1-10)", level = "mean (SD)",
         value = sprintf("%.1f (%.1f)", mean(pre_s$mood_normal, na.rm = TRUE), sd(pre_s$mood_normal, na.rm = TRUE))),
  tibble(characteristic = "Confidence in biological knowledge (1-10)", level = "mean (SD)",
         value = sprintf("%.1f (%.1f)", mean(pre_s$bio_confidence, na.rm = TRUE), sd(pre_s$bio_confidence, na.rm = TRUE))))
write_csv(table1, file.path(tab_dir, "table1_participants.csv"))
small <- table1 |> filter(grepl("^[12] \\(", value))
if (nrow(small)) logit("Table 1: ", nrow(small), " cells with 1-2 people - collapse categories to protect identity")

# =============================================================================
# Assemble the analysis table (one row per participant-visit)
# =============================================================================
analysis <- visits |>
  left_join(sites, by = "site") |>
  left_join(hrv, by = "visit_id") |>
  left_join(survey_visit, by = "visit_id")
write_csv(analysis, "output/analysis_table.csv")
writeLines(log_lines, file.path(qc_dir, "qc_log.txt"))
message("\nQC complete. See ", qc_dir, "/qc_log.txt")
