# ============================
# Global-baseline (ARMY run)
# ============================

run_rci_global_baseline_plus_army <- function(
    infile_army = "C:/Users/nking/Documents/R/RCI/AYY_Species_Summary_All_with_years_plusArmy.csv",
    root_out    = "RCI_outputs",
    subfolder   = "global_baseline_plus_army"
) {
  # ---- libs (same as your script) ----
  suppressPackageStartupMessages({
    library(dplyr); library(readr); library(stringr); library(ggplot2); library(broom)
    library(tidyr); library(purrr); library(brglm2)
  })
  
  # ---- input binding (keeps your code unchanged) ----
  infile <- infile_army   # your pipeline references `infile`; we point it to the new file
  
  # ---- output roots (ARMY) ----
  # Everything for this run will live under: RCI_outputs/global_baseline_plus_army/...
  out_dir_main      <- file.path(root_out, subfolder)
  out_dir           <- out_dir_main                                # your code uses out_dir in places
  out_dir_bystr_gb  <- file.path(out_dir_main, "by_storage_global_baseline")
  plots_dir_bystr_gb<- file.path(out_dir_bystr_gb, "p70_plots_by_storage_global_baseline")
  
  # create folders (recursive so it's robust)
  dir.create(out_dir_main,       showWarnings = FALSE, recursive = TRUE)
  dir.create(out_dir_bystr_gb,   showWarnings = FALSE, recursive = TRUE)
  dir.create(plots_dir_bystr_gb, showWarnings = FALSE, recursive = TRUE)
  
  # ============================
  # >>> BEGIN: YOUR EXISTING PIPELINE (UNCHANGED) <<<
  #
  # Paste the WHOLE analysis you sent me *as-is* below this line.
  # IMPORTANT: because we just rebound:
  #   - infile            -> your colleague’s file
  #   - out_dir_main      -> RCI_outputs/global_baseline_plus_army
  #   - out_dir_bystr_gb  -> RCI_outputs/global_baseline_plus_army/by_storage_global_baseline
  # every read/write in your code will now target the new folder, without touching your original outputs.
  #
  # You do NOT need to rename objects. They stay local to this function and won’t overwrite globals.
  
  # =========================================================
  # BY-STORAGE with GLOBAL BASELINE (like max-year)
  # =========================================================
  # (Paste everything from:  "dat <- read_csv(infile, ...)" down to the end of your script.)
  # Your helpers (collapse_by_year_storage, etc.) can be redefined here safely.
  
  dat <- readr::read_csv(infile, show_col_types = FALSE)
  # 0) LOAD + NORMALIZE + QA
  # =========================================================
  
  remap <- function(nm) {
    s <- tolower(gsub("\\s+", "", nm))
    if      (s == "family") "Family"
    else if (s %in% c("taxonname","taxon","taxon_name")) "TaxonName"
    else if (s %in% c("acquisitionnum","accession","accessionnum","accessionnumber")) "AcquisitionNum"
    else if (s %in% c("storedrycode","storagecode","storecode","storage")) "StoreDryCode"
    else if (s == "substrate") "Substrate"
    else if (s %in% c("germinationtreatment","dormancytreatment","germinationtreatment")) "Germination treatment"
    else if (s %in% c("numbersown","num_sown","numbersown","number sown")) "Number sown"
    else if (s %in% c("numbergermin","germinated","numbergermin","number germin")) "Number germin"
    else if (s %in% c("%germin","percentgermination","percent")) "%germin"
    else if (s %in% c("yearsdifference","year","years","yeardiff")) "YearsDifference"
    else nm
  }
  names(dat) <- vapply(names(dat), remap, character(1))
  
  # Robustly recompute %germin and clean
  dat <- dat %>%
    mutate(
      `Number sown`   = as.numeric(`Number sown`),
      `Number germin` = as.numeric(`Number germin`),
      pct_from_counts = ifelse(!is.na(`Number sown`) & `Number sown` > 0 &
                                 !is.na(`Number germin`) & `Number germin` >= 0 &
                                 `Number germin` <= `Number sown`,
                               100 * (`Number germin` / `Number sown`),
                               NA_real_),
      `%germin` = dplyr::coalesce(
        pct_from_counts,
        ifelse(!is.na(`%germin`) & `%germin` > 100, `%germin` / 100, as.numeric(`%germin`))
      ),
      YearsDifference = as.numeric(YearsDifference),
      `%germin` = pmin(pmax(`%germin`, 0), 100)
    ) %>% select(-pct_from_counts)
  
  
  # --- DEBUG just before guardrails ---
  .dat_debug <<- dat  # export the function's local 'dat' for inspection
  
  bad_gt <- dat %>%
    dplyr::filter(
      is.finite(`Number sown`), is.finite(`Number germin`),
      `Number germin` > `Number sown`
    )
  
  if (nrow(bad_gt) > 0) {
    .bad_gt_debug <<- bad_gt  # export the offending rows for quick look
    readr::write_csv(
      bad_gt,
      file.path(out_dir_main, "_DATA_issues_germin_gt_sown.csv")
    )
    stop(sprintf(
      "Found %d row(s) with Number germin > Number sown; wrote _DATA_issues_germin_gt_sown.csv",
      nrow(bad_gt)
    ))
  }
  
  
  # QA guardrails
  stopifnot(max(dat$`%germin`, na.rm = TRUE) <= 100)
  stopifnot(!any(dat$`Number germin` > dat$`Number sown`, na.rm = TRUE))
  
  
  #Sanity check (after sourcing/running whole function block)
  library(dplyr)
  
  # 1) What storage codes are present?
  dat %>% distinct(StoreDryCode) %>% arrange(StoreDryCode)
  
  # 2) Any weird spellings or trailing spaces in storage?
  dat %>% filter(grepl("^\\s|\\s$", StoreDryCode)) %>% count()
  
  # 3) Years range & NA count
  summary(dat$YearsDifference); sum(is.na(dat$YearsDifference))
  
  # 4) Percent germination range
  range(dat$`%germin`, na.rm = TRUE); sum(dat$`%germin` > 100, na.rm = TRUE)
  
  # 5) Count violations where germin > sown (should be 0 after your fix)
  dat %>%
    filter(!is.na(`Number sown`), !is.na(`Number germin`), `Number germin` > `Number sown`) %>%
    select(Family, TaxonName, AcquisitionNum, StoreDryCode, YearsDifference, `Number sown`, `Number germin`)
  
  # 6) How many 'Initial' rows have nonzero year?
  dat %>% filter(StoreDryCode == "Initial", !is.na(YearsDifference), YearsDifference != 0) %>% nrow()
  
  
  
  
  # =========================================================
  # 1) COMMON HELPERS
  # =========================================================
  predict_prob_ci <- function(m, t, level = 0.95) {
    pr <- predict(m, newdata = data.frame(YearsDifference = t), type = "link", se.fit = TRUE)
    z  <- qnorm(1 - (1 - level)/2)
    c(fit = pnorm(pr$fit), lo = pnorm(pr$fit - z*pr$se.fit), hi = pnorm(pr$fit + z*pr$se.fit))
  }
  wilson_ci <- function(x, n, level = 0.95) {
    if (is.na(x) || is.na(n) || n <= 0) return(c(fit = NA, lo = NA, hi = NA))
    z <- qnorm(1 - (1 - level)/2); p <- x/n; den <- 1 + z^2/n
    center <- (p + z^2/(2*n)) / den
    halfw  <- (z * sqrt((p*(1-p) + z^2/(4*n)) / n)) / den
    c(fit = p, lo = center - halfw, hi = center + halfw)
  }
  
  # Strategy for multiple tests at the same year within an accession (storage-agnostic):
  #  - "max"    : take the replicate with highest % germination at that year (recommended here)
  #  - "pooled" : sum counts across replicates at that year (conservative)
  YEAR_REP_STRATEGY <- "max"
  
  collapse_by_year <- function(df, fam, sp, acc, strategy = c("max","pooled")) {
    strategy <- match.arg(strategy)
    sub <- df %>%
      filter(Family == fam, TaxonName == sp, AcquisitionNum == acc) %>%
      filter(!is.na(YearsDifference),
             !is.na(`Number sown`), !is.na(`Number germin`),
             `Number sown` > 0, `Number germin` >= 0)
    if (nrow(sub) == 0) return(sub %>% mutate(nongerm = numeric(0), `%germin` = numeric(0)))
    if (strategy == "pooled") {
      sub <- sub %>% group_by(YearsDifference) %>%
        summarise(`Number sown` = sum(`Number sown`), `Number germin` = sum(`Number germin`), .groups="drop")
    } else { # "max"
      sub <- sub %>%
        mutate(p = `Number germin`/`Number sown`) %>%
        arrange(YearsDifference, desc(p), desc(`Number sown`)) %>%
        group_by(YearsDifference) %>% slice(1) %>% ungroup() %>% select(-p)
    }
    sub %>% mutate(nongerm = `Number sown` - `Number germin`,
                   `%germin` = 100 * (`Number germin` / `Number sown`))
  }
  
  # Within-storage variant (for supplement)
  collapse_by_year_storage <- function(df, fam, sp, acc,
                                       storage_col = "StoreDryCode",
                                       strategy = c("max","pooled")) {
    strategy <- match.arg(strategy)
    sub <- df %>%
      dplyr::filter(Family == fam, TaxonName == sp, AcquisitionNum == acc) %>%
      dplyr::filter(!is.na(YearsDifference),
                    !is.na(`Number sown`), !is.na(`Number germin`),
                    `Number sown` > 0, `Number germin` >= 0) %>%
      dplyr::mutate(StoreDryCode = .data[[storage_col]])   # <— rename here
    
    if (nrow(sub) == 0) return(sub %>% dplyr::mutate(nongerm = numeric(0), `%germin` = numeric(0)))
    
    if (strategy == "pooled") {
      sub <- sub %>% dplyr::group_by(StoreDryCode, YearsDifference) %>%
        dplyr::summarise(`Number sown` = sum(`Number sown`),
                         `Number germin` = sum(`Number germin`), .groups="drop")
    } else { # "max"
      sub <- sub %>%
        dplyr::mutate(p = `Number germin`/`Number sown`) %>%
        dplyr::arrange(StoreDryCode, YearsDifference, dplyr::desc(p), dplyr::desc(`Number sown`)) %>%
        dplyr::group_by(StoreDryCode, YearsDifference) %>% dplyr::slice(1) %>% dplyr::ungroup() %>%
        dplyr::select(-p)
    }
    
    sub %>% dplyr::mutate(nongerm = `Number sown` - `Number germin`,
                          `%germin` = 100 * (`Number germin` / `Number sown`))
  }
  
  
  # --- Output roots (bootstrap) ---
  #if (!exists("out_dir") || is.null(out_dir)) out_dir <- "RCI_outputs"
  #dir.create(out_dir, showWarnings = FALSE)
  
  
  fit_probit_robust <- function(sub_df) {
    sep_warned <- FALSE; m1 <- NULL
    withCallingHandlers({
      m1 <- glm(cbind(`Number germin`, nongerm) ~ YearsDifference,
                data = sub_df,
                family = binomial(link = "probit"),
                control = glm.control(epsilon = 1e-8, maxit = 200))
    }, warning = function(w) {
      if (grepl("fitted probabilities numerically 0 or 1 occurred",
                conditionMessage(w), fixed = TRUE)) sep_warned <<- TRUE
      invokeRestart("muffleWarning")
    })
    if (!is.null(m1) && is.finite(logLik(m1)) && !sep_warned) {
      attr(m1, "fit_method") <- "glm"
      return(m1)
    }
    m2 <- brglm2::brglm(
      cbind(`Number germin`, nongerm) ~ YearsDifference,
      data   = sub_df,
      family = binomial(link = "probit"),
      type   = "AS_mixed"
    )
    attr(m2, "fit_method") <- "brglm2"
    m2
  }
  
  
  # ---- Step 1 (REPLACEMENT): GLOBAL baseline with a small early-year window ----
  # Choose the highest viability within {earliest year … earliest year + window} (per accession)
  
  baseline_window_years <- 5  # <<< tweak this as needed (e.g., 3, 5, etc.), applies to all species
  
  force_initial_if_two_points <- TRUE  # <- turn on the special case
  
  baseline_global <- dat %>%
    dplyr::filter(!is.na(YearsDifference), !is.na(`%germin`)) %>%
    dplyr::group_by(Family, TaxonName, AcquisitionNum) %>%
    dplyr::group_modify(~{
      d <- .x %>%
        dplyr::mutate(
          YearsDifference = suppressWarnings(as.numeric(YearsDifference)),
          `%germin`       = suppressWarnings(as.numeric(`%germin`))
        ) %>%
        dplyr::group_by(YearsDifference) %>%
        dplyr::summarise(max_germin = max(`%germin`, na.rm = TRUE), .groups = "drop") %>%
        dplyr::arrange(YearsDifference)
      
      if (!nrow(d) || all(is.na(d$YearsDifference)) || all(is.na(d$max_germin))) {
        return(tibble::tibble(baseline_year = NA_real_, baseline_viab = NA_real_, threshold = NA_real_))
      }
      
      yrs <- sort(unique(d$YearsDifference))
      earliest <- min(yrs, na.rm = TRUE)
      upper    <- earliest + baseline_window_years
      
      # --- special case: exactly two years and the earliest is 0 -> force Initial as baseline
      #if (force_initial_if_two_points && length(yrs) == 2 && earliest == 0) { #swap in for line below if wanting only year 0 to be prefered when accession has only two tests
      if (force_initial_if_two_points && length(yrs) == 2 && min(yrs) <= 1) {
        force_year <- if (0 %in% yrs) 0 else 1
        pick <- d %>% dplyr::filter(YearsDifference == force_year) %>%
          dplyr::arrange(dplyr::desc(max_germin)) %>% dplyr::slice(1)
      } else {
        # normal rule: highest within [earliest, earliest+window], tiebreak by earlier year
        cand <- d %>% dplyr::filter(YearsDifference >= earliest, YearsDifference <= upper)
        if (!nrow(cand)) cand <- d %>% dplyr::filter(YearsDifference == earliest)
        pick <- cand %>% dplyr::arrange(dplyr::desc(max_germin), YearsDifference) %>% dplyr::slice(1)
      }
      
      tibble::tibble(
        baseline_year = pick$YearsDifference,
        baseline_viab = pick$max_germin,
        threshold     = 0.7 * pick$max_germin
      )
    }) %>%
    dplyr::ungroup()
  
  # 2) Per accession × storage: use the GLOBAL baseline/threshold,
  #    but find max year meeting P70 *within that storage*.
  #    ALSO: let the GLOBAL baseline count as an extra comparison point
  #    for inclusion (plots/flags) — but do NOT use it for GLMs.
  per_storage_gb <- dat %>%
    dplyr::filter(!is.na(YearsDifference), !is.na(`%germin`)) %>%
    dplyr::filter(StoreDryCode != "Initial") %>%             # <— add this
    dplyr::group_by(Family, TaxonName, AcquisitionNum, StoreDryCode) %>%
    dplyr::summarise(n_points = dplyr::n(), .groups = "drop") %>%
    dplyr::left_join(baseline_global, by = c("Family","TaxonName","AcquisitionNum")) %>%
    dplyr::rowwise() %>%
    dplyr::mutate(
      storage_years = list(
        dat %>%
          dplyr::filter(Family == .env$Family,
                        TaxonName == .env$TaxonName,
                        AcquisitionNum == .env$AcquisitionNum,
                        StoreDryCode == .env$StoreDryCode,
                        StoreDryCode != "Initial") %>%            # <— and this
          dplyr::filter(!is.na(YearsDifference), !is.na(`%germin`)) %>%
          dplyr::pull(YearsDifference) %>% unique()
      ),
      nyrs_storage = length(storage_years),
      
      has_global_baseline = is.finite(baseline_year) && is.finite(baseline_viab) && baseline_viab > 0,
      # count the baseline ONLY if it adds a *new* year w.r.t. this storage
      adds_new_year = has_global_baseline && !(baseline_year %in% storage_years),
      n_points_for_inclusion = nyrs_storage + as.integer(adds_new_year),
      
      # longest year ≥ P70 within THIS storage, using the GLOBAL threshold
      max_year_meeting_p70 = {
        thr <- threshold
        if (is.na(thr)) NA_real_ else {
          g <- dat %>%
            dplyr::filter(Family == .env$Family,
                          TaxonName == .env$TaxonName,
                          AcquisitionNum == .env$AcquisitionNum,
                          StoreDryCode == .env$StoreDryCode,
                          StoreDryCode != "Initial") %>%          # <— and this
            dplyr::filter(!is.na(YearsDifference), !is.na(`%germin`))
          g_ok <- dplyr::filter(g, `%germin` >= thr)
          if (nrow(g_ok) == 0) NA_real_ else max(g_ok$YearsDifference, na.rm = TRUE)
        }
      }
    ) %>%
    dplyr::ungroup()
  
  
  # Optional filter (mirrors earlier logic) — now uses n_points_for_inclusion
  # This allows (baseline + one storage point) to pass inclusion,
  # while GLMs later still use real within-storage points only.
  per_storage_gb_filt <- per_storage_gb %>%
    dplyr::filter(!is.na(threshold), baseline_viab > 0, n_points_for_inclusion >= 2)
  
  readr::write_csv(
    per_storage_gb_filt,
    file.path(out_dir_bystr_gb, "p70_accession_intervals_by_storage_GLOBALbaseline.csv")
  )
  
  
  # 3) Add CI support flags using the GLOBAL threshold, *within storage* series
  assess_interval_support_bystr_gb <- function(df, table_in) {
    out <- table_in
    out$glmm_support_latest   <- NA
    out$wilson_support_latest <- NA
    out$glmm_lo_at_latest     <- NA_real_
    out$wilson_lo_at_latest   <- NA_real_
    
    for (i in seq_len(nrow(table_in))) {
      fam <- table_in$Family[i]; sp <- table_in$TaxonName[i]
      acc <- table_in$AcquisitionNum[i]; stor <- table_in$StoreDryCode[i]
      p70 <- table_in$threshold[i]     # GLOBAL P70 for that accession
      t   <- table_in$max_year_meeting_p70[i]
      if (is.na(p70) || is.na(t)) next
      
      sub <- collapse_by_year_storage(df, fam, sp, acc, strategy = "max") %>%
        dplyr::filter(StoreDryCode == stor) %>%
        dplyr::mutate(
          `%germin`       = as.numeric(`%germin`),
          YearsDifference = as.numeric(YearsDifference),
          nongerm         = `Number sown` - `Number germin`
        )
      
      # GLM robust (>=3 points, >=2 distinct years)
      if (nrow(sub) >= 3 && length(unique(sub$YearsDifference)) >= 2) {
        m <- try(fit_probit_robust(sub), silent = TRUE)
        if (!inherits(m, "try-error")) {
          pr <- predict_prob_ci(m, t)   # returns lo/hi on [0,1]
          out$glmm_lo_at_latest[i]   <- pr["lo"] * 100
          out$glmm_support_latest[i] <- (pr["lo"] * 100) >= p70
        }
      }
      
      # Wilson at t (or nearest) within storage
      sub_t <- dplyr::filter(sub, YearsDifference == t)
      if (nrow(sub_t) == 0 && nrow(sub) > 0) {
        sub_t <- sub[which.min(abs(sub$YearsDifference - t)), , drop = FALSE]
      }
      if (nrow(sub_t) == 1) {
        ciw <- wilson_ci(sub_t$`Number germin`, sub_t$`Number sown`)
        out$wilson_lo_at_latest[i]   <- ciw["lo"] * 100
        out$wilson_support_latest[i] <- (ciw["lo"] * 100) >= p70
      }
    }
    out
  }
  
  per_storage_gb_with_ci <- assess_interval_support_bystr_gb(dat, per_storage_gb_filt)
  readr::write_csv(per_storage_gb_with_ci,
                   file.path(out_dir_bystr_gb, "p70_accession_intervals_by_storage_GLOBALbaseline_with_CIflags.csv"))
  
  # 4) Choose storage-specific recollection interval per species (longest across accessions in that storage)
  support_flags_bystr_gb <- per_storage_gb_filt %>%
    dplyr::group_by(Family, TaxonName, StoreDryCode) %>%
    dplyr::group_modify(~{
      top <- .x %>% dplyr::filter(!is.na(max_year_meeting_p70)) %>%
        dplyr::arrange(dplyr::desc(max_year_meeting_p70),
                       dplyr::desc(n_points),
                       dplyr::desc(baseline_viab)) %>%
        dplyr::slice(1)
      if (nrow(top) == 0) return(dplyr::mutate(.x, storage_recollection_years = NA_real_))
      dplyr::mutate(.x, storage_recollection_years = top$max_year_meeting_p70)
    }) %>%
    dplyr::ungroup() %>%
    dplyr::mutate(supports_storage_interval = max_year_meeting_p70 >= storage_recollection_years)
  
  readr::write_csv(support_flags_bystr_gb,
                   file.path(out_dir_bystr_gb, "p70_support_flags_by_storage_GLOBALbaseline.csv"))
  
  ###This rewrites the p70 summary support with CI csv
  #saved in archives folder if need to reload
  # =========================================================
  # REBUILD species summary (MAX-YEAR, pooled across storages)
  # — uses SAME ≤5y windowed baseline as baseline_global —
  # Produces: p70_species_summary_filtered_with_support_and_CI.csv
  # =========================================================
  
  stopifnot(exists("baseline_global"))   # must be built with the ≤5y rule
  eps <- 1e-8
  
  acc_years <- dat %>%
    dplyr::filter(!is.na(YearsDifference)) %>%
    dplyr::group_by(Family, TaxonName, AcquisitionNum) %>%
    dplyr::summarise(nyrs = dplyr::n_distinct(YearsDifference), .groups = "drop")
  
  # Per-accession: longest year ≥ P70 across ANY storage (pooled),
  # KEEP ONLY accessions with ≥2 distinct years so single-point series can't drive species results
  acc_pool_max <- dat %>%
    dplyr::filter(!is.na(YearsDifference), !is.na(`%germin`)) %>%
    dplyr::left_join(baseline_global, by = c("Family","TaxonName","AcquisitionNum")) %>%
    dplyr::inner_join(acc_years %>% dplyr::filter(nyrs >= 2),
                      by = c("Family","TaxonName","AcquisitionNum")) %>%
    dplyr::filter(is.finite(baseline_year), is.finite(baseline_viab), baseline_viab > 0) %>%
    dplyr::group_by(Family, TaxonName, AcquisitionNum,
                    baseline_year, baseline_viab, threshold) %>%
    dplyr::summarise(
      max_year_meeting_p70 = {
        meet <- YearsDifference[`%germin` >= threshold]
        if (length(meet)) max(meet, na.rm = TRUE) else NA_real_
      },
      .groups = "drop"
    )
  
  # Species level: pick the maximum of accession-level maxima
  # Tie-breakers (if two accessions reach the same max year):
  #   1) higher baseline_viab, 2) then smaller AcquisitionNum (alpha-ish)
  species_summary_new <- acc_pool_max %>%
    group_by(Family, TaxonName) %>%
    mutate(
      species_interval_tmp = suppressWarnings(max(max_year_meeting_p70, na.rm = TRUE))
    ) %>%
    ungroup() %>%
    mutate(species_interval_tmp = if_else(is.infinite(species_interval_tmp), NA_real_, species_interval_tmp)) %>%
    group_by(Family, TaxonName) %>%
    filter(!is.na(species_interval_tmp)) %>%
    arrange(
      Family, TaxonName,
      desc(max_year_meeting_p70),
      desc(baseline_viab),
      AcquisitionNum
    ) %>%
    slice_head(n = 1) %>%
    ungroup() %>%
    # remove the locally computed total_accessions to avoid a clash
    select(-dplyr::any_of("total_accessions")) %>%
    left_join(
      acc_pool_max %>%
        group_by(Family, TaxonName) %>%
        summarise(
          total_accessions = n_distinct(AcquisitionNum),
          supporting_accessions = sum(
            !is.na(max_year_meeting_p70) &
              (max_year_meeting_p70 + eps >= suppressWarnings(max(max_year_meeting_p70, na.rm = TRUE))),
            na.rm = TRUE
          ),
          .groups = "drop"
        ),
      by = c("Family","TaxonName")
    ) %>%
    transmute(
      Family, TaxonName,
      recollection_interval_years = species_interval_tmp,
      supporting_accessions,
      total_accessions,
      support_fraction = if_else(total_accessions > 0,
                                 supporting_accessions / total_accessions,
                                 NA_real_),
      chosen_accession = AcquisitionNum,
      chosen_accession_threshold = threshold
    )
  
  
  # Also include species that had *no* accession meeting P70 at any year
  # (rare; we keep them so downstream joins don’t drop species silently)
  species_all_keys <- dat %>%
    dplyr::distinct(Family, TaxonName)
  
  species_summary_final <- species_all_keys %>%
    dplyr::left_join(species_summary_new, by = c("Family","TaxonName"))
  
  # Write to the same place your downstream code expects
  readr::write_csv(
    species_summary_final,
    file.path(out_dir_main, "p70_species_summary_filtered_with_support_and_CI.csv")
  )
  
  message("Rebuilt species summary with ≤5y windowed baseline → ",
          file.path(out_dir_main, "p70_species_summary_filtered_with_support_and_CI.csv"))
  
  
  # 5) Species × storage summary (global baseline used throughout)
  ## ---- Step 5: Compare species (max-year) vs by-storage (GLOBAL baseline) ----
  
  # 5a) Species × storage summary (global baseline used throughout)
  species_storage_summary_gb <- support_flags_bystr_gb %>%
    dplyr::group_by(Family, TaxonName, StoreDryCode) %>%
    dplyr::summarise(
      storage_recollection_years = {
        v <- storage_recollection_years
        if (all(is.na(v))) NA_real_ else max(v, na.rm = TRUE)
      },
      n_supporting_accessions = {
        v <- supports_storage_interval
        sum(v %in% TRUE, na.rm = TRUE)  # count only TRUE; ignore NA/FALSE
      },
      .groups = "drop"
    )
  
  readr::write_csv(
    species_storage_summary_gb,
    file.path(out_dir_bystr_gb, "p70_species_by_storage_summary_GLOBALbaseline.csv")
  )
  
  # Clean to storages that actually have a recommendation and ≥1 supporting accession
  species_storage_summary_gb_clean <- species_storage_summary_gb %>%
    dplyr::filter(!is.na(storage_recollection_years),
                  storage_recollection_years > 0,
                  n_supporting_accessions > 0)
  
  readr::write_csv(
    species_storage_summary_gb_clean,
    file.path(out_dir_bystr_gb, "p70_species_by_storage_summary_GLOBALbaseline_CLEAN.csv")
  )
  
  # 5b) Best (longest) per-storage interval per species (after cleaning)
  best_by_storage <- species_storage_summary_gb_clean %>%
    dplyr::group_by(Family, TaxonName) %>%
    dplyr::slice_max(storage_recollection_years, with_ties = FALSE) %>%
    dplyr::rename(best_storage = StoreDryCode,
                  best_storage_years = storage_recollection_years) %>%
    dplyr::ungroup()
  
  # 5c) Species-level (max-year) table from your pooled pipeline
  max_year_species <- readr::read_csv(
    file.path(out_dir_main, "p70_species_summary_filtered_with_support_and_CI.csv"),
    show_col_types = FALSE
  ) %>%
    dplyr::select(Family, TaxonName, recollection_interval_years,
                  supporting_accessions, total_accessions, support_fraction)
  
  # Base comparison
  compare_max_vs_bystr <- max_year_species %>%
    dplyr::left_join(best_by_storage, by = c("Family","TaxonName")) %>%
    dplyr::mutate(delta_years = best_storage_years - recollection_interval_years)
  
  readr::write_csv(
    compare_max_vs_bystr,
    file.path(out_dir_bystr_gb, "COMPARE_maxYear_vs_byStorage_GLOBALbaseline.csv")
  )
  
  # 5d) Storages that meet/beat the species recommendation (fresh, non-stale)
  eps <- 1e-8
  
  bystr_vs_species <- support_flags_bystr_gb %>%
    dplyr::select(Family, TaxonName, StoreDryCode, storage_recollection_years) %>%
    dplyr::distinct() %>%
    dplyr::left_join(
      max_year_species %>% dplyr::select(Family, TaxonName, recollection_interval_years),
      by = c("Family","TaxonName")
    ) %>%
    dplyr::mutate(
      meets_species_interval =
        !is.na(storage_recollection_years) &
        !is.na(recollection_interval_years) &
        (storage_recollection_years + eps >= recollection_interval_years)
    )
  
  storages_meeting <- bystr_vs_species %>%
    dplyr::filter(meets_species_interval) %>%
    dplyr::group_by(Family, TaxonName) %>%
    dplyr::summarise(
      storage_meeting_species_interval = paste(sort(unique(StoreDryCode)), collapse = "; "),
      .groups = "drop"
    )
  
  storage_pick_tbl <- bystr_vs_species %>%
    dplyr::filter(meets_species_interval) %>%
    dplyr::group_by(Family, TaxonName) %>%
    dplyr::slice_max(storage_recollection_years, with_ties = TRUE) %>%
    dplyr::arrange(Family, TaxonName, StoreDryCode, .by_group = TRUE) %>%
    dplyr::slice_head(n = 1) %>%
    dplyr::ungroup() %>%
    dplyr::transmute(Family, TaxonName, storage_pick = StoreDryCode)
  
  compare_max_vs_bystr2 <- compare_max_vs_bystr %>%
    dplyr::left_join(storages_meeting, by = c("Family","TaxonName")) %>%
    dplyr::left_join(storage_pick_tbl, by = c("Family","TaxonName")) %>%
    dplyr::mutate(
      storage_for_species_interval = dplyr::coalesce(best_storage, storage_pick)
    ) %>%
    dplyr::select(
      Family, TaxonName,
      recollection_interval_years,
      supporting_accessions, total_accessions, support_fraction,
      best_storage, best_storage_years, delta_years,
      storage_meeting_species_interval, storage_for_species_interval
    )
  
  readr::write_csv(
    compare_max_vs_bystr2,
    file.path(out_dir_bystr_gb, "COMPARE_maxYear_vs_byStorage_GLOBALbaseline_PLUSstorage.csv")
  )
  
  # 5e) Attribute the species-level interval to the storage that actually produced it
  species_keys <- readr::read_csv(
    file.path(out_dir_main, "p70_species_summary_filtered_with_support_and_CI.csv"),
    show_col_types = FALSE
  ) %>%
    dplyr::select(Family, TaxonName, recollection_interval_years,
                  chosen_accession, chosen_accession_threshold = chosen_accession_threshold)
  
  attrib_exact <- dat %>%
    dplyr::inner_join(species_keys, by = c("Family","TaxonName")) %>%
    dplyr::filter(AcquisitionNum == chosen_accession,
                  StoreDryCode != "Initial",                        # <— add
                  !is.na(YearsDifference), !is.na(`%germin`),
                  YearsDifference == recollection_interval_years) %>%
    dplyr::group_by(Family, TaxonName) %>%
    dplyr::arrange(dplyr::desc(`%germin`), StoreDryCode, .by_group = TRUE) %>%
    dplyr::slice_head(n = 1) %>%
    dplyr::ungroup() %>%
    dplyr::transmute(
      Family, TaxonName,
      storage_from_chosen       = StoreDryCode,
      storage_from_chosen_years = YearsDifference,
      storage_from_chosen_viab  = `%germin`
    )
  
  attrib_fallback <- dat %>%
    dplyr::inner_join(species_keys, by = c("Family","TaxonName")) %>%
    dplyr::filter(AcquisitionNum == chosen_accession,
                  StoreDryCode != "Initial",                        # <— add
                  !is.na(YearsDifference), !is.na(`%germin`),
                  YearsDifference <= recollection_interval_years,
                  `%germin` >= chosen_accession_threshold) %>%
    dplyr::group_by(Family, TaxonName) %>%
    dplyr::arrange(dplyr::desc(YearsDifference), dplyr::desc(`%germin`), StoreDryCode, .by_group = TRUE) %>%
    dplyr::slice_head(n = 1) %>%
    dplyr::ungroup() %>%
    dplyr::transmute(
      Family, TaxonName,
      storage_from_chosen_fb       = StoreDryCode,
      storage_from_chosen_years_fb = YearsDifference,
      storage_from_chosen_viab_fb  = `%germin`
    )
  
  attrib_table <- attrib_exact %>%
    dplyr::full_join(attrib_fallback, by = c("Family","TaxonName")) %>%
    dplyr::mutate(
      storage_attr       = dplyr::coalesce(storage_from_chosen,       storage_from_chosen_fb),
      storage_attr_years = dplyr::coalesce(storage_from_chosen_years, storage_from_chosen_years_fb),
      storage_attr_viab  = dplyr::coalesce(storage_from_chosen_viab,  storage_from_chosen_viab_fb)
    ) %>%
    dplyr::select(Family, TaxonName, storage_attr, storage_attr_years, storage_attr_viab)
  
  # Fill years for already-chosen storage (if present)
  bystr_years <- readr::read_csv(
    file.path(out_dir_bystr_gb, "p70_species_by_storage_summary_GLOBALbaseline.csv"),
    show_col_types = FALSE
  ) %>%
    dplyr::select(Family, TaxonName, StoreDryCode, storage_recollection_years)
  
  if (!"storage_for_species_interval" %in% names(compare_max_vs_bystr2)) {
    compare_max_vs_bystr2$storage_for_species_interval <- NA_character_
  }
  if (!"storage_for_species_years" %in% names(compare_max_vs_bystr2)) {
    compare_max_vs_bystr2$storage_for_species_years <- NA_real_
  }
  
  compare_max_vs_bystr2 <- compare_max_vs_bystr2 %>%
    dplyr::left_join(
      bystr_years,
      by = c("Family","TaxonName",
             "storage_for_species_interval" = "StoreDryCode")
    ) %>%
    dplyr::mutate(
      storage_for_species_years = dplyr::coalesce(storage_for_species_years,
                                                  storage_recollection_years)
    ) %>%
    dplyr::select(-storage_recollection_years)
  
  compare_max_vs_bystr3 <- compare_max_vs_bystr2 %>%
    dplyr::left_join(attrib_table, by = c("Family","TaxonName")) %>%
    dplyr::mutate(
      storage_for_species_interval = dplyr::coalesce(storage_for_species_interval, storage_attr),
      storage_for_species_years    = dplyr::coalesce(storage_for_species_years,    storage_attr_years),
      storage_for_species_meets = dplyr::case_when(
        is.na(storage_for_species_years) | is.na(recollection_interval_years) ~ NA,
        TRUE ~ storage_for_species_years >= recollection_interval_years
      ),
      storage_for_species_gap = dplyr::case_when(
        is.na(storage_for_species_years) | is.na(recollection_interval_years) ~ NA_real_,
        TRUE ~ storage_for_species_years - recollection_interval_years
      )
    ) %>%
    dplyr::select(
      Family, TaxonName,
      recollection_interval_years,
      supporting_accessions, total_accessions, support_fraction,
      best_storage, best_storage_years, delta_years,
      storage_meeting_species_interval,
      storage_for_species_interval, storage_for_species_years,
      storage_for_species_meets, storage_for_species_gap
    )
  
  readr::write_csv(
    compare_max_vs_bystr3,
    file.path(out_dir_bystr_gb, "COMPARE_maxYear_vs_byStorage_GLOBALbaseline_PLUSstorage_ATTRIBUTED.csv")
  )
  
  
  ##For column headings 
  
  ##recollection_interval_years (species-level, max-year):
  #Longest year ≥ P70 when you pool across storages. It shows the highest possible 
  #interval supported by any storage for the chosen accession/species. 
  #It can be driven by a single storage/time point if that’s the only one that reaches P70.
  
  
  #storage_for_species_years (by-storage):
  #The year ≥ P70 for the specific storage that you’re attributing the species recommendation to. 
  #Because the by-storage workflow can require ≥2 time points (or at least flags single-point cases), 
  #this tends to be the more robust storage-specific interval.
  
  
  
  
  # Freeze sensitivity flags (GLOBAL baseline, within-storage)
  # =========================================================
  # Uses per_storage_gb_with_ci and species_storage_summary_gb created earlier.
  
  #If both 5C and -18C exist and 5C > 0, we say freeze-sensitive = TRUE when
  #ratio < 0.5 (i.e., the −18 °C recollection interval is less than half of the 5 °C interval).
  #Otherwise (ratio ≥ 0.5), that rule yields FALSE (no freeze sensitivity by the ratio criterion).
  
  #can be across accessions**
  
  # Freeze sensitivity flags (GLOBAL baseline, within-storage)
  # =========================================================
  # Uses per_storage_gb_with_ci (accession×storage rows with CI flags).
  
  # Requires:
  #   - per_storage_gb_with_ci (from your by-storage GLOBAL-baseline pipeline)
  #   - out_dir_bystr_gb (output dir for by-storage GLOBAL-baseline)
  #   - The attributed comparison table:
  #       COMPARE_maxYear_vs_byStorage_GLOBALbaseline_PLUSstorage_ATTRIBUTED.csv
  # Libraries: dplyr, readr
  
  # Helper: safe max that returns NA if all values are NA
  safe_max <- function(x) {
    if (length(x) == 0 || all(is.na(x))) NA_real_ else max(x, na.rm = TRUE)
  }
  
  # ---- Build flags (Option B) ----
  freeze_flags_gb <- per_storage_gb_with_ci %>%
    dplyr::group_by(Family, TaxonName) %>%
    dplyr::summarise(
      R5   = safe_max(max_year_meeting_p70[StoreDryCode == "5C"]),
      R18  = safe_max(max_year_meeting_p70[StoreDryCode == "-18C"]),
      GLM5 = any(isTRUE(glmm_support_latest[StoreDryCode == "5C"]),    na.rm = TRUE),
      W5   = any(isTRUE(wilson_support_latest[StoreDryCode == "5C"]),  na.rm = TRUE),
      GLM18= any(isTRUE(glmm_support_latest[StoreDryCode == "-18C"]),  na.rm = TRUE),
      W18  = any(isTRUE(wilson_support_latest[StoreDryCode == "-18C"]),na.rm = TRUE),
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      have_5C  = is.finite(R5),
      have_18C = is.finite(R18),
      ci5      = dplyr::coalesce(GLM5, FALSE) | dplyr::coalesce(W5,  FALSE),
      ci18     = dplyr::coalesce(GLM18,FALSE) | dplyr::coalesce(W18, FALSE),
      
      # Ratio trigger unchanged
      #ratio_trigger = have_5C & have_18C & (R5 > 0) & ((R18 / R5) < 0.5), #old, does not include equal to, see Lobelia grayana edge case
      ratio_trigger = have_5C & have_18C & (R5 > 0) & ((R18 / R5) <= 0.5),
      
      
      # --- Option B: CI must favor 5C AND 5C must have the longer interval ---
      ci_trigger_balanced = (ci5 & !ci18) &
        (is.finite(R5) & is.finite(R18) & (R5 > R18)),
      
      flag_freeze_sensitive = dplyr::case_when(
        !have_5C | !have_18C ~ NA,                              # can't compare
        TRUE                 ~ (ratio_trigger | ci_trigger_balanced)
      ),
      
      reason = dplyr::case_when(
        !have_5C & !have_18C ~ "no 5C or -18C data",
        !have_5C             ~ "no 5C data",
        !have_18C            ~ "no -18C data",
        ratio_trigger        ~ sprintf("-18C interval (%.0f y) < 50%% of 5C (%.0f y)", R18, R5),
        ci_trigger_balanced  ~ "CI supports 5C at its latest; 5C interval > -18C",
        TRUE                 ~ "no evidence of freeze sensitivity"
      )
    ) %>%
    dplyr::select(Family, TaxonName,
                  R5, R18, GLM5, W5, GLM18, W18,
                  flag_freeze_sensitive, reason)
  
  # ---- Override NA → FALSE when species recommendation clearly comes from -18C only ----
  cmp_attr <- readr::read_csv(
    file.path(out_dir_bystr_gb, "COMPARE_maxYear_vs_byStorage_GLOBALbaseline_PLUSstorage_ATTRIBUTED.csv"),
    show_col_types = FALSE
  ) %>%
    dplyr::select(Family, TaxonName,
                  storage_for_species_interval, storage_for_species_years)
  
  freeze_flags_gb_overridden <- freeze_flags_gb %>%
    dplyr::left_join(cmp_attr, by = c("Family","TaxonName")) %>%
    dplyr::mutate(
      flag_freeze_sensitive = dplyr::case_when(
        is.na(flag_freeze_sensitive) &
          !is.na(storage_for_species_interval) &
          storage_for_species_interval == "-18C" ~ FALSE,
        TRUE ~ flag_freeze_sensitive
      ),
      reason = dplyr::case_when(
        (is.na(reason) | reason == "no 5C data") &
          !is.na(storage_for_species_interval) &
          storage_for_species_interval == "-18C" ~
          sprintf("only -18C data; species interval = %.0f y at -18C",
                  dplyr::coalesce(storage_for_species_years, R18)),
        TRUE ~ reason
      )
    ) %>%
    dplyr::mutate(reason = gsub("\u2212|\u2013|\u2014", "-", reason)) %>%  # Excel-safe dashes
    dplyr::select(Family, TaxonName,
                  R5, R18, GLM5, W5, GLM18, W18,
                  flag_freeze_sensitive, reason)
  
  # Write Excel-friendly CSV
  readr::write_excel_csv(
    freeze_flags_gb_overridden,
    file.path(out_dir_bystr_gb, "freeze_sensitivity_flags_GLOBALbaseline.csv")
  )
  
  
  
  # ==== Combine COMPARE...ATTRIBUTED with Freeze Flags ====
  library(dplyr)
  library(readr)
  
  # Input files (already produced earlier in your pipeline)
  cmp_path   <- file.path(out_dir_bystr_gb, "COMPARE_maxYear_vs_byStorage_GLOBALbaseline_PLUSstorage_ATTRIBUTED.csv")
  freeze_path<- file.path(out_dir_bystr_gb, "freeze_sensitivity_flags_GLOBALbaseline.csv")
  
  compare_tbl <- readr::read_csv(cmp_path, show_col_types = FALSE) %>%
    mutate(.row_order = dplyr::row_number())  # preserve original order
  
  freeze_tbl <- readr::read_csv(freeze_path, show_col_types = FALSE) %>%
    # keep only the columns you want to append
    dplyr::select(Family, TaxonName, 
                  flag_freeze_sensitive, reason)
  
  # Left-join so we only keep taxa present in the compare...attributed doc
  combined_tbl <- compare_tbl %>%
    dplyr::left_join(freeze_tbl, by = c("Family","TaxonName")) %>%
    dplyr::arrange(.row_order) %>%
    dplyr::select(-.row_order)
  
  # ---- Write Excel-friendly CSV (good for Excel open/import) ----
  out_csv <- file.path(out_dir_bystr_gb, 
                       "COMPARE_maxYear_vs_byStorage_GLOBALbaseline_PLUSstorage_ATTRIBUTED_WITH_FREEZE_FLAGS.csv")
  readr::write_excel_csv(combined_tbl, out_csv)
  
  # ---- Optional: Write real .xlsx workbook (requires writexl) ----
  # install.packages("writexl")  # if needed
  if (requireNamespace("writexl", quietly = TRUE)) {
    out_xlsx <- file.path(out_dir_bystr_gb, 
                          "COMPARE_maxYear_vs_byStorage_GLOBALbaseline_PLUSstorage_ATTRIBUTED_WITH_FREEZE_FLAGS.xlsx")
    writexl::write_xlsx(combined_tbl, out_xlsx)
  }
  
  
  ###CSV that takes the combined compare + freeze flag docs and drops the taxa with all NAs (column C thru P)
  
  # Input: the combined file you just created
  in_path <- file.path(
    out_dir_bystr_gb,
    "COMPARE_maxYear_vs_byStorage_GLOBALbaseline_PLUSstorage_ATTRIBUTED_WITH_FREEZE_FLAGS.csv"
  )
  
  # Read + keep original order
  tbl <- readr::read_csv(in_path, show_col_types = FALSE) %>%
    mutate(.row_order = row_number())
  
  # Columns C:P (by position)
  #cols_CtoP <- names(tbl)[3:16]
  cols_CtoP <- names(tbl)[intersect(3:16, seq_along(names(tbl)))]
  
  
  # Taxa with all-NA across C:P (to drop)
  dropped_taxa <- tbl %>%
    filter(if_all(all_of(cols_CtoP), ~ is.na(.))) %>%
    select(Family, TaxonName)
  
  # Keep rows where ANY of C:P is non-NA
  kept_tbl <- tbl %>%
    filter(if_any(all_of(cols_CtoP), ~ !is.na(.))) %>%
    arrange(.row_order) %>%
    select(-.row_order)
  
  # ---- Write Excel-friendly CSV
  out_csv <- file.path(
    out_dir_bystr_gb,
    "COMPARE_maxYear_vs_byStorage_GLOBALbaseline_PLUSstorage_ATTRIBUTED_WITH_FREEZE_FLAGS_NONA_CtoP.csv"
  )
  readr::write_excel_csv(kept_tbl, out_csv)
  
  # ---- Optional: XLSX (if writexl is available)
  if (requireNamespace("writexl", quietly = TRUE)) {
    writexl::write_xlsx(
      kept_tbl,
      file.path(
        out_dir_bystr_gb,
        "COMPARE_maxYear_vs_byStorage_GLOBALbaseline_PLUSstorage_ATTRIBUTED_WITH_FREEZE_FLAGS_NONA_CtoP.xlsx"
      )
    )
  }
  
  # (Optional) also save the dropped list for auditing
  readr::write_csv(
    dropped_taxa,
    file.path(out_dir_bystr_gb, "ATTRIBUTED_WITH_FREEZE_FLAGS_DROPPED_CtoP_allNA.csv")
  )
  
  message(sprintf(
    "Kept %d rows, dropped %d rows with all-NA in columns C:P.",
    nrow(kept_tbl), nrow(dropped_taxa)
  ))
  
  #### Predicted probability for additional (potential) supporting accessions
  # Will create a new compare sheet with extra columns after `supporting_accessions`
  
  margin_years <- 5
  eps <- 1e-8
  
  # ---- Load the current compare…attributed…freeze flags (NONA) sheet ----
  cmp_path <- file.path(
    out_dir_bystr_gb,
    "COMPARE_maxYear_vs_byStorage_GLOBALbaseline_PLUSstorage_ATTRIBUTED_WITH_FREEZE_FLAGS_NONA_CtoP.csv"
  )
  cmp <- readr::read_csv(cmp_path, show_col_types = FALSE) %>%
    dplyr::distinct(Family, TaxonName, .keep_all = TRUE)
  
  # ---- Build/reuse acc_pool_max (per accession, longest year meeting P70 across ANY storage) ----
  if (!exists("acc_pool_max")) {
    stopifnot(exists("baseline_global"))
    acc_years <- dat %>%
      dplyr::filter(!is.na(YearsDifference)) %>%
      dplyr::group_by(Family, TaxonName, AcquisitionNum) %>%
      dplyr::summarise(nyrs = dplyr::n_distinct(YearsDifference), .groups = "drop")
    
    acc_pool_max <- dat %>%
      dplyr::filter(!is.na(YearsDifference), !is.na(`%germin`)) %>%
      dplyr::left_join(baseline_global, by = c("Family","TaxonName","AcquisitionNum")) %>%
      dplyr::inner_join(acc_years %>% dplyr::filter(nyrs >= 2),
                        by = c("Family","TaxonName","AcquisitionNum")) %>%
      dplyr::filter(is.finite(baseline_year), is.finite(baseline_viab), baseline_viab > 0) %>%
      dplyr::group_by(Family, TaxonName, AcquisitionNum,
                      baseline_year, baseline_viab, threshold) %>%
      dplyr::summarise(
        max_year_meeting_p70 = {
          meet <- YearsDifference[`%germin` >= threshold]
          if (length(meet)) max(meet, na.rm = TRUE) else NA_real_
        },
        .groups = "drop"
      )
  }
  
  # ---- SIMPLE "within-margin" potential (storage-agnostic, excludes already-supporting) ----
  potential_simple <- acc_pool_max %>%
    dplyr::inner_join(
      cmp %>% dplyr::select(Family, TaxonName, recollection_interval_years) %>% dplyr::distinct(),
      by = c("Family","TaxonName")
    ) %>%
    dplyr::group_by(Family, TaxonName, recollection_interval_years) %>%
    dplyr::summarise(
      potentially_supporting_accessions = sum(
        !is.na(max_year_meeting_p70) &
          (max_year_meeting_p70 + margin_years >= recollection_interval_years) &
          (max_year_meeting_p70 + eps <  recollection_interval_years),
        na.rm = TRUE
      ),
      .groups = "drop"
    )
  
  # ---- GLM-based potential at species interval (per accession; any storage can qualify) ----
  glm_probe_one_accession <- function(fam, sp, acc, thr, t_species) {
    sub_all <- collapse_by_year_storage(dat, fam, sp, acc, strategy = "max") %>%
      dplyr::mutate(
        `%germin` = as.numeric(`%germin`),
        YearsDifference = as.numeric(YearsDifference),
        nongerm = `Number sown` - `Number germin`
      )
    
    # guardrails
    if (!nrow(sub_all) || is.na(thr) || is.na(t_species)) {
      return(tibble::tibble(
        pred_best = NA_real_, lo_best = NA_real_, had_any_model = FALSE
      ))
    }
    
    out <- sub_all %>%
      dplyr::group_by(StoreDryCode) %>%
      dplyr::group_modify(~{
        dd <- .x
        if (nrow(dd) < 3 || dplyr::n_distinct(dd$YearsDifference) < 2) {
          return(tibble::tibble(pred = NA_real_, lo = NA_real_, ok = FALSE))
        }
        m <- try(fit_probit_robust(dd), silent = TRUE)
        if (inherits(m, "try-error")) {
          return(tibble::tibble(pred = NA_real_, lo = NA_real_, ok = FALSE))
        }
        
        pr <- try(predict_prob_ci(m, t_species), silent = TRUE)
        if (inherits(pr, "try-error") || is.null(pr)) {
          return(tibble::tibble(pred = NA_real_, lo = NA_real_, ok = FALSE))
        }
        
        # optional one-time sanity peek at return signature
        if (!exists(".printed_ppc_sig")) {
          .printed_ppc_sig <<- TRUE
          message("predict_prob_ci() example output: ",
                  paste0(names(pr), "=", round(as.numeric(pr), 3), collapse=", "))
        }
        
        # be agnostic to names: use positions
        pr <- as.numeric(pr)
        if (!length(pr) || !is.finite(pr[1])) {
          return(tibble::tibble(pred = NA_real_, lo = NA_real_, ok = FALSE))
        }
        pred01 <- pr[1]
        lo01   <- if (length(pr) >= 2 && is.finite(pr[2])) pr[2] else NA_real_
        
        # clamp to [0,1] and convert to %
        pred01 <- min(max(pred01, 0), 1)
        lo01   <- if (is.na(lo01)) NA_real_ else min(max(lo01, 0), 1)
        
        tibble::tibble(pred = pred01 * 100, lo = lo01 * 100, ok = TRUE)
      }) %>%
      dplyr::ungroup()
    
    usable <- dplyr::filter(out, ok)
    if (!nrow(usable)) {
      return(tibble::tibble(
        pred_best = NA_real_, lo_best = NA_real_, had_any_model = FALSE
      ))
    }
    
    safe_max <- function(x) if (length(x) == 0 || all(is.na(x))) NA_real_ else max(x, na.rm = TRUE)
    
    tibble::tibble(
      pred_best     = safe_max(usable$pred),
      lo_best       = safe_max(usable$lo),
      had_any_model = TRUE
    )
  }
  
  # Build per-accession GLM predictions at the species interval
  glm_pred_tbl <- acc_pool_max %>%
    dplyr::inner_join(
      cmp %>% dplyr::select(Family, TaxonName, recollection_interval_years) %>% dplyr::distinct(),
      by = c("Family","TaxonName")
    ) %>%
    dplyr::select(Family, TaxonName, AcquisitionNum, threshold, recollection_interval_years) %>%
    dplyr::distinct() %>%
    dplyr::group_by(Family, TaxonName, AcquisitionNum) %>%
    dplyr::group_modify(~{
      res <- glm_probe_one_accession(
        fam = .y$Family,
        sp  = .y$TaxonName,
        acc = .y$AcquisitionNum,
        thr = .x$threshold[1],
        t_species = .x$recollection_interval_years[1]
      )
      dplyr::select(res, pred_best, lo_best, had_any_model)
    }) %>%
    dplyr::ungroup()
  
  # Determine which accessions are ALREADY supporting (exclude from “potential”)
  support_flags <- acc_pool_max %>%
    dplyr::inner_join(
      cmp %>% dplyr::select(Family, TaxonName, recollection_interval_years) %>% dplyr::distinct(),
      by = c("Family","TaxonName")
    ) %>%
    dplyr::mutate(is_supporting_at_species =
                    !is.na(max_year_meeting_p70) &
                    (max_year_meeting_p70 + eps >= recollection_interval_years)) %>%
    dplyr::select(Family, TaxonName, AcquisitionNum, recollection_interval_years,
                  is_supporting_at_species, threshold)
  
  # GLM-based potential counts (exclude already supporting)
  # ---- Accession-level model flags, then species-level counts ----
  acc_model_flags <- support_flags %>%                 # accession-level keys + threshold + support flag
    dplyr::left_join(glm_pred_tbl, by = c("Family","TaxonName","AcquisitionNum")) %>%
    dplyr::mutate(
      had_any_model = dplyr::coalesce(had_any_model, FALSE),
      ge_point = !is_supporting_at_species & had_any_model & !is.na(pred_best) & (pred_best >= threshold),
      ge_ci    = !is_supporting_at_species & had_any_model & !is.na(lo_best)   & (lo_best   >= threshold)
    ) %>%
    dplyr::select(Family, TaxonName, AcquisitionNum, recollection_interval_years,
                  ge_point, ge_ci)
  
  glm_potential <- acc_model_flags %>%
    dplyr::group_by(Family, TaxonName, recollection_interval_years) %>%
    dplyr::summarise(
      model_potential_accessions    = dplyr::n_distinct(AcquisitionNum[ ge_point ]),
      model_ci_potential_accessions = dplyr::n_distinct(AcquisitionNum[ ge_ci ]),
      .groups = "drop"
    )
  
  
  # ---- Assemble main table (insert new columns after supporting_accessions) ----
  cmp_with_potential <- cmp %>%
    dplyr::left_join(potential_simple, by = c("Family","TaxonName","recollection_interval_years")) %>%
    dplyr::left_join(glm_potential,   by = c("Family","TaxonName","recollection_interval_years")) %>%
    dplyr::mutate(
      potentially_supporting_accessions = as.integer(dplyr::coalesce(potentially_supporting_accessions, 0L)),
      model_potential_accessions        = as.integer(dplyr::coalesce(model_potential_accessions, 0L)),
      model_ci_potential_accessions     = as.integer(dplyr::coalesce(model_ci_potential_accessions, 0L))
    ) %>%
    dplyr::relocate(potentially_supporting_accessions, .after = supporting_accessions) %>%
    dplyr::relocate(model_potential_accessions,        .after = potentially_supporting_accessions) %>%
    dplyr::relocate(model_ci_potential_accessions,     .after = model_potential_accessions) %>%
    dplyr::distinct(Family, TaxonName, .keep_all = TRUE)
  
  # ---- Union + disjoint breakdown of potential accessions (per species) ----
  pot_sets <- acc_pool_max %>%
    dplyr::select(Family, TaxonName, AcquisitionNum, max_year_meeting_p70, threshold) %>%
    dplyr::inner_join(
      cmp_with_potential %>% dplyr::select(Family, TaxonName, recollection_interval_years) %>% dplyr::distinct(),
      by = c("Family","TaxonName")
    ) %>%
    dplyr::left_join(glm_pred_tbl, by = c("Family","TaxonName","AcquisitionNum")) %>%
    dplyr::mutate(
      had_any_model = dplyr::coalesce(had_any_model, FALSE),
      is_supporting = !is.na(max_year_meeting_p70) & (max_year_meeting_p70 + eps >= recollection_interval_years),
      pot_simple    = !is_supporting &
        !is.na(max_year_meeting_p70) &
        (max_year_meeting_p70 + margin_years >= recollection_interval_years) &
        (max_year_meeting_p70 + eps <  recollection_interval_years),
      pot_model     = !is_supporting & had_any_model & !is.na(pred_best) & (pred_best >= threshold),
      pot_model_ci  = !is_supporting & had_any_model & !is.na(lo_best)   & (lo_best   >= threshold)
    ) %>%
    dplyr::group_by(Family, TaxonName, recollection_interval_years) %>%
    dplyr::summarise(
      potential_union       = dplyr::n_distinct(AcquisitionNum[ pot_simple | pot_model | pot_model_ci ]),
      potential_simple_only = dplyr::n_distinct(AcquisitionNum[ pot_simple & !pot_model & !pot_model_ci ]),
      potential_model_only  = dplyr::n_distinct(AcquisitionNum[ pot_model  & !pot_simple & !pot_model_ci ]),
      potential_ci_only     = dplyr::n_distinct(AcquisitionNum[ pot_model_ci & !pot_simple & !pot_model ]),
      potential_overlap     = dplyr::n_distinct(AcquisitionNum[
        (pot_simple & pot_model) |
          (pot_simple & pot_model_ci) |
          (pot_model & pot_model_ci)
      ]),
      .groups = "drop"
    )
  
  cmp_with_potential <- cmp_with_potential %>%
    dplyr::left_join(pot_sets, by = c("Family","TaxonName","recollection_interval_years")) %>%
    dplyr::mutate(
      potential_union         = as.integer(dplyr::coalesce(potential_union, 0L)),
      potential_simple_only   = as.integer(dplyr::coalesce(potential_simple_only, 0L)),
      potential_model_only    = as.integer(dplyr::coalesce(potential_model_only, 0L)),
      potential_ci_only       = as.integer(dplyr::coalesce(potential_ci_only, 0L)),
      potential_overlap       = as.integer(dplyr::coalesce(potential_overlap, 0L))
    ) %>%
    dplyr::relocate(
      potential_union, potential_simple_only, potential_model_only, potential_ci_only, potential_overlap,
      .after = model_ci_potential_accessions
    ) %>%
    dplyr::distinct(Family, TaxonName, .keep_all = TRUE)
  
  # ---- Sanity checks (optional) ----
  stopifnot(
    all(cmp_with_potential$potential_union >= 0 | is.na(cmp_with_potential$potential_union)),
    all(cmp_with_potential$supporting_accessions + cmp_with_potential$potential_union <= cmp_with_potential$total_accessions |
          is.na(cmp_with_potential$total_accessions))
  )
  
  # ---- Write output ----
  out_path <- file.path(
    out_dir_bystr_gb,
    "COMPARE_maxYear_vs_byStorage_GLOBALbaseline_PLUSstorage_ATTRIBUTED_WITH_FREEZE_FLAGS_NONA_CtoP_WITH_POTENTIAL_GLM.csv"
  )
  readr::write_csv(cmp_with_potential, out_path)
  message("Wrote: ", out_path)
  
  
  
  ##Audit
  # Export contributor accession IDs per species/bucket (+ union) to CSV
  contributors_out <- file.path(
    out_dir_bystr_gb,
    "POTENTIAL_support_contributors_BY_SPECIES.csv"
  )
  
  # Build a long table of accession-level bucket membership
  contrib_long <- acc_pool_max %>%
    dplyr::select(Family, TaxonName, AcquisitionNum, max_year_meeting_p70, threshold) %>%
    dplyr::inner_join(
      cmp_with_potential %>% dplyr::select(Family, TaxonName, recollection_interval_years) %>% dplyr::distinct(),
      by = c("Family","TaxonName")
    ) %>%
    dplyr::left_join(glm_pred_tbl, by = c("Family","TaxonName","AcquisitionNum")) %>%
    dplyr::mutate(
      had_any_model = dplyr::coalesce(had_any_model, FALSE),
      is_supporting = !is.na(max_year_meeting_p70) & (max_year_meeting_p70 + eps >= recollection_interval_years),
      pot_simple    = !is_supporting &
        !is.na(max_year_meeting_p70) &
        (max_year_meeting_p70 + margin_years >= recollection_interval_years) &
        (max_year_meeting_p70 + eps <  recollection_interval_years),
      pot_model     = !is_supporting & had_any_model & !is.na(pred_best) & (pred_best >= threshold),
      pot_model_ci  = !is_supporting & had_any_model & !is.na(lo_best)   & (lo_best   >= threshold),
      which_bucket  = dplyr::case_when(
        pot_simple & !pot_model & !pot_model_ci ~ "simple_only",
        pot_model  & !pot_simple & !pot_model_ci ~ "model_only",
        pot_model_ci & !pot_simple & !pot_model ~ "ci_only",
        (pot_simple + pot_model + pot_model_ci) >= 2 ~ "overlap",
        TRUE ~ NA_character_
      ),
      any_potential = (pot_simple | pot_model | pot_model_ci)
    ) %>%
    dplyr::filter(any_potential) %>%
    dplyr::select(Family, TaxonName, recollection_interval_years, AcquisitionNum, which_bucket, any_potential)
  
  # Disjoint bucket IDs and counts
  bucket_ids <- contrib_long %>%
    dplyr::filter(!is.na(which_bucket)) %>%
    dplyr::group_by(Family, TaxonName, recollection_interval_years, which_bucket) %>%
    dplyr::summarise(
      ids = paste(sort(unique(AcquisitionNum)), collapse = "; "),
      n   = dplyr::n_distinct(AcquisitionNum),
      .groups = "drop"
    ) %>%
    tidyr::pivot_wider(
      names_from = which_bucket,
      values_from = c(ids, n),
      values_fill = list(ids = "", n = 0)
    )
  
  # Union IDs and counts (any potential method)
  union_ids <- contrib_long %>%
    dplyr::group_by(Family, TaxonName, recollection_interval_years) %>%
    dplyr::summarise(
      ids_union = paste(sort(unique(AcquisitionNum)), collapse = "; "),
      n_union   = dplyr::n_distinct(AcquisitionNum),
      .groups = "drop"
    )
  
  # Combine and write
  contributors_by_species <- union_ids %>%
    dplyr::left_join(bucket_ids, by = c("Family","TaxonName","recollection_interval_years")) %>%
    dplyr::arrange(Family, TaxonName)
  
  readr::write_csv(contributors_by_species, contributors_out)
  message("Wrote: ", contributors_out)
  
  
  # 6) Plotting function (by storage, GLOBAL baseline shown in subtitle)
  # ========= OVERLAY PLOTS: one figure per species × accession (multi-storage) =========
  # - Uses GLOBAL baseline (earliest-year highest % across all storages within accession)
  # - Overlays lines/points for each storage (Initial included)
  # - Marks: circle = global baseline point; triangle = per-storage "latest ≥ P70" point
  # - Only creates a plot if the accession has ≥2 storages supporting its storage-specific interval
  
  # ---- Overlay plots (GLOBAL baseline) ----
  library(dplyr)
  library(ggplot2)
  library(RColorBrewer)
  library(purrr)
  
  #Before plotting, make sure all storage designations are the exact same 
  #see raw data - distinct counts and values 
  dplyr::count(dat, StoreDryCode, sort = TRUE)
  
  #spot oddities
  library(stringr)
  
  raw_vals <- unique(dat$StoreDryCode)
  
  probe <- tibble(
    raw = raw_vals,
    has_leading_or_trailing_space = str_detect(raw, "^\\s|\\s$"),
    has_unicode_dash = str_detect(raw, "[\u2212\u2012\u2013\u2014]"),  # −, ‒, –, —
    has_degree_sign = str_detect(raw, "\u00B0"),
    has_space_inside = str_detect(raw, "\\s"),
    codepoints = vapply(raw_vals, function(s) paste(sprintf("\\u%04X", utf8ToInt(paste0(s))), collapse=" "), "")
  )
  
  probe
  
  
  #define safe normalizer (if needed)
  normalize_storage <- function(x) {
    x <- as.character(x)
    x <- stringr::str_trim(x)
    
    # unify all dash-like characters to ASCII hyphen
    x <- stringr::str_replace_all(x, "[\u2212\u2012\u2013\u2014]", "-")
    
    # drop degree signs, dots, and all whitespace
    x <- stringr::str_replace_all(x, "[\u00B0\\.\\s]", "")
    
    # uppercase
    x <- toupper(x)
    
    # common pretty spellings like "-18°C" or "-18 C" will now be "-18C"
    x
  }
  
  
  #check how raw values collapse to normalized values
  norm_map <- dat %>%
    mutate(StoreDryCode_norm = normalize_storage(StoreDryCode)) %>%
    count(StoreDryCode, StoreDryCode_norm, sort = TRUE)
  
  norm_map
  
  
  
  
  
  ###With GLM stats**** (only run this chunk or the chunk below, not both)      <- will need to swap code from GlobalBaseline script back in
  # ========= OVERLAY PLOTS (GLOBAL baseline) — drop-in replacement =========
  # Draw all storages per accession (except "Initial"), show global baseline & latest ≥ P70 markers
  
  # Guardrail: only allow these storage labels in plots
  ALLOWED_STORAGES <- c("-18C", "5C", "Ambient", "Initial")
  bad <- setdiff(unique(na.omit(dat$StoreDryCode)), ALLOWED_STORAGES)
  if (length(bad)) {
    stop(sprintf(
      "Unexpected StoreDryCode(s): %s\nPlease fix these in the data before plotting.",
      paste(sort(bad), collapse = ", ")
    ))
  }
  
  plots_dir_overlays <- file.path(out_dir_bystr_gb, "p70_plots_overlays_GLOBALbaseline")
  dir.create(plots_dir_overlays, showWarnings = FALSE, recursive = TRUE)
  
  plot_accession_overlay_gb <- function(df, acc_rows) {
    fam <- acc_rows$Family[1]
    sp  <- acc_rows$TaxonName[1]
    acc <- acc_rows$AcquisitionNum[1]
    
    base_year <- acc_rows$baseline_year[1]
    base_viab <- acc_rows$baseline_viab[1]
    thr       <- acc_rows$threshold[1]
    
    if (is.na(thr) || thr <= 0 || is.na(base_year) || is.na(base_viab) || base_viab <= 0) {
      return(invisible(NULL))
    }
    
    # Draw ALL storages (except Initial)
    stor_list <- dat %>%
      dplyr::filter(Family == fam, TaxonName == sp, AcquisitionNum == acc) %>%
      dplyr::filter(!is.na(YearsDifference), !is.na(`%germin`)) %>%
      dplyr::pull(StoreDryCode) %>% unique() %>% setdiff("Initial")
    if (!length(stor_list)) return(invisible(NULL))
    
    pieces <- lapply(stor_list, function(stor) {
      collapse_by_year_storage(df, fam, sp, acc, strategy = "max") %>%
        dplyr::filter(StoreDryCode == stor) %>%
        dplyr::mutate(
          `%germin`       = as.numeric(`%germin`),
          YearsDifference = as.numeric(YearsDifference),
          `Number sown`   = as.numeric(`Number sown`),
          `Number germin` = as.numeric(`Number germin`),
          nongerm         = `Number sown` - `Number germin`,
          prop            = pmin(pmax(`%germin` / 100, 0), 1)  # 0–1 for GLM
        ) %>%
        dplyr::arrange(YearsDifference)
    })
    sub_all <- dplyr::bind_rows(pieces)
    if (!nrow(sub_all)) return(invisible(NULL))
    
    # Consistent colors/order
    storage_levels <- c("-18C", "5C", "Ambient")
    sub_all$StoreDryCode <- factor(sub_all$StoreDryCode, levels = storage_levels)
    storage_colors <- c("-18C" = "#1b9e77", "5C" = "#d95f02", "Ambient" = "#7570b3")
    
    # Latest ≥ P70 join uses StoreDryCode
    latest_tbl <- acc_rows %>% dplyr::select(StoreDryCode, max_year_meeting_p70)
    sub_all <- sub_all %>%
      dplyr::left_join(latest_tbl, by = "StoreDryCode") %>%
      dplyr::mutate(
        is_latest_ok = !is.na(max_year_meeting_p70) &
          (YearsDifference == max_year_meeting_p70) &
          (`%germin` >= thr)
      )
    
    # Baseline marker (from scalars)
    baseline_df <- data.frame(YearsDifference = base_year, g = base_viab)
    
    # GLM eligibility and caption
    elig_glm <- sub_all %>%
      dplyr::group_by(StoreDryCode) %>%
      dplyr::summarise(
        n    = dplyr::n(),
        nyrs = dplyr::n_distinct(YearsDifference),
        .groups = "drop"
      ) %>%
      dplyr::filter(n >= 3, nyrs >= 2) %>%
      dplyr::pull(StoreDryCode) %>% as.character() %>% sort()
    
    glm_caption <- NULL
    if (length(elig_glm)) {
      out_lines <- list()
      for (st in elig_glm) {
        sub_st <- sub_all[sub_all$StoreDryCode == st, ]
        m <- try(fit_probit_robust(sub_st), silent = TRUE)
        if (!inherits(m, "try-error")) {
          td <- broom::tidy(m)
          slope <- td$estimate[td$term == "YearsDifference"]
          pval  <- td$p.value[td$term == "YearsDifference"]
          nobs  <- nrow(model.frame(m))
          out_lines[[length(out_lines)+1]] <- sprintf("%s=%.3f (p=%.3g, n=%d)", st, slope, pval, nobs)
        } else {
          out_lines[[length(out_lines)+1]] <- sprintf("%s=n/a", st)
        }
      }
      glm_caption <- paste0("Probit slope \u03B21 (per storage): ", paste(out_lines, collapse = "; "))
    }
    
    storages_str <- paste(sort(unique(as.character(sub_all$StoreDryCode))), collapse = " \u00B7 ")
    
    p <- ggplot(sub_all, aes(x = YearsDifference, y = prop * 100, color = StoreDryCode)) +
      { if (length(elig_glm))
        geom_smooth(
          data = dplyr::filter(sub_all, StoreDryCode %in% elig_glm),
          aes(
            x = YearsDifference,
            y = prop,                 # fit on 0–1 (valid for binomial)
            group = StoreDryCode,
            color = StoreDryCode,
            weight = `Number sown`    # optional: give more weight to larger tests
          ),
          method = "glm",
          method.args = list(family = binomial(link = "probit")),
          se = TRUE, alpha = 0.20, linewidth = 0.8,
          inherit.aes = FALSE
        )
      } +
      geom_line(aes(group = StoreDryCode), linewidth = 0.8, alpha = 0.9) +
      geom_point(size = 2.6) +
      geom_hline(yintercept = thr, linetype = "dashed", linewidth = 0.7, color = "grey30") +
      annotate("text", x = Inf, y = thr, hjust = 1.02, vjust = -0.5,
               label = paste0("P70 (global) = ", round(thr, 1), "%"),
               size = 3.3, color = "grey30") +
      # Markers
      geom_point(data = baseline_df,
                 aes(x = YearsDifference, y = g, shape = "Baseline"),
                 inherit.aes = FALSE,
                 size = 3.6, stroke = 1.1, fill = "white", color = "black") +
      geom_point(data = dplyr::filter(sub_all, is_latest_ok),
                 aes(x = YearsDifference, y = `%germin`, shape = "Latest \u2265 P70"),
                 inherit.aes = FALSE,
                 size = 3.6, stroke = 1.0, fill = "grey85", color = "black") +
      scale_y_continuous(limits = c(0, 100), expand = expansion(mult = c(0.02, 0.05))) +
      scale_color_manual(values = storage_colors, name = "Storage", drop = FALSE) +
      scale_shape_manual(values = c("Baseline" = 21, "Latest \u2265 P70" = 24),
                         name = "Markers") +
      labs(
        title = paste0(sp, " \u2014 ", acc),
        subtitle = paste0(
          "GLOBAL baseline: ", round(base_viab, 1), "% at year ", base_year,
          " | Storages: ", storages_str,
          " | Triangles = latest \u2265 P70 (per storage)"
        ),
        x = "Years since collection", y = "Percent germination",
        caption = glm_caption
      ) +
      theme_bw(base_size = 12) +
      theme(
        panel.grid.minor = element_blank(),
        legend.position  = "right",
        legend.title     = element_text(face = "bold"),
        plot.title       = element_text(face = "bold"),
        plot.subtitle    = element_text(color = "grey30")
      )
    
    outfile <- file.path(
      plots_dir_overlays,
      paste0(gsub("[^A-Za-z0-9]+","_", sp), "_", acc, "_OVERLAY.png")
    )
    ggsave(outfile, plot = p, width = 9, height = 5.6, dpi = 220)
    invisible(outfile)
  }
  
  # Build accession groups (supporting rows, and ≥2 distinct years overall)
  acc_groups <- support_flags_bystr_gb %>%
    dplyr::filter(supports_storage_interval) %>%
    dplyr::group_by(Family, TaxonName, AcquisitionNum) %>%
    dplyr::group_modify(~{
      yrs <- dat %>%
        dplyr::filter(Family == .y$Family,
                      TaxonName == .y$TaxonName,
                      AcquisitionNum == .y$AcquisitionNum) %>%
        dplyr::pull(YearsDifference) %>% unique()
      if (length(yrs) < 2) dplyr::slice_head(.x, n = 0) else .x
    }) %>%
    dplyr::ungroup() %>%
    dplyr::group_by(Family, TaxonName, AcquisitionNum) %>%
    dplyr::group_split()
  
  invisible(lapply(acc_groups, function(g) plot_accession_overlay_gb(dat, g)))
  message("Overlay plots saved to: ", plots_dir_overlays)
  
  
  
  
  
  # ---- GLM table for accession×storage series (unchanged) ----
  glm_rows_bystr_gb <- list(); skips_bystr_gb <- list()
  targets_bystr_gb <- support_flags_bystr_gb %>%
    dplyr::filter(supports_storage_interval) %>%
    dplyr::select(Family, TaxonName, AcquisitionNum, StoreDryCode,
                  baseline_year, baseline_viab, threshold, max_year_meeting_p70)
  
  for (i in seq_len(nrow(targets_bystr_gb))) {
    r <- targets_bystr_gb[i, ]
    fam  <- r$Family; sp <- r$TaxonName; acc <- r$AcquisitionNum; stor <- r$StoreDryCode
    
    sub <- collapse_by_year_storage(dat, fam, sp, acc, strategy = "max") %>%
      dplyr::filter(StoreDryCode == stor) %>%
      dplyr::mutate(
        `%germin`       = as.numeric(`%germin`),
        YearsDifference = as.numeric(YearsDifference),
        nongerm         = `Number sown` - `Number germin`
      )
    
    if (nrow(sub) < 3 || length(unique(sub$YearsDifference)) < 2) {
      skips_bystr_gb[[length(skips_bystr_gb)+1]] <-
        data.frame(Family=fam, TaxonName=sp, AcquisitionNum=acc,
                   StoreDryCode=stor, reason=sprintf("n=%d or too few distinct years", nrow(sub)))
      next
    }
    
    m <- try(fit_probit_robust(sub), silent = TRUE)
    if (inherits(m, "try-error")) {
      skips_bystr_gb[[length(skips_bystr_gb)+1]] <-
        data.frame(Family=fam, TaxonName=sp, AcquisitionNum=acc,
                   StoreDryCode=stor, reason="robust GLM error")
    } else {
      td <- broom::tidy(m); gl <- broom::glance(m)
      td$Family <- fam; td$TaxonName <- sp; td$AcquisitionNum <- acc; td$StoreDryCode <- stor
      td$n_obs <- nrow(model.frame(m)); td$AIC <- gl$AIC; td$BIC <- gl$BIC
      td$deviance <- gl$deviance; td$df_residual <- gl$df.residual
      glm_rows_bystr_gb[[length(glm_rows_bystr_gb)+1]] <- td
    }
  }
  
  if (length(glm_rows_bystr_gb)) readr::write_csv(dplyr::bind_rows(glm_rows_bystr_gb),
                                                  file.path(out_dir_bystr_gb, "p70_glm_per_accession_by_storage_GLOBALbaseline.csv"))
  if (length(skips_bystr_gb)) readr::write_csv(dplyr::bind_rows(skips_bystr_gb),
                                               file.path(out_dir_bystr_gb, "p70_glm_skipped_accessions_by_storage_GLOBALbaseline.csv"))
  
  message("Done.\n- By-storage (GLOBAL baseline) tables & plots: ", out_dir_bystr_gb)
  
  
  
  
  ####OR
  
  
  
  
  ### With GLM stats (run this OR the non-GLM version, not both)
  #This version defines predictor tables (union column)
  
  # ========= OVERLAY PLOTS (GLOBAL baseline) — drop-in replacement =========
  
  ALLOWED_STORAGES <- c("-18C", "5C", "Ambient", "Initial")
  bad <- setdiff(unique(na.omit(dat$StoreDryCode)), ALLOWED_STORAGES)
  if (length(bad)) {
    stop(sprintf(
      "Unexpected StoreDryCode(s): %s\nPlease fix these in the data before plotting.",
      paste(sort(bad), collapse = ", ")
    ))
  }
  
  plots_dir_overlays <- file.path(out_dir_bystr_gb, "p70_plots_overlays_GLOBALbaseline")
  dir.create(plots_dir_overlays, showWarnings = FALSE, recursive = TRUE)
  
  plot_accession_overlay_gb <- function(df, acc_rows) {
    fam <- acc_rows$Family[1]
    sp  <- acc_rows$TaxonName[1]
    acc <- acc_rows$AcquisitionNum[1]
    
    # Global baseline scalars for this accession
    base_year <- acc_rows$baseline_year[1]
    base_viab <- acc_rows$baseline_viab[1]
    thr       <- acc_rows$threshold[1]
    if (is.na(thr) || thr <= 0 || is.na(base_year) || is.na(base_viab) || base_viab <= 0) {
      return(invisible(NULL))
    }
    
    # Species recollection interval (used in compare sheet)
    t_species <- cmp %>%
      dplyr::filter(Family == fam, TaxonName == sp) %>%
      dplyr::slice(1) %>%
      dplyr::pull(recollection_interval_years)
    species_line <- if (is.finite(t_species)) {
      geom_vline(xintercept = t_species, linetype = "dotted", linewidth = 0.7, color = "grey40")
    } else NULL
    
    # Storages to draw (exclude "Initial")
    stor_list <- df %>%
      dplyr::filter(Family == fam, TaxonName == sp, AcquisitionNum == acc) %>%
      dplyr::filter(!is.na(YearsDifference), !is.na(`%germin`)) %>%
      dplyr::pull(StoreDryCode) %>% unique() %>% setdiff("Initial")
    if (!length(stor_list)) return(invisible(NULL))
    
    # Collapse by year per storage
    pieces <- lapply(stor_list, function(stor) {
      collapse_by_year_storage(df, fam, sp, acc, strategy = "max") %>%
        dplyr::filter(StoreDryCode == stor) %>%
        dplyr::mutate(
          `%germin`       = as.numeric(`%germin`),
          YearsDifference = as.numeric(YearsDifference),
          nongerm         = `Number sown` - `Number germin`,
          prop            = pmin(pmax(`%germin` / 100, 0), 1)  # 0..1 for modeling
        ) %>%
        dplyr::arrange(YearsDifference)
    })
    sub_all <- dplyr::bind_rows(pieces)
    if (!nrow(sub_all)) return(invisible(NULL))
    
    # Consistent colors/order across plots
    storage_levels <- c("-18C", "5C", "Ambient")
    sub_all$StoreDryCode <- factor(sub_all$StoreDryCode, levels = storage_levels)
    storage_colors <- c("-18C" = "#1b9e77", "5C" = "#d95f02", "Ambient" = "#7570b3")
    
    # Latest ≥ P70 markers (triangles)
    latest_tbl <- acc_rows %>% dplyr::select(StoreDryCode, max_year_meeting_p70)
    sub_all <- sub_all %>%
      dplyr::left_join(latest_tbl, by = "StoreDryCode") %>%
      dplyr::mutate(
        is_latest_ok = !is.na(max_year_meeting_p70) &
          YearsDifference == max_year_meeting_p70 &
          `%germin` >= thr
      )
    
    # Baseline marker (drawn from scalars to avoid aes issues)
    baseline_df <- data.frame(YearsDifference = base_year, g = base_viab)
    
    # Which storages have enough data for a GLM?
    elig_glm <- sub_all %>%
      dplyr::group_by(StoreDryCode) %>%
      dplyr::summarise(n = dplyr::n(),
                       nyrs = dplyr::n_distinct(YearsDifference),
                       .groups = "drop") %>%
      dplyr::filter(n >= 3, nyrs >= 2) %>%
      dplyr::pull(StoreDryCode) %>% as.character() %>% sort()
    
    # ---- custom probit smooths on 0–100 scale (replaces geom_smooth to avoid warnings) ----
    smooth_df <- NULL
    if (length(elig_glm)) {
      smooth_df <- sub_all %>%
        dplyr::filter(StoreDryCode %in% elig_glm) %>%
        dplyr::group_by(StoreDryCode) %>%
        dplyr::group_modify(~{
          dd <- .x
          m <- try(fit_probit_robust(dd), silent = TRUE)
          if (inherits(m, "try-error")) return(tibble::tibble())
          xs <- seq(min(dd$YearsDifference, na.rm = TRUE),
                    max(dd$YearsDifference, na.rm = TRUE),
                    length.out = 120)
          p  <- predict(m, newdata = data.frame(YearsDifference = xs), type = "response")
          # IMPORTANT: do NOT return the grouping var here; group_modify will add it.
          tibble::tibble(
            YearsDifference = xs,
            fit = pmin(pmax(p * 100, 0), 100)
          )
        }) %>%
        dplyr::ungroup()
    }
    
    # ---- per-storage prediction at the species interval (diamonds + CI) ----
    pred_tbl <- NULL
    if (is.finite(t_species) && length(elig_glm)) {
      pred_tbl <- sub_all %>%
        dplyr::filter(StoreDryCode %in% elig_glm) %>%
        dplyr::group_by(StoreDryCode) %>%
        dplyr::group_modify(~{
          dd <- .x
          m <- try(fit_probit_robust(dd), silent = TRUE)
          if (inherits(m, "try-error")) {
            return(tibble::tibble(pred = NA_real_, lo = NA_real_, hi = NA_real_))
          }
          pr <- try(predict_prob_ci(m, t_species), silent = TRUE) # ~ c(fit, lo, hi) in [0,1]
          if (inherits(pr, "try-error") || is.null(pr)) {
            return(tibble::tibble(pred = NA_real_, lo = NA_real_, hi = NA_real_))
          }
          pr <- as.numeric(pr); pr <- pmin(pmax(pr, 0), 1)
          tibble::tibble(
            pred = pr[1]*100,
            lo   = if (length(pr)>=2) pr[2]*100 else NA_real_,
            hi   = if (length(pr)>=3) pr[3]*100 else NA_real_
          )
        }) %>% dplyr::ungroup() %>%
        dplyr::mutate(pred = pmin(pmax(pred, 0), 100),
                      lo   = ifelse(is.na(lo), NA_real_, pmin(pmax(lo, 0), 100)),
                      hi   = ifelse(is.na(hi), NA_real_, pmin(pmax(hi, 0), 100)))
    }
    
    pred_point_layer <- if (!is.null(pred_tbl) && any(is.finite(pred_tbl$pred))) {
      geom_point(
        data = dplyr::mutate(pred_tbl, x = t_species),
        aes(x = x, y = pred, color = StoreDryCode, shape = "Model @ species interval"),
        inherit.aes = FALSE, size = 3.2, stroke = 0.9
      )
    } else NULL
    
    pred_ci_layer <- if (!is.null(pred_tbl) && any(is.finite(pred_tbl$lo) & is.finite(pred_tbl$hi))) {
      geom_errorbar(
        data = dplyr::mutate(pred_tbl, x = t_species),
        aes(x = x, ymin = lo, ymax = hi, color = StoreDryCode),
        inherit.aes = FALSE, width = 0.2, linewidth = 0.7, alpha = 0.6
      )
    } else NULL
    
    # Caption with per-storage β1
    glm_caption <- NULL
    if (length(elig_glm)) {
      out_lines <- list()
      for (st in elig_glm) {
        sub_st <- sub_all[sub_all$StoreDryCode == st, ]
        m <- try(fit_probit_robust(sub_st), silent = TRUE)
        if (!inherits(m, "try-error")) {
          td <- broom::tidy(m)
          slope <- td$estimate[td$term == "YearsDifference"]
          pval  <- td$p.value[td$term == "YearsDifference"]
          nobs  <- nrow(model.frame(m))
          out_lines[[length(out_lines)+1]] <- sprintf("%s=%.3f (p=%.3g, n=%d)", st, slope, pval, nobs)
        } else {
          out_lines[[length(out_lines)+1]] <- sprintf("%s=n/a", st)
        }
      }
      glm_caption <- paste0("Probit slope β1 (per storage): ", paste(out_lines, collapse = "; "))
    }
    
    storages_str <- paste(sort(unique(as.character(sub_all$StoreDryCode))), collapse = " · ")
    
    p <- ggplot(sub_all, aes(x = YearsDifference, y = `%germin`, color = StoreDryCode)) +
      # custom smooths instead of geom_smooth
      { if (!is.null(smooth_df) && nrow(smooth_df))
        geom_line(data = smooth_df,
                  aes(x = YearsDifference, y = fit, color = StoreDryCode),
                  linewidth = 0.8, alpha = 0.35, inherit.aes = FALSE)
      } +
      geom_line(aes(group = StoreDryCode), linewidth = 0.8, alpha = 0.9) +
      geom_point(size = 2.6) +
      geom_hline(yintercept = thr, linetype = "dashed", linewidth = 0.7, color = "grey30") +
      annotate("text", x = Inf, y = thr, hjust = 1.02, vjust = -0.5,
               label = paste0("P70 (global) = ", round(thr, 1), "%"),
               size = 3.3, color = "grey30") +
      species_line + pred_ci_layer + pred_point_layer +
      # Markers
      geom_point(data = baseline_df,
                 aes(x = YearsDifference, y = g, shape = "Baseline"),
                 inherit.aes = FALSE,
                 size = 3.6, stroke = 1.1, fill = "white", color = "black") +
      geom_point(data = dplyr::filter(sub_all, is_latest_ok),
                 aes(x = YearsDifference, y = `%germin`, shape = "Latest ≥ P70"),
                 inherit.aes = FALSE,
                 size = 3.6, stroke = 1.0, fill = "grey85", color = "black") +
      scale_y_continuous(limits = c(0, 100), expand = expansion(mult = c(0.02, 0.05))) +
      scale_color_manual(values = storage_colors, name = "Storage", drop = FALSE) +
      scale_shape_manual(
        values = c("Baseline" = 21, "Latest ≥ P70" = 24, "Model @ species interval" = 23),
        name   = "Markers"
      ) +
      labs(
        title = paste0(sp, " — ", acc),
        subtitle = paste0(
          "GLOBAL baseline: ", round(base_viab, 1), "% at year ", base_year,
          " | Storages: ", storages_str,
          " | Triangles = latest ≥ P70 (per storage)"
        ),
        x = "Years since collection", y = "Percent germination",
        caption = glm_caption
      ) +
      theme_bw(base_size = 12) +
      theme(
        panel.grid.minor = element_blank(),
        legend.position  = "right",
        legend.title     = element_text(face = "bold"),
        plot.title       = element_text(face = "bold"),
        plot.subtitle    = element_text(color = "grey30")
      )
    
    outfile <- file.path(
      plots_dir_overlays,
      paste0(gsub("[^A-Za-z0-9]+","_", sp), "_", acc, "_OVERLAY.png")
    )
    ggsave(outfile, plot = p, width = 9, height = 5.6, dpi = 220)
    invisible(outfile)
  }
  
  # Build accession groups and render
  acc_groups <- support_flags_bystr_gb %>%
    dplyr::filter(supports_storage_interval) %>%
    dplyr::group_by(Family, TaxonName, AcquisitionNum) %>%
    dplyr::group_modify(~{
      yrs <- dat %>%
        dplyr::filter(Family == .y$Family,
                      TaxonName == .y$TaxonName,
                      AcquisitionNum == .y$AcquisitionNum) %>%
        dplyr::pull(YearsDifference) %>% unique()
      if (length(yrs) < 2) dplyr::slice_head(.x, n = 0) else .x
    }) %>%
    dplyr::ungroup() %>%
    dplyr::group_by(Family, TaxonName, AcquisitionNum) %>%
    dplyr::group_split()
  
  invisible(lapply(acc_groups, function(g) plot_accession_overlay_gb(dat, g)))
  message("Overlay plots saved to: ", plots_dir_overlays)
  
  
  # ---- GLM table for accession×storage series (unchanged) ----
  glm_rows_bystr_gb <- list(); skips_bystr_gb <- list()
  targets_bystr_gb <- support_flags_bystr_gb %>%
    dplyr::filter(supports_storage_interval) %>%
    dplyr::select(Family, TaxonName, AcquisitionNum, StoreDryCode,
                  baseline_year, baseline_viab, threshold, max_year_meeting_p70)
  
  for (i in seq_len(nrow(targets_bystr_gb))) {
    r <- targets_bystr_gb[i, ]
    fam  <- r$Family; sp <- r$TaxonName; acc <- r$AcquisitionNum; stor <- r$StoreDryCode
    
    sub <- collapse_by_year_storage(dat, fam, sp, acc, strategy = "max") %>%
      dplyr::filter(StoreDryCode == stor) %>%
      dplyr::mutate(
        `%germin`       = as.numeric(`%germin`),
        YearsDifference = as.numeric(YearsDifference),
        nongerm         = `Number sown` - `Number germin`
      )
    
    if (nrow(sub) < 3 || length(unique(sub$YearsDifference)) < 2) {
      skips_bystr_gb[[length(skips_bystr_gb)+1]] <-
        data.frame(Family=fam, TaxonName=sp, AcquisitionNum=acc,
                   StoreDryCode=stor, reason=sprintf("n=%d or too few distinct years", nrow(sub)))
      next
    }
    
    m <- try(fit_probit_robust(sub), silent = TRUE)
    if (inherits(m, "try-error")) {
      skips_bystr_gb[[length(skips_bystr_gb)+1]] <-
        data.frame(Family=fam, TaxonName=sp, AcquisitionNum=acc,
                   StoreDryCode=stor, reason="robust GLM error")
    } else {
      td <- broom::tidy(m); gl <- broom::glance(m)
      td$Family <- fam; td$TaxonName <- sp; td$AcquisitionNum <- acc; td$StoreDryCode <- stor
      td$n_obs <- nrow(model.frame(m)); td$AIC <- gl$AIC; td$BIC <- gl$BIC
      td$deviance <- gl$deviance; td$df_residual <- gl$df.residual
      glm_rows_bystr_gb[[length(glm_rows_bystr_gb)+1]] <- td
    }
  }
  
  if (length(glm_rows_bystr_gb)) readr::write_csv(dplyr::bind_rows(glm_rows_bystr_gb),
                                                  file.path(out_dir_bystr_gb, "p70_glm_per_accession_by_storage_GLOBALbaseline.csv"))
  if (length(skips_bystr_gb)) readr::write_csv(dplyr::bind_rows(skips_bystr_gb),
                                               file.path(out_dir_bystr_gb, "p70_glm_skipped_accessions_by_storage_GLOBALbaseline.csv"))
  
  message("Done.\n- By-storage (GLOBAL baseline) tables & plots: ", out_dir_bystr_gb)
  
  
  
  
  
  
  # ===== Build Chau-style RCI notation from your current outputs =====
  library(dplyr); library(readr); library(tidyr); library(purrr)
  
  # Inputs already produced by your pipeline:
  # - dat (raw tests)
  # - baseline_global (for thresholds)
  # - compare_max_vs_byStorage ... ATTRIBUTED (for chosen storage)
  keys <- readr::read_csv(
    file.path(out_dir_main, "p70_species_summary_filtered_with_support_and_CI.csv"),
    show_col_types = FALSE
  ) %>%
    select(Family, TaxonName, chosen_accession, recollection_interval_years, chosen_accession_threshold)
  
  attrib <- readr::read_csv(
    file.path(out_dir_bystr_gb, "COMPARE_maxYear_vs_byStorage_GLOBALbaseline_PLUSstorage_ATTRIBUTED.csv"),
    show_col_types = FALSE
  ) %>% select(Family, TaxonName, storage_for_species_interval)
  
  # Helper: collapse replicates within year, within the anchor storage
  collapse_anchor <- function(df, fam, sp, acc, stor) {
    df %>%
      filter(Family==fam, TaxonName==sp, AcquisitionNum==acc, StoreDryCode==stor) %>%
      filter(!is.na(YearsDifference), !is.na(`Number sown`), !is.na(`Number germin`), `Number sown`>0) %>%
      mutate(p = `Number germin` / `Number sown`) %>%
      arrange(YearsDifference, desc(p), desc(`Number sown`)) %>%
      group_by(YearsDifference) %>% slice(1) %>% ungroup() %>%
      transmute(YearsDifference = as.numeric(YearsDifference),
                pct = 100 * (`Number germin`/`Number sown`)) %>%
      arrange(YearsDifference)
  }
  
  # Build RCI notation
  rci_tbl <- keys %>%
    left_join(attrib, by=c("Family","TaxonName")) %>%
    left_join(baseline_global, by=c("Family","TaxonName","chosen_accession"="AcquisitionNum")) %>%
    # use chosen accession's threshold; fall back to species threshold if needed
    mutate(thr = coalesce(chosen_accession_threshold, threshold)) %>%
    group_by(Family, TaxonName) %>%
    group_modify(~{
      fam <- .y$Family; sp <- .y$TaxonName
      acc <- .x$chosen_accession[1]
      stor<- .x$storage_for_species_interval[1]
      a   <- .x$recollection_interval_years[1]
      thr <- .x$thr[1]
      
      if (is.na(acc) || is.na(stor) || is.na(thr)) {
        return(tibble::tibble(RCI_notation = NA_character_))
      }
      series <- collapse_anchor(dat, fam, sp, acc, stor)
      if (!nrow(series)) return(tibble::tibble(RCI_notation = NA_character_))
      
      # Identify a (latest >= P70) and b (first < P70 after a)
      hit_idx <- which(series$pct >= thr)
      if (length(hit_idx) == 0) {
        # never reaches P70: use first observed <P70 year as an upper bound if present
        first_fail <- series$YearsDifference[which(series$pct < thr)[1]]
        note <- if (is.finite(first_fail)) paste0("<", round(first_fail)) else "<1"
        return(tibble::tibble(RCI_notation = note))
      }
      a_obs <- max(series$YearsDifference[hit_idx], na.rm = TRUE)
      after_a <- series %>% filter(YearsDifference > a_obs & pct < thr)
      if (nrow(after_a) == 0) {
        # right-censored
        return(tibble::tibble(RCI_notation = paste0(round(a_obs), "+")))
      } else {
        b_obs <- min(after_a$YearsDifference, na.rm = TRUE)
        return(tibble::tibble(RCI_notation = paste0(round(a_obs), "–", round(b_obs))))
      }
    }) %>% ungroup()
  
  # Optional: mirror Chau’s “supporting” rule using a >=5y screen
  apply_5y_screen <- TRUE
  support_counts <- NULL
  if (apply_5y_screen) {
    support_counts <- dat %>%
      filter(!is.na(YearsDifference), !is.na(`%germin`)) %>%
      left_join(baseline_global, by=c("Family","TaxonName","AcquisitionNum")) %>%
      group_by(Family, TaxonName, AcquisitionNum) %>%
      summarise(max_year = suppressWarnings(max(as.numeric(YearsDifference), na.rm=TRUE)),
                .groups="drop") %>%
      mutate(eligible = max_year >= 5) %>%
      group_by(Family, TaxonName) %>%
      summarise(eligible_accessions = sum(eligible, na.rm=TRUE),
                .groups="drop")
  }
  
  # Join onto your main compare sheet
  cmp_path <- file.path(out_dir_bystr_gb, "COMPARE_maxYear_vs_byStorage_GLOBALbaseline_PLUSstorage_ATTRIBUTED_WITH_FREEZE_FLAGS_NONA_CtoP_WITH_POTENTIAL_GLM.csv")
  cmp <- readr::read_csv(cmp_path, show_col_types = FALSE)
  
  cmp_with_notation <- cmp %>%
    left_join(rci_tbl, by=c("Family","TaxonName")) %>%
    { if (!is.null(support_counts)) left_join(., support_counts, by=c("Family","TaxonName")) else . }
  
  readr::write_excel_csv(
    cmp_with_notation,
    file.path(out_dir_bystr_gb, "COMPARE_..._WITH_RCI_NOTATION.csv")
  )
  
  
  
  ##########RCI doc for publication
  # ===== Publication-ready RCI sheet (R build) =====
  library(dplyr); library(readr); library(stringr); library(tidyr); library(purrr)
  
  # --- Inputs you already have ---
  # dat                 : your cleaned raw tests table
  # baseline_global     : built with your ≤5y rule (has baseline_year, baseline_viab, threshold)
  # collapse_by_year_storage(): your helper that collapses replicates ("max" strategy)
  # out_dir_bystr_gb    : output dir for by-storage GLOBAL-baseline
  # out_dir_main        : output dir for pooled summaries
  
  # --- 0) Load compare-with-notation ---
  cmp_path <- file.path(out_dir_bystr_gb, "COMPARE_..._WITH_RCI_NOTATION.csv")
  stopifnot(file.exists(cmp_path))
  cmp <- readr::read_csv(cmp_path, show_col_types = FALSE)
  
  # Detect which storage columns are present
  # Detect which storage columns are present (with braces)
  if ("best_storage" %in% names(cmp)) {
    col_best_storage <- "best_storage"
  } else if ("storage_for_species_interval" %in% names(cmp)) {
    col_best_storage <- "storage_for_species_interval"
  } else {
    col_best_storage <- NA_character_
  }
  
  if ("storage_for_species_years" %in% names(cmp)) {
    col_storage_years <- "storage_for_species_years"
  } else {
    col_storage_years <- NA_character_
  }
  
  
  # --- 1) Species keys (chosen accession + species RCI + chosen accession threshold) ---
  species_keys <- readr::read_csv(
    file.path(out_dir_main, "p70_species_summary_filtered_with_support_and_CI.csv"),
    show_col_types = FALSE
  ) %>%
    dplyr::select(Family, TaxonName, chosen_accession,
                  recollection_interval_years,
                  chosen_accession_threshold = chosen_accession_threshold)
  
  # --- 2) Standardize compare fields (NO .data inside select) ---
  cmp_mut <- cmp %>%
    dplyr::mutate(
      anchor_storage        = if (!is.na(col_best_storage)) .data[[col_best_storage]] else NA_character_,
      anchor_storage_years  = if (!is.na(col_storage_years)) .data[[col_storage_years]] else NA_real_
    )
  
  cmp_keys <- cmp_mut %>%
    dplyr::select(
      Family, TaxonName,
      anchor_storage, anchor_storage_years,
      RCI_notation,
      supporting_accessions = dplyr::any_of("supporting_accessions"),
      potential_union      = dplyr::any_of("potential_union"),
      `Storage behavior`   = dplyr::any_of("Storage behavior"),
      storage_behavior     = dplyr::any_of("storage_behavior"),
      flag_freeze_sensitive= dplyr::any_of("flag_freeze_sensitive")
    )
  
  # Join keys + compare
  keys <- species_keys %>%
    dplyr::left_join(cmp_keys, by = c("Family","TaxonName"))
  
  # --- 3) Highest germination baseline (from your baseline_global for CHOSEN accession) ---
  keys <- keys %>%
    dplyr::left_join(
      baseline_global %>% dplyr::select(Family, TaxonName, AcquisitionNum,
                                        baseline_year, baseline_viab, threshold),
      by = c("Family","TaxonName", "chosen_accession" = "AcquisitionNum")
    ) %>%
    dplyr::mutate(
      baseline_pct = baseline_viab,  # this is your "highest germination" baseline
      fresh_seeds_baseline = dplyr::case_when(
        is.na(baseline_year) ~ NA_character_,
        baseline_year == 0   ~ "Yes",
        TRUE                 ~ "No"
      )
    )
  
  # --- 4) Helpers (no GlobalEnv side effects) ---
  most_recent_germ_at_RCI <- function(df_all, fam, sp, acc, stor, rci_year, thr) {
    sub <- collapse_by_year_storage(df_all, fam, sp, acc, strategy = "max") %>%
      dplyr::filter(StoreDryCode == stor) %>%
      dplyr::mutate(YearsDifference = as.numeric(YearsDifference),
                    `%germin` = as.numeric(`%germin`)) %>%
      dplyr::arrange(YearsDifference)
    if (!nrow(sub) || is.na(rci_year)) return(NA_real_)
    # 1) Exact match at RCI year
    ex <- dplyr::filter(sub, abs(YearsDifference - rci_year) < 1e-9)
    if (nrow(ex) == 1) return(ex$`%germin`[1])
    # 2) Fallback: nearest earlier year that still meets threshold
    if (!is.finite(thr)) return(NA_real_)
    ok <- dplyr::filter(sub, YearsDifference <= rci_year, `%germin` >= thr)
    if (!nrow(ok)) return(NA_real_)
    ok %>%
      dplyr::arrange(dplyr::desc(YearsDifference), dplyr::desc(`%germin`)) %>%
      dplyr::slice(1) %>% dplyr::pull(`%germin`)
  }
  
  anchor_years_stored <- function(df_all, fam, sp, acc, stor) {
    sub <- df_all %>%
      dplyr::filter(Family==fam, TaxonName==sp, AcquisitionNum==acc, StoreDryCode==stor) %>%
      dplyr::filter(!is.na(YearsDifference)) %>%
      dplyr::mutate(YearsDifference = as.numeric(YearsDifference))
    if (!nrow(sub)) return(NA_real_)
    max(sub$YearsDifference, na.rm=TRUE)
  }
  
  # --- 5) Build publication table core fields ---
  # --- 5) Build publication table core fields (adds Storage behavior mapping) ---
  pub <- keys %>%
    dplyr::rowwise() %>%
    dplyr::mutate(
      # Human-readable storage temp from anchor_storage
      Recommended_storage_temperature = dplyr::case_when(
        anchor_storage == "-18C"    ~ "\u221218 \u00B0C",  # −18 °C
        anchor_storage == "5C"      ~ "5 \u00B0C",
        anchor_storage == "Ambient" ~ "Ambient",
        TRUE ~ NA_character_
      ),
      # Storage behavior derived from anchor_storage per your rule
      `Storage behavior` = dplyr::case_when(
        anchor_storage == "-18C"    ~ "Orthodox",
        anchor_storage == "5C"      ~ "Freeze-sensitive",
        is.na(anchor_storage)       ~ "Unknown",
        anchor_storage == "Ambient" ~ "Unknown",  # change if you want a different label
        TRUE                        ~ "Unknown"
      ),
      # Desiccation protocol rule
      Recommended_desiccation_protocol = dplyr::case_when(
        Recommended_storage_temperature %in% c("5 \u00B0C", "\u221218 \u00B0C") ~ "15–20% RH at storage temperature",
        TRUE ~ "Unknown"
      ),
      # You asked for this column too (mirrors recommended temp)
      Storage_behavior_temperature = Recommended_storage_temperature,
      
      # RCI + baseline fields
      `Recollection interval (yrs)`       = RCI_notation,
      `Highest germination (baseline, %)` = round(baseline_pct, 1),
      `Fresh seeds baseline?`             = fresh_seeds_baseline
    ) %>%
    dplyr::ungroup()
  
  
  # ==== OVERRIDE SETUP =========================================================
  # Path to your GLM/compare file that contains the "reason" column
  glm_path <- file.path(out_dir_bystr_gb,
                        "COMPARE_maxYear_vs_byStorage_GLOBALbaseline_PLUSstorage_ATTRIBUTED_WITH_FREEZE_FLAGS_NONA_CtoP_WITH_POTENTIAL_GLM.csv"
  )
  stopifnot(file.exists(glm_path))
  glm_cmp <- readr::read_csv(glm_path, show_col_types = FALSE)
  
  # Pull reason in and flag the override
  reason_tbl <- glm_cmp %>%
    dplyr::select(Family, TaxonName, reason = dplyr::any_of("reason")) %>%
    dplyr::mutate(
      reason_clean = tolower(trimws(reason)),
      override_to_minus18 = !is.na(reason_clean) &
        reason_clean == "no evidence of freeze sensitivity"
    ) %>%
    dplyr::select(Family, TaxonName, override_to_minus18)
  
  # Join the override flag
  pub <- pub %>%
    dplyr::left_join(reason_tbl, by = c("Family","TaxonName"))
  
  # One switch to control whether germ metrics should follow the override:
  override_affects_metrics <- FALSE  # set TRUE if you want J/K to follow −18 °C when overridden
  
  # Force the recommendation/behavior when override is TRUE
  pub <- pub %>%
    dplyr::mutate(
      Recommended_storage_temperature = dplyr::case_when(
        override_to_minus18 ~ "\u221218 \u00B0C",
        TRUE                ~ Recommended_storage_temperature
      ),
      `Storage behavior` = dplyr::case_when(
        override_to_minus18 ~ "Orthodox",
        TRUE                ~ `Storage behavior`
      )
    )
  
  # Decide which storage code to use for downstream *metric* calculations
  # (extras + best-across at the RCI)
  # anchor_storage was the storage inferred from your compare; here we map the rec
  # temperature text back to its storage code only when the override should
  # affect metrics.
  storage_for_metrics <- pub %>%
    dplyr::transmute(Family, TaxonName,
                     storage_for_metrics = dplyr::case_when(
                       override_affects_metrics & override_to_minus18 ~ "-18C",
                       TRUE                                           ~ NA_character_  # means: keep using anchor_storage
                     )
    )
  
  # Attach storage_for_metrics to keys BEFORE computing extras / best-across
  keys <- keys %>%
    dplyr::left_join(storage_for_metrics, by = c("Family","TaxonName")) %>%
    dplyr::mutate(
      storage_for_metrics = dplyr::coalesce(storage_for_metrics, anchor_storage)
    )
  
  
  
  # --- 6) Add "Most recent germ (%) at RCI" and "Years stored (anchor series)" ---
  # --- 6) Compute extras in a separate table, then join back (no column loss) ---
  # Minimal key table to evaluate the helpers per species/anchor
  extras_keys <- keys %>%
    dplyr::select(Family, TaxonName, chosen_accession,
                  storage_for_metrics, recollection_interval_years,
                  chosen_accession_threshold) %>%
    dplyr::distinct()
  
  extras <- extras_keys %>%
    dplyr::rowwise() %>%
    dplyr::mutate(
      `Most recent germ (%) at RCI` = {
        mg <- most_recent_germ_at_RCI(
          df_all   = dat,
          fam      = Family,
          sp       = TaxonName,
          acc      = chosen_accession,
          stor     = storage_for_metrics,          # << changed
          rci_year = recollection_interval_years,
          thr      = chosen_accession_threshold
        )
        if (is.finite(mg)) round(mg, 1) else NA_real_
      },
      `Years stored (anchor series)` = anchor_years_stored(
        df_all = dat,
        fam    = Family,
        sp     = TaxonName,
        acc    = chosen_accession,
        stor   = storage_for_metrics              # << changed
      )
    ) %>%
    dplyr::ungroup() %>%
    dplyr::select(Family, TaxonName,
                  `Most recent germ (%) at RCI`,
                  `Years stored (anchor series)`)
  
  
  # Join the extras back to your publication table (keeps all existing columns)
  pub <- pub %>%
    dplyr::left_join(extras, by = c("Family","TaxonName"))
  
  
  
  # --- 7) Bring in supporting & potential union counts from compare file ---
  # ---- Fix Step 7: dedupe & join support columns safely ----
  
  # 7a) Build a distinct support table (one row per species) and normalize types
  safe_max <- function(x) if (length(x) == 0 || all(is.na(x))) NA_real_ else max(x, na.rm = TRUE)
  
  supp_tbl <- cmp %>%
    dplyr::select(
      Family, TaxonName,
      supporting_accessions = dplyr::any_of("supporting_accessions"),
      potential_union       = dplyr::any_of("potential_union")
    ) %>%
    # coerce list-cols if present
    dplyr::mutate(
      supporting_accessions = if (is.list(supporting_accessions))
        vapply(supporting_accessions, function(x) suppressWarnings(as.numeric(x)[1]), numeric(1))
      else supporting_accessions,
      potential_union = if (is.list(potential_union))
        vapply(potential_union, function(x) suppressWarnings(as.numeric(x)[1]), numeric(1))
      else potential_union
    ) %>%
    # collapse to one row per species (use max; change to first() if you prefer)
    dplyr::group_by(Family, TaxonName) %>%
    dplyr::summarise(
      supporting_accessions = safe_max(suppressWarnings(as.numeric(supporting_accessions))),
      potential_union       = safe_max(suppressWarnings(as.numeric(potential_union))),
      .groups = "drop"
    )
  
  # 7b) Remove any existing columns of the same names from `pub` to avoid suffixing
  pub <- pub %>%
    dplyr::select(-dplyr::any_of(c("supporting_accessions", "potential_union")))
  
  # 7c) Join the clean support counts back
  pub <- pub %>%
    dplyr::left_join(supp_tbl, by = c("Family","TaxonName"))
  
  # ---------- Best across accessions (supporting accessions, EXACT RCI year) ----------
  
  library(dplyr)
  library(tidyr)
  
  eps <- 1e-8
  
  # 1) Build/reuse per-accession longest-year meeting P70 across ANY storage
  if (!exists("acc_pool_max")) {
    stopifnot(exists("baseline_global"))
    acc_years <- dat %>%
      filter(!is.na(YearsDifference)) %>%
      group_by(Family, TaxonName, AcquisitionNum) %>%
      summarise(nyrs = n_distinct(YearsDifference), .groups = "drop")
    
    acc_pool_max <- dat %>%
      filter(!is.na(YearsDifference), !is.na(`%germin`)) %>%
      left_join(baseline_global, by = c("Family","TaxonName","AcquisitionNum")) %>%
      inner_join(acc_years %>% filter(nyrs >= 2),
                 by = c("Family","TaxonName","AcquisitionNum")) %>%
      filter(is.finite(baseline_year), is.finite(baseline_viab), baseline_viab > 0) %>%
      group_by(Family, TaxonName, AcquisitionNum, threshold) %>%
      summarise(
        max_year_meeting_p70 = {
          meet <- YearsDifference[`%germin` >= threshold]
          if (length(meet)) max(meet, na.rm = TRUE) else NA_real_
        },
        .groups = "drop"
      )
  }
  
  # 2) Supporting-accession set per species (same rule you use elsewhere)
  supporting_set <- acc_pool_max %>%
    inner_join(
      species_keys %>% select(Family, TaxonName, recollection_interval_years) %>% distinct(),
      by = c("Family","TaxonName")
    ) %>%
    mutate(is_supporting = !is.na(max_year_meeting_p70) &
             (max_year_meeting_p70 + eps >= recollection_interval_years)) %>%
    filter(is_supporting) %>%
    select(Family, TaxonName, AcquisitionNum, threshold, recollection_interval_years)
  
  # 3) Helper: best value at EXACT RCI year among supporting accessions
  # helper now takes stor_filter = NULL (no filter) or a code like "-18C"
  # helper now takes stor_filter = NULL (no filter) or a code like "-18C"
  best_at_rci_supporting_exact <- function(df_all, fam, sp, rci_year, sup_tbl, stor_filter = NULL) {
    sup_acc <- sup_tbl %>% dplyr::filter(Family==fam, TaxonName==sp)
    if (!nrow(sup_acc) || !is.finite(rci_year)) {
      return(tibble::tibble(best_germ_exact = NA_real_, best_provider = NA_character_))
    }
    
    cand <- sup_acc %>%
      dplyr::group_by(AcquisitionNum) %>%
      dplyr::group_modify(~{
        acc <- .y$AcquisitionNum
        thr <- .x$threshold[1]
        
        sub <- collapse_by_year_storage(df_all, fam, sp, acc, strategy = "max") %>%
          dplyr::mutate(
            YearsDifference = as.numeric(YearsDifference),
            `%germin`       = as.numeric(`%germin`)
          ) %>%
          dplyr::filter(StoreDryCode != "Initial") %>%
          dplyr::arrange(StoreDryCode, YearsDifference)
        
        if (!nrow(sub) || !is.finite(thr)) {
          return(tibble::tibble(
            StoreDryCode    = character(0),
            YearsDifference = numeric(0),
            `%germin`       = numeric(0),
            threshold       = numeric(0)
          ))
        }
        
        if (!is.null(stor_filter)) sub <- dplyr::filter(sub, StoreDryCode == stor_filter)
        
        at_rci <- sub %>% dplyr::filter(abs(YearsDifference - rci_year) < 1e-9)
        if (!nrow(at_rci)) {
          return(tibble::tibble(
            StoreDryCode    = character(0),
            YearsDifference = numeric(0),
            `%germin`       = numeric(0),
            threshold       = numeric(0)
          ))
        }
        
        at_rci %>%
          dplyr::mutate(threshold = thr) %>%
          # CRITICAL: do NOT return the grouping var; group_modify adds it
          dplyr::select(-dplyr::any_of("AcquisitionNum"))
      }) %>%
      dplyr::ungroup()
    
    if (!nrow(cand)) {
      return(tibble::tibble(best_germ_exact = NA_real_, best_provider = NA_character_))
    }
    
    ok <- cand %>% dplyr::filter(!is.na(`%germin`), !is.na(threshold), `%germin` >= threshold)
    if (!nrow(ok)) {
      return(tibble::tibble(best_germ_exact = NA_real_, best_provider = NA_character_))
    }
    
    best <- ok %>% dplyr::arrange(dplyr::desc(`%germin`)) %>% dplyr::slice(1)
    tibble::tibble(
      best_germ_exact = round(best$`%germin`[1], 1),
      best_provider   = paste0(best$AcquisitionNum[1], "/", best$StoreDryCode[1],
                               " @ ", best$YearsDifference[1], "y")
    )
  }
  
  
  # derive per-species stor_filter based on the override switch
  stor_pref <- pub %>%
    dplyr::transmute(Family, TaxonName,
                     stor_filter = dplyr::case_when(
                       override_affects_metrics & override_to_minus18 ~ "-18C",
                       TRUE                                           ~ NA_character_
                     )
    )
  
  best_tbl_exact <- pub %>%
    dplyr::select(Family, TaxonName) %>% dplyr::distinct() %>%
    dplyr::left_join(
      species_keys %>% dplyr::select(Family, TaxonName, recollection_interval_years) %>% dplyr::distinct(),
      by = c("Family","TaxonName")
    ) %>%
    dplyr::left_join(stor_pref, by = c("Family","TaxonName")) %>%
    dplyr::rowwise() %>%
    dplyr::mutate(
      tmp = list(best_at_rci_supporting_exact(
        df_all   = dat,
        fam      = Family,
        sp       = TaxonName,
        rci_year = recollection_interval_years,
        sup_tbl  = supporting_set,
        stor_filter = if (is.na(stor_filter)) NULL else stor_filter
      ))
    ) %>%
    dplyr::ungroup() %>%
    tidyr::unnest_wider(tmp)
  
  pub <- pub %>%
    dplyr::left_join(best_tbl_exact, by = c("Family","TaxonName")) %>%
    dplyr::mutate(
      `Best across accessions at RCI (%)` = best_germ_exact,
      `Best across accessions source`     = best_provider
    )
  
  
  
  
  # --- Rename display columns & coerce types before transmute ---
  pub <- pub %>%
    dplyr::mutate(
      supporting_accessions = suppressWarnings(as.integer(round(supporting_accessions))),
      potential_union       = suppressWarnings(as.integer(round(potential_union)))
    ) %>%
    dplyr::rename(
      `Supporting accessions`          = supporting_accessions,
      `Potentially supporting (union)` = potential_union
    )
  
  
  # --- 8) Final select & order (alias pretty names here) ---
  publication_sheet <- pub %>%
    dplyr::transmute(
      Family, Taxon = TaxonName,
      `Recommended storage temperature` = Recommended_storage_temperature,
      `Recommended desiccation protocol` = Recommended_desiccation_protocol,
      `Storage behavior` = `Storage behavior`,
      `Storage behavior temperature` = Storage_behavior_temperature,
      `Recollection interval (yrs)`,
      `Highest germination (baseline, %)`,
      `Fresh seeds baseline?`,
      `Most recent germ (%) at RCI`,
      `Best across accessions at RCI (%)`,
      `Best across accessions source`,
      `Years stored (anchor series)`,
      `Supporting accessions`,
      `Potentially supporting (union)`
    )
  
  
  # --- Write outputs ---
  out_xlsx <- file.path(out_dir_bystr_gb, "RCI_publication_sheet_from_R.xlsx")
  out_csv  <- file.path(out_dir_bystr_gb, "RCI_publication_sheet_from_R.csv")
  
  if (requireNamespace("writexl", quietly = TRUE)) {
    writexl::write_xlsx(publication_sheet, out_xlsx); message("Wrote: ", out_xlsx)
  } else {
    readr::write_excel_csv(publication_sheet, out_csv); message("Wrote: ", out_csv)
  }
  
  
  
  ###comparing which taxa are in RCI pub doc vs compare....with potential glm
  glm_ids <- glm_cmp %>% dplyr::select(Family, TaxonName) %>% dplyr::distinct()
  pub_ids <- pub     %>% dplyr::select(Family, TaxonName) %>% dplyr::distinct()
  
  # In RCI but not in GLM/compare
  in_pub_not_glm <- dplyr::anti_join(pub_ids, glm_ids, by = c("Family","TaxonName"))
  
  # In GLM/compare but not in RCI
  in_glm_not_pub <- dplyr::anti_join(glm_ids, pub_ids, by = c("Family","TaxonName"))
  
  
  
  
  ############Extras:
  ## ===== RP (Relative Performance) module =====
  # Requirements in memory: dat, collapse_by_year_storage()
  # Optional: path to your current compare sheet (cmp_path)
  
  rp_pair_tolerance <- 0.25  # years; set 0 for exact pairing only
  min_year_for_rp   <- 2     # ignore pairs earlier than this (as in paper’s spirit)
  
  rp_by_accession <- dat %>%
    dplyr::distinct(Family, TaxonName, AcquisitionNum) %>%
    dplyr::group_by(Family, TaxonName, AcquisitionNum) %>%
    dplyr::group_modify(~{
      fam <- .y$Family; sp <- .y$TaxonName; acc <- .y$AcquisitionNum
      d   <- collapse_by_year_storage(dat, fam, sp, acc, strategy = "max") %>%
        dplyr::filter(StoreDryCode %in% c("5C", "-18C")) %>%
        dplyr::mutate(YearsDifference = as.numeric(YearsDifference),
                      g = as.numeric(`%germin`)) %>%
        dplyr::select(StoreDryCode, YearsDifference, g)
      if (!nrow(d)) return(tibble::tibble(RP = NA_real_, rp_year = NA_real_))
      
      # exact matches first
      years_5   <- d$YearsDifference[d$StoreDryCode == "5C"]
      years_18  <- d$YearsDifference[d$StoreDryCode == "-18C"]
      pairs <- tibble::tibble()
      if (length(years_5) && length(years_18)) {
        for (y in sort(unique(c(years_5, years_18)))) {
          y5  <- dplyr::filter(d, StoreDryCode=="5C",  abs(YearsDifference - y) <= rp_pair_tolerance) %>%
            dplyr::arrange(abs(YearsDifference - y)) %>% dplyr::slice_head(n=1)
          y18 <- dplyr::filter(d, StoreDryCode=="-18C", abs(YearsDifference - y) <= rp_pair_tolerance) %>%
            dplyr::arrange(abs(YearsDifference - y)) %>% dplyr::slice_head(n=1)
          if (nrow(y5)==1 && nrow(y18)==1) {
            pairs <- dplyr::bind_rows(pairs, tibble::tibble(
              y = mean(c(y5$YearsDifference, y18$YearsDifference)),
              g5 = y5$g, g18 = y18$g
            ))
          }
        }
      }
      if (!nrow(pairs)) return(tibble::tibble(RP = NA_real_, rp_year = NA_real_))
      
      pairs <- pairs %>% dplyr::filter(is.finite(g5), is.finite(g18),
                                       y >= min_year_for_rp,
                                       (g5 + g18) > 0)
      if (!nrow(pairs)) return(tibble::tibble(RP = NA_real_, rp_year = NA_real_))
      
      latest <- pairs %>% dplyr::slice_max(y, n = 1, with_ties = FALSE)
      rp <- (latest$g18 - latest$g5) / (latest$g18 + latest$g5)
      tibble::tibble(RP = rp, rp_year = latest$y)
    }) %>%
    dplyr::ungroup()
  
  # Species summary (median RP and count)
  rp_by_species <- rp_by_accession %>%
    dplyr::group_by(Family, TaxonName) %>%
    dplyr::summarise(
      RP_median = if (all(is.na(RP))) NA_real_ else stats::median(RP, na.rm = TRUE),
      RP_n      = sum(is.finite(RP)),
      RP_call   = dplyr::case_when(
        is.na(RP_median) ~ NA_character_,
        RP_median < 0    ~ "tends 5C (freeze-sensitive)",
        RP_median > 0    ~ "tends −18C (orthodox)",
        TRUE             ~ "neutral"
      ),
      .groups = "drop"
    )
  
  # Optional: join onto your current compare…WITH_POTENTIAL_GLM sheet
  cmp_path <- file.path(out_dir_bystr_gb,
                        "COMPARE_maxYear_vs_byStorage_GLOBALbaseline_PLUSstorage_ATTRIBUTED_WITH_FREEZE_FLAGS_NONA_CtoP_WITH_POTENTIAL_GLM.csv")
  cmp_with_rp <- readr::read_csv(cmp_path, show_col_types = FALSE) %>%
    dplyr::left_join(rp_by_species, by = c("Family","TaxonName"))
  
  readr::write_excel_csv(
    cmp_with_rp,
    file.path(out_dir_bystr_gb,
              "COMPARE_..._WITH_POTENTIAL_GLM_AND_RP.csv")
  )
  
  
  
  ## ===== Baseline-window sensitivity: 3 / 5 / 7 years =====
  #might need to come back to this later
  #But I prefer 5yr methodology as is effective for 96% of the taxa before Tims data
  
  build_baseline <- function(df, window_years = 5, force_initial_if_two_points = TRUE) {
    df %>%
      dplyr::filter(!is.na(YearsDifference), !is.na(`%germin`)) %>%
      dplyr::group_by(Family, TaxonName, AcquisitionNum) %>%
      dplyr::group_modify(~{
        d <- .x %>%
          dplyr::mutate(YearsDifference = suppressWarnings(as.numeric(YearsDifference)),
                        `%germin`       = suppressWarnings(as.numeric(`%germin`))) %>%
          dplyr::group_by(YearsDifference) %>%
          dplyr::summarise(max_germin = max(`%germin`, na.rm = TRUE), .groups="drop") %>%
          dplyr::arrange(YearsDifference)
        if (!nrow(d)) return(tibble::tibble(baseline_year=NA_real_, baseline_viab=NA_real_, threshold=NA_real_))
        yrs <- sort(unique(d$YearsDifference))
        earliest <- min(yrs, na.rm = TRUE); upper <- earliest + window_years
        
        if (force_initial_if_two_points && length(yrs)==2 && earliest %in% c(0,1)) {
          pick <- d %>% dplyr::filter(YearsDifference==0) %>%
            dplyr::arrange(dplyr::desc(max_germin)) %>% dplyr::slice(1)
        } else {
          cand <- d %>% dplyr::filter(YearsDifference >= earliest, YearsDifference <= upper)
          if (!nrow(cand)) cand <- d %>% dplyr::filter(YearsDifference == earliest)
          pick <- cand %>% dplyr::arrange(dplyr::desc(max_germin), YearsDifference) %>% dplyr::slice(1)
        }
        tibble::tibble(
          baseline_year = pick$YearsDifference,
          baseline_viab = pick$max_germin,
          threshold     = 0.7 * pick$max_germin
        )
      }) %>% dplyr::ungroup()
  }
  
  species_interval_from_baseline <- function(df, baseline_tbl) {
    acc_years <- df %>% dplyr::filter(!is.na(YearsDifference)) %>%
      dplyr::group_by(Family, TaxonName, AcquisitionNum) %>%
      dplyr::summarise(nyrs = dplyr::n_distinct(YearsDifference), .groups="drop")
    
    acc_pool_max <- df %>%
      dplyr::filter(!is.na(YearsDifference), !is.na(`%germin`)) %>%
      dplyr::left_join(baseline_tbl, by=c("Family","TaxonName","AcquisitionNum")) %>%
      dplyr::inner_join(acc_years %>% dplyr::filter(nyrs >= 2),
                        by=c("Family","TaxonName","AcquisitionNum")) %>%
      dplyr::filter(is.finite(baseline_year), is.finite(baseline_viab), baseline_viab > 0) %>%
      dplyr::group_by(Family, TaxonName, AcquisitionNum, baseline_year, baseline_viab, threshold) %>%
      dplyr::summarise(
        max_year_meeting_p70 = {
          yy <- YearsDifference[`%germin` >= threshold]
          if (length(yy)) max(yy, na.rm=TRUE) else NA_real_
        }, .groups="drop"
      )
    
    eps <- 1e-8
    acc_support_counts <- acc_pool_max %>%
      dplyr::group_by(Family, TaxonName) %>%
      dplyr::summarise(
        total_accessions = dplyr::n_distinct(AcquisitionNum),
        species_interval = suppressWarnings(max(max_year_meeting_p70, na.rm = TRUE)),
        supporting_accessions = sum(!is.na(max_year_meeting_p70) &
                                      (max_year_meeting_p70 + eps >= suppressWarnings(max(max_year_meeting_p70, na.rm = TRUE))), na.rm=TRUE),
        .groups="drop"
      ) %>%
      dplyr::mutate(
        species_interval = ifelse(is.infinite(species_interval), NA_real_, species_interval),
        support_fraction = ifelse(total_accessions>0, supporting_accessions/total_accessions, NA_real_)
      )
    
    acc_support_counts %>%
      dplyr::select(Family, TaxonName, species_interval, support_fraction)
  }
  
  windows <- c(3,5,7)
  sens_list <- lapply(windows, function(w) {
    bl <- build_baseline(dat, window_years = w, force_initial_if_two_points = TRUE)
    si <- species_interval_from_baseline(dat, bl)
    names(si)[names(si) == "species_interval"]  <- paste0("interval_", w, "y")
    names(si)[names(si) == "support_fraction"]  <- paste0("support_",  w, "y")
    si
  })
  
  sens_tbl <- Reduce(function(x,y) dplyr::full_join(x, y, by=c("Family","TaxonName")), sens_list) %>%
    dplyr::mutate(
      delta_7_vs_5 = interval_7y - interval_5y,
      delta_3_vs_5 = interval_3y - interval_5y,
      window_flag  = dplyr::case_when(
        is.na(interval_3y) | is.na(interval_5y) | is.na(interval_7y) ~ NA_character_,
        interval_3y == interval_5y & interval_5y == interval_7y       ~ "stable",
        TRUE                                                          ~ "sensitive"
      )
    )
  
  readr::write_excel_csv(sens_tbl,
                         file.path(out_dir_bystr_gb, "BASELINE_WINDOW_SENSITIVITY_3_5_7.csv"))
  
  
  
  
  
  
  # Optionally, return a list of the key output paths for convenience:
  invisible(list(
    out_dir_main      = out_dir_main,
    out_dir_bystr_gb  = out_dir_bystr_gb,
    publication_csv   = file.path(out_dir_bystr_gb, "RCI_publication_sheet_from_R.csv"),
    compare_csv       = file.path(out_dir_bystr_gb, "COMPARE_maxYear_vs_byStorage_GLOBALbaseline.csv"),
    compare_plus_attr = file.path(out_dir_bystr_gb, "COMPARE_maxYear_vs_byStorage_GLOBALbaseline_PLUSstorage_ATTRIBUTED.csv"),
    compare_final     = file.path(out_dir_bystr_gb, "COMPARE_maxYear_vs_byStorage_GLOBALbaseline_PLUSstorage_ATTRIBUTED_WITH_FREEZE_FLAGS_NONA_CtoP_WITH_POTENTIAL_GLM.csv")
  ))
}

  
  
run_rci_global_baseline_plus_army(
  infile_army = "C:/Users/nking/Documents/R/RCI/AYY_Species_Summary_All_with_years_plusArmy.csv"
)
  
  
  # Search/replace is NOT required. We already set `out_dir_main`, `out_dir`, and `out_dir_bystr_gb`
  # to the new ARMY locations above, so all file.path(...) calls will write to the new folder.
  
  # >>> END: YOUR EXISTING PIPELINE <<< 
  # ============================
 
# ============================
# How to run:
# ============================
# run_rci_global_baseline_plus_army(
#   infile_army = "R/RCI/raw/your_colleague_data.csv"
# )
#
# All outputs will land in:
#   R/RCI/RCI_outputs/global_baseline_plus_army/...
#
# Your original outputs (by_storage_global_baseline) remain untouched.






###Just run plot section for non-union
#corrects smooth lines for GLM
#saves to a new subfolder in global_baseline_plus_army/by_storage_global_baseline
# ---- Fast re-plot helper (no overwrites; saves to a new subfolder) ----
plot_rci_overlays_only <- function(
    infile_army   = "C:/Users/nking/Documents/R/RCI/AYY_Species_Summary_All_with_years_plusArmy.csv",
    root_out      = "RCI_outputs",
    subfolder     = "global_baseline_plus_army",
    plots_subdir  = "p70_plots_overlays_GLOBALbaseline_glmSmooth",
    draw_glm_overlays = FALSE,   # show shaded probit smooths on the plot?
    show_glm_caption  = TRUE     # show probit slope caption even if smooths are off?
) {
  suppressPackageStartupMessages({
    library(dplyr); library(readr); library(ggplot2); library(broom); library(purrr); library(tidyr)
  })
  
  out_dir_bystr_gb   <- file.path(root_out, subfolder, "by_storage_global_baseline")
  plots_dir_overlays <- file.path(out_dir_bystr_gb, plots_subdir)
  dir.create(plots_dir_overlays, showWarnings = FALSE, recursive = TRUE)
  
  # --- Load raw plotting data ---
  dat <- readr::read_csv(infile_army, show_col_types = FALSE)
  
  # Normalize column names expected below
  remap <- function(nm) {
    s <- tolower(gsub("\\s+", "", nm))
    if      (s == "family") "Family"
    else if (s %in% c("taxonname","taxon","taxon_name")) "TaxonName"
    else if (s %in% c("acquisitionnum","accession","accessionnum","accessionnumber")) "AcquisitionNum"
    else if (s %in% c("storedrycode","storagecode","storecode","storage")) "StoreDryCode"
    else if (s %in% c("numbersown","num_sown","numbersown","numbersown." ,"number sown")) "Number sown"
    else if (s %in% c("numbergermin","germinated","numbergerm","number germin")) "Number germin"
    else if (s %in% c("%germin","percentgermination","percent")) "%germin"
    else if (s %in% c("yearsdifference","year","years","yeardiff")) "YearsDifference"
    else nm
  }
  names(dat) <- vapply(names(dat), remap, character(1))
  dat <- dat %>%
    mutate(
      `Number sown`   = suppressWarnings(as.numeric(`Number sown`)),
      `Number germin` = suppressWarnings(as.numeric(`Number germin`)),
      `%germin`       = suppressWarnings(as.numeric(`%germin`)),
      YearsDifference = suppressWarnings(as.numeric(YearsDifference))
    )
  
  # --- Read support table from your earlier full pipeline run ---
  supp_path <- file.path(out_dir_bystr_gb, "p70_support_flags_by_storage_GLOBALbaseline.csv")
  if (!file.exists(supp_path)) {
    stop("Can't find ", supp_path, "\nRun the full function once before using this fast re-plot helper.")
  }
  support_flags_bystr_gb <- readr::read_csv(supp_path, show_col_types = FALSE)
  
  # --- Helpers (local only) ---
  collapse_by_year_storage <- function(df, fam, sp, acc, strategy = c("max","pooled")) {
    strategy <- match.arg(strategy)
    sub <- df %>%
      filter(Family == fam, TaxonName == sp, AcquisitionNum == acc) %>%
      filter(!is.na(YearsDifference),
             !is.na(`Number sown`), !is.na(`Number germin`),
             `Number sown` > 0, `Number germin` >= 0)
    if (nrow(sub) == 0) return(sub %>% mutate(nongerm = numeric(0), `%germin` = numeric(0)))
    if (strategy == "pooled") {
      sub <- sub %>%
        group_by(StoreDryCode, YearsDifference) %>%
        summarise(`Number sown` = sum(`Number sown`),
                  `Number germin` = sum(`Number germin`), .groups = "drop")
    } else {
      sub <- sub %>%
        mutate(p = `Number germin`/`Number sown`) %>%
        arrange(StoreDryCode, YearsDifference, desc(p), desc(`Number sown`)) %>%
        group_by(StoreDryCode, YearsDifference) %>% slice(1) %>% ungroup() %>%
        select(-p)
    }
    sub %>%
      mutate(nongerm = `Number sown` - `Number germin`,
             `%germin` = 100 * (`Number germin` / `Number sown`))
  }
  
  fit_probit_robust <- function(dd) {
    sep_warned <- FALSE; m1 <- NULL
    withCallingHandlers({
      m1 <- glm(cbind(`Number germin`, nongerm) ~ YearsDifference,
                data = dd, family = binomial(link = "probit"),
                control = glm.control(epsilon = 1e-8, maxit = 200))
    }, warning = function(w) {
      if (grepl("fitted probabilities numerically 0 or 1 occurred",
                conditionMessage(w), fixed = TRUE)) sep_warned <<- TRUE
      invokeRestart("muffleWarning")
    })
    if (!is.null(m1) && is.finite(logLik(m1)) && !sep_warned) return(m1)
    if (requireNamespace("brglm2", quietly = TRUE)) {
      return(brglm2::brglm(cbind(`Number germin`, nongerm) ~ YearsDifference,
                           data = dd, family = binomial(link = "probit"),
                           type = "AS_mixed"))
    }
    m1
  }
  
  # --- Guardrail: allowed storage labels ---
  ALLOWED_STORAGES <- c("-18C", "5C", "Ambient", "Initial")
  bad <- setdiff(unique(na.omit(dat$StoreDryCode)), ALLOWED_STORAGES)
  if (length(bad)) stop(sprintf("Unexpected StoreDryCode(s): %s", paste(sort(bad), collapse = ", ")))
  
  # --- Plotter (probability scale; optional GLM overlays; robust caption) ---
  plot_accession_overlay_gb <- function(df, acc_rows) {
    fam <- acc_rows$Family[1]; sp <- acc_rows$TaxonName[1]; acc <- acc_rows$AcquisitionNum[1]
    base_year <- acc_rows$baseline_year[1]; base_viab <- acc_rows$baseline_viab[1]; thr <- acc_rows$threshold[1]
    
    if (is.na(thr) || thr <= 0 || is.na(base_year) || is.na(base_viab) || base_viab <= 0)
      return(invisible(NULL))
    
    stor_list <- dat %>%
      filter(Family == fam, TaxonName == sp, AcquisitionNum == acc) %>%
      filter(!is.na(YearsDifference), !is.na(`%germin`)) %>%
      pull(StoreDryCode) %>% unique() %>% setdiff("Initial")
    if (!length(stor_list)) return(invisible(NULL))
    
    pieces <- lapply(stor_list, function(stor) {
      collapse_by_year_storage(df, fam, sp, acc, strategy = "max") %>%
        filter(StoreDryCode == stor) %>%
        mutate(
          `%germin`       = as.numeric(`%germin`),
          YearsDifference = as.numeric(YearsDifference),
          nongerm         = `Number sown` - `Number germin`,
          prop            = pmin(pmax(`%germin` / 100, 0), 1)
        ) %>%
        arrange(YearsDifference)
    })
    sub_all <- bind_rows(pieces)
    if (!nrow(sub_all)) return(invisible(NULL))
    
    # factors/colors
    storage_levels <- c("-18C", "5C", "Ambient")
    sub_all$StoreDryCode <- factor(sub_all$StoreDryCode, levels = storage_levels)
    storage_colors <- c("-18C" = "#1b9e77", "5C" = "#d95f02", "Ambient" = "#7570b3")
    
    # latest >= P70 join
    latest_tbl <- acc_rows %>% select(StoreDryCode, max_year_meeting_p70)
    sub_all <- sub_all %>%
      left_join(latest_tbl, by = "StoreDryCode") %>%
      mutate(is_latest_ok = !is.na(max_year_meeting_p70) &
               (abs(YearsDifference - max_year_meeting_p70) < 1e-9) &
               `%germin` >= thr)
    
    thr01 <- thr/100
    baseline_df <- data.frame(YearsDifference = base_year, g01 = base_viab/100)
    storages_str <- paste(sort(unique(as.character(sub_all$StoreDryCode))), collapse = " · ")
    
    # Which storages are eligible for modeling?
    elig_glm <- sub_all %>%
      group_by(StoreDryCode) %>%
      summarise(
        n        = n(),
        nyrs     = n_distinct(YearsDifference),
        mid_pts  = sum(prop > 0 & prop < 1, na.rm = TRUE),
        .groups  = "drop"
      ) %>%
      filter(n >= 3, nyrs >= 2, mid_pts >= 2) %>%
      pull(StoreDryCode) %>% as.character() %>% sort()
    
    # Caption (robust fit, warnings muffled, falls back to brglm2)
    glm_caption <- NULL
    if (show_glm_caption && length(elig_glm)) {
      out_lines <- vector("list", length(elig_glm))
      for (i in seq_along(elig_glm)) {
        st <- elig_glm[i]
        sub_st <- sub_all[sub_all$StoreDryCode == st, ]
        m <- try(fit_probit_robust(sub_st), silent = TRUE)
        if (!inherits(m, "try-error")) {
          td   <- broom::tidy(m)
          slope<- td$estimate[td$term == "YearsDifference"]
          pval <- td$p.value[td$term == "YearsDifference"]
          nobs <- nrow(model.frame(m))
          out_lines[[i]] <- sprintf("%s=%.3f (p=%.3g, n=%d)", st, slope, pval, nobs)
        } else {
          out_lines[[i]] <- sprintf("%s=n/a", st)
        }
      }
      glm_caption <- paste0("Probit slope \u03B21 (per storage): ", paste(out_lines, collapse = "; "))
    }
    
    p <- ggplot(sub_all, aes(x = YearsDifference, y = prop, color = StoreDryCode)) +
      { if (draw_glm_overlays && length(elig_glm))
        geom_smooth(
          data = dplyr::filter(sub_all, StoreDryCode %in% elig_glm),
          aes(x = YearsDifference, y = prop, group = StoreDryCode, color = StoreDryCode,
              weight = `Number sown`),
          method = "glm",
          method.args = list(family = binomial(link = "probit")),
          se = TRUE, alpha = 0.20, linewidth = 0.8, inherit.aes = FALSE
        )
      } +
      geom_line(aes(group = StoreDryCode), linewidth = 0.8, alpha = 0.9) +
      geom_point(size = 2.6) +
      geom_hline(yintercept = thr01, linetype = "dashed", linewidth = 0.7, color = "grey30") +
      annotate("text", x = Inf, y = thr01, hjust = 1.02, vjust = -0.5,
               label = paste0("P70 (global) = ", round(thr, 1), "%"),
               size = 3.3, color = "grey30") +
      geom_point(data = baseline_df,
                 aes(x = YearsDifference, y = g01, shape = "Baseline"),
                 inherit.aes = FALSE, size = 3.6, stroke = 1.1, fill = "white", color = "black") +
      geom_point(data = dplyr::filter(sub_all, is_latest_ok),
                 aes(x = YearsDifference, y = prop, shape = "Latest ≥ P70"),
                 inherit.aes = FALSE, size = 3.6, stroke = 1.0, fill = "grey85", color = "black") +
      scale_y_continuous(limits = c(0, 1),
                         labels = scales::percent_format(accuracy = 1),
                         expand = expansion(mult = c(0.02, 0.05))) +
      scale_color_manual(values = storage_colors, name = "Storage", drop = FALSE) +
      scale_shape_manual(values = c("Baseline" = 21, "Latest ≥ P70" = 24), name = "Markers") +
      labs(
        title = paste0(sp, " — ", acc),
        subtitle = paste0("GLOBAL baseline: ", round(base_viab, 1), "% at year ", base_year,
                          " | Storages: ", storages_str,
                          " | Triangles = latest ≥ P70 (per storage)"),
        x = "Years since collection",
        y = "Percent germination",
        caption = glm_caption
      ) +
      theme_bw(base_size = 12) +
      theme(panel.grid.minor = element_blank(),
            legend.position  = "right",
            legend.title     = element_text(face = "bold"),
            plot.title       = element_text(face = "bold"),
            plot.subtitle    = element_text(color = "grey30"))
    
    outfile <- file.path(plots_dir_overlays,
                         paste0(gsub("[^A-Za-z0-9]+","_", sp), "_", acc, "_OVERLAY.png"))
    ggsave(outfile, plot = p, width = 9, height = 5.6, dpi = 220)
    invisible(outfile)
  }
  
  # --- Which accessions to draw (same filter as your pipeline) ---
  acc_groups <- support_flags_bystr_gb %>%
    filter(supports_storage_interval) %>%
    group_by(Family, TaxonName, AcquisitionNum) %>%
    group_split()
  
  invisible(lapply(acc_groups, function(g) plot_accession_overlay_gb(dat, g)))
  message("Overlay plots saved to: ", plots_dir_overlays)
}




plot_rci_overlays_only(
  infile_army = "C:/Users/nking/Documents/R/RCI/AYY_Species_Summary_All_with_years_plusArmy.csv",
  root_out    = "RCI_outputs",
  subfolder   = "global_baseline_plus_army",
  plots_subdir = "p70_plots_overlays_GLOBALbaseline_glmSmooth"  #need to change at beginning of this function chunk as well when switching/adding subfolders
)






##Supporting Cyanea pinnatifida
## === Quick probe for Cyanea pinnatifida / accession 81021001 ===
## Run this AFTER run_rci_global_baseline_plus_army()

library(dplyr); library(readr); library(tidyr); library(stringr)

# ---- set species/accession + where the function wrote files
fam <- "Campanulaceae"
sp  <- "Cyanea pinnatifida"
acc <- "81021001"  # keep as character
root_out <- "RCI_outputs"
subfolder <- "global_baseline_plus_army"
out_dir_main <- file.path(root_out, subfolder)

stopifnot(exists(".dat_debug"))
dat <- .dat_debug

# --- helper: baseline for THIS accession (same ≤5y/“force initial” rule you used)
baseline_for_one <- function(df, fam, sp, acc, window_years = 5, force_initial_if_two_points = TRUE){
  d <- df %>%
    filter(Family==fam, TaxonName==sp, AcquisitionNum==acc) %>%
    mutate(YearsDifference = suppressWarnings(as.numeric(YearsDifference)),
           `%germin`       = suppressWarnings(as.numeric(`%germin`))) %>%
    filter(!is.na(YearsDifference), !is.na(`%germin`)) %>%
    group_by(YearsDifference) %>%
    summarise(max_germin = max(`%germin`, na.rm=TRUE), .groups="drop") %>%
    arrange(YearsDifference)
  if (!nrow(d)) return(list(baseline_year=NA_real_, baseline_viab=NA_real_, thr=NA_real_))
  yrs <- sort(unique(d$YearsDifference))
  earliest <- min(yrs, na.rm=TRUE); upper <- earliest + window_years
  if (force_initial_if_two_points && length(yrs)==2 && min(yrs) <= 1) {
    force_year <- if (0 %in% yrs) 0 else 1
    pick <- d %>% filter(YearsDifference==force_year) %>% arrange(desc(max_germin)) %>% slice(1)
  } else {
    cand <- d %>% filter(YearsDifference >= earliest, YearsDifference <= upper)
    if (!nrow(cand)) cand <- d %>% filter(YearsDifference == earliest)
    pick <- cand %>% arrange(desc(max_germin), YearsDifference) %>% slice(1)
  }
  list(baseline_year = pick$YearsDifference, baseline_viab = pick$max_germin, thr = 0.7 * pick$max_germin)
}

# --- helper: collapse replicates within year *within storage* (max strategy)
collapse_by_year_storage <- function(df, fam, sp, acc){
  df %>%
    filter(Family==fam, TaxonName==sp, AcquisitionNum==acc) %>%
    filter(!is.na(YearsDifference),
           !is.na(`Number sown`), !is.na(`Number germin`),
           `Number sown`>0, `Number germin`>=0) %>%
    mutate(p = `Number germin`/`Number sown`) %>%
    arrange(StoreDryCode, YearsDifference, desc(p), desc(`Number sown`)) %>%
    group_by(StoreDryCode, YearsDifference) %>% slice(1) %>% ungroup() %>%
    transmute(StoreDryCode,
              YearsDifference = as.numeric(YearsDifference),
              `%germin`       = 100 * (`Number germin`/`Number sown`))
}

# (1) species-level recollection interval (what we compare against)
species_rec <- readr::read_csv(
  file.path(out_dir_main, "p70_species_summary_filtered_with_support_and_CI.csv"),
  show_col_types = FALSE
) %>%
  filter(Family==fam, TaxonName==sp) %>%
  pull(recollection_interval_years) %>% unique()
cat("Species recollection interval:", species_rec, "years\n")

# (2) ensure accession has ≥2 distinct test years overall (gate used in your pipeline)
nyrs <- dat %>%
  filter(Family==fam, TaxonName==sp, AcquisitionNum==acc, !is.na(YearsDifference)) %>%
  summarise(nyrs = n_distinct(YearsDifference)) %>% pull(nyrs)
cat("Accession", acc, "distinct test years:", nyrs, "\n")

# (3) compute this accession’s GLOBAL baseline + threshold
bl <- baseline_for_one(dat, fam, sp, acc)
cat("Baseline:", round(bl$baseline_viab,1), "% at year", bl$baseline_year, "→ P70 =", round(bl$thr,1), "%\n")

# (4) pooled (across storages) max year meeting P70 for this accession
sub_all <- collapse_by_year_storage(dat, fam, sp, acc) %>% filter(StoreDryCode!="Initial")
my <- sub_all %>% filter(`%germin` >= bl$thr) %>% summarise(mx = ifelse(n()>0, max(YearsDifference, na.rm=TRUE), NA_real_)) %>% pull(mx)
cat("max_year_meeting_p70 (pooled):", my, "\n")

# (5) classify exactly how the main script would
margin_years <- 5; eps <- 1e-8
is_supporting <- is.finite(my) && is.finite(species_rec) && (my + eps >= species_rec)
pot_simple    <- !is_supporting && is.finite(my) && is.finite(species_rec) &&
  (my + margin_years >= species_rec) && (my + eps < species_rec)

cat("Supporting at species interval? ", is_supporting, "\n",
    "Potential (simple within +", margin_years, "y)? ", pot_simple, "\n", sep="")

# (6) extra context dump (latest ≥P70 per storage)
by_stor <- sub_all %>%
  group_by(StoreDryCode) %>%
  summarise(latest_ge_p70 = {
    ok <- YearsDifference[`%germin` >= bl$thr]
    if (length(ok)) max(ok, na.rm=TRUE) else NA_real_
  }, .groups="drop")
by_stor






