# Figure 3. MS lesion location and survival after glioblastoma diagnosis.
#  a  Kaplan-Meier OS, brainstem/pons lesion vs none reported (0-15-month axis as in Figs 1a/2a),
#     curves labelled directly, log-rank P, number at risk under each tick.
#  b  Table-forest: unadjusted Cox model for each lesion site (lesion vs none reported) with
#     Benjamini-Hochberg q values, plus the brainstem/pons model adjusted for EDSS at MS diagnosis
#     and (ADD_RT_ADJ) for RT + TMZ. Columns follow Fig. 1c (stats_output_R/Figure1c_table_columns.csv),
#     extended by the q column.
# Layout (LAYOUT below): "wide" (chosen) = panel a spans to the right edge of the table, box aspect
# 2.6:1, at-risk table under it; "narrow" = the 74 x 44 mm box of Figs 1a/2a, top left.
#
# Same visual system as Figures 1-2: shared grid, theme, table-forest and canvas helpers in 00_setup.R.
# Run R/figure1.R first (it writes the column positions used here).
source("R/00_setup.R")
if (!requireNamespace("readxl", quietly = TRUE)) stop("Figure 3 needs the readxl package: install.packages(\"readxl\")")
d <- load_cohort()

# lesion sites in anatomical order, with display names and groups (shared by panels b and c)
SITES <- data.frame(
  var   = c("Periventricular", "Juxtacortical", "DeepWhiteMatter", "CorpusCallosum",
            "Brainstem", "Cerebellum", "SpinalCord", "OpticPathway"),
  label = c("Periventricular", "Juxtacortical", "Deep white matter", "Corpus callosum",
            "Brainstem/pons", "Cerebellum", "Spinal cord", "Optic pathway"),
  group = rep(c("Supratentorial", "Infratentorial", "Other"), c(4, 2, 2)))
stopifnot(all(SITES$var %in% names(d)), !anyNA(d[, SITES$var]), all(unlist(d[, SITES$var]) %in% c(0, 1)))
KEY <- "Brainstem"                                  # site examined in panel a and adjusted in c
ADD_RT_ADJ <- TRUE                                  # add a row adjusted for RT + TMZ (author decision)
MIN_PER_GROUP <- 2                                  # sites with fewer patients in either group are skipped

# ============================ statistics ==================================
d$key <- factor(ifelse(d[[KEY]] == 1, "lesion", "none"), levels = c("lesion", "none"))
fits <- lapply(levels(d$key), function(g)
  survfit(Surv(OS_time_months, OS_event) ~ 1, data = d[d$key == g, ], conf.type = "log-log"))
names(fits) <- levels(d$key)
km_tab <- bind_rows(lapply(levels(d$key), function(g) {
  m <- km_median(d[d$key == g, ])
  data.frame(group = g, n = sum(d$key == g), deaths = sum(d$OS_event[d$key == g]), median = m["median"],
             flat_to = m["flat_to"], lo_txt = ci_bound_txt(m["lo"], m["lo_ne"]), hi_txt = ci_bound_txt(m["hi"], m["hi_ne"]))
}))
lr <- survdiff(Surv(OS_time_months, OS_event) ~ key, data = d)
lr_p <- pchisq(lr$chisq, df = 1, lower.tail = FALSE)

# site frequencies (stats output; the n columns of panel b carry the same counts)
SITES$n   <- vapply(SITES$var, function(v) sum(d[[v]] == 1), 0)
SITES$pct <- 100 * SITES$n / nrow(d)

# unadjusted Cox model per site (lesion vs none reported) + BH-FDR across the sites modelled
SITES$modelled <- SITES$n >= MIN_PER_GROUP & nrow(d) - SITES$n >= MIN_PER_GROUP
res <- bind_rows(lapply(which(SITES$modelled), function(i)
  transform(cox_row(SITES$label[i], bin(d, d[[SITES$var[i]]] == 1), "x"), group = SITES$group[i])))
res$q <- p.adjust(res$p, method = "BH")
# brainstem/pons adjusted for a covariate, complete cases; one table row under its own heading
adj_model <- function(df, heading) {
  df$x <- as.integer(df[[KEY]] == 1)
  covs <- setdiff(names(df), c("x", "OS_time_months", "OS_event", KEY))
  f <- coxph(as.formula(paste("Surv(OS_time_months, OS_event) ~ x +", paste(covs, collapse = " + "))),
             data = df, ties = "efron")
  sa <- summary(f)
  list(fit = sa, row = data.frame(
    label = SITES$label[SITES$var == KEY], n = sa$n, events = sa$nevent,
    n1 = sum(df$x == 1), ev1 = sum(df$OS_event[df$x == 1]), n0 = sum(df$x == 0), ev0 = sum(df$OS_event[df$x == 0]),
    med1 = NA, med0 = NA, flat1 = NA, flat0 = NA,
    HR = sa$conf.int["x", 1], lo = sa$conf.int["x", 3], hi = sa$conf.int["x", 4],
    p = sa$coefficients["x", 5], group = heading, q = NA, no_median = TRUE))
}
base_cols <- c("OS_time_months", "OS_event", KEY)
m_edss <- adj_model(d[!is.na(d$EDSS_MS), c(base_cols, "EDSS_MS")], "Adjusted for EDSS at MS diagnosis")
sa <- m_edss$fit
res_adj <- m_edss$row
edss_hr <- sa$conf.int["EDSS_MS", c(1, 3, 4)]; edss_p <- sa$coefficients["EDSS_MS", 5]
if (ADD_RT_ADJ) {                    # RT + TMZ yes vs no; "Unknown" excluded (complete cases)
  rt <- d[d$RT_TMZ %in% c("Yes", "No"), base_cols]; rt$RT_TMZ_yes <- as.integer(d$RT_TMZ[d$RT_TMZ %in% c("Yes", "No")] == "Yes")
  m_rt <- adj_model(rt, "Adjusted for RT + TMZ (complete cases)")
  res_adj <- rbind(res_adj, m_rt$row)
}
res <- bind_rows(transform(res, no_median = FALSE), res_adj)
rownames(res) <- NULL

# sensitivity: exclude patients whose MS lesions were never imaged (coded 0 at every site although
# their lesion status is unknown). Detected from the free-text lesion column of the raw workbook.
raw <- readxl::read_excel(file.path(DATA, "MS_GBM_literature_cases_raw.xlsx"), sheet = "Sheet A Patients")
not_imaged <- raw$CaseID[grepl("not imaged", raw[["Location of the MS Lesion"]], ignore.case = TRUE)]
not_imaged <- intersect(not_imaged, d$CaseID)
stopifnot(all(rowSums(d[d$CaseID %in% not_imaged, SITES$var]) == 0))   # they are coded 0 everywhere
ds <- d[!d$CaseID %in% not_imaged, ]
sens <- bind_rows(lapply(which(SITES$modelled), function(i)
  transform(cox_row(SITES$label[i], bin(ds, ds[[SITES$var[i]]] == 1), "x"), var = SITES$var[i])))
sens$q <- p.adjust(sens$p, method = "BH")

# ============================ panel a (size-independent parts) ============
XMAX <- KM_XMAX; XBRK <- KM_XBRK
KM_LAB <- c(lesion = "Brainstem/pons lesion", none = "No brainstem/pons lesion")
STYLE <- data.frame(grp = names(fits), lty = c("solid", "42"), col = c("black", "black"))
add_style <- function(z) cbind(z, STYLE[match(z$grp, STYLE$grp), c("lty", "col")])   # keeps row order
st <- bind_rows(lapply(names(fits), function(g) { z <- km_steps(fits[[g]], XMAX, stop_at_last = TRUE); z$grp <- g; z }))
cz <- bind_rows(lapply(names(fits), function(g) { z <- km_censor(fits[[g]], XMAX); z$grp <- rep(g, nrow(z)); z }))
cz <- cz[cz$time > 0, ]               # marks at t = 0 would sit on the y-axis; stated in the legend
st <- add_style(st); cz <- add_style(cz)
# direct labels: brainstem/pons right of its final drop at 4 months; none above its 8-10-month step
curve_lab <- add_style(data.frame(grp = names(fits), x = c(4.4, 8.2), y = c(0.10, 0.48),
                                  hjust = c(0, 0), vjust = c(0.5, 0)))
pa <- ggplot(st, aes(time, surv)) +
  geom_hline(yintercept = seq(0.2, 1, 0.2), linewidth = lw(LWD_GRID), colour = GREY_GRID) +
  geom_path(aes(group = grp, linetype = lty, colour = col), linewidth = lw(LWD_CURVE), linejoin = "mitre") +
  geom_point(data = cz, aes(colour = col), shape = 3, size = 1.2, stroke = 0.4) +
  geom_text(data = curve_lab, aes(x, y, label = KM_LAB[grp], hjust = hjust, vjust = vjust, colour = col),
            family = FONT, size = TXT) +
  annotate("text", x = XMAX, y = 0.95, hjust = 1, vjust = 1, family = FONT, size = TXT, parse = TRUE,
           label = sprintf('"Log-rank "*italic(P)*" = %s"', fmt_p(lr_p))) +
  scale_linetype_identity() + scale_colour_identity() +
  scale_x_continuous(limits = c(0, XMAX), breaks = XBRK, expand = c(0, 0)) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2), expand = c(0, 0),
                     labels = c("0", "0.2", "0.4", "0.6", "0.8", "1.0")) +
  coord_cartesian(clip = "off") +
  labs(x = "Time since glioblastoma diagnosis, mo", y = "Probability of overall survival") +
  theme_journal()

# ============================ table-forest settings (panel b) ==============
col_file <- file.path(STATS, "Figure1c_table_columns.csv")   # written by R/figure1.R
if (!file.exists(col_file)) stop("Run R/figure1.R first: Figure 3b reuses the column positions of Figure 1c")
cols <- read_csv(col_file, show_col_types = FALSE); cols <- setNames(cols$value, cols$name)
make_tf <- function(d_hdr1)
  tf_layout(res, d_hdr1 = d_hdr1, hr_lim = c(0.05, 20), cols = cols,
            comp_lab = "Lesion site", span_lab = c("Lesion", "No lesion"),
            breaks = c(0.05, 0.2, 1, 5, 20), minor = c(0.1, 0.5, 2, 10))   # 1-2-5 series, every other labelled
tf <- make_tf(0)                      # rows and checks (depths are set per layout below)
if (any(tf$rows$ends != "none")) message("Note: CI clamped at the forest axis for: ",
                                         paste(tf$rows$label[tf$rows$ends != "none"], collapse = ", "))

# ============================ layouts =====================================
W <- DOUBLE_COL_MM; A_X <- 22         # a's box starts where it does in Fig. 2a (room for at-risk labels)
LAYOUT <- "wide"                      # author's choice; "narrow" kept as an alternative
LAYOUTS <- list(
  narrow = c(PW = BOX_W, PH = BOX_H),                              # same box as Figs 1a/2a
  wide   = c(PW = R_EDGE - A_X, PH = round((R_EDGE - A_X) / 2.6))) # full table width, aspect 2.6:1
build_layout <- function(v) {
  PW <- LAYOUTS[[v]][["PW"]]; PH <- LAYOUTS[[v]][["PH"]]; MM_MO <- PW / XMAX
  # check: no curve label touches a curve at this box size
  lab_chk <- transform(curve_lab, grp = KM_LAB[grp])
  stopifnot(all(vapply(seq_len(nrow(lab_chk)), function(i)
    label_clears(lab_chk[i, ], transform(st, grp = KM_LAB[grp]), mm_per_x = MM_MO, box_h = PH), logical(1))))
  D_PBOT  <- D_PTOP + PH                  # a's x-axis baseline
  D_RISK1 <- D_PBOT + 11.0                # "No. at risk" heading
  D_RISKS <- D_RISK1 + 3.4 * seq_along(fits)
  D_BTIT  <- max(D_RISKS) + 10            # author spacing preference (as Fig. 2)
  tf <- make_tf(D_BTIT + 4.0)
  H  <- tf$d_end
  yy <- function(depth) H - depth
  let  <- data.frame(x = X_LET, y = yy(c(D_TITLE, D_BTIT)), label = c("a", "b"))
  ttl  <- data.frame(x = let$x + 3.0, y = let$y,
                     label = c("Brainstem/pons lesions", "Unadjusted and adjusted Cox models"))
  risk <- bind_rows(lapply(seq_along(fits), function(k)
    data.frame(x = A_X + XBRK * MM_MO, y = yy(D_RISKS[k]), label = at_risk(fits[[k]], XBRK))))
  risk_lab <- data.frame(x = X_LET + 1.5, y = yy(D_RISKS), label = c("Lesion", "No lesion"))
  overlay <- canvas(W, H, list(
    tf_layers(tf, yy),
    annotate("text", x = X_LET, y = yy(D_RISK1), label = "No. at risk", hjust = 0, family = FONT, size = TXT),
    txt_layer(risk), txt_layer(risk_lab, hjust = 0),
    txt_layer(ttl, hjust = 0, vjust = 0),
    letter_layer(let)))
  fig <- gTree(children = gList(place_panel(pa, A_X, yy(D_PBOT), PW, PH), place_panel(overlay, 0, 0, W, H)))
  name <- "Figure3"
  save_fig(fig, name, W, H)
  list(name = name, H = H, PW = PW, PH = PH)
}

# ============================ legend notes (all values computed) ===========
beyond <- d[d$OS_time_months > XMAX, ]
d0 <- d[d$OS_time_months == 0, ]
grp_word <- c(lesion = "brainstem/pons lesion", none = "no brainstem/pons lesion")
cnt <- function(v) { tb <- table(factor(v, levels = names(grp_word))); tb <- tb[tb > 0]
  if (length(tb) == 1) grp_word[names(tb)] else paste(sprintf("%s %d", grp_word[names(tb)], as.integer(tb)), collapse = ", ") }
deaths0 <- d0$key[d0$OS_event == 1]; cens0 <- d0$key[d0$OS_event == 0]
both <- sum(d[[KEY]] == 1 & d$Cerebellum == 1)
skipped <- SITES$label[!SITES$modelled]
start_s <- fits$lesion$surv[fits$lesion$time == 0]
time0_txt <- sprintf(paste("At time 0, %d patient%s (%s) died, so that curve starts at %s; %d patients with 0 months",
                           "of follow-up (%s) were censored (not marked)."),
                     length(deaths0), if (length(deaths0) == 1) "" else "s", cnt(deaths0),
                     formatC(start_s, format = "f", digits = 3), length(cens0), cnt(cens0))
q_key <- res$q[res$label == SITES$label[SITES$var == KEY] & !res$no_median]
sens_txt <- function(v) { r <- sens[sens$var == v, ]
  sprintf("%s %s, P = %s, q = %s", tolower(r$label), fmt_hr(r$HR, r$lo, r$hi), fmt_p(r$p), fmt_p(r$q)) }
legend_notes <- c(
  paste("Lesion sites were coded from the text and images of each case report; a site is counted only when a",
        "lesion there was reported, so absence means not reported (including not imaged or no plaque described)."),
  sprintf(paste("a, Kaplan-Meier estimates (%s); log-rank P = %s (unadjusted Cox model q = %s across the %d sites, panel b).",
                "Time axis truncated at %d months (%d patient%s followed beyond it, censored at %s months). %s",
                "Curves end at the last death when no patient remains at risk.",
                "%d of %d patients with a brainstem/pons lesion also had a cerebellar lesion."),
          paste(sprintf("%s, n = %d, %d deaths", grp_word[km_tab$group], km_tab$n, km_tab$deaths), collapse = "; "),
          fmt_p(lr_p), fmt_p(q_key), sum(SITES$modelled),
          XMAX, nrow(beyond), if (nrow(beyond) == 1) "" else "s", paste(beyond$OS_time_months, collapse = ", "),
          time0_txt, both, sum(d[[KEY]] == 1)),
  paste("b, Cox proportional hazards models, Efron method for ties; each row compares patients with a lesion reported",
        "at that site with those without (reference).",
        if (length(skipped)) sprintf("Sites with fewer than %d patients in either group were not modelled (%s).",
                                     MIN_PER_GROUP, paste(tolower(skipped), collapse = ", ")) else
          sprintf("Every site had at least %d patients in each group, so all %d were modelled.", MIN_PER_GROUP, nrow(SITES)),
        sprintf("q values, Benjamini-Hochberg false discovery rate across the %d unadjusted site models.", sum(SITES$modelled)),
        sprintf(paste("Adjusted rows: brainstem/pons lesion adjusted for EDSS at MS diagnosis (continuous; complete",
                      "cases, n = %d; EDSS HR per point %s, P = %s)%s. Medians and q are not shown for adjusted models",
                      "(\u2014); unadjusted medians are in the brainstem/pons row above."),
                sa$n, fmt_hr(edss_hr[1], edss_hr[2], edss_hr[3]), fmt_p(edss_p),
                if (ADD_RT_ADJ) sprintf(paste0("; and adjusted for RT + TMZ (yes vs no; patients with unknown treatment ",
                                               "excluded, complete cases, n = %d, %d deaths; RT + TMZ HR %s, P = %s)"),
                                        m_rt$fit$n, m_rt$fit$nevent,
                                        fmt_hr(m_rt$fit$conf.int["RT_TMZ_yes", 1], m_rt$fit$conf.int["RT_TMZ_yes", 3],
                                               m_rt$fit$conf.int["RT_TMZ_yes", 4]),
                                        fmt_p(m_rt$fit$coefficients["RT_TMZ_yes", 5])) else ""),
        sprintf(paste("Sensitivity analysis excluding the %d patient%s whose MS lesions were not imaged (coded as no lesion",
                      "at every site; n = %d, q across %d sites): %s; %s."),
                length(not_imaged), if (length(not_imaged) == 1) "" else "s", nrow(ds), nrow(sens),
                sens_txt("Periventricular"), sens_txt(KEY)),
        "Median OS from Kaplan-Meier estimates; median = first time at which the Kaplan-Meier estimate falls to 0.5",
        "or below.", tf_flat_note(tf$rows, roles = c("lesion group", "no-lesion group")),
        "P values are Wald tests. HR <1 indicates lower risk of death with a lesion at that site. Hazard ratios are",
        "plotted on a log scale. Squares, point estimates; horizontal lines, 95% CIs. EDSS, Expanded Disability Status Scale."))
legend_notes <- gsub("  +", " ", legend_notes)
caption <- paste("Fig. 3  MS lesion location and survival after glioblastoma diagnosis.", paste(legend_notes, collapse = " "))
built <- list(build_layout(LAYOUT)); save_onpage(built[[1]]$name, W, built[[1]]$H, caption)
close_measure_device()

# ============================ statistics shown in the figure =============
write_csv(cbind(km_tab, logrank_chisq = lr$chisq, logrank_df = 1, logrank_p = lr_p), file.path(STATS, "Figure3a_km.csv"))
write_csv(bind_rows(lapply(names(fits), function(g) data.frame(group = g, time = XBRK, n_at_risk = at_risk(fits[[g]], XBRK)))),
          file.path(STATS, "Figure3a_at_risk.csv"))
write_csv(SITES, file.path(STATS, "Figure3_lesion_sites.csv"))
write_csv(res, file.path(STATS, "Figure3b_cox.csv"))
write_csv(transform(sens, excluded = paste(not_imaged, collapse = ";")), file.path(STATS, "Figure3b_sensitivity_not_imaged.csv"))
model_csv <- function(f, file) write_csv(data.frame(term = rownames(f$conf.int), HR = f$conf.int[, 1], lo = f$conf.int[, 3],
                                                   hi = f$conf.int[, 4], p = f$coefficients[, 5], n = f$n, events = f$nevent),
                                        file.path(STATS, file))
model_csv(sa, "Figure3b_brainstem_edss_model.csv")
if (ADD_RT_ADJ) model_csv(m_rt$fit, "Figure3b_brainstem_rt_tmz_model.csv")

for (b in built) cat(sprintf("%s (%s layout): %d x %.1f mm (panel a box %.1f x %.1f mm)\n", b$name, LAYOUT, W, b$H, b$PW, b$PH))
print(km_tab, row.names = FALSE)
cat(sprintf("log-rank chi-sq %.2f, P = %s\n", lr$chisq, fmt_p(lr_p)))
print(SITES[, c("label", "group", "n", "pct", "modelled")], row.names = FALSE)
rows <- tf$rows
print(data.frame(label = rows$label, lesion = paste(rows$nd1, rows$m1), none = paste(rows$nd0, rows$m0),
                 HR = rows$hr, P = rows$pv, q = rows$qv), right = FALSE)
cat("Sensitivity (excluding not imaged:", not_imaged, "):\n"); print(data.frame(label = sens$label, HR = fmt_hr(sens$HR, sens$lo, sens$hi),
  P = fmt_p(sens$p), q = fmt_p(sens$q), n = sens$n), right = FALSE)
cat("Forest CI ends:", paste(tf$rows$ends, collapse = " "), "\n")
cat(sprintf("EDSS (per point) in adjusted model: HR %s, P = %s\n", fmt_hr(edss_hr[1], edss_hr[2], edss_hr[3]), fmt_p(edss_p)))
cat("\nLegend notes (for the figure legend):\n", paste0("  ", legend_notes, "\n"))
