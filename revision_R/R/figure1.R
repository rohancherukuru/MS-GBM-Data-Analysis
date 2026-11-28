# Figure 1. Overall survival after glioblastoma diagnosis in patients with multiple sclerosis.
#  a  Kaplan-Meier OS of the published cases: 95% CI band (log-log), median, number at risk
#     under each tick. Time axis 0-15 months (the last death is at 14 months).
#  b  TriNetX cohort: median OS as horizontal bars with capped 95% CI whiskers, MS + GBM vs GBM alone,
#     on a twin of a's plotting box and 0-15-month axis, with the hazard ratio as a summary block
#     (data/trinetx_summary.csv).
#  c  Table-forest of unadjusted Cox models in the published cases (JAMA column order:
#     comparison | group | reference | HR (95% CI) | P | forest strip).
#
# Layout: everything is placed on one canvas in millimetres (place_panel() in 00_setup.R).
# Panels a and b are identical plotting boxes on the same baseline; column widths in c are measured
# from the text they hold, so nothing collides and no column is wider than it needs to be.
source("R/00_setup.R")
d <- load_cohort()

# ============================ statistics ==================================
fit <- survfit(Surv(OS_time_months, OS_event) ~ 1, data = d, conf.type = "log-log")
med <- km_median(d)

tx <- read_csv(file.path(DATA, "trinetx_summary.csv"), show_col_types = FALSE)
hr_tx <- tx[tx$group == "hazard_ratio", ]
gb    <- tx[match(c("MS + GBM", "GBM alone"), tx$group), ]

sub_in <- function(var, levels) d[d[[var]] %in% levels, ]
s_rb <- sub_in("Surgery", c("Resection", "Biopsy"))
s_rn <- sub_in("Surgery", c("Resection", "No surgery"))
s_rt <- sub_in("RT_TMZ", c("Yes", "No"))
s_ms <- sub_in("MS_type_cat", c("RRMS", "SPMS"))
dur  <- median(d$MS_duration_years)
res <- bind_rows(
  cox_row("Resection vs biopsy only", bin(s_rb, s_rb$Surgery == "Resection"), "x"),
  cox_row("Resection vs no surgery",  bin(s_rn, s_rn$Surgery == "Resection"), "x"),
  cox_row("RT + TMZ vs no RT + TMZ",  bin(s_rt, s_rt$RT_TMZ == "Yes"), "x"),
  cox_row("Age >55 vs \u226455 y",    bin(d, d$Age_years > 55), "x"),
  cox_row("EDSS at MS diagnosis \u22656 vs <6", bin(d, d$EDSS_MS >= 6), "x"),
  cox_row("SPMS vs RRMS",             bin(s_ms, s_ms$MS_type_cat == "SPMS"), "x"),
  cox_row(sprintf("MS duration >%g vs \u2264%g y", dur, dur), bin(d, d$MS_duration_years > dur), "x"))
rownames(res) <- NULL
res$group <- rep(c("Treatment", "Patient and MS characteristics"), c(3, 4))

# ============================ page geometry (mm) ==========================
# Shared grid (X_LET, R_EDGE, GAP, RH, BOX_W/H, KM axis, D_TITLE, D_PTOP) is defined in 00_setup.R.
W   <- DOUBLE_COL_MM             # 183 mm, double column
A_X <- 15; PW <- BOX_W; PH <- BOX_H   # plotting box of a and of b
B_X <- R_EDGE - PW               # b's box is right-aligned; gap to a's box = B_X - (A_X + PW) ~ 18 mm
B_LET <- B_X - 5                 # letter b (b has no y-axis labels)
XMAX <- KM_XMAX; XBRK <- KM_XBRK # time axis of a and b (months)
MM_MO <- PW / XMAX               # mm per month on both axes

# vertical positions as depth from the top edge; converted to canvas y once H is known
D_PBOT  <- D_PTOP + PH           # shared x-axis baseline of a and b
D_RISK1 <- D_PBOT + 11.0         # "No. at risk" (centre), ~3 mm below the axis title as in JAMA
D_RISK2 <- D_RISK1 + 3.4         # at-risk counts (centre)
D_CTIT  <- D_RISK2 + 6.8         # baseline of letter/title c
tf <- tf_layout(res, d_hdr1 = D_CTIT + 4.6, hr_lim = c(0.01, 10))   # c: table-forest geometry
H  <- tf$d_end                   # figure height (ends with the forest axis title)
yy <- function(depth) H - depth  # depth from top -> canvas y

# ============================ a  Kaplan-Meier ============================
st <- km_steps(fit, XMAX)
cz <- km_censor(fit, XMAX)
cz <- cz[cz$time > 0, ]   # marks at t = 0 would sit on the y-axis; stated in the legend instead
MED_Y <- 0.95             # top of the in-plot summary text (a's median block, b's HR block)
pa <- ggplot(st, aes(time)) +
  geom_ribbon(aes(ymin = lower, ymax = upper), fill = GREY_CI, colour = NA) +
  geom_hline(yintercept = seq(0.2, 1, 0.2), linewidth = lw(LWD_GRID), colour = GREY_GRID) +  # above band
  annotate("segment", x = 0, xend = med["median"], y = 0.5, yend = 0.5,
           linetype = "22", linewidth = lw(LWD_AXIS), colour = GREY_REF) +
  annotate("segment", x = med["median"], xend = med["median"], y = 0, yend = 0.5,
           linetype = "22", linewidth = lw(LWD_AXIS), colour = GREY_REF) +
  geom_path(aes(y = surv), linewidth = lw(LWD_CURVE), linejoin = "mitre") +   # path keeps step order
  geom_point(data = cz, aes(time, surv), shape = 3, size = 1.2, stroke = 0.4) +
  annotate("text", x = 6, y = MED_Y, hjust = 0, vjust = 1, family = FONT, size = TXT, lineheight = 1.15,
           label = sprintf("Median OS, %s mo (95%% CI, %s\u2013%s)\n%d patients, %d deaths",
                           fmt_num(med["median"]), fmt_num(med["lo"]), fmt_num(med["hi"]),
                           nrow(d), sum(d$OS_event))) +
  scale_x_continuous(limits = c(0, XMAX), breaks = XBRK, expand = c(0, 0)) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2), expand = c(0, 0),
                     labels = c("0", "0.2", "0.4", "0.6", "0.8", "1.0")) +
  coord_cartesian(clip = "off") +
  labs(x = "Time since glioblastoma diagnosis, mo", y = "Probability of overall survival") +
  theme_journal()

# ============================ b  TriNetX: median OS ======================
# Twin of a: same box, same 0-15-month axis, same L-shaped frame (y-axis line without ticks).
# Horizontal bars from 0 to the median (MS + GBM on top, matching "MS + GBM vs GBM alone"); 95% CI
# as capped whiskers, black beyond the bar; inside the bar white on the dark fill, black on the light. A text line
# above each bar carries the group label; the median (95% CI) goes just right of the upper cap if it
# fits before 15 months for both bars, otherwise right-aligned on the label line. No gridlines.
b <- data.frame(med = gb$median_os_months, lo = gb$ci_low, hi = gb$ci_high, y = c(0.56, 0.26),
                fill = c("grey55", "grey85"),
                ink_in = c("white", "black"),                # whisker colour inside each bar (contrast)
                lab = sprintf("%s (n = %s)", gb$group, formatC(gb$n, format = "d", big.mark = ",")),
                val = sprintf("%s (%s\u2013%s)", fmt_num(gb$median_os_months),
                              fmt_num(gb$ci_low), fmt_num(gb$ci_high)))
BAR_MM <- 4.0                                                # bar thickness (~30% of its 13-mm slot)
CAP_MM <- 1.6                                                # whisker cap height
LAB_GAP_MM <- 1.2                                            # bar top to label baseline
VAL_GAP_MM <- 1.0                                            # upper cap to value text
LWD_BAR <- pt2lwd(0.25)                                      # thin bar outline (keeps grey85 crisp)
X_TXT <- 1.0 / MM_MO                                         # text starts 1 mm right of the y-axis line
val_beside <- all(b$hi + (VAL_GAP_MM + str_mm(b$val)) / MM_MO <= XMAX)
if (!val_beside) stopifnot(all(str_mm(b$lab) + str_mm(b$val) + 3 <= PW))   # label/value must not meet
# whisker pieces: inside the bar (ink_in, with the lower cap) and beyond it (black, with the upper cap)
w_in  <- with(b, data.frame(x = lo, xend = pmin(med, hi), y = y, col = ink_in))[b$lo < b$med, ]
w_out <- with(b, data.frame(x = pmax(lo, med), xend = hi, y = y))[b$hi > b$med, ]
caps  <- with(b, data.frame(x = c(lo, hi), y = c(y, y),
                            col = c(ifelse(lo < med, ink_in, "black"), ifelse(hi > med, "black", ink_in))))
LINE_MM <- PT * 1.15 / .pt                                   # one text line (7 pt x 1.15), mm
p_tx <- fmt_p(hr_tx$p)                                       # P from trinetx_summary.csv
hr_l1 <- "Hazard ratio, MS + GBM vs GBM alone"
hr_l2_math <- sprintf('"%s (95%% CI, %s\u2013%s); "*italic(P)*" = %s"',     # plotmath, for the italic P
                      fmt_ratio(hr_tx$median_os_months), fmt_ratio(hr_tx$ci_low), fmt_ratio(hr_tx$ci_high), p_tx)
bh <- BAR_MM / 2 / PH; ch <- CAP_MM / 2 / PH; ty <- (BAR_MM / 2 + LAB_GAP_MM) / PH   # mm -> data units
pb <- ggplot(b) +
  geom_rect(aes(xmin = 0, xmax = med, ymin = y - bh, ymax = y + bh, fill = fill),
            colour = "black", linewidth = lw(LWD_BAR), linejoin = "mitre") +
  scale_fill_identity() +
  geom_segment(data = w_in,  aes(x = x, xend = xend, y = y, yend = y, colour = col), linewidth = lw(LWD_CI)) +
  geom_segment(data = w_out, aes(x = x, xend = xend, y = y, yend = y), linewidth = lw(LWD_CI), colour = "black") +
  geom_segment(data = caps, aes(x = x, xend = x, y = y - ch, yend = y + ch, colour = col), linewidth = lw(LWD_CI)) +
  scale_colour_identity() +
  geom_text(aes(x = X_TXT, y = y + ty, label = lab), hjust = 0, vjust = 0, family = FONT, size = TXT) +
  (if (val_beside)
     geom_text(aes(x = hi + VAL_GAP_MM / MM_MO, y = y, label = val), hjust = 0, vjust = 0.5, family = FONT, size = TXT)
   else
     geom_text(aes(x = XMAX, y = y + ty, label = val), hjust = 1, vjust = 0, family = FONT, size = TXT)) +
  annotate("text", x = X_TXT, y = MED_Y, label = hr_l1, hjust = 0, vjust = 1, family = FONT, size = TXT) +
  annotate("text", x = X_TXT, y = MED_Y - LINE_MM / PH, label = hr_l2_math, parse = TRUE,
           hjust = 0, vjust = 1, family = FONT, size = TXT) +
  scale_x_continuous(limits = c(0, XMAX), breaks = XBRK, expand = c(0, 0)) +
  scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) +
  coord_cartesian(clip = "off") +
  labs(x = "Median overall survival, mo", y = NULL) +
  theme_journal() +
  theme(axis.ticks.y = element_blank(), axis.text.y = element_blank())

# ============================ c  table-forest + panel-level text ==========
let <- data.frame(x = c(X_LET, B_LET, X_LET), y = yy(c(D_TITLE, D_TITLE, D_CTIT)), label = c("a", "b", "c"))
ttl <- data.frame(x = let$x + 3.0, y = let$y,
                  label = c("Published cases", "TriNetX cohort", "Unadjusted Cox models, published cases"))
risk <- data.frame(x = A_X + XBRK * MM_MO, y = yy(D_RISK2), label = at_risk(fit, XBRK))
overlay <- canvas(W, H, list(
  tf_layers(tf, yy),
  # a: number at risk; letters and titles
  annotate("text", x = X_LET, y = yy(D_RISK1), label = "No. at risk", hjust = 0, family = FONT, size = TXT),
  txt_layer(risk),
  txt_layer(ttl, hjust = 0, vjust = 0),
  letter_layer(let)))

# ============================ assemble and save ============================
fig <- gTree(children = gList(
  place_panel(pa, A_X, yy(D_PBOT), PW, PH),
  place_panel(pb, B_X, yy(D_PBOT), PW, PH),
  place_panel(overlay, 0, 0, W, H)))
save_fig(fig, "Figure1", W, H)

# ============================ legend notes (all values computed) ===========
last_death <- max(d$OS_time_months[d$OS_event == 1])
beyond     <- d[d$OS_time_months > XMAX, ]
cens0      <- sum(d$OS_time_months == 0 & d$OS_event == 0)
death0     <- sum(d$OS_time_months == 0 & d$OS_event == 1)
n_word <- function(k, one, many) sprintf("%d %s", k, if (k == 1) one else many)
legend_notes <- c(
  sprintf(paste("a, Kaplan-Meier estimate for the %d published cases with evaluable survival. Time axis truncated at %d months:",
                "the last death occurred at %g months and %s (censored at %s months), so the estimate is unchanged beyond the axis.",
                "At time 0, %s died and %s with 0 months of follow-up %s censored (not marked).",
                "Shaded band, 95%% CI (log-log transformation); dashed lines, median (first time at which the",
                "Kaplan-Meier estimate falls to 0.5 or below)."),
          nrow(d), XMAX, last_death,
          if (nrow(beyond) == 1) "1 patient remained at risk" else sprintf("%d patients remained at risk", nrow(beyond)),
          paste(beyond$OS_time_months, collapse = ", "),
          n_word(death0, "patient", "patients"), n_word(cens0, "patient", "patients"), if (cens0 == 1) "was" else "were"),
  paste("b, TriNetX Global Collaborative Network (MS diagnosed \u22651 day before GBM); bars, median OS; whiskers, 95% CI.",
        "Hazard ratio and P value as reported by the TriNetX analysis (original submission, Figure 6)."),
  paste("c, Unadjusted (univariable) Cox proportional hazards models, Efron method for ties; each row compares the",
        "first-named group with the second (reference). Median OS from Kaplan-Meier estimates; median = first time",
        "at which the Kaplan-Meier estimate falls to 0.5 or below.", tf_flat_note(tf$rows), "P values are Wald tests.",
        "HR <1 indicates lower risk of death for the first-named group. Hazard ratios are plotted on a log scale;",
        "arrowheads mark 95% CIs extending beyond the axis.",
        "Squares, point estimates; horizontal lines, 95% CIs.",
        "EDSS, Expanded Disability Status Scale; RRMS/SPMS, relapsing-remitting/secondary progressive MS;",
        "RT, radiotherapy; TMZ, temozolomide."))
save_onpage("Figure1", W, H, caption = paste(
  "Fig. 1  Overall survival after glioblastoma diagnosis in patients with multiple sclerosis.", paste(legend_notes, collapse = " ")))
close_measure_device()

# ============================ statistics shown in the figure =============
write_csv(data.frame(n = nrow(d), deaths = sum(d$OS_event), median = med["median"],
                     lo = med["lo"], hi = med["hi"], axis_max_months = XMAX, last_death_months = last_death,
                     deaths_at_0 = death0, censored_at_0 = cens0), file.path(STATS, "Figure1a_km.csv"))
write_csv(data.frame(time = XBRK, n_at_risk = at_risk(fit, XBRK)), file.path(STATS, "Figure1a_at_risk.csv"))
write_csv(tx, file.path(STATS, "Figure1b_trinetx.csv"))
write_csv(res, file.path(STATS, "Figure1c_cox.csv"))
# column positions of the 1c table, reused by later table-forests so their columns line up exactly
write_csv(data.frame(name = names(tf$cols), value = tf$cols), file.path(STATS, "Figure1c_table_columns.csv"))
writeLines(capture.output(sessionInfo()), file.path(STATS, "sessionInfo.txt"))

cat(sprintf("Figure 1: %d x %.1f mm\n", W, H))
cat(sprintf("a: median OS %s mo (95%% CI %s-%s); %d patients, %d deaths\n", fmt_num(med["median"]),
            fmt_num(med["lo"]), fmt_num(med["hi"]), nrow(d), sum(d$OS_event)))
cat(sprintf("b: HR %s (%s-%s), P = %s\n", fmt_ratio(hr_tx$median_os_months), fmt_ratio(hr_tx$ci_low),
            fmt_ratio(hr_tx$ci_high), p_tx))
rows <- tf$rows
print(data.frame(label = rows$label, group = paste(rows$nd1, rows$m1), reference = paste(rows$nd0, rows$m0),
                 HR = rows$hr, P = rows$pv), right = FALSE)
cat("\nLegend notes (for the figure legend):\n", paste0("  ", legend_notes, "\n"))
