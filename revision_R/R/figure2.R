# Figure 2. MS disease-modifying therapy (DMT) and survival after glioblastoma diagnosis.
#  a  Kaplan-Meier OS by DMT group (twin of Fig. 1a: same box, same 0-15-month axis), curves
#     labelled directly, 3-group log-rank P, number at risk per group under each tick.
#  b  Publication year of each case report (2-year bins, stacked) by DMT group; marker = treatment
#     received (RT + TMZ / no RT + TMZ / unknown); dashed line = temozolomide approval (2005).
#  c  Table-forest of unadjusted Cox models, platform and none/unknown vs high-efficacy, with the
#     column positions of Fig. 1c (read from stats_output_R/Figure1c_table_columns.csv).
#
# Same visual system as Figure 1: shared grid, theme, table-forest and canvas helpers in 00_setup.R.
source("R/00_setup.R")
d <- load_cohort()

GROUPS <- c("High-efficacy", "Platform", "None/unknown")      # order used in every panel
stopifnot(setequal(unique(d$DMT_group), GROUPS))
d$grp <- factor(d$DMT_group, levels = GROUPS)
pubyr <- read_csv(file.path(DATA, "case_publication_year.csv"), show_col_types = FALSE)
d$year <- pubyr$year[match(d$CaseID, pubyr$CaseID)]
stopifnot(!anyNA(d$year))

# ============================ statistics ==================================
fits <- lapply(GROUPS, function(g)
  survfit(Surv(OS_time_months, OS_event) ~ 1, data = d[d$grp == g, ], conf.type = "log-log"))
names(fits) <- GROUPS
km_tab <- bind_rows(lapply(GROUPS, function(g) {
  m <- km_median(d[d$grp == g, ])
  data.frame(group = g, n = sum(d$grp == g), deaths = sum(d$OS_event[d$grp == g]),
             median = m["median"], lo = m["lo"], hi = m["hi"], flat_to = m["flat_to"],
             lo_txt = ci_bound_txt(m["lo"], m["lo_ne"]), hi_txt = ci_bound_txt(m["hi"], m["hi_ne"]))
}))
lr <- survdiff(Surv(OS_time_months, OS_event) ~ grp, data = d)
lr_p <- pchisq(lr$chisq, df = length(GROUPS) - 1, lower.tail = FALSE)

pair <- function(g) { s <- d[d$grp %in% c(g, GROUPS[1]), ]; bin(s, s$grp == g) }
res <- bind_rows(lapply(GROUPS[-1], function(g)
  cox_row(sprintf("%s vs %s", g, tolower(GROUPS[1])), pair(g), "x")))
rownames(res) <- NULL

# ============================ page geometry (mm) ==========================
W   <- DOUBLE_COL_MM
A_X <- 22; PW <- BOX_W; PH <- BOX_H   # a: box shifted right of Fig. 1a to make room for at-risk row labels
XMAX <- KM_XMAX; XBRK <- KM_XBRK; MM_MO <- PW / XMAX
B_LET <- A_X + PW + 7                 # letter b, clear of a's last tick label
B_X   <- B_LET + max(str_mm(GROUPS)) + 0.8 + TICK_MM + 0.6   # b's box starts after its category labels
B_W   <- R_EDGE - 2.2 - B_X; B_H <- BOX_H   # b: same height and baseline as a; room for the "2030" label
YR_LIM <- c(1970, 2030); YR_BRK <- seq(1970, 2030, 10)

D_PBOT  <- D_PTOP + PH                # shared x-axis baseline of a and b
D_RISK1 <- D_PBOT + 11.0              # "No. at risk" / "Treatment received" headings
D_RISKS <- D_RISK1 + 3.4 * seq_along(GROUPS)   # one line per group / per marker type
D_CTIT  <- max(D_RISKS) + 10.0   # extra space between the at-risk table and panel c
col_file <- file.path(STATS, "Figure1c_table_columns.csv")   # written by R/figure1.R
if (!file.exists(col_file)) stop("Run R/figure1.R first: Figure 2c reuses the column positions of Figure 1c")
cols <- read_csv(col_file, show_col_types = FALSE); cols <- setNames(cols$value, cols$name)
tf <- tf_layout(res, d_hdr1 = D_CTIT + 4.6, hr_lim = c(0.1, 100), cols = cols)   # columns as in Fig. 1c
H  <- tf$d_end
yy <- function(depth) H - depth

# ============================ a  Kaplan-Meier by DMT group ================
# grayscale-safe styles: solid black / dashed black / dotted grey (tone and line type both differ)
STYLE <- data.frame(grp = GROUPS, lty = c("solid", "42", "12"), col = c("black", "black", "grey45"))
add_style <- function(z) cbind(z, STYLE[match(z$grp, STYLE$grp), c("lty", "col")])   # keeps row order
st <- bind_rows(lapply(GROUPS, function(g) { z <- km_steps(fits[[g]], XMAX, stop_at_last = TRUE); z$grp <- g; z }))
cz <- bind_rows(lapply(GROUPS, function(g) { z <- km_censor(fits[[g]], XMAX); z$grp <- rep(g, nrow(z)); z }))
cz <- cz[cz$time > 0, ]               # marks at t = 0 would sit on the y-axis; stated in the legend
st <- add_style(st); cz <- add_style(cz)
# direct labels (JAMA style), placed next to each curve: high-efficacy above its 3-5-month step,
# platform above its flat 1-12-month segment, none/unknown right of its final drop at 4 months.
curve_lab <- add_style(data.frame(grp = GROUPS, x = c(3.5, 12, 4.4), y = c(0.88, 0.535, 0.10),
                                  hjust = c(0, 1, 0), vjust = c(0, 0, 0.5)))
# check: no label touches any curve
stopifnot(all(vapply(split(curve_lab, seq_len(nrow(curve_lab))), label_clears, logical(1),
                     st = st, mm_per_x = MM_MO, box_h = PH)))
pa <- ggplot(st, aes(time, surv)) +
  geom_hline(yintercept = seq(0.2, 1, 0.2), linewidth = lw(LWD_GRID), colour = GREY_GRID) +
  geom_path(aes(group = grp, linetype = lty, colour = col), linewidth = lw(LWD_CURVE), linejoin = "mitre") +
  geom_point(data = cz, aes(colour = col), shape = 3, size = 1.2, stroke = 0.4) +
  geom_text(data = curve_lab, aes(x, y, label = grp, hjust = hjust, vjust = vjust, colour = col),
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

# ============================ b  publication year x treatment ==============
ROW_Y <- c(0.78, 0.50, 0.22)          # category rows (top to bottom = GROUPS order)
DOT_MM <- 1.6                         # marker diameter (neighbouring 2-year bins do not touch)
TRT <- data.frame(RT_TMZ = c("Yes", "No", "Unknown"), lab = c("RT + TMZ", "No RT + TMZ", "Unknown"),
                  fill = c("black", "white", "grey70"), col = c("black", "black", "grey45"))
e <- d[, c("CaseID", "grp", "year", "RT_TMZ")]
# 2-year bins (centres at even years; half-up rounding so odd years move up by 1); markers in the
# same group and bin are stacked symmetrically about the row line, ordered RT + TMZ, no, unknown.
e$xb <- 2 * floor(e$year / 2 + 0.5)
e$trt <- match(e$RT_TMZ, TRT$RT_TMZ); stopifnot(!anyNA(e$trt))
e <- e[order(e$grp, e$xb, e$trt, e$CaseID), ]
dy <- 1.1 * DOT_MM / BOX_H
e$k <- ave(e$trt, e$grp, e$xb, FUN = length); e$i <- ave(e$trt, e$grp, e$xb, FUN = seq_along)
e$slot <- e$i - (e$k + 1) / 2
e$y <- ROW_Y[as.integer(e$grp)] + e$slot * dy
e <- cbind(e, TRT[e$trt, c("fill", "col")])
PT_SIZE <- DOT_MM / 0.8; PT_STROKE <- 0.45   # ggplot point size giving ~DOT_MM outer diameter
TMZ_YEAR <- 2005
pb <- ggplot(e, aes(xb, y)) +
  geom_hline(yintercept = ROW_Y, linewidth = lw(LWD_GRID), colour = GREY_GRID) +
  annotate("segment", x = TMZ_YEAR, xend = TMZ_YEAR, y = 0, yend = 1,
           linetype = "42", linewidth = lw(LWD_AXIS), colour = GREY_REF) +   # dashed (a's dotted = none/unknown)
  annotate("text", x = TMZ_YEAR - 1, y = 0.99, hjust = 1, vjust = 1, family = FONT, size = TXT, lineheight = 1.1,
           label = sprintf("Temozolomide\napproved, %d", TMZ_YEAR)) +
  geom_point(aes(fill = fill, colour = col), shape = 21, size = PT_SIZE, stroke = PT_STROKE) +
  scale_fill_identity() + scale_colour_identity() +
  scale_x_continuous(limits = YR_LIM, breaks = YR_BRK, expand = c(0, 0)) +
  scale_y_continuous(limits = c(0, 1), breaks = ROW_Y, labels = GROUPS, expand = c(0, 0)) +
  coord_cartesian(clip = "off") +
  labs(x = "Year of case report publication", y = NULL) +
  theme_journal()

# ============================ panel-level text, c, assembly ===============
let <- data.frame(x = c(X_LET, B_LET, X_LET), y = yy(c(D_TITLE, D_TITLE, D_CTIT)), label = c("a", "b", "c"))
ttl <- data.frame(x = let$x + 3.0, y = let$y,
                  label = c("Overall survival by MS therapy", "Publication year and treatment received",
                            "Unadjusted Cox models"))
risk <- bind_rows(lapply(seq_along(GROUPS), function(k)
  data.frame(x = A_X + XBRK * MM_MO, y = yy(D_RISKS[k]), label = at_risk(fits[[k]], XBRK))))
risk_lab <- data.frame(x = X_LET + 1.5, y = yy(D_RISKS), label = GROUPS)
key <- data.frame(x = B_LET + 1.0, y = yy(D_RISKS), TRT)
overlay <- canvas(W, H, list(
  tf_layers(tf, yy),
  annotate("text", x = c(X_LET, B_LET), y = yy(D_RISK1), label = c("No. at risk", "Treatment received"),
           hjust = 0, family = FONT, size = TXT),
  txt_layer(risk), txt_layer(risk_lab, hjust = 0),
  geom_point(data = key, aes(x, y, fill = fill, colour = col), shape = 21, size = PT_SIZE, stroke = PT_STROKE),
  geom_text(data = key, aes(x + 2.0, y, label = lab), hjust = 0, family = FONT, size = TXT),
  scale_fill_identity(), scale_colour_identity(),
  txt_layer(ttl, hjust = 0, vjust = 0),
  letter_layer(let)))
fig <- gTree(children = gList(
  place_panel(pa, A_X, yy(D_PBOT), PW, PH),
  place_panel(pb, B_X, yy(D_PBOT), B_W, B_H),
  place_panel(overlay, 0, 0, W, H)))
save_fig(fig, "Figure2", W, H)

# ============================ legend notes (all values computed) ===========
era <- bind_rows(lapply(GROUPS, function(g) {
  s <- d[d$grp == g, ]
  data.frame(group = g, n = nrow(s), year_min = min(s$year), year_max = max(s$year),
             year_median = median(s$year), rt_tmz_yes = sum(s$RT_TMZ == "Yes"),
             rt_tmz_no = sum(s$RT_TMZ == "No"), rt_tmz_unknown = sum(s$RT_TMZ == "Unknown"),
             published_before_tmz = sum(s$year < TMZ_YEAR))
}))
beyond <- d[d$OS_time_months > XMAX, ]
d0 <- d[d$OS_time_months == 0, ]
deaths0 <- table(droplevels(d0$grp[d0$OS_event == 1])); cens0 <- table(droplevels(d0$grp[d0$OS_event == 0]))
start_s <- vapply(names(deaths0), function(g) fits[[g]]$surv[fits[[g]]$time == 0], 0)
grp_counts <- function(tb) if (length(tb) == 1) tolower(names(tb)) else   # "(none/unknown)" or "(a 1, b 1)"
  paste(sprintf("%s %d", tolower(names(tb)), as.integer(tb)), collapse = ", ")
time0_txt <- paste0(
  if (length(deaths0)) sprintf("At time 0, %d patient%s (%s) died, so %s at %s; ", sum(deaths0),
                               if (sum(deaths0) == 1) "" else "s", grp_counts(deaths0),
                               if (length(deaths0) == 1) "that curve starts" else "those curves start",
                               paste(formatC(start_s, format = "f", digits = 3), collapse = " and ")) else "At time 0, ",
  sprintf("%d patients with 0 months of follow-up (%s) were censored (not marked).", sum(cens0), grp_counts(cens0)))
round_half_up <- function(v) floor(v + 0.5)
era_txt <- paste(sprintf("%s, %d\u2013%d (median %d), %d of %d published before %d, %d of %d with RT + TMZ",
                         tolower(era$group), era$year_min, era$year_max, round_half_up(era$year_median),
                         era$published_before_tmz, era$n, TMZ_YEAR, era$rt_tmz_yes, era$n), collapse = "; ")
legend_notes <- c(
  paste("DMT group is the highest-efficacy agent received before or at GBM diagnosis: high-efficacy, natalizumab,",
        "fingolimod or other S1P modulators, anti-CD20 antibodies, alemtuzumab, cladribine or mitoxantrone;",
        "platform, interferon-\u03b2, glatiramer acetate, teriflunomide or fumarates; none/unknown, no platform or",
        "high-efficacy DMT recorded (includes azathioprine or corticosteroids only)."),
  sprintf(paste("a, Kaplan-Meier estimates (%s); 3-group log-rank test. Time axis truncated at %d months",
                "(%d patient%s followed beyond it, censored at %s months). %s Curves end at the last death when no",
                "patient remains at risk."),
          paste(sprintf("%s, n = %d, %d deaths", tolower(km_tab$group), km_tab$n, km_tab$deaths), collapse = "; "),
          XMAX, nrow(beyond), if (nrow(beyond) == 1) "" else "s", paste(beyond$OS_time_months, collapse = ", "), time0_txt),
  sprintf(paste("b, One marker per patient, by publication year of the case report. Years binned to 2-year intervals;",
                "markers in the same bin are stacked. Dashed line, approval of temozolomide for newly diagnosed",
                "glioblastoma (%d). By DMT group: %s."),
          TMZ_YEAR, era_txt),
  paste("c, Unadjusted (univariable) Cox proportional hazards models, Efron method for ties; each row compares the",
        "first-named group with high-efficacy DMT (reference). Median OS from Kaplan-Meier estimates; median = first",
        "time at which the Kaplan-Meier estimate falls to 0.5 or below.", tf_flat_note(tf$rows),
        "P values are Wald tests. HR <1 indicates lower risk of death for the first-named group. Hazard ratios",
        "are plotted on a log scale; arrowheads mark 95% CIs extending beyond the axis. Squares, point estimates;",
        "horizontal lines, 95% CIs. RT, radiotherapy; TMZ, temozolomide."))
save_onpage("Figure2", W, H, caption = paste(
  "Fig. 2  MS disease-modifying therapy and survival after glioblastoma diagnosis.", paste(legend_notes, collapse = " ")))
close_measure_device()

# ============================ statistics shown in the figure =============
write_csv(cbind(km_tab, logrank_chisq = lr$chisq, logrank_df = length(GROUPS) - 1, logrank_p = lr_p),
          file.path(STATS, "Figure2a_km.csv"))
write_csv(bind_rows(lapply(GROUPS, function(g) data.frame(group = g, time = XBRK, n_at_risk = at_risk(fits[[g]], XBRK)))),
          file.path(STATS, "Figure2a_at_risk.csv"))
write_csv(e[order(e$grp, e$xb, e$trt), c("CaseID", "grp", "year", "xb", "RT_TMZ", "slot")],
          file.path(STATS, "Figure2b_publication_year.csv"))
write_csv(era, file.path(STATS, "Figure2b_era_summary.csv"))
write_csv(res, file.path(STATS, "Figure2c_cox.csv"))

cat(sprintf("Figure 2: %d x %.1f mm\n", W, H))
print(transform(km_tab, median = fmt_num(median), lo = NULL, hi = NULL), row.names = FALSE)
cat(sprintf("log-rank chi-sq %.2f, df %d, P = %s\n", lr$chisq, length(GROUPS) - 1, fmt_p(lr_p)))
rows <- tf$rows
print(data.frame(label = rows$label, group = paste(rows$nd1, rows$m1), reference = paste(rows$nd0, rows$m0),
                 n = rows$n, HR = rows$hr, P = rows$pv), right = FALSE)
print(era, row.names = FALSE)
cat("\nLegend notes (for the figure legend):\n", paste0("  ", legend_notes, "\n"))
