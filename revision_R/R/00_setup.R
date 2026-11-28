# Shared setup for the figures: packages, paths, data loading, statistics helpers, journal style
# and an exact-millimetre layout system.
#
# Style modelled on figures in the target and model journals:
#   - Stupp et al., JAMA 2017 (Fig 2/4 Kaplan-Meier: wide, short panels, light horizontal gridlines,
#     x-axis spanning exactly the displayed follow-up, "No. at risk" counts directly under the ticks;
#     Fig 3 table-forest: grouped, indented rows, log-scale HR axis with minor ticks).
#   - Bessette et al., BJC Reports 2025 (Fig 1/4 KM with 95% CI bands and censor marks;
#     Fig 5 table-forest: Variable | n | plot | HR (95% CI) | P value with full-width zebra shading).
#   - Nature-family conventions: bold lowercase panel letters, 5-7 pt sans-serif text.
# ---- required packages (grid ships with R; the rest are on CRAN) ----
REQUIRED <- c("survival", "ggplot2", "readr", "dplyr", "systemfonts", "ragg", "png")
missing_pkgs <- REQUIRED[!vapply(REQUIRED, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs))
  stop("Install missing packages first: install.packages(c(\"", paste(missing_pkgs, collapse = "\", \""), "\"))")
suppressPackageStartupMessages({
  library(survival); library(ggplot2); library(grid); library(readr); library(dplyr)
})

# ---- paths (run scripts from the package root: Rscript R/figure1.R) ----
DATA  <- "data"
FIGS  <- "figures_R"
STATS <- "stats_output_R"
dir.create(FIGS, showWarnings = FALSE); dir.create(STATS, showWarnings = FALSE)

# ---- font: Arial if installed (Mac/Windows), otherwise the Arial-metric Liberation Sans ----
FONT <- if ("Arial" %in% systemfonts::system_fonts()$family) "Arial" else "Liberation Sans"
DOUBLE_COL_MM <- 183; SINGLE_COL_MM <- 89

# ---- typography and line weights (defined once, used by every panel) ----
PT       <- 7        # all text, final size (Nature/BJC: 5-7 pt)
PT_LET   <- 8        # bold lowercase panel letters
TXT      <- PT / .pt # ggplot geom_text size that gives PT points
# line widths in grid "lwd" units (1 lwd = 1/96 in = 0.75 pt); ggplot linewidth = lwd / .pt
pt2lwd <- function(pt) pt / 0.75
LWD_AXIS  <- pt2lwd(0.5)   # axis lines and ticks
LWD_GRID  <- pt2lwd(0.4)   # gridlines and table rules
LWD_CURVE <- pt2lwd(0.75)  # Kaplan-Meier curve
LWD_CI    <- pt2lwd(0.6)   # whiskers in the dot plot and forest plot
lw <- function(lwd) lwd / .pt
TICK_MM   <- 1.0     # outward tick length (as in JAMA, ~1 mm)
SQ_MM     <- 1.0     # side of the point-estimate squares, mm (identical in panels b and c)
GREY_CI   <- "grey89"   # confidence band
GREY_GRID <- "grey80"   # gridlines (drawn above the band)
GREY_ZEB  <- "grey91"   # table zebra shading (survives print)
GREY_REF  <- "grey45"   # reference (null / median) lines

# Text widths are measured on an off-screen Cairo device so the system font is found. It is
# opened here and closed by close_measure_device() at the end of each figure script.
grDevices::cairo_pdf(tempfile(fileext = ".pdf"))
MEASURE_DEV <- grDevices::dev.cur()
close_measure_device <- function() if (MEASURE_DEV %in% grDevices::dev.list()) invisible(grDevices::dev.off(MEASURE_DEV))
str_mm <- function(x, size = PT, face = "plain")   # rendered width of each string, mm
  unname(vapply(x, function(s) convertWidth(grobWidth(textGrob(
    s, gp = gpar(fontfamily = FONT, fontsize = size, fontface = face))), "mm", TRUE), 0))

# ---- data ----
load_cohort <- function() {
  d <- read_csv(file.path(DATA, "analysis_dataset.csv"), show_col_types = FALSE,
                na = c("", "NA"))          # keep the literal value "No surgery" etc.
  d <- d[d$OS_evaluable %in% c(TRUE, "True"), ]
  d$OS_event <- as.integer(d$OS_event)
  d
}

# ---- Kaplan-Meier helpers ----
# Step-shaped curve and CI band from a survfit object, starting at (0, 1) and carried flat to the
# end of the displayed axis (xmax), so the curve reaches the right edge of the panel. With
# stop_at_last = TRUE the curve instead ends at its last event when nobody is left at risk at xmax.
km_steps <- function(fit, xmax, stop_at_last = FALSE) {
  t <- c(0, fit$time); s <- c(1, fit$surv); lo <- c(1, fit$lower); hi <- c(1, fit$upper)
  keep <- t <= xmax
  t <- t[keep]; s <- s[keep]; lo <- lo[keep]; hi <- hi[keep]
  st <- data.frame(time  = c(rep(t, each = 2)[-1], xmax),
                   surv  = rep(s, each = 2),
                   lower = rep(lo, each = 2),
                   upper = rep(hi, each = 2))
  if (stop_at_last && at_risk(fit, xmax) == 0) st <- st[-nrow(st), ]
  st
}
km_censor <- function(fit, xmax) {
  i <- fit$n.censor > 0 & fit$time <= xmax
  data.frame(time = fit$time[i], surv = fit$surv[i], n = fit$n.censor[i])
}
at_risk <- function(fit, times) summary(fit, times = times, extend = TRUE)$n.risk

# ---- ggplot theme for the axis-bearing panels ----
theme_journal <- function() {
  theme_classic(base_size = PT, base_family = FONT) +
    theme(axis.line  = element_line(linewidth = lw(LWD_AXIS), colour = "black"),
          axis.ticks = element_line(linewidth = lw(LWD_AXIS), colour = "black"),
          axis.ticks.length = unit(TICK_MM, "mm"),
          axis.text  = element_text(size = PT, colour = "black"),
          axis.text.x = element_text(margin = margin(t = 0.8, unit = "mm")),
          axis.text.y = element_text(margin = margin(r = 0.8, unit = "mm")),
          axis.title = element_text(size = PT, colour = "black"),
          axis.title.y = element_text(margin = margin(r = 1.5, unit = "mm")),
          axis.title.x = element_text(margin = margin(t = 1.2, unit = "mm")),
          panel.background = element_rect(fill = NA, colour = NA),
          plot.background  = element_rect(fill = NA, colour = NA),
          legend.position = "none",
          plot.margin = margin(0, 0, 0, 0))
}

# ---- exact-millimetre layout ----
# The figure is one canvas measured in mm from its bottom-left corner. place_panel() puts a ggplot
# on that canvas so that its *plotting panel* (not the whole plot) occupies exactly
# [x, x + w] x [y, y + h]; tick labels and axis titles hang outside it. This is what keeps the
# axes of different panels the same length and on the same baseline.
place_panel <- function(p, x, y, w, h) {
  g <- ggplotGrob(p)
  pn <- g$layout[g$layout$name == "panel", ]
  g$widths[pn$l]  <- unit(w, "mm")
  g$heights[pn$t] <- unit(h, "mm")
  W <- vapply(seq_along(g$widths),  function(i) convertWidth(g$widths[i], "mm", TRUE), 0)
  H <- vapply(seq_along(g$heights), function(i) convertHeight(g$heights[i], "mm", TRUE), 0)
  left  <- sum(W[seq_len(pn$l - 1)])
  below <- if (pn$t < length(H)) sum(H[(pn$t + 1):length(H)]) else 0
  gTree(children = gList(g),
        vp = viewport(x = unit(x - left, "mm"), y = unit(y - below, "mm"),
                      width = unit(sum(W), "mm"), height = unit(sum(H), "mm"),
                      just = c("left", "bottom")))
}

# ---- shared page grid (mm), identical in every figure ----
X_LET  <- 1.0      # 1 mm inset from the left trim: panel letters and panel-level text
R_EDGE <- 180.6    # right edge of tables and right-hand panels (last tick label overhangs ~1.4 mm)
GAP    <- 3.0      # space between table columns
RH     <- 4.3      # table row height (group headings: 0.85 x RH)
BOX_W  <- 74       # plotting box of the Kaplan-Meier panels and their twins (~1.7:1, as in JAMA)
BOX_H  <- 44
KM_XMAX <- 15; KM_XBRK <- seq(0, KM_XMAX, 3)   # survival time axis (months)
D_TITLE <- 3.2     # baseline of the top row of panel letters/titles (depth from the top edge)
D_PTOP  <- 7.0     # top of the plotting boxes in the top row
txt_layer <- function(data, ...) geom_text(data = data, aes(x, y, label = label), family = FONT, size = TXT, ...)
letter_layer <- function(let) geom_text(data = let, aes(x, y, label = label), hjust = 0, vjust = 0,
                                        family = FONT, fontface = "bold", size = PT_LET / .pt)

# ---- table-forest (Group | Reference spanning headers, HR, P, [q], log-scale forest strip) ----
# Optional columns in `res`: q (adds a q-value column after P), no_median = TRUE (medians shown as
# an em dash, e.g. for an adjusted model). Optional arguments: comp_lab (first header) and
# span_lab (the two spanning headers).
# `res` has one row per Cox comparison: label, n1, ev1, n0, ev0, med1, med0, HR, lo, hi, p and,
# optionally, `group` (rows are then gathered under bold group headings). tf_layout() works out all
# depths (mm from the top edge, starting at the first header line d_hdr1) and column positions from
# the text widths; tf_layers() turns that into ggplot layers once the canvas height is known.
tf_layout <- function(res, d_hdr1, hr_lim, cols = NULL, comp_lab = "Comparison",
                      span_lab = c("Group", "Reference"), breaks = NULL, minor = NULL) {
  headed <- "group" %in% names(res) && !anyNA(res$group)
  tab <- if (headed) {
    bind_rows(lapply(split(res, factor(res$group, unique(res$group))), function(g)
      bind_rows(data.frame(label = g$group[1], heading = TRUE),
                transform(g, heading = FALSE, stripe = seq_len(nrow(g)) %% 2 == 1))))
  } else transform(res, heading = FALSE, stripe = seq_len(nrow(res)) %% 2 == 1)
  tab$h <- ifelse(tab$heading, 0.85, 1) * RH
  d_hdr  <- d_hdr1 + c(0, 2.9, 5.8)                        # three header lines (centres)
  d_rule <- d_hdr[3] + 2.1                                 # rule under the header
  tab$top <- d_rule + cumsum(c(0, head(tab$h, -1)))        # depth of each row's top edge
  tab$d   <- tab$top + tab$h / 2                           # depth of each row's centre
  rows <- tab[!tab$heading, ]
  rows$nd1 <- sprintf("%d (%d)", rows$n1, rows$ev1); rows$nd0 <- sprintf("%d (%d)", rows$n0, rows$ev0)
  rows$m1  <- fmt_num(rows$med1);                   rows$m0  <- fmt_num(rows$med0)
  if ("no_median" %in% names(rows)) {
    nm <- rows$no_median %in% TRUE
    rows$m1[nm] <- "\u2014"; rows$m0[nm] <- "\u2014"; rows$flat1[nm] <- NA; rows$flat0[nm] <- NA
  }
  rows$hr  <- fmt_hr(rows$HR, rows$lo, rows$hi);    rows$pv  <- fmt_p(rows$p)
  has_q <- "q" %in% names(rows)
  if (has_q) {
    rows$qv <- fmt_p(rows$q)
    if ("no_median" %in% names(rows)) rows$qv[rows$no_median %in% TRUE & is.na(rows$q)] <- "\u2014"
  }
  # column widths measured from their contents (bold header words included)
  wcol <- function(vals, hdr) max(str_mm(vals), str_mm(hdr, face = "bold"))
  w_nd  <- wcol(c(rows$nd1, rows$nd0), c("No.", "(deaths)"))
  w_med <- wcol(c(rows$m1, rows$m0), c("Median", "OS, mo"))
  w_lab <- max(str_mm(rows$label), if (headed) str_mm(tab$label[tab$heading], face = "bold") - 3 else 0)
  w_hr  <- wcol(rows$hr, "HR (95% CI)"); w_p <- wcol(rows$pv, "P value")
  w_q   <- if (has_q) wcol(rows$qv, "q value") else 0
  if (is.null(cols)) {                                     # columns sized to this table's contents
    x <- list(lab = X_LET, ind = X_LET + 3)
    x$g_n <- x$ind + w_lab + 2 + w_nd / 2
    x$g_m <- x$g_n + w_nd / 2 + GAP + w_med / 2
    x$r_n <- x$g_m + w_med / 2 + 1.5 * GAP + w_nd / 2
    x$r_m <- x$r_n + w_nd / 2 + GAP + w_med / 2
    x$hr  <- x$r_m + w_med / 2 + 1.5 * GAP                 # left of HR (95% CI)
    x$p   <- x$hr + w_hr + GAP + w_p                        # right of P
    x$f0  <- x$p + 2 * GAP; x$f1 <- R_EDGE                  # forest strip
    x$w_nd <- w_nd; x$w_med <- w_med
  } else {                                                 # columns locked to another figure's table
    x <- as.list(cols)
    # row labels must clear the first number column; group headings (rows with no other cells)
    # only need to end before the HR column
    w_rowlab <- max(str_mm(rows$label))
    w_head   <- if (headed) max(str_mm(tab$label[tab$heading], face = "bold")) else 0
    fits <- c(label = x$ind + w_rowlab + 2 <= x$g_n - x$w_nd / 2, heading = x$lab + w_head + GAP <= x$hr,
              nd = w_nd <= x$w_nd, med = w_med <= x$w_med, hr = x$hr + w_hr + GAP + w_p <= x$p + 1e-6)
    if (!all(fits)) stop("table contents do not fit the locked columns: ", paste(names(fits)[!fits], collapse = ", "))
    w_nd <- x$w_nd; w_med <- x$w_med
  }
  if (has_q) { x$q <- x$p + GAP + w_q; x$f0 <- x$q + 2 * GAP }   # q column pushes the forest strip right
  stopifnot(all(rows$HR >= hr_lim[1] & rows$HR <= hr_lim[2]))   # point estimates must be on the axis
  fx <- function(hr) x$f0 + (log10(pmin(pmax(hr, hr_lim[1]), hr_lim[2])) - log10(hr_lim[1])) /
    diff(log10(hr_lim)) * (x$f1 - x$f0)
  # CIs running off the axis end in an arrowhead at that end
  rows$ends <- ifelse(rows$lo < hr_lim[1] & rows$hi > hr_lim[2], "both",
               ifelse(rows$lo < hr_lim[1], "first", ifelse(rows$hi > hr_lim[2], "last", "none")))
  span <- data.frame(lab = span_lab,
                     x0 = c(x$g_n - w_nd / 2, x$r_n - w_nd / 2), x1 = c(x$g_m + w_med / 2, x$r_m + w_med / 2))
  d_axis <- d_rule + sum(tab$h) + 0.6                      # forest x-axis line
  list(tab = tab, rows = rows, x = x, cols = unlist(x), fx = fx, span = span, hr_lim = hr_lim,
       comp_lab = comp_lab, has_q = has_q, breaks = breaks, minor = minor,
       d_hdr = d_hdr, d_rule = d_rule, d_axis = d_axis, d_end = d_axis + 8.6)
}
q_drop <- function() {   # mm: half the extra descent of the "q value" header relative to "P value"
  dsc <- function(e) convertHeight(descentDetails(textGrob(e, gp = gpar(fontfamily = FONT, fontsize = PT))), "mm", TRUE)
  (dsc(expression(bolditalic("q")*bold(" value"))) - dsc(expression(bolditalic("P")*bold(" value")))) / 2
}
tf_layers <- function(tf, yy) {
  tab <- tf$tab; rows <- tf$rows; x <- tf$x; fx <- tf$fx; span <- tf$span
  tab$y <- yy(tab$d); rows$y <- yy(rows$d); y_ax <- yy(tf$d_axis); d_hdr <- tf$d_hdr
  hdr <- data.frame(
    x = c((span$x0 + span$x1) / 2, x$g_n, x$g_m, x$r_n, x$r_m, x$g_n, x$g_m, x$r_n, x$r_m, x$lab, x$hr),
    d = c(d_hdr[1], d_hdr[1], rep(d_hdr[2], 4), rep(d_hdr[3], 4), d_hdr[3], d_hdr[3]),
    label = c(span$lab, "No.", "Median", "No.", "Median", "(deaths)", "OS, mo", "(deaths)", "OS, mo",
              tf$comp_lab, "HR (95% CI)"),
    hjust = c(0.5, 0.5, rep(0.5, 8), 0, 0))
  cells <- rbind(
    data.frame(x = ifelse(tab$heading, x$lab, x$ind), y = tab$y, hjust = 0, label = tab$label,
               face = ifelse(tab$heading, "bold", "plain")),
    data.frame(x = x$g_n, y = rows$y, hjust = 0.5, face = "plain", label = rows$nd1),
    data.frame(x = x$g_m, y = rows$y, hjust = 0.5, face = "plain", label = rows$m1),
    data.frame(x = x$r_n, y = rows$y, hjust = 0.5, face = "plain", label = rows$nd0),
    data.frame(x = x$r_m, y = rows$y, hjust = 0.5, face = "plain", label = rows$m0),
    data.frame(x = x$hr,  y = rows$y, hjust = 0,   face = "plain", label = rows$hr),
    data.frame(x = x$p,   y = rows$y, hjust = 1,   face = "plain", label = rows$pv),
    if (tf$has_q) data.frame(x = x$q, y = rows$y, hjust = 1, face = "plain", label = rows$qv))
  flag <- rbind(data.frame(x = x$g_m, y = rows$y, num = rows$m1, on = !is.na(rows$flat1)),
                data.frame(x = x$r_m, y = rows$y, num = rows$m0, on = !is.na(rows$flat0)))
  flag <- flag[flag$on, ]
  flag$x <- flag$x + str_mm(flag$num) / 2 + 0.1; flag$label <- rep(DAGGER, nrow(flag))
  # direction cue in the header, split at HR = 1 (JAMA "Favors" style), short arrows one line above
  dir_lab <- data.frame(x = fx(1) + c(-1.2, 1.2), y = yy(d_hdr[3]), label = c("Lower risk", "Higher risk"),
                        hjust = c(1, 0))
  dir_arr <- data.frame(x = fx(1) + c(-1.2, 1.2), xend = fx(1) + c(-7.2, 7.2), y = yy(d_hdr[2]))
  sub_rule <- tab$top[tab$heading][-1]                     # rule above later group headings
  # forest axis: labelled decades with unlabelled minor ticks at 2x and 5x, unless breaks are given
  if (is.null(tf$breaks)) {
    major <- 10^(log10(tf$hr_lim[1]):log10(tf$hr_lim[2]))
    minor <- as.vector(outer(c(2, 5), major)); minor <- minor[minor < tf$hr_lim[2]]
  } else { major <- tf$breaks; minor <- tf$minor }
  ci_layer <- function(ends) {                             # CI lines, with arrowheads if clamped
    r <- rows[rows$ends == ends, ]
    if (!nrow(r)) return(NULL)
    geom_segment(data = r, aes(x = fx(lo), xend = fx(hi), y = y, yend = y), linewidth = lw(LWD_CI),
                 arrow = if (ends == "none") NULL else arrow(length = unit(1.1, "mm"), angle = 25,
                                                             type = "closed", ends = ends),
                 arrow.fill = "black", linejoin = "mitre")
  }
  list(
    # zebra stripes, rules, null line, CIs, squares
    geom_rect(data = rows[rows$stripe, ], aes(xmin = X_LET, xmax = R_EDGE, ymin = y - h / 2, ymax = y + h / 2),
              fill = GREY_ZEB, colour = NA),
    annotate("segment", x = X_LET, xend = R_EDGE, y = yy(tf$d_rule), yend = yy(tf$d_rule), linewidth = lw(LWD_GRID)),
    if (length(sub_rule)) annotate("segment", x = X_LET, xend = R_EDGE, y = yy(sub_rule), yend = yy(sub_rule),
                                   linewidth = lw(pt2lwd(0.25)), colour = "grey60"),
    annotate("segment", x = span$x0, xend = span$x1, y = yy(d_hdr[1]) - 1.7, yend = yy(d_hdr[1]) - 1.7,
             linewidth = lw(LWD_GRID)),
    annotate("segment", x = fx(1), xend = fx(1), y = y_ax, yend = yy(tf$d_rule),
             linetype = "22", linewidth = lw(LWD_AXIS), colour = GREY_REF),
    lapply(c("none", "first", "last", "both"), ci_layer),
    geom_rect(data = rows, aes(xmin = fx(HR) - SQ_MM / 2, xmax = fx(HR) + SQ_MM / 2,
                               ymin = y - SQ_MM / 2, ymax = y + SQ_MM / 2), fill = "black"),
    # forest x-axis (same line weight and tick length as the axis-bearing panels)
    annotate("segment", x = x$f0, xend = x$f1, y = y_ax, yend = y_ax, linewidth = lw(LWD_AXIS)),
    annotate("segment", x = fx(major), xend = fx(major), y = y_ax, yend = y_ax - TICK_MM, linewidth = lw(LWD_AXIS)),
    annotate("segment", x = fx(minor), xend = fx(minor), y = y_ax, yend = y_ax - TICK_MM * 0.6, linewidth = lw(LWD_AXIS)),
    annotate("text", x = fx(major), y = y_ax - TICK_MM - 0.8, vjust = 1, family = FONT, size = TXT,
             label = format(major, drop0trailing = TRUE, scientific = FALSE, trim = TRUE)),
    annotate("text", x = (x$f0 + x$f1) / 2, y = y_ax - TICK_MM - 4.0, vjust = 1, family = FONT, size = TXT,
             label = "Hazard ratio (95% CI)"),
    # header, direction cue and cells
    geom_text(data = transform(hdr, y = yy(d)), aes(x, y, label = label, hjust = hjust), fontface = "bold",
              family = FONT, size = TXT),
    annotate("text", x = x$p, y = yy(d_hdr[3]), label = 'bolditalic("P")*bold(" value")', parse = TRUE,
             hjust = 1, family = FONT, size = TXT),
    # the descender of "q" enlarges the label's box, so centring would lift it; shift it down so its
    # baseline matches "P value"
    if (tf$has_q) annotate("text", x = x$q, y = yy(d_hdr[3]) - q_drop(), label = 'bolditalic("q")*bold(" value")',
                           parse = TRUE, hjust = 1, family = FONT, size = TXT),
    geom_text(data = dir_lab, aes(x, y, label = label, hjust = hjust), family = FONT, size = TXT),
    geom_segment(data = dir_arr, aes(x = x, xend = xend, y = y, yend = y), linewidth = lw(LWD_AXIS),
                 arrow = arrow(length = unit(0.9, "mm"), angle = 25, type = "closed"), arrow.fill = "black"),
    geom_text(data = cells, aes(x, y, label = label, hjust = hjust, fontface = face), family = FONT, size = TXT),
    if (nrow(flag)) geom_text(data = flag, aes(x, y, label = label), hjust = 0, family = FONT, size = TXT))
}
# check that a direct curve label's text box (measured width, 2.6 mm tall) touches no curve segment.
# lab: one row with grp, x, y, hjust, vjust (data units); st: step data with time, surv, grp.
label_clears <- function(lab, st, mm_per_x, box_h) {
  w <- str_mm(lab$grp) / mm_per_x; h <- 2.6 / box_h
  x0 <- lab$x - lab$hjust * w; y0 <- lab$y - lab$vjust * h
  same <- head(st$grp, -1) == st$grp[-1]
  xa <- head(st$time, -1)[same]; xb <- st$time[-1][same]; ya <- head(st$surv, -1)[same]; yb <- st$surv[-1][same]
  !any(pmin(xa, xb) <= x0 + w & pmax(xa, xb) >= x0 & pmin(ya, yb) <= y0 + h & pmax(ya, yb) >= y0)
}
# canvas overlay: a full-figure ggplot in mm coordinates that carries all free text and tables
canvas <- function(W, H, layers) {
  ggplot() + layers +
    scale_x_continuous(limits = c(0, W), expand = c(0, 0)) +
    scale_y_continuous(limits = c(0, H), expand = c(0, 0)) +
    coord_cartesian(clip = "off") +
    theme_void() + theme(plot.margin = margin(0, 0, 0, 0))
}

# ---- statistics helpers (all univariate, Efron ties = same as lifelines) ----
cox_uni <- function(df, x) {
  f <- coxph(as.formula(paste("Surv(OS_time_months, OS_event) ~", x)), data = df, ties = "efron")
  s <- summary(f)
  data.frame(HR = s$conf.int[1, 1], lo = s$conf.int[1, 3], hi = s$conf.int[1, 4],
             p = s$coefficients[1, 5], n = s$n, events = s$nevent)
}
cox_row <- function(label, df, var) {   # one unadjusted Cox model: group (var = 1) vs reference (0)
  r <- cox_uni(df, var)
  g1 <- df[df[[var]] == 1, ]; g0 <- df[df[[var]] == 0, ]
  data.frame(label = label, n = r$n, events = r$events,
             n1 = nrow(g1), ev1 = sum(g1$OS_event), n0 = nrow(g0), ev0 = sum(g0$OS_event),
             med1 = km_median(g1)["median"], med0 = km_median(g0)["median"],
             flat1 = km_median(g1)["flat_to"], flat0 = km_median(g0)["flat_to"],
             HR = r$HR, lo = r$lo, hi = r$hi, p = r$p)
}
bin <- function(df, cond) { df$x <- as.integer(cond); df }   # add the 0/1 comparison column "x"
# Median OS = first time at which the Kaplan-Meier estimate falls to 0.5 or below (an exact 0.5
# counts; 1e-9 tolerance for floating point). R's quantile.survfit() would instead return the
# midpoint of an interval where the curve is flat at exactly 0.5, so it is not used. The 95% CI
# bounds apply the same "first time <= 0.5" rule to the log-log confidence curves: lower bound from
# the lower curve, upper bound from the upper curve.
# Returned alongside: flat_to = end of the interval over which the estimate equals exactly 0.50 from
# the median onwards (NA if it does not; the median is then not uniquely defined and is flagged with
# a dagger), and lo_ne / hi_ne = 1 if that bound is not estimable because the log-log curve is
# undefined once S = 0 (reported "NE"; "NR" is kept for a curve that never reaches 0.5).
TOL <- 1e-9
first_le_half <- function(time, s) { i <- which(s <= 0.5 + TOL); if (length(i)) time[min(i)] else NA_real_ }
km_median <- function(df) {
  k <- survfit(Surv(OS_time_months, OS_event) ~ 1, data = df, conf.type = "log-log")
  med <- first_le_half(k$time, k$surv)
  flat_to <- NA_real_
  if (!is.na(med) && abs(k$surv[match(med, k$time)] - 0.5) < TOL) {
    nxt <- k$time[k$time > med & k$surv < 0.5 - TOL]          # next drop below 0.5
    flat_to <- if (length(nxt)) min(nxt) else max(k$time)
  }
  undefined_at_zero <- function(curve) any(is.na(curve) & k$surv < TOL)
  lo <- first_le_half(k$time, k$lower); hi <- first_le_half(k$time, k$upper)
  c(median = med, lo = lo, hi = hi, flat_to = flat_to,
    lo_ne = as.numeric(is.na(lo) && undefined_at_zero(k$lower)),
    hi_ne = as.numeric(is.na(hi) && undefined_at_zero(k$upper)))
}
ci_bound_txt <- function(v, ne) ifelse(!is.na(v), fmt_num(v), ifelse(ne == 1, "NE", "NR"))   # for CSVs
DAGGER <- "\u2020"
tf_flat_note <- function(rows, roles = c("first-named group", "reference group")) {   # dagger note
  fl <- rbind(data.frame(where = sprintf("%s, %s", rows$label, roles[1]), from = rows$med1, to = rows$flat1),
              data.frame(where = sprintf("%s, %s", rows$label, roles[2]), from = rows$med0, to = rows$flat0))
  fl <- fl[!is.na(fl$to), ]
  flat_note(fl$where, fl$from, fl$to)
}
# legend note for medians flagged with a dagger: one clause per flagged median
flat_note <- function(where, from, to)
  if (!length(where)) "" else
    sprintf("\u2020Kaplan-Meier estimate equals 0.50 %s; median not uniquely defined.",
            paste(sprintf("from %s to %s months (%s)", fmt_num(from), fmt_num(to), where), collapse = "; "))
fmt_num <- function(x, d = 1) ifelse(is.na(x), "NR", formatC(x, format = "f", digits = d))
# ratios, formatted number by number: "<0.01" below 0.01, 1 decimal from 10 up, otherwise 2 decimals
# (e.g. 0.07 (<0.01-0.74); 19.0 (2.28-159.1))
fmt_ratio <- function(x) vapply(x, function(v) if (v < 0.01) "<0.01" else
  formatC(v, format = "f", digits = if (v >= 10) 1 else 2), character(1))
fmt_hr  <- function(h, l, u) sprintf("%s (%s\u2013%s)", fmt_ratio(h), fmt_ratio(l), fmt_ratio(u))
# P values in BJC Reports style: leading zero, 3 decimals below 0.1, 2 otherwise, "<0.001"
fmt_p   <- function(p) vapply(p, function(v) if (is.na(v)) "" else if (v < 0.001) "<0.001" else
  formatC(v, format = "f", digits = if (v < 0.1) 3 else 2), character(1))

# ---- output: vector PDF (cairo), 600-dpi LZW TIFF, 300-dpi PNG, all on white ----
save_fig <- function(plot, name, width_mm, height_mm, formats = c("pdf", "tiff", "png")) {
  if ("pdf" %in% formats)
    ggsave(file.path(FIGS, paste0(name, ".pdf")), plot, width = width_mm, height = height_mm,
           units = "mm", device = cairo_pdf, bg = "white")
  if ("tiff" %in% formats)
    ggsave(file.path(FIGS, paste0(name, ".tiff")), plot, width = width_mm, height = height_mm,
           units = "mm", dpi = 600, device = ragg::agg_tiff, compression = "lzw", bg = "white")
  ggsave(file.path(FIGS, paste0(name, ".png")), plot, width = width_mm, height = height_mm,
         units = "mm", dpi = 300, device = ragg::agg_png, bg = "white")
}

# ---- proof for reviewers: the figure at true size on a US-letter page (300 dpi) ----
# Two-column dummy body text above and below, figure across the full text width, legend underneath.
save_onpage <- function(name, width_mm, height_mm, caption) {
  img <- png::readPNG(file.path(FIGS, paste0(name, ".png")))
  pw <- 215.9; ph <- 279.4                 # US letter, mm
  side <- (pw - width_mm) / 2              # text block = figure width (183 mm, ~16.5 mm margins)
  top <- 19; bottom <- 19; lead <- 4.3     # top/bottom margins and body line spacing, mm
  gutter <- 6; col_w <- (width_mm - gutter) / 2
  body <- paste(rep(paste(
    "Glioblastoma arising in a patient with multiple sclerosis is rare, and most of what is known",
    "comes from single case reports. We pooled the published cases and compared them with a large",
    "federated electronic health record network to describe the natural history of the disease.",
    "Overall survival was measured from the date of glioblastoma diagnosis to death or last contact."), 6),
    collapse = " ")
  ragg::agg_png(file.path(FIGS, paste0(name, "_onpage.png")), width = pw, height = ph,
                units = "mm", res = 300, background = "white")
  grid.newpage()
  wrap_mm <- function(txt, width, size) {    # greedy word wrap using real string widths
    gp <- gpar(fontfamily = FONT, fontsize = size); out <- character(); cur <- ""
    for (w in strsplit(txt, " ")[[1]]) {
      try <- if (cur == "") w else paste(cur, w)
      if (convertWidth(grobWidth(textGrob(try, gp = gp)), "mm", TRUE) > width && cur != "") {
        out <- c(out, cur); cur <- w } else cur <- try
    }
    c(out, cur)
  }
  lines_all <- wrap_mm(body, col_w, 9.5)
  column <- function(x, y_top, n) {
    if (n < 1) return(invisible())
    l <- rep(lines_all, length.out = n)
    grid.text(l, x = unit(x, "mm"), y = unit(ph - y_top - (seq_len(n) - 1) * lead, "mm"),
              hjust = 0, vjust = 1, gp = gpar(fontfamily = FONT, fontsize = 9.5))
  }
  # 7 lines of body text above the figure; fewer (down to none) if figure + legend would not fit
  cap <- wrap_mm(caption, width_mm, 8)
  need <- height_mm + 4 + length(cap) * 3.5             # figure + legend, mm
  n_top <- max(0, min(7, floor((ph - top - bottom - need - 6) / lead)))
  overflow <- top + (if (n_top) n_top * lead + 6 else 0) + need - (ph - bottom)
  if (overflow > 0) message(sprintf("%s_onpage: figure + legend exceed the US-letter text block by %.0f mm",
                                    name, overflow))
  column(side, top, n_top); column(side + col_w + gutter, top, n_top)
  fig_top <- top + if (n_top) n_top * lead + 6 else 0
  grid.raster(img, x = unit(side, "mm"), y = unit(ph - fig_top, "mm"),
              width = unit(width_mm, "mm"), height = unit(height_mm, "mm"), just = c("left", "top"))
  cap_top <- fig_top + height_mm + 4
  grid.text(cap, x = unit(side, "mm"), y = unit(ph - cap_top - (seq_along(cap) - 1) * 3.5, "mm"),
            hjust = 0, vjust = 1, gp = gpar(fontfamily = FONT, fontsize = 8))
  below <- cap_top + length(cap) * 3.5 + 6
  n_bot <- floor((ph - bottom - below) / lead)
  column(side, below, n_bot); column(side + col_w + gutter, below, n_bot)
  invisible(dev.off())
}
