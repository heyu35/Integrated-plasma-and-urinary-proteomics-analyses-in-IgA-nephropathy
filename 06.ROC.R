

args <- commandArgs(trailingOnly = TRUE)
BOOT_N <- if (length(args) >= 1) as.integer(args[[1]]) else 2000L
if (is.na(BOOT_N) || BOOT_N < 1L) stop("BOOT_N must be a positive integer")

options(warn = 1)
suppressPackageStartupMessages({
  library(readxl)
  library(pROC)
  library(openxlsx)
})

data_path <- "/Users/heyu/Desktop/蛋白质组学/Case-control proteomics/验证/AZ_ROC.xlsx"
out_dir <- dirname(data_path)
preview <- BOOT_N < 500L
pdf_path <- if (preview) "/tmp/az_roc_preview.pdf" else file.path(out_dir, "AZ_ROC_curves.pdf")
png_dir <- "/tmp"
xlsx_path <- if (preview) "/tmp/az_roc_preview.xlsx" else file.path(out_dir, "AZ_ROC_AUC.xlsx")
pdf_w <- 14.8
pdf_h <- 8.9

markers <- c("CFD", "RETN", "S100A9", "TGFBR2", "SULF2", "TGFBI")
controls <- c(DC = "disease control", HC = "healthy control")
cols <- c(
  CFD = "#0072B2", RETN = "#E69F00", S100A9 = "#009E73",
  TGFBR2 = "#CC79A7", SULF2 = "#56B4E9", TGFBI = "#882255",
  Combination = "#D55E00"
)
line_lty <- c(CFD = 1, RETN = 2, S100A9 = 1, TGFBR2 = 4, SULF2 = 5, TGFBI = 3, Combination = 1)
line_lwd <- c(CFD = 2.15, RETN = 2.15, S100A9 = 2.15, TGFBR2 = 2.15, SULF2 = 2.15, TGFBI = 2.15, Combination = 2.8)
seed <- 20261108L
joint_name <- "Combination"
font_family <- "Helvetica"

fmt_ci <- function(auc, lo, hi) sprintf("%.3f (%.3f\u2013%.3f)", auc, lo, hi)
fmt_p <- function(x) sprintf("%+.3f", x)

read_data <- function(path) {
  raw <- read_excel(path)
  d <- as.data.frame(raw, stringsAsFactors = FALSE)
  need <- c("group", markers)
  missed <- setdiff(need, names(d))
  if (length(missed)) stop("Missing columns: ", paste(missed, collapse = ", "))
  d <- d[, need, drop = FALSE]
  d$group <- trimws(as.character(d$group))
  for (m in markers) d[[m]] <- suppressWarnings(as.numeric(d[[m]]))
  d
}

fixed_roc <- function(y, x) {
  rc <- roc(response = y, predictor = x, levels = c(0, 1), direction = "<", quiet = TRUE)
  cia <- ci.auc(rc, conf.level = 0.95, method = "delong")
  list(
    roc = rc,
    auc = unname(cia[2]),
    lo = unname(cia[1]),
    hi = unname(cia[3]),
    higher = TRUE,
    n_igan = sum(y == 1),
    n_ctrl = sum(y == 0)
  )
}

marker_roc <- function(df, marker) {
  ok <- !is.na(df[[marker]])
  out <- fixed_roc(df$y[ok], df[[marker]][ok])
  out$name <- marker
  out
}

log2_floor <- function(v) {
  v <- as.numeric(v)
  pos <- v[is.finite(v) & v > 0]
  if (!length(pos)) stop("No positive values to log-transform")
  n_rep <- sum(is.finite(v) & v <= 0)
  v[is.finite(v) & v <= 0] <- min(pos) / 2
  list(x = log2(v), n_replaced = n_rep)
}

stratified_folds <- function(y, k = 10L) {
  foldid <- integer(length(y))
  for (cls in sort(unique(y))) {
    idx <- which(y == cls)
    foldid[idx] <- sample(rep(seq_len(k), length.out = length(idx)))
  }
  foldid
}

fit_joint <- function(df, marker_names) {
  cc <- complete.cases(df[, marker_names, drop = FALSE])
  dd <- df[cc, , drop = FALSE]
  n_replaced <- integer(length(marker_names))
  names(n_replaced) <- marker_names
  for (m in marker_names) {
    tr <- log2_floor(dd[[m]])
    dd[[m]] <- tr$x
    n_replaced[m] <- tr$n_replaced
  }
  y <- dd$y
  set.seed(seed)
  foldid <- stratified_folds(y, 10L)
  lp <- rep(NA_real_, length(y))
  fml <- as.formula(paste("y ~", paste(marker_names, collapse = " + ")))
  for (k in seq_len(10L)) {
    fit_k <- suppressWarnings(glm(fml, data = dd[foldid != k, , drop = FALSE], family = binomial()))
    lp[foldid == k] <- as.numeric(predict(fit_k, newdata = dd[foldid == k, , drop = FALSE], type = "link"))
  }
  if (anyNA(lp)) stop("Joint-model out-of-fold predictions contain NA")
  fit_all <- suppressWarnings(glm(fml, data = dd, family = binomial()))
  oof <- fixed_roc(y, lp)
  app <- fixed_roc(y, as.numeric(predict(fit_all, type = "link")))
  beta <- setNames(coef(fit_all), names(coef(fit_all)))
  if (any(names(beta) == "(Intercept)") == FALSE) stop("Joint model has no intercept")
  missed <- setdiff(marker_names, names(beta))
  if (length(missed)) stop("Joint model dropped: ", paste(missed, collapse = ", "))
  list(
    roc = oof$roc,
    auc = oof$auc, lo = oof$lo, hi = oof$hi, higher = TRUE,
    n_igan = oof$n_igan, n_ctrl = oof$n_ctrl,
    auc_apparent = app$auc, lo_apparent = app$lo, hi_apparent = app$hi,
    coef = beta,
    n_replaced = n_replaced,
    name = joint_name
  )
}

new_plot <- function() {
  plot(
    NA, NA, xlim = c(0, 1), ylim = c(0, 1), type = "n",
    xlab = "1 - Specificity", ylab = "Sensitivity",
    main = "", axes = FALSE, xaxs = "i", yaxs = "i", asp = 1
  )
  axis(1, at = seq(0, 1, 0.2), lwd = 0.8)
  axis(2, at = seq(0, 1, 0.2), lwd = 0.8, las = 1)
  box(lwd = 0.8)
}

add_ribbon <- function(rc, col) {
  ci <- ci.se(
    rc, specificities = seq(0, 1, by = 0.02),
    boot.n = BOOT_N, boot.stratified = TRUE, progress = NULL
  )
  sp <- attr(ci, "specificities")
  lo <- ci[, 1]
  hi <- ci[, ncol(ci)]
  ok <- is.finite(sp) & is.finite(lo) & is.finite(hi)
  sp <- sp[ok]
  lo <- lo[ok]
  hi <- hi[ok]
  o <- order(sp)
  xs <- 1 - sp[o]
  polygon(
    c(xs, rev(xs)), c(lo[o], rev(hi[o])),
    col = adjustcolor(col, 0.20), border = NA
  )
}

draw_one <- function(obj, col, letter, subtitle) {
  new_plot()
  abline(0, 1, col = "#B5B5B5", lty = 2, lwd = 1)
  add_ribbon(obj$roc, col)
  abline(0, 1, col = "#B5B5B5", lty = 2, lwd = 1)
  lines(1 - obj$roc$specificities, obj$roc$sensitivities, col = col, lwd = 2.4)
  box(lwd = 0.8)
  mtext(sprintf("%s   %s", letter, obj$name), side = 3, line = 1.35, font = 2, cex = 0.92, adj = 0)
  mtext(subtitle, side = 3, line = 0.28, cex = 0.62, adj = 0, col = "#444444")
  legend(
    if (obj$auc < 0.5) "topleft" else "bottomright",
    legend = c(
      sprintf("AUC = %.3f", obj$auc),
      sprintf("95%% CI %.3f\u2013%.3f", obj$lo, obj$hi),
      sprintf("n = %d / %d", obj$n_igan, obj$n_ctrl)
    ),
    bty = "o", box.col = "#D0D0D0", bg = rgb(1, 1, 1, 0.94),
    cex = 0.72, x.intersp = 0.35, y.intersp = 0.95, inset = 0.02
  )
}

draw_model_card <- function(fit, control_key) {
  plot.new()
  plot.window(xlim = c(0, 1), ylim = c(0, 1), xaxs = "i", yaxs = "i")
  rect(0.02, 0.02, 0.98, 0.98, border = "#E2E2E2", col = "#FAFBFC", lwd = 0.8)
  y <- 0.94
  put <- function(lab, font = 1, cex = 0.72, col = "#222222", x = 0.07, dy = 0.048) {
    text(x, y, lab, adj = c(0, 0.5), font = font, cex = cex, col = col)
    y <<- y - dy
  }
  put("Six-marker model", font = 2, cex = 0.92, dy = 0.055)
  put("Logistic regression", cex = 0.68, col = "#555555", dy = 0.040)
  put("All six markers included", cex = 0.68, col = "#555555", dy = 0.040)
  put("10-fold out-of-fold prediction", cex = 0.68, col = "#555555", dy = 0.040)
  put(sprintf("IgAN %d / %s %d", fit$n_igan, control_key, fit$n_ctrl), cex = 0.68, col = "#555555", dy = 0.050)
  put(sprintf("AUC = %.3f", fit$auc), font = 2, cex = 0.92, col = cols[[joint_name]], dy = 0.048)
  put(sprintf("95%% CI %.3f\u2013%.3f", fit$lo, fit$hi), font = 2, cex = 0.78, col = cols[[joint_name]], dy = 0.055)
  put("Coefficient per log2 unit", font = 2, cex = 0.70, dy = 0.046)
  for (m in markers) {
    b <- fit$coef[[m]]
    text(0.07, y, m, adj = c(0, 0.5), cex = 0.72, col = cols[[m]])
    text(0.46, y, fmt_p(b), adj = c(0, 0.5), cex = 0.72, col = "#222222")
    y <- y - 0.042
  }
  text(0.07, max(y, 0.06), "No marker removed", adj = c(0, 0.5), cex = 0.68, font = 2, col = "#333333")
}

page_setup <- function() {
  layout(matrix(1:8, nrow = 2, byrow = TRUE))
  par(
    mai = c(0.42, 0.52, 0.58, 0.08),
    omi = c(1.22, 0.20, 0.48, 0.14),
    pty = "s",
    family = font_family, cex = 0.92, lwd = 0.8, las = 1,
    tcl = -0.25, mgp = c(1.55, 0.38, 0),
    xaxs = "i", yaxs = "i"
  )
}

draw_footer <- function(extra) {
  lines <- c(
    "Gray dashed line: chance (AUC = 0.5). Band: 95% CI of sensitivity (stratified bootstrap). AUC interval: DeLong 95% CI.",
    "Markers use the raw concentration; a higher value favors IgAN. n is IgAN / control. The positive class is IgAN.",
    "Combined model: logistic regression of all six markers, log2 concentration, 10-fold out-of-fold prediction. No marker removed."
  )
  if (!is.null(extra) && nzchar(extra)) lines <- c(lines, extra)
  for (i in seq_along(lines)) {
    mtext(lines[i], side = 1, outer = TRUE, cex = 0.64, line = 0.15 + (i - 1) * 0.95, adj = 0, col = "#333333")
  }
}

draw_comparison_page <- function(bundle, control_key, control_label, note) {
  page_setup()
  panel_letters <- LETTERS[seq_along(markers)]
  for (i in seq_along(markers)) {
    obj <- bundle$markers[[markers[i]]]
    draw_one(obj, cols[[markers[i]]], panel_letters[i], "Higher value favors IgAN")
  }
  obj <- bundle$joint
  obj$name <- joint_name
  draw_one(obj, cols[[joint_name]], LETTERS[length(markers) + 1L], "Higher score favors IgAN")
  draw_model_card(bundle$joint, control_key)
  mtext(
    sprintf("IgAN vs %s (%s)", control_key, control_label),
    side = 3, outer = TRUE, cex = 1.15, font = 2, line = 0.85
  )
  draw_footer(note)
}

draw_overlay <- function(bundle, control_key, control_label) {
  new_plot()
  abline(0, 1, col = "#B5B5B5", lty = 2, lwd = 1)
  for (m in markers) {
    obj <- bundle$markers[[m]]
    lines(
      1 - obj$roc$specificities, obj$roc$sensitivities,
      col = cols[[m]], lwd = line_lwd[[m]], lty = line_lty[[m]]
    )
  }
  obj <- bundle$joint
  lines(
    1 - obj$roc$specificities, obj$roc$sensitivities,
    col = cols[[joint_name]], lwd = line_lwd[[joint_name]], lty = line_lty[[joint_name]]
  )
  box(lwd = 0.8)
  mtext(sprintf("IgAN vs %s (%s)", control_key, control_label), side = 3, line = 0.25, font = 2, cex = 0.92)
}

draw_side_legend <- function(bundle) {
  plot.new()
  plot.window(xlim = c(0, 1), ylim = c(0, 1), xaxs = "i", yaxs = "i")
  text(0.02, 0.96, "AUC (95% CI)", adj = c(0, 0.5), font = 2, cex = 0.84, col = "#1F4E79")
  segments(0.02, 0.91, 0.98, 0.91, col = "#1F4E79", lwd = 1)
  items <- c(markers, joint_name)
  yy <- seq(0.84, 0.08, length.out = length(items))
  for (i in seq_along(items)) {
    nm <- items[i]
    src <- if (nm == joint_name) bundle$joint else bundle$markers[[nm]]
    segments(0.04, yy[i] + 0.012, 0.18, yy[i] + 0.012, col = cols[[nm]], lty = line_lty[[nm]], lwd = line_lwd[[nm]])
    text(0.22, yy[i] + 0.028, nm, adj = c(0, 0.5), cex = 0.74,
         font = if (nm == joint_name) 2 else 1, col = cols[[nm]])
    text(0.22, yy[i] - 0.028, fmt_ci(src$auc, src$lo, src$hi), adj = c(0, 0.5), cex = 0.68, col = "#222222")
  }
}

draw_table <- function(bundles) {
  plot.new()
  plot.window(xlim = c(0, 1), ylim = c(0, 1), xaxs = "i", yaxs = "i")
  x_name <- 0.03
  x_dc <- 0.24
  x_hc <- 0.62
  y_head <- 0.93
  text(x_name, y_head, "Marker", adj = c(0, 0.5), font = 2, cex = 0.86, col = "#1F4E79")
  text(x_dc, y_head, "IgAN vs DC    AUC (95% CI)", adj = c(0, 0.5), font = 2, cex = 0.86, col = "#1F4E79")
  text(x_hc, y_head, "IgAN vs HC    AUC (95% CI)", adj = c(0, 0.5), font = 2, cex = 0.86, col = "#1F4E79")
  segments(0.03, 0.88, 0.97, 0.88, col = "#1F4E79", lwd = 1.2)
  rows <- c(markers, joint_name)
  y0 <- 0.80
  dy <- 0.088
  for (i in seq_along(rows)) {
    nm <- rows[i]
    yy <- y0 - (i - 1) * dy
    if (i %% 2 == 0) rect(0.02, yy - 0.038, 0.98, yy + 0.038, col = "#F4F7FB", border = NA)
    col_txt <- if (nm == joint_name) cols[[joint_name]] else "#222222"
    font_txt <- if (nm == joint_name) 2 else 1
    text(x_name, yy, nm, adj = c(0, 0.5), cex = 0.82, font = font_txt, col = if (nm == joint_name) col_txt else cols[[nm]])
    for (k in c("DC", "HC")) {
      src <- if (nm == joint_name) bundles[[k]]$joint else bundles[[k]]$markers[[nm]]
      lab <- sprintf("%s    n %d/%d", fmt_ci(src$auc, src$lo, src$hi), src$n_igan, src$n_ctrl)
      xx <- if (k == "DC") x_dc else x_hc
      text(xx, yy, lab, adj = c(0, 0.5), cex = 0.80, font = font_txt, col = col_txt)
    }
  }
  y_line <- y0 - (length(rows) - 1) * dy - 0.05
  segments(0.03, y_line, 0.97, y_line, col = "#1F4E79", lwd = 1.2)
  text(0.03, 0.10, "Higher values favor IgAN. The combined model keeps all six markers. n is IgAN/control.",
       adj = c(0, 0.5), cex = 0.70, col = "#444444")
  text(0.03, 0.035, "Overlay line types: RETN dashed, TGFBR2 dash-dot, SULF2 long-dash, TGFBI dotted. Combined curve: 10-fold out-of-fold prediction.",
       adj = c(0, 0.5), cex = 0.70, col = "#444444")
}

draw_summary_page <- function(bundles, note) {
  layout(rbind(c(1, 2, 3, 4), c(5, 5, 5, 5)), widths = c(1.15, 0.92, 1.15, 0.92))
  par(
    mai = c(0.48, 0.55, 0.42, 0.08),
    omi = c(1.05, 0.22, 0.50, 0.16),
    family = font_family, cex = 0.92, lwd = 0.8, las = 1,
    tcl = -0.25, mgp = c(1.55, 0.38, 0),
    pty = "s"
  )
  draw_overlay(bundles$DC, "DC", controls[["DC"]])
  par(pty = "m", mai = c(0.30, 0.04, 0.36, 0.08))
  draw_side_legend(bundles$DC)
  par(pty = "s", mai = c(0.48, 0.55, 0.42, 0.08))
  draw_overlay(bundles$HC, "HC", controls[["HC"]])
  par(pty = "m", mai = c(0.30, 0.04, 0.36, 0.08))
  draw_side_legend(bundles$HC)
  par(mai = c(0.08, 0.30, 0.02, 0.18), pty = "m")
  draw_table(bundles)
  mtext("Single markers and the six-marker combined model", side = 3, outer = TRUE, cex = 1.12, font = 2, line = 0.85)
  draw_footer(note)
}

build_auc_table <- function(bundles) {
  rows <- list()
  for (k in names(bundles)) {
    for (m in markers) {
      o <- bundles[[k]]$markers[[m]]
      rows[[length(rows) + 1L]] <- data.frame(
        Comparison = paste0("IgAN vs ", k),
        Marker = m,
        Model = "Single marker",
        IgAN_n = o$n_igan,
        Control_n = o$n_ctrl,
        Direction = "Higher value favors IgAN",
        AUC = o$auc,
        CI_lower = o$lo,
        CI_upper = o$hi,
        AUC_95CI = fmt_ci(o$auc, o$lo, o$hi),
        stringsAsFactors = FALSE
      )
    }
    f <- bundles[[k]]$joint
    rows[[length(rows) + 1L]] <- data.frame(
      Comparison = paste0("IgAN vs ", k), Marker = "Combination",
      Model = "Logistic regression, 10-fold out-of-fold, all markers",
      IgAN_n = f$n_igan, Control_n = f$n_ctrl, Direction = "Higher score favors IgAN",
      AUC = f$auc, CI_lower = f$lo, CI_upper = f$hi, AUC_95CI = fmt_ci(f$auc, f$lo, f$hi),
      stringsAsFactors = FALSE
    )
    rows[[length(rows) + 1L]] <- data.frame(
      Comparison = paste0("IgAN vs ", k), Marker = "Combination, apparent",
      Model = "Full-data fit (optimistic)",
      IgAN_n = f$n_igan, Control_n = f$n_ctrl, Direction = "Higher score favors IgAN",
      AUC = f$auc_apparent, CI_lower = f$lo_apparent, CI_upper = f$hi_apparent,
      AUC_95CI = fmt_ci(f$auc_apparent, f$lo_apparent, f$hi_apparent),
      stringsAsFactors = FALSE
    )
  }
  do.call(rbind, rows)
}

build_coef_table <- function(bundles) {
  rows <- list()
  for (k in names(bundles)) {
    beta <- bundles[[k]]$joint$coef
    for (v in names(beta)) {
      b <- unname(beta[[v]])
      rows[[length(rows) + 1L]] <- data.frame(
        Comparison = paste0("IgAN vs ", k),
        Variable = v,
        Coefficient_log2 = b,
        OR_per_doubling = if (v == "(Intercept)") NA_real_ else exp(b),
        Included = "Yes",
        stringsAsFactors = FALSE
      )
    }
  }
  do.call(rbind, rows)
}

write_xlsx <- function(path, auc_df, coef_df, notes) {
  wb <- createWorkbook()
  hs <- createStyle(textDecoration = "bold", fgFill = "#1F4E79", fontColour = "#FFFFFF",
                    halign = "center", fontName = "Helvetica")
  body <- createStyle(fontName = "Helvetica")
  num3 <- createStyle(numFmt = "0.000", fontName = "Helvetica")
  addWorksheet(wb, "AUC")
  writeData(wb, "AUC", auc_df)
  addStyle(wb, "AUC", hs, rows = 1, cols = seq_len(ncol(auc_df)), gridExpand = TRUE)
  addStyle(wb, "AUC", body, rows = 2:(nrow(auc_df) + 1), cols = seq_len(ncol(auc_df)), gridExpand = TRUE, stack = TRUE)
  num_cols <- which(names(auc_df) %in% c("AUC", "CI_lower", "CI_upper"))
  addStyle(wb, "AUC", num3, rows = 2:(nrow(auc_df) + 1), cols = num_cols, gridExpand = TRUE, stack = TRUE)
  setColWidths(wb, "AUC", cols = seq_len(ncol(auc_df)), widths = "auto")
  freezePane(wb, "AUC", firstRow = TRUE)
  addWorksheet(wb, "Coefficients")
  writeData(wb, "Coefficients", coef_df)
  addStyle(wb, "Coefficients", hs, rows = 1, cols = seq_len(ncol(coef_df)), gridExpand = TRUE)
  addStyle(wb, "Coefficients", body, rows = 2:(nrow(coef_df) + 1), cols = seq_len(ncol(coef_df)), gridExpand = TRUE, stack = TRUE)
  addStyle(wb, "Coefficients", num3, rows = 2:(nrow(coef_df) + 1),
           cols = which(names(coef_df) %in% c("Coefficient_log2", "OR_per_doubling")), gridExpand = TRUE, stack = TRUE)
  setColWidths(wb, "Coefficients", cols = seq_len(ncol(coef_df)), widths = "auto")
  freezePane(wb, "Coefficients", firstRow = TRUE)
  addWorksheet(wb, "Notes")
  writeData(wb, "Notes", data.frame(Note = notes, stringsAsFactors = FALSE))
  addStyle(wb, "Notes", hs, rows = 1, cols = 1)
  addStyle(wb, "Notes", createStyle(fontName = "Helvetica", wrapText = TRUE, valign = "top"),
           rows = 2:(length(notes) + 1), cols = 1, gridExpand = TRUE, stack = TRUE)
  setColWidths(wb, "Notes", cols = 1, widths = 120)
  setRowHeights(wb, "Notes", rows = 2:(length(notes) + 1), heights = 32)
  saveWorkbook(wb, path, overwrite = TRUE)
}

d <- read_data(data_path)
cat("N =", nrow(d), "\n")
print(table(d$group, useNA = "ifany"))
unknown <- setdiff(unique(d$group), c("IgAN", names(controls)))
if (length(unknown)) stop("Unexpected group labels: ", paste(unknown, collapse = ", "))

bundles <- list()
for (k in names(controls)) {
  sub <- d[d$group %in% c("IgAN", k), , drop = FALSE]
  sub$y <- ifelse(sub$group == "IgAN", 1, 0)
  mk <- lapply(markers, function(m) marker_roc(sub, m))
  names(mk) <- markers
  joint <- fit_joint(sub, markers)
  bundles[[k]] <- list(markers = mk, joint = joint)
  cat("\n==== IgAN vs", k, "====\n")
  for (m in markers) {
    o <- mk[[m]]
    cat(sprintf("  %-8s AUC %s   n %d/%d\n", m, fmt_ci(o$auc, o$lo, o$hi), o$n_igan, o$n_ctrl))
  }
  cat(sprintf("  joint OOF  AUC %s   n %d/%d\n", fmt_ci(joint$auc, joint$lo, joint$hi), joint$n_igan, joint$n_ctrl))
  cat(sprintf("  apparent   AUC %s\n", fmt_ci(joint$auc_apparent, joint$lo_apparent, joint$hi_apparent)))
  cat("  coef:\n")
  print(round(joint$coef, 4))
  cat("  zeros replaced:", paste(sprintf("%s=%d", names(joint$n_replaced), joint$n_replaced), collapse = ", "), "\n")
}

notes <- c(
  "Data file: AZ_ROC.xlsx. Groups: IgAN, DC (disease control), and HC (healthy control). Markers: CFD, RETN, S100A9, TGFBR2, SULF2, and TGFBI.",
  "Each single marker is scored as higher value = higher probability of IgAN, using the raw concentration. AUC may be below 0.5. The positive class is IgAN.",
  "The 95% CI of AUC is the DeLong interval. The band on each curve is the 95% CI of sensitivity at fixed specificity, from a stratified bootstrap.",
  sprintf("Bootstrap replicates = %d. Random seed = %d.", BOOT_N, seed),
  "The combined model is a binomial logistic regression. CFD, RETN, S100A9, TGFBR2, SULF2, and TGFBI are all entered and none are removed.",
  "Concentrations are log2-transformed before the combined model. Zeros and negative values are replaced by half the smallest positive value of that marker in that comparison.",
  "The combined curve is the out-of-fold linear predictor from stratified 10-fold cross-validation. Coefficients are from the model fit to all complete cases.",
  "The apparent AUC from the full-data fit is included in the table for comparison.",
  "The HC group is small. When IgAN and HC separate strongly, logistic regression can produce fitted probabilities of 0 or 1.",
  sprintf(
    "Pearson correlation of RETN and S100A9: r = %.3f.",
    cor(d$RETN, d$S100A9, use = "pairwise.complete.obs")
  ),
  sprintf("R %s; pROC %s.",
          paste(R.version$major, R.version$minor, sep = "."),
          as.character(packageVersion("pROC")))
)

if (!preview) write_xlsx(xlsx_path, build_auc_table(bundles), build_coef_table(bundles), notes)

cat("\nDrawing PDF, bootstrap =", BOOT_N, "\n")
quartz(type = "pdf", file = pdf_path, width = pdf_w, height = pdf_h, family = font_family, pointsize = 11)
draw_comparison_page(bundles$DC, "DC", controls[["DC"]], NULL)
draw_comparison_page(bundles$HC, "HC", controls[["HC"]], NULL)
draw_summary_page(bundles, NULL)
dev.off()
cat("PDF:", pdf_path, "\n")

if (preview) {
  grDevices::png(file.path(png_dir, "az_roc_p1.png"), width = pdf_w, height = pdf_h, units = "in", res = 110, type = "quartz", family = font_family)
  draw_comparison_page(bundles$DC, "DC", controls[["DC"]], NULL)
  dev.off()
  grDevices::png(file.path(png_dir, "az_roc_p2.png"), width = pdf_w, height = pdf_h, units = "in", res = 110, type = "quartz", family = font_family)
  draw_comparison_page(bundles$HC, "HC", controls[["HC"]], NULL)
  dev.off()
  grDevices::png(file.path(png_dir, "az_roc_p3.png"), width = pdf_w, height = pdf_h, units = "in", res = 110, type = "quartz", family = font_family)
  draw_summary_page(bundles, NULL)
  dev.off()
  cat("PNG previews in /tmp\n")
}
cat("DONE\n")
