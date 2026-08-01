options(stringsAsFactors = FALSE, scipen = 999)

script_directory <- function() {
  a <- commandArgs(trailingOnly = FALSE)
  f <- grep("^--file=", a, value = TRUE)
  if (!length(f)) return(normalizePath(getwd()))
  normalizePath(dirname(sub("^--file=", "", f[[1L]])))
}
package_root <- Sys.getenv("FISCAL_PACKAGE_ROOT", unset = "")
code_dir <- if (nzchar(package_root)) file.path(normalizePath(package_root), "codigo") else script_directory()
replication_dir <- dirname(code_dir)
out_dir <- file.path(replication_dir, "resultados", "figuras")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

precomputed_dir <- file.path(replication_dir, "dados", "resultados_precomputados")
capacity_file <- file.path(precomputed_dir, "capacidade", "curva_capacidade_fiscal.csv")
irf_file <- file.path(precomputed_dir, "baseline_001", "irfs_agregadas.csv")
sector_time_file <- file.path(precomputed_dir, "baseline_001", "politica_fiscal_setor_tempo.csv")
sector_totals_file <- file.path(precomputed_dir, "baseline_001", "politica_fiscal_totais_setoriais.csv")

stopifnot(file.exists(capacity_file), file.exists(irf_file),
          file.exists(sector_time_file), file.exists(sector_totals_file))

capacity <- read.csv(capacity_file, check.names = FALSE)
irf <- read.csv(irf_file, check.names = FALSE)
sector_time <- read.csv(sector_time_file, check.names = FALSE)
sector_totals <- read.csv(sector_totals_file, check.names = FALSE)

regime_map <- c(
  "Ramsey fiscal" = "Ramsey",
  "DC estrito" = "DC^U",
  "ADC-Natural" = "DC^F",
  "CPI estrito" = "pi^C"
)
regime_order <- c("Ramsey", "DC^U", "DC^F", "pi^C")
regime_col <- c("Ramsey" = "#1F2937", "DC^U" = "#0072B2",
                "DC^F" = "#009E73", "pi^C" = "#D55E00")
component_col <- c("Hiato" = "#56B4E9", "Within" = "#E69F00", "Across" = "#009E73")

rename_regime <- function(x) unname(regime_map[x])

capacity$regime_plot <- rename_regime(capacity$regime)
capacity <- capacity[!is.na(capacity$regime_plot), ]
irf$regime_plot <- rename_regime(irf$regime)
irf <- irf[!is.na(irf$regime_plot), ]
sector_time$regime_plot <- rename_regime(sector_time$regime)
sector_time <- sector_time[!is.na(sector_time$regime_plot), ]
sector_totals$regime_plot <- rename_regime(sector_totals$regime)
sector_totals <- sector_totals[!is.na(sector_totals$regime_plot), ]

save_plot <- function(name, draw, width = 10, height = 5.625) {
  png(file.path(out_dir, paste0(name, ".png")), width = round(width * 180),
      height = round(height * 180), res = 180, bg = "white")
  draw()
  dev.off()
  pdf(file.path(out_dir, paste0(name, ".pdf")), width = width, height = height,
      family = "Helvetica", useDingbats = FALSE, bg = "white")
  draw()
  dev.off()
}

base_par <- function(mar = c(4.0, 4.4, 2.4, 0.8)) {
  par(mar = mar, family = "sans", fg = "#263238", col.axis = "#37474F",
      col.lab = "#263238", las = 1, bty = "l", cex.axis = 0.88,
      cex.lab = 0.95, tcl = -0.25)
}

relative_bar <- function(capacity_percent, title_text, subtitle_text, file_name) {
  d <- capacity[abs(capacity$capacity_percent - capacity_percent) < 1e-10, ]
  d <- d[match(regime_order, d$regime_plot), ]
  ratio <- d$welfare / d$welfare[d$regime_plot == "Ramsey"]
  draw <- function() {
    base_par(c(4.2, 4.2, 3.4, 0.8))
    ymax <- max(ratio) * 1.35
    mids <- barplot(ratio, log = "y", ylim = c(0.85, ymax),
                    col = regime_col[d$regime_plot], border = NA,
                    names.arg = d$regime_plot, ylab = "Perda relativa ao Ramsey (log)",
                    main = title_text, cex.main = 1.15, font.main = 2)
    abline(h = 1, col = "#607D8B", lty = 2, lwd = 1.2)
    text(mids, ratio * 1.10, labels = sprintf("%.2fx", ratio), cex = 0.92,
         font = 2, col = regime_col[d$regime_plot])
    mtext(subtitle_text, side = 3, line = 0.45, cex = 0.84, col = "#546E7A")
  }
  save_plot(file_name, draw)
}

relative_bar(0,
  "Sem fiscal, os dois indices DC coincidem",
  "DC^U e DC^F ficam proximos ao Ramsey; pi^C gera perda muito maior",
  "01_sem_fiscal_welfare")

relative_bar(0.01,
  "Com capacidade de 0,01%, o ranking de Rubbo e preservado",
  "DC^U continua proximo ao Ramsey e supera o target de hiato zero",
  "02_capacidade_001_welfare")

relative_bar(0.05,
  "Com capacidade de 0,05%, zerar o hiato deixa de dominar",
  "DC^U e pi^C superam DC^F, que impoe hiato exatamente zero",
  "03_capacidade_005_welfare")

draw_capacity_curve <- function() {
  base_par(c(4.3, 4.6, 3.3, 1.0))
  yr <- range(capacity$welfare[capacity$welfare > 0], finite = TRUE)
  plot(range(capacity$capacity_percent), yr, type = "n", log = "y",
       xlab = "Capacidade fiscal (% do produto de SS, valor presente)",
       ylab = "Perda de welfare (log)", main = "O ranking muda quando a capacidade fiscal aumenta",
       cex.main = 1.15, font.main = 2)
  abline(h = c(20, 50, 100, 500, 1000, 5000, 10000), col = "#ECEFF1", lwd = 0.9)
  abline(v = 0.05, col = "#90A4AE", lty = 3)
  for (r in regime_order) {
    d <- capacity[capacity$regime_plot == r, ]
    d <- d[order(d$capacity_percent), ]
    lines(d$capacity_percent, d$welfare, col = regime_col[r], lwd = 2.5)
    points(d$capacity_percent, d$welfare, col = regime_col[r], pch = 16, cex = 0.58)
  }
  legend("topright", legend = regime_order, col = regime_col[regime_order],
         lwd = 2.5, pch = 16, bty = "n", cex = 0.88)
  mtext("A linha pontilhada marca 0,05%", side = 3, line = 0.45,
        cex = 0.84, col = "#546E7A")
}
save_plot("04_curva_capacidade_fiscal", draw_capacity_curve)

draw_decomposition <- function() {
  par(mfrow = c(2, 2), mar = c(3.2, 3.5, 2.1, 0.7), oma = c(1.2, 1.0, 2.0, 0.2),
      family = "sans", fg = "#263238", col.axis = "#37474F", col.lab = "#263238",
      las = 1, bty = "l", cex.axis = 0.70, cex.lab = 0.78, tcl = -0.22)
  for (r in regime_order) {
    d <- capacity[capacity$regime_plot == r, ]
    d <- d[order(d$capacity_percent), ]
    ymax <- max(d$loss_gap, d$loss_within, d$loss_across, na.rm = TRUE) * 1.04
    plot(d$capacity_percent, d$loss_gap, type = "n", ylim = c(0, ymax),
         xlab = "Capacidade (%)", ylab = "Perda", main = r, font.main = 2,
         cex.main = 0.92)
    abline(h = pretty(c(0, ymax), 5), col = "#ECEFF1", lwd = 0.8)
    lines(d$capacity_percent, d$loss_gap, col = component_col["Hiato"], lwd = 2.0)
    lines(d$capacity_percent, d$loss_within, col = component_col["Within"], lwd = 2.0)
    lines(d$capacity_percent, d$loss_across, col = component_col["Across"], lwd = 2.0)
  }
  mtext("A capacidade fiscal altera a origem da perda", side = 3, outer = TRUE,
        line = 0.6, cex = 1.12, font = 2)
  legend("bottom", inset = -0.01, xpd = NA, horiz = TRUE,
         legend = names(component_col), col = component_col, lwd = 2.2,
         bty = "n", cex = 0.82)
}
save_plot("05_decomposicao_welfare", draw_decomposition)

draw_irf_panels <- function(vars, labels, name, title_text) {
  d0 <- irf[irf$t <= 20, ]
  draw <- function() {
    par(mfrow = c(2, 2), mar = c(3.1, 3.5, 2.1, 0.7), oma = c(1.4, 0.8, 2.0, 0.2),
        family = "sans", fg = "#263238", col.axis = "#37474F", col.lab = "#263238",
        las = 1, bty = "l", cex.axis = 0.70, cex.lab = 0.78, tcl = -0.22)
    for (j in seq_along(vars)) {
      v <- vars[j]
      yr <- range(d0[[v]], finite = TRUE)
      pad <- max(diff(yr) * 0.08, 0.001)
      plot(range(d0$t), yr + c(-pad, pad), type = "n", xlab = "Trimestre",
           ylab = "Desvio (%)", main = labels[j], font.main = 2, cex.main = 0.90)
      abline(h = 0, col = "#B0BEC5", lty = 2)
      for (r in regime_order) {
        z <- d0[d0$regime_plot == r, ]
        z <- z[order(z$t), ]
        lines(z$t, z[[v]], col = regime_col[r], lwd = 2.0)
      }
    }
    mtext(title_text, side = 3, outer = TRUE, line = 0.55, cex = 1.10, font = 2)
    legend("bottom", inset = -0.01, xpd = NA, horiz = TRUE,
           legend = regime_order, col = regime_col[regime_order], lwd = 2.2,
           bty = "n", cex = 0.78)
  }
  save_plot(name, draw)
}

draw_irf_panels(
  c("natural_output", "actual_output", "output_gap", "interest_rate"),
  c("Produto natural", "Produto observado", "Hiato do produto", "Taxa de juros"),
  "06_irf_agregada", "Resposta agregada ao choque de produtividade no petroleo")

draw_irf_panels(
  c("inflation_cpi", "inflation_dc", "inflation_adc", "inflation_oil"),
  c("Inflacao ao consumidor", "Indice DC^U", "Indice DC^F", "Inflacao do petroleo"),
  "07_irf_inflacoes", "Os targets redistribuem a inflacao entre setores")

top_by_pv <- aggregate(fiscal_spending_pv ~ sector_code + sector_name,
                       data = sector_time, FUN = sum)
top_by_pv <- top_by_pv[order(top_by_pv$fiscal_spending_pv, decreasing = TRUE), ]
top_codes <- head(top_by_pv$sector_code, 8)
top_names <- top_by_pv$sector_name[match(top_codes, top_by_pv$sector_code)]
short_name <- function(x, n = 28) ifelse(nchar(x) > n, paste0(substr(x, 1, n - 3), "..."), x)
sector_labels <- setNames(short_name(top_names), top_codes)

draw_spending_heatmap <- function() {
  d0 <- sector_time[sector_time$sector_code %in% top_codes & sector_time$t <= 20, ]
  max_spend <- max(d0$fiscal_spending_current, na.rm = TRUE)
  pal <- colorRampPalette(c("#F7FBFF", "#D2E9F6", "#56B4E9", "#0072B2", "#08306B"))(100)
  par(mfrow = c(2, 2), mar = c(3.0, 7.2, 2.0, 0.6), oma = c(1.0, 0.2, 2.0, 0.2),
      family = "sans", fg = "#263238", col.axis = "#37474F", las = 1,
      cex.axis = 0.60, tcl = -0.20)
  for (r in regime_order) {
    z <- d0[d0$regime_plot == r, ]
    mat <- matrix(0, nrow = length(top_codes), ncol = 21,
                  dimnames = list(top_codes, as.character(0:20)))
    if (nrow(z)) {
      for (k in seq_len(nrow(z))) {
        rr <- match(z$sector_code[k], top_codes)
        cc <- z$t[k] + 1
        if (!is.na(rr) && cc >= 1 && cc <= 21)
          mat[rr, cc] <- mat[rr, cc] + z$fiscal_spending_current[k]
      }
    }
    zz <- sqrt(pmax(mat, 0) / max_spend)
    image(x = 0:20, y = seq_along(top_codes), z = t(zz), col = pal,
          zlim = c(0, 1), axes = FALSE, xlab = "", ylab = "", main = r,
          cex.main = 0.88, font.main = 2)
    axis(1, at = c(0, 5, 10, 15, 20), labels = c(0, 5, 10, 15, 20))
    axis(2, at = seq_along(top_codes), labels = sector_labels[top_codes],
         las = 1, cex.axis = 0.54)
    box(col = "#CFD8DC")
  }
  mtext("Onde o fiscal gasta nos 20 primeiros trimestres", side = 3,
        outer = TRUE, line = 0.55, cex = 1.08, font = 2)
}
save_plot("08_heatmap_gasto_setorial", draw_spending_heatmap)

draw_spending_pv <- function() {
  d0 <- sector_totals[sector_totals$sector_code %in% top_codes, ]
  totals <- aggregate(fiscal_spending_pv ~ regime_plot, data = sector_totals, sum)
  d0$total_regime <- totals$fiscal_spending_pv[match(d0$regime_plot, totals$regime_plot)]
  d0$share <- 100 * d0$fiscal_spending_pv / d0$total_regime
  par(mfrow = c(2, 2), mar = c(3.2, 7.2, 2.0, 0.7), oma = c(1.1, 0.2, 2.0, 0.2),
      family = "sans", fg = "#263238", col.axis = "#37474F", col.lab = "#263238",
      las = 1, bty = "l", cex.axis = 0.60, cex.lab = 0.72, tcl = -0.22)
  xmax <- max(d0$share, na.rm = TRUE) * 1.08
  for (r in regime_order) {
    z <- d0[d0$regime_plot == r, ]
    z <- z[match(top_codes, z$sector_code), ]
    y <- seq_along(top_codes)
    plot(c(0, xmax), range(y), type = "n", xlab = "% do gasto PV do regime",
         ylab = "", yaxt = "n", main = r, font.main = 2, cex.main = 0.88)
    abline(h = y, col = "#ECEFF1", lwd = 0.7)
    segments(0, y, z$share, y, col = "#B0BEC5", lwd = 1.2)
    points(z$share, y, pch = 16, cex = 1.0, col = regime_col[r])
    axis(2, at = y, labels = sector_labels[top_codes], las = 1, cex.axis = 0.54)
  }
  mtext("A composicao setorial do gasto depende do mandato monetario", side = 3,
        outer = TRUE, line = 0.55, cex = 1.06, font = 2)
}
save_plot("09_gasto_setorial_pv", draw_spending_pv)

draw_wedges <- function() {
  d0 <- sector_time[sector_time$sector_code %in% top_codes & sector_time$t == 0, ]
  d0$wedge_pp <- 100 * d0$subsidy_discretionary
  par(mfrow = c(2, 2), mar = c(3.2, 7.2, 2.0, 0.7), oma = c(1.1, 0.2, 2.0, 0.2),
      family = "sans", fg = "#263238", col.axis = "#37474F", col.lab = "#263238",
      las = 1, bty = "l", cex.axis = 0.60, cex.lab = 0.72, tcl = -0.22)
  xmax <- max(d0$wedge_pp, na.rm = TRUE) * 1.08
  for (r in regime_order) {
    z <- d0[d0$regime_plot == r, ]
    z <- z[match(top_codes, z$sector_code), ]
    y <- seq_along(top_codes)
    plot(c(0, xmax), range(y), type = "n", xlab = "Wedge discricionario no impacto (p.p.)",
         ylab = "", yaxt = "n", main = r, font.main = 2, cex.main = 0.88)
    abline(h = y, col = "#ECEFF1", lwd = 0.7)
    segments(0, y, z$wedge_pp, y, col = "#B0BEC5", lwd = 1.2)
    points(z$wedge_pp, y, pch = 16, cex = 1.0, col = regime_col[r])
    axis(2, at = y, labels = sector_labels[top_codes], las = 1, cex.axis = 0.54)
  }
  mtext("O wedge discricionario se concentra em poucos setores", side = 3,
        outer = TRUE, line = 0.55, cex = 1.06, font = 2)
}
save_plot("10_wedges_setoriais", draw_wedges)

cat("Figuras geradas em:", out_dir, "\n")
