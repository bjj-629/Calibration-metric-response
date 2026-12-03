# ============================================================================
# 본문 [그림 1]~[그림 3]
#   그림 1: 변형 전후 AUC 산점도
#   그림 2: 점·선 그래프 (AUC 군 안에 사건발생률, 공통 y축) + 95% 몬테카를로 구간,
#           흑백에서도 구분되도록 지표별 점 모양 구분
#   그림 3: 점 그래프 (x축 = 지표) + Bank Marketing 2,000회 반복 평균(구간 포함) 추가
#
# 실행: source("main_figures.R", encoding = "UTF-8")
# 출력: SIM_OUT/main_figures/ 에 png·tiff(300 dpi, 폭 16 cm, 글자 9 pt)와 그림별 수치 CSV
# ============================================================================

SIM_OUT      <- "simulation_n300_fixed"   # 01_simulation.R 결과 폴더
REAL_REP_CSV <- "real_parallel_2000/bank_marketing_2000_repetitions.csv"   # 02_real_data_2000_splits.R 결과
FIG_DIR      <- file.path(SIM_OUT, "main_figures")
N_TEST       <- 300L
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)

FIG_W_IN <- 16 / 2.54
PT       <- 9

SC_KEYS <- c("Overestimation", "Underestimation", "Extreme_cutExpected", "Central_cutExpected")
SC_LAB  <- c("Global upward shift", "Global downward shift", "Extremization", "Centralization")
METRICS <- c("ECE", "ICI", "ECCE_MAD", "ECCE_R")
MET_LAB <- c("ECE", "ICI", "ECCE-MAD", "ECCE-R")
AUC_KEYS <- c("High", "Medium", "Low")
AUC_LAB  <- c("High", "Mid", "Low")
PREVS    <- c(0.50, 0.20, 0.05)
PREV_LAB <- c(".50", ".20", ".05")
KAPPA_LAB <- expression("Response coefficient" ~ kappa)

# 지표별 색(기존 그림의 회색·청회색 계열)과 점 모양(흑백 구분용)
M_COL <- c("#1a1a1a", "#4a5d78", "#7a7a7a", "#8fa0b3")
M_PCH <- c(16, 17, 15, 23)          # ● ▲ ■ ◇
M_DODGE <- c(-0.15, -0.05, 0.05, 0.15)

# [표 6] 단일분할 반응계수 (원고 값; MCSE 없음)
T6 <- data.frame(scenario = SC_KEYS,
                 ECE      = c(0.7779,  0.0000, -0.2576, 0.8691),
                 ICI      = c(0.7428, -0.0804, -0.2907, 0.8003),
                 ECCE_MAD = c(0.8952,  0.9798,  0.4777, 0.4624),
                 ECCE_R   = c(0.8414,  0.1382, -0.1138, 0.4061))

save_fig <- function(stem, fun, w_in, h_in) {
  png(file.path(FIG_DIR, paste0(stem, ".png")), width = w_in, height = h_in, units = "in",
      res = 300, pointsize = PT); fun(); invisible(dev.off())
  tiff(file.path(FIG_DIR, paste0(stem, ".tiff")), width = w_in, height = h_in, units = "in",
       res = 300, pointsize = PT, compression = "lzw"); fun(); invisible(dev.off())
}
err_bar <- function(x, lo, hi, col) {
  ok <- is.finite(lo) & is.finite(hi) & (hi - lo) > 0
  if (any(ok)) suppressWarnings(arrows(x[ok], lo[ok], x[ok], hi[ok], angle = 90, code = 3,
                                       length = 0.015, col = col, lwd = 0.7))
}
grid_h <- function(yl) {
  abline(h = pretty(yl), col = "grey88", lwd = 0.6)
  abline(h = 0, col = "grey35", lwd = 0.8)
}

# ---------------------------------------------------------------------------
# 자료
# ---------------------------------------------------------------------------
rs <- read.csv(file.path(SIM_OUT, "main_response_summary.csv"), stringsAsFactors = FALSE)
rs <- rs[rs$n_test == N_TEST & rs$scenario %in% SC_KEYS, ]
stopifnot(nrow(rs) == 9 * 4 * 4)
pick <- function(auc, prev, sc, m, col)
  rs[rs$auc_level == auc & abs(rs$prev - prev) < 1e-9 & rs$scenario == sc & rs$metric == m, col]

# ---------------------------------------------------------------------------
# 그림 1: 변형 전후 AUC (설계별 반복 평균, 9점)
# ---------------------------------------------------------------------------
M <- readRDS(file.path(SIM_OUT, "metric_iteration_all.rds"))
M <- M[M$design_id %in% unique(rs$design_id) & M$scenario %in% SC_KEYS, ]
max_dauc <- max(abs(M$auc_contam - M$auc_pred))
n_vec    <- nrow(M)                          # 9 설계 × 2,000회 × 4 변형
A <- aggregate(cbind(auc_pred, auc_contam) ~ design_id, data = M, FUN = mean)
A <- merge(A, unique(rs[, c("design_id", "auc_level", "prev")]), by = "design_id")
rm(M)
write.csv(A, file.path(FIG_DIR, "fig1_values.csv"), row.names = FALSE)

draw_fig1 <- function() {
  par(mar = c(3.3, 3.6, 0.8, 0.8), mgp = c(2.1, 0.6, 0), tcl = -0.3, las = 1)
  lim <- range(c(A$auc_pred, A$auc_contam)) + c(-0.02, 0.015)
  plot(NA, xlim = lim, ylim = lim, asp = 1, xlab = "Original AUC", ylab = "")
  mtext("Transformed AUC", side = 2, line = 2.6, las = 0)
  abline(0, 1, lty = 2, col = "#4a5d78", lwd = 0.9)
  points(A$auc_pred, A$auc_contam, pch = 16, col = "#4a5d78", cex = 1.2)
  # 대각선 위쪽(왼쪽 위)은 비어 있으므로 짧은 범례를 둠
  legend("topleft", bty = "o", box.col = "grey70", bg = "white", inset = 0.03, cex = 0.9,
         legend = c(sprintf("Max |%sAUC| = %.4f", "\u0394", max_dauc),
                    sprintf("Rank preserved = %.0f%%", 100)))
}
save_fig("fig1_auc_before_after", draw_fig1, FIG_W_IN * 0.62, FIG_W_IN * 0.62)

# ---------------------------------------------------------------------------
# 그림 2: 점·선 그래프 (x: AUC 군 안의 사건발생률, 공통 y축, 95% MC 구간)
# ---------------------------------------------------------------------------
XPOS <- function(g, j) (g - 1) * 3.6 + j
X_ALL <- as.vector(sapply(1:3, function(g) XPOS(g, 1:3)))
YL2 <- range(c(rs$ci_lower, rs$ci_upper, 0)); YL2 <- YL2 + c(-0.04, 0.04) * diff(YL2)
write.csv(rs[, c("scenario", "auc_level", "prev", "metric", "mean_movement",
                 "response", "mcse_response", "ci_lower", "ci_upper")],
          file.path(FIG_DIR, "fig2_values.csv"), row.names = FALSE)

draw_fig2 <- function() {
  layout(matrix(c(1, 2, 3, 4, 5, 5), 3, byrow = TRUE), heights = c(1, 1, 0.22))
  for (k in seq_along(SC_KEYS)) {
    left <- k %in% c(1, 3)
    par(mar = c(3.4, if (left) 3.9 else 1.6, 1.8, 0.5), mgp = c(2.4, 0.6, 0), tcl = -0.3, cex = 1)
    plot(NA, xlim = c(0.5, XPOS(3, 3) + 0.5), ylim = YL2, xaxt = "n", yaxt = "n", xlab = "", ylab = "")
    grid_h(YL2)
    abline(v = c(mean(c(XPOS(1, 3), XPOS(2, 1))), mean(c(XPOS(2, 3), XPOS(3, 1)))), lty = 3, col = "grey70")
    axis(2, at = pretty(YL2), labels = if (left) format(pretty(YL2)) else FALSE, las = 1, cex.axis = 0.9)
    if (left) mtext(KAPPA_LAB, side = 2, line = 2.6, cex = 0.95)
    axis(1, at = X_ALL, labels = FALSE)                       # 눈금만, 라벨은 mtext로(겹침 자동 생략 방지)
    mtext(rep(PREV_LAB, 3), side = 1, at = X_ALL, line = 0.6, cex = 0.8)
    mtext(AUC_LAB, side = 1, at = sapply(1:3, function(g) XPOS(g, 2)), line = 2.0, cex = 0.95)
    for (mi in seq_along(METRICS)) for (g in 1:3) {
      x  <- XPOS(g, 1:3) + M_DODGE[mi]
      r  <- sapply(PREVS, function(p) pick(AUC_KEYS[g], p, SC_KEYS[k], METRICS[mi], "response"))
      lo <- sapply(PREVS, function(p) pick(AUC_KEYS[g], p, SC_KEYS[k], METRICS[mi], "ci_lower"))
      hi <- sapply(PREVS, function(p) pick(AUC_KEYS[g], p, SC_KEYS[k], METRICS[mi], "ci_upper"))
      err_bar(x, lo, hi, M_COL[mi])
      lines(x, r, col = M_COL[mi], lwd = 1.3)
      points(x, r, pch = M_PCH[mi], col = M_COL[mi], bg = "white", cex = 1.0)
    }
    title(main = SC_LAB[k], font.main = 1, line = 0.5, cex.main = 1.05)
  }
  par(mar = c(0, 0, 0, 0), cex = 1); plot.new()
  text(0.5, 0.80, "Event rate within target AUC level", cex = 1)
  legend(0.5, 0.32, MET_LAB, col = M_COL, pch = M_PCH, pt.bg = "white", lty = 1, lwd = 1.3,
         horiz = TRUE, bty = "n", xjust = 0.5, yjust = 0.5, x.intersp = 0.6, text.width = 0.12)
}
save_fig("fig2_response_coefficients", draw_fig2, FIG_W_IN, FIG_W_IN * 0.86)

# ---------------------------------------------------------------------------
# 그림 3: 점 그래프 (x: 지표, 기호: 자료 출처)
# ---------------------------------------------------------------------------
INCLUDE_REPEATED <- file.exists(REAL_REP_CSV)
if (!INCLUDE_REPEATED) message("반복분할 CSV가 없어 그림 3에서 2,000회 반복 평균을 생략합니다: ", REAL_REP_CSV)

rep_stat <- NULL
if (INCLUDE_REPEATED) {
  rp <- read.csv(REAL_REP_CSV, stringsAsFactors = FALSE)
  rep_stat <- do.call(rbind, lapply(SC_KEYS, function(sc) {
    t <- rp[rp$Scenario == sc, ]; D <- t$Shift
    do.call(rbind, lapply(METRICS, function(m) {
      dd <- t[[paste0("d_", m)]]
      th <- mean(dd) / mean(D)
      mc <- sd(dd - th * D) / (sqrt(length(dd)) * mean(D))
      data.frame(scenario = sc, metric = m, response = th, lo = th - 1.96 * mc, hi = th + 1.96 * mc)
    }))
  }))
}

SRC <- data.frame(
  key = c("s05", "single", "rep", "s20"),
  lab = c("Simulation: Mid, event rate 0.05", "Bank Marketing: single split",
          "Bank Marketing: mean of 2,000 splits", "Simulation: Mid, event rate 0.20"),
  col = c("grey45", "black", "black", "#3a7ca5"),
  pch = c(16, 18, 5, 15),
  cex = c(1.1, 1.5, 1.1, 1.1),
  off = c(-0.24, -0.08, 0.08, 0.24), stringsAsFactors = FALSE)
if (!INCLUDE_REPEATED) SRC <- SRC[SRC$key != "rep", ]

src_vals <- function(sc, key) {
  if (key %in% c("s05", "s20")) {
    p <- if (key == "s05") 0.05 else 0.20
    v <- t(sapply(METRICS, function(m) unlist(
      rs[rs$auc_level == "Medium" & abs(rs$prev - p) < 1e-9 & rs$scenario == sc & rs$metric == m,
         c("response", "ci_lower", "ci_upper")])))
    return(data.frame(r = v[, 1], lo = v[, 2], hi = v[, 3]))
  }
  if (key == "single") {
    return(data.frame(r = as.numeric(T6[T6$scenario == sc, METRICS]), lo = NA_real_, hi = NA_real_))
  }
  r <- rep_stat[rep_stat$scenario == sc, ]; r <- r[match(METRICS, r$metric), ]
  data.frame(r = r$response, lo = r$lo, hi = r$hi)
}

fig3_vals <- do.call(rbind, lapply(SC_KEYS, function(sc) do.call(rbind, lapply(seq_len(nrow(SRC)), function(s) {
  v <- src_vals(sc, SRC$key[s])
  data.frame(scenario = sc, source = SRC$lab[s], metric = METRICS,
             response = v$r, ci_lower = v$lo, ci_upper = v$hi)
}))))
write.csv(fig3_vals, file.path(FIG_DIR, "fig3_values.csv"), row.names = FALSE)

draw_fig3 <- function() {
  layout(matrix(c(1, 2, 3, 4, 5, 5), 3, byrow = TRUE), heights = c(1, 1, 0.24))
  for (k in seq_along(SC_KEYS)) {
    v_all <- fig3_vals[fig3_vals$scenario == SC_KEYS[k], ]
    yl <- range(c(v_all$response, v_all$ci_lower, v_all$ci_upper, 0), na.rm = TRUE)
    yl <- yl + c(-0.06, 0.06) * diff(yl)
    par(mar = c(2.6, 3.9, 1.8, 0.5), mgp = c(2.4, 0.6, 0), tcl = -0.3, cex = 1)
    plot(NA, xlim = c(0.5, 4.5), ylim = yl, xaxt = "n", yaxt = "n", xlab = "", ylab = "")
    grid_h(yl)
    axis(2, at = pretty(yl), las = 1, cex.axis = 0.9)
    mtext(KAPPA_LAB, side = 2, line = 2.6, cex = 0.95)
    axis(1, at = 1:4, labels = FALSE)
    mtext(MET_LAB, side = 1, at = 1:4, line = 0.6, cex = 0.85)
    for (s in seq_len(nrow(SRC))) {
      v <- src_vals(SC_KEYS[k], SRC$key[s]); x <- 1:4 + SRC$off[s]
      err_bar(x, v$lo, v$hi, SRC$col[s])
      points(x, v$r, pch = SRC$pch[s], col = SRC$col[s], cex = SRC$cex[s], lwd = 1.2)
    }
    title(main = SC_LAB[k], font.main = 1, line = 0.5, cex.main = 1.05)
  }
  par(mar = c(0, 0, 0, 0), cex = 1); plot.new()
  legend("center", SRC$lab, col = SRC$col, pch = SRC$pch, pt.cex = SRC$cex, pt.lwd = 1.2,
         ncol = 2, bty = "n", x.intersp = 0.8)
}
save_fig("fig3_real_vs_reference", draw_fig3, FIG_W_IN, FIG_W_IN * 0.78)

cat("Saved to", normalizePath(FIG_DIR), "\n")
