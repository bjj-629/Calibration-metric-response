# ============================================================================
# 보충자료 [그림 S1]·[그림 S2]: 대표 불일치 조건에서
#   구간별 오차(ECE) · 보정곡선(ICI) · 누적오차곡선(ECCE)
# 동일한 예측확률 변형이 각 지표의 증가·감소로 이어지는 과정을 그림으로 제시
#
# 실행: source("supplementary_decomposition.R", encoding = "UTF-8")
# 입력: 01_simulation.R 결과 폴더의 predictions/design_XXX.rds (base R만 사용)
#
# 출력 (OUT/supplementary_figures)
#   fig11A_iter.png / .tiff : [그림 S1] 대표 반복 1회 (위: 변형 전후 수준, 아래: 변화량)
#   fig11B_mean.png / .tiff : [그림 S2] 2,000회 평균 변화량
#   fig11_numbers.csv       : 캡션·본문용 수치
# ============================================================================

ROOT_DIR <- "."   # 01_simulation.R의 ROOT_DIR과 같은 폴더
OUT      <- file.path(ROOT_DIR, "simulation_n100-300-500_fixed")   # 01_simulation.R 결과 폴더
DESIGN   <- 135L          # Mid AUC, 사건발생률 0.05, n=300
ITER     <- 608L          # 평균과 같은 부호 패턴(ECE −, ICI·ECCE-MAD·ECCE-R +)이면서 크기가 평균에 가장 가까운 반복
TYPE     <- "under"       # "over" | "under" | "extreme" | "center"
FRACTION <- 1             # 강도 (본 분석 = 1)
LAMBDA   <- 0.5           # 중심화 거리 유지 비율 (TYPE = "center"일 때)
K_BINS   <- 10L
SPAN     <- 0.75
FIG_DIR  <- file.path(OUT, "supplementary_figures")
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)

# 그림 크기: 학술지 본문 폭 약 16 cm, 글자 9 pt
FIG_W_IN <- 16 / 2.54
PT       <- 9

# ---------------------------------------------------------------------------
# 1. 함수 (재실행 스크립트와 같은 정의)
# ---------------------------------------------------------------------------
transform_prob <- function(p, cut, type, fr = 1, lam = 0.5) {
  switch(type,
    over    = p + fr * (1 - max(p)),
    under   = p - fr * min(p),
    extreme = { d <- fr * min(min(p), 1 - max(p)); ifelse(p < cut, p - d, p + d) },
    center  = cut + lam * (p - cut),
    stop("unknown type"))
}

bin_index <- function(p, K) {
  n <- length(p); b <- integer(n)
  b[order(p)] <- pmin(K, ceiling(seq_len(n) * K / n))
  b
}

# 구간별: 가중치, 평균 예측확률, 관측 사건발생률, 부호 있는 오차(관측 − 예측)
bin_table <- function(p, y, b, K) {
  w  <- tabulate(b, nbins = K) / length(p)
  mp <- as.numeric(tapply(p, factor(b, levels = 1:K), mean))
  ob <- as.numeric(tapply(y, factor(b, levels = 1:K), mean))
  data.frame(bin = 1:K, w = w, mean_pred = mp, obs = ob, err = ob - mp)
}

# ICI: 보정곡선 추정값 g(p) (degree 1, gaussian, interpolate, [0,1] 절단)
cal_fit <- function(p, y, span) {
  fit <- suppressWarnings(stats::loess(y ~ p, span = span, degree = 1, family = "gaussian",
                                       control = stats::loess.control(surface = "interpolate")))
  pmin(pmax(as.numeric(stats::predict(fit, newdata = data.frame(p = p))), 0), 1)
}

# ECCE: 정렬 순서의 누적오차 C_0 = 0, C_k = sum_{i<=k}(y_i − p_i)/n
cum_curve <- function(p, y) {
  o <- order(p)
  c(0, cumsum(y[o] - p[o]) / length(p))
}

one_iteration <- function(p, y, cut) {
  q  <- transform_prob(p, cut, TYPE, FRACTION, LAMBDA)
  stopifnot(identical(rank(p), rank(q)))
  b  <- bin_index(p, K_BINS)                 # 순위 보존 → 변형 후 구간 구성 동일
  B0 <- bin_table(p, y, b, K_BINS); B1 <- bin_table(q, y, b, K_BINS)
  g0 <- cal_fit(p, y, SPAN);        g1 <- cal_fit(q, y, SPAN)
  C0 <- cum_curve(p, y);            C1 <- cum_curve(q, y)
  o  <- order(p)
  list(p = p, q = q, y = y, o = o, B0 = B0, B1 = B1,
       a0 = abs(g0 - p)[o], a1 = abs(g1 - q)[o],    # 관측치별 |g − p| (정렬 순서)
       g0 = g0[o], g1 = g1[o], C0 = C0, C1 = C1,
       ECE  = c(sum(B0$w * abs(B0$err)), sum(B1$w * abs(B1$err))),
       ICI  = c(mean(abs(g0 - p)), mean(abs(g1 - q))),
       MAD  = c(max(abs(C0)), max(abs(C1))),
       R    = c(max(C0) - min(C0), max(C1) - min(C1)),
       move = mean(abs(q - p)))
}

# ---------------------------------------------------------------------------
# 2. 자료
# ---------------------------------------------------------------------------
pr <- readRDS(file.path(OUT, "predictions", sprintf("design_%03d.rds", DESIGN)))
cut <- unique(pr$prev); stopifnot(length(cut) == 1L)
its <- sort(unique(pr$iter))
spl <- split(pr[, c("predicted", "y")], pr$iter)
get_it <- function(it) { z <- spl[[as.character(it)]]; list(p = z$predicted, y = z$y) }

z  <- get_it(ITER)
R1 <- one_iteration(z$p, z$y, cut)
n  <- length(R1$p)
sgn <- function(x) formatC(x, format = "e", digits = 1, flag = "+")
TOL <- 1e-12                                   # 부동소수점 잡음을 0으로 처리
sign_tol <- function(x) ifelse(abs(x) < TOL, 0, sign(x))
SC <- 1e4                                      # 변화량 축: x 10^-4 단위
sym_lim <- function(v) c(-1, 1) * max(abs(v), na.rm = TRUE) * 1.12   # 막대가 잘리지 않도록 대칭 범위
ylab_sc <- expression("Contribution to change ("*10^-4*")")
head2 <- function(main, sub) {                 # 제목 2줄: 패널명 / 수치
  title(main = main, adj = 0, font.main = 1, line = 1.3)
  mtext(sub, side = 3, adj = 0, line = 0.25, cex = 0.9)
}

# ---------------------------------------------------------------------------
# 3. 그림 A: 대표 반복
#    위: 변형 전(실선/회색) · 후(점선/검정)의 수준
#    아래: 변화량 (합 또는 평균이 그 지표의 변화량과 정확히 일치)
# ---------------------------------------------------------------------------
draw_A <- function() {
  par(mfrow = c(2, 3), mar = c(3.0, 3.6, 2.9, 0.6), mgp = c(2.0, 0.6, 0), tcl = -0.3,
      cex = 1, cex.main = 1, cex.lab = 1, cex.axis = 0.9)
  B0 <- R1$B0; B1 <- R1$B1; xr <- (1:n) / n

  # (a) 구간별 부호 있는 오차
  m <- rbind(B0$err, B1$err)
  barplot(m, beside = TRUE, names.arg = 1:K_BINS, col = c("grey70", "grey20"), border = NA,
          xlab = "Bin", ylab = "Observed - mean predicted")
  abline(h = 0, lwd = 0.8)
  head2("(a) ECE: bin error", sprintf("ECE %.4f -> %.4f", R1$ECE[1], R1$ECE[2]))
  legend("bottomleft", c("Before", "After"), fill = c("grey70", "grey20"), border = NA, bty = "n")

  # (b) 보정곡선 잔차 g(p) − p
  yl <- range(c(R1$g0 - sort(R1$p), R1$g1 - sort(R1$q)))
  plot(xr, R1$g0 - sort(R1$p), type = "l", col = "grey55", lwd = 1.6, ylim = yl,
       xlab = "Rank / n", ylab = "Calibration curve - predicted")
  lines(xr, R1$g1 - sort(R1$q), lty = 2, lwd = 1.2)
  abline(h = 0, lwd = 0.8)
  head2("(b) ICI: calibration", sprintf("ICI %.4f -> %.4f", R1$ICI[1], R1$ICI[2]))

  # (c) 누적오차곡선
  xk <- (0:n) / n
  k0 <- which.max(abs(R1$C0)); k1 <- which.max(abs(R1$C1))
  plot(xk, R1$C0, type = "l", col = "grey55", lwd = 1.6, ylim = range(c(R1$C0, R1$C1)),
       xlab = "k / n", ylab = expression(C[k]))
  lines(xk, R1$C1, lty = 2, lwd = 1.2)
  abline(h = 0, lwd = 0.8)
  points(xk[k0], R1$C0[k0], pch = 1, col = "grey40"); points(xk[k1], R1$C1[k1], pch = 19)
  head2("(c) ECCE: cumulative", sprintf("MAD %.4f -> %.4f", R1$MAD[1], R1$MAD[2]))

  # (d) 구간별 기여: w_b(|e_b'| − |e_b|), 합 = ΔECE
  dE <- B1$w * (abs(B1$err) - abs(B0$err))
  barplot(dE * SC, names.arg = 1:K_BINS, col = ifelse(dE < 0, "grey20", "grey70"), border = NA,
          ylim = sym_lim(dE * SC), xlab = "Bin", ylab = ylab_sc)
  abline(h = 0, lwd = 0.8)
  head2("(d) ECE change", paste0("Sum = ", sgn(sum(dE))))

  # (e) 관측치별 |g − p| 변화 / n, 합 = ΔICI (구간 단위로 묶어 표시)
  dI <- (R1$a1 - R1$a0) / n
  gI <- tapply(dI, ceiling((1:n) * K_BINS / n), sum)
  barplot(as.numeric(gI) * SC, names.arg = 1:K_BINS, col = ifelse(gI < 0, "grey20", "grey70"), border = NA,
          ylim = sym_lim(gI * SC), xlab = "Rank group", ylab = ylab_sc)
  abline(h = 0, lwd = 0.8)
  head2("(e) ICI change", paste0("Sum = ", sgn(sum(dI))))

  # (f) 누적오차 변화 C_k' − C_k, 변형 후 최댓값·최솟값 위치 표시
  dC  <- R1$C1 - R1$C0
  kmax <- which.max(R1$C1); kmin <- which.min(R1$C1)
  plot(xk, dC * SC, type = "l", lwd = 1.2, ylim = range(c(0, dC)) * SC * 1.12,
       xlab = "k / n", ylab = expression(C[k]*"' - "*C[k]*" ("*10^-4*")"))
  abline(v = xk[c(kmax, kmin)], lty = c(2, 3), col = "grey40")
  legend("topleft", c("Position of max", "Position of min"), lty = c(2, 3), col = "grey40", bty = "n")
  head2("(f) ECCE change", paste0("MAD ", sgn(diff(R1$MAD)), ", R ", sgn(diff(R1$R))))
}

# ---------------------------------------------------------------------------
# 4. 그림 B: 2,000회 평균 변화량 (같은 분해를 반복마다 계산 후 평균)
# ---------------------------------------------------------------------------
cat("Computing", length(its), "iterations for the mean panel...\n")
acc_E <- acc_I <- numeric(K_BINS); acc_C0 <- acc_C1 <- numeric(n + 1)
negE <- numeric(K_BINS); dM <- matrix(NA_real_, length(its), 4,
                                      dimnames = list(NULL, c("ECE", "ICI", "ECCE_MAD", "ECCE_R")))
pattern_same <- logical(length(its)); mv <- numeric(length(its))
for (i in seq_along(its)) {
  zi <- get_it(its[i]); Ri <- one_iteration(zi$p, zi$y, cut)
  dE <- Ri$B1$w * (abs(Ri$B1$err) - abs(Ri$B0$err))
  dI <- tapply((Ri$a1 - Ri$a0) / n, ceiling((1:n) * K_BINS / n), sum)
  acc_E <- acc_E + dE; acc_I <- acc_I + as.numeric(dI); negE <- negE + (dE < 0)
  acc_C0 <- acc_C0 + Ri$C0; acc_C1 <- acc_C1 + Ri$C1
  dM[i, ] <- c(diff(Ri$ECE), diff(Ri$ICI), diff(Ri$MAD), diff(Ri$R)); mv[i] <- Ri$move
}
nb <- length(its)
mE <- acc_E / nb; mI <- acc_I / nb; mC0 <- acc_C0 / nb; mC1 <- acc_C1 / nb
ref_sign <- sign(colMeans(dM))
pattern_same <- apply(sign_tol(dM), 1, function(s) all(s == ref_sign))
zero_share <- colMeans(abs(dM) < TOL)

draw_B <- function() {
  par(mfrow = c(1, 3), mar = c(3.0, 3.6, 2.9, 0.6), mgp = c(2.0, 0.6, 0), tcl = -0.3,
      cex = 1, cex.main = 1, cex.lab = 1, cex.axis = 0.9)
  barplot(mE * SC, names.arg = 1:K_BINS, col = ifelse(mE < 0, "grey20", "grey70"), border = NA,
          ylim = sym_lim(mE * SC), xlab = "Bin", ylab = ylab_sc)
  abline(h = 0, lwd = 0.8)
  head2("(a) ECE change (mean)", paste0("Sum = ", sgn(sum(mE))))

  barplot(mI * SC, names.arg = 1:K_BINS, col = ifelse(mI < 0, "grey20", "grey70"), border = NA,
          ylim = sym_lim(mI * SC), xlab = "Rank group", ylab = ylab_sc)
  abline(h = 0, lwd = 0.8)
  head2("(b) ICI change (mean)", paste0("Sum = ", sgn(sum(mI))))

  xk <- (0:n) / n
  plot(xk, mC0, type = "l", col = "grey55", lwd = 1.6, ylim = range(c(mC0, mC1, 0)),
       xlab = "k / n", ylab = expression("Mean " * C[k]))
  lines(xk, mC1, lty = 2, lwd = 1.2)
  abline(h = 0, lwd = 0.8)
  legend("topleft", c("Before", "After"), lty = c(1, 2), col = c("grey55", "black"), lwd = c(1.6, 1.2), bty = "n")
  head2("(c) ECCE (mean)", paste0("MAD ", sgn(mean(dM[, "ECCE_MAD"])), ", R ", sgn(mean(dM[, "ECCE_R"]))))
}

# ---------------------------------------------------------------------------
# 5. 저장
# ---------------------------------------------------------------------------
save_fig <- function(stem, fun, h_in) {
  png(file.path(FIG_DIR, paste0(stem, ".png")), width = FIG_W_IN, height = h_in, units = "in",
      res = 300, pointsize = PT); fun(); invisible(dev.off())
  tiff(file.path(FIG_DIR, paste0(stem, ".tiff")), width = FIG_W_IN, height = h_in, units = "in",
       res = 300, pointsize = PT, compression = "lzw"); fun(); invisible(dev.off())
}
save_fig("fig11A_iter", draw_A, 5.9)
save_fig("fig11B_mean", draw_B, 3.0)

nums <- data.frame(
  item = c("design_id", "iteration", "transformation", "mean_movement_iter",
           paste0("iter_before_", colnames(dM)), paste0("iter_after_", colnames(dM)),
           paste0("iter_delta_", colnames(dM)),
           paste0("mean_delta_", colnames(dM)), "mean_movement_all",
           "share_iterations_same_sign_pattern_as_mean", paste0("share_zero_change_", colnames(dM)),
           paste0("share_bins_negative_ECE_contribution_bin", 1:K_BINS)),
  value = c(DESIGN, ITER, TYPE, R1$move,
            c(R1$ECE[1], R1$ICI[1], R1$MAD[1], R1$R[1]),
            c(R1$ECE[2], R1$ICI[2], R1$MAD[2], R1$R[2]),
            c(diff(R1$ECE), diff(R1$ICI), diff(R1$MAD), diff(R1$R)),
            colMeans(dM), mean(mv), mean(pattern_same), zero_share, negE / nb))
write.csv(nums, file.path(FIG_DIR, "fig11_numbers.csv"), row.names = FALSE)

cat(sprintf("Saved to %s\nIteration %d deltas: ECE %s, ICI %s, MAD %s, R %s\n",
            FIG_DIR, ITER, sgn(diff(R1$ECE)), sgn(diff(R1$ICI)), sgn(diff(R1$MAD)), sgn(diff(R1$R))))
cat(sprintf("Share of iterations with the mean sign pattern: %.1f%%\n", 100 * mean(pattern_same)))
