# ============================================================================
# 이진 예측모형에서 예측확률 변화에 따른 보정지표의 반응 비교: 모의실험
#
#  - 9개 설계조건(목표 AUC 0.90·0.75·0.60 × 사건발생률 0.50·0.20·0.05), 설계별 2,000회 반복
#  - 주 분석: 전역상향·전역하향·극단화(이동량 100%), 중심화(λ = 0.50), ECE 10구간, ICI span 0.75
#  - 민감도 분석(보충자료): 이동량 75·50·25%, 중심화 λ = 0.75·0.25,
#    ECE 5·15구간, ICI span 0.50·1.00, 검증표본 크기 100·500 (N_TEST_VALUES)
#  - 결과 폴더: ROOT_DIR/simulation_n100-300-500_fixed
#  - 같은 반복에서 계산한 두 지표 반응계수 차이의 MCSE
#
# 실행:  source("01_simulation.R", encoding = "UTF-8")
#   먼저 MAX_ITER <- 10L 로 시험 실행 → analysis_check.txt 확인 → MAX_ITER <- B 로 본 실행
#
#  - 시드: train = SEED_BASE + design_id*10000 + 2*iter - 1, test = ... + 2*iter
#    (설계·반복·자료 간 모든 시드가 서로 다름, 실행 전 검사)
#  - 난수생성기: Mersenne-Twister / Inversion / Rejection 을 명시
#  - AUC는 순위합(Mann–Whitney) 공식으로 계산
# ============================================================================

rm(list = ls())

# ---------------------------------------------------------------------------
# 0. 사용자 설정
# ---------------------------------------------------------------------------
ROOT_DIR <- "."   # 결과를 저장할 폴더


B          <- 2000L
MAX_ITER   <- B       # 시험 실행: 10L / 본 실행: B
WORKERS    <- 28L
CHUNK_SIZE <- 25L     # 작업 1개 = 한 설계의 연속 25회 반복
RESUME     <- TRUE    # 중단 후 재실행 시 완료된 묶음은 건너뜀

# 주 분석: n_test = 300. 검증표본 크기 민감도 분석: c(100L, 300L, 500L)
N_TEST_VALUES <- c(100L, 300L, 500L)   # 주 분석 300 + 검증표본 크기 민감도 분석 100·500
# 검증자료 사건 수: "fixed" = floor(n*prev + 0.5) (원고 식 22), "binomial" = rbinom
TEST_EVENTS <- "fixed"

N_TRAIN   <- 6513L    # pmsampsize(p=100, AUC=0.90, prev=0.05, shrinkage=0.90) 결과
CORR      <- 0.30
SEED_BASE <- 500000000L

MOVEMENT_FRACTIONS <- c(1.00, 0.75, 0.50, 0.25)   # 이동량 비율: 전역상향·전역하향·극단화 (1.00 = 주 분석)
CENTER_LAMBDAS     <- c(0.50, 0.75, 0.25)         # 중심화 거리 유지 비율 (0.50 = 주 분석)
ECE_BINS_EXTRA     <- c(5L, 15L)                  # ECE 구간 수 (주 분석 10)
ICI_SPANS_EXTRA    <- c(0.50, 1.00)               # ICI span (주 분석 0.75)

tag <- paste0("n", paste(N_TEST_VALUES, collapse = "-"), "_", TEST_EVENTS,
              if (MAX_ITER < B) paste0("_dryrun", MAX_ITER) else "")
OUT_DIR   <- file.path(ROOT_DIR, paste0("simulation_", tag))
CHUNK_DIR <- file.path(OUT_DIR, "chunks")
PRED_DIR  <- file.path(OUT_DIR, "predictions")
for (d in c(OUT_DIR, CHUNK_DIR, PRED_DIR)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

stopifnot(TEST_EVENTS %in% c("fixed", "binomial"), MAX_ITER >= 1L, MAX_ITER <= B)

# ---------------------------------------------------------------------------
# 1. 설계 격자와 design_id
#    (tidyr::expand_grid(p, n_test, auc, variance_diff, prev) 순서)
# ---------------------------------------------------------------------------
AUC_TAB <- data.frame(auc_level = c("High", "Medium", "Low"),
                      target_auc = c(0.90, 0.75, 0.60), stringsAsFactors = FALSE)
grid <- expand.grid(prev = c(0.50, 0.20, 0.05), variance_diff = c(0, 0.30),
                    auc_idx = 1:3, n_test = c(100L, 300L, 500L), p = c(8L, 50L, 100L))
grid$design_id  <- seq_len(nrow(grid))
grid$auc_level  <- AUC_TAB$auc_level[grid$auc_idx]
grid$target_auc <- AUC_TAB$target_auc[grid$auc_idx]
stopifnot(nrow(grid) == 162L)

chk <- function(id, p, n, auc, prev) {
  g <- grid[grid$design_id == id, ]
  stopifnot(g$p == p, g$n_test == n, g$auc_level == auc, g$prev == prev, g$variance_diff == 0)
}
chk(127, 100, 300, "High", 0.50); chk(135, 100, 300, "Medium", 0.05)
chk(141, 100, 300, "Low", 0.05);  chk(109, 100, 100, "High", 0.50)
chk(159, 100, 500, "Low", 0.05)

DES <- grid[grid$p == 100L & grid$variance_diff == 0 & grid$n_test %in% N_TEST_VALUES, ]
DES <- DES[order(DES$design_id), ]
rownames(DES) <- NULL

# ---------------------------------------------------------------------------
# 2. 시드: 중복 없는 구조 + 전체 검사
# ---------------------------------------------------------------------------
seed_pair <- function(design_id, iter) {
  s <- SEED_BASE + as.integer(design_id) * 10000L + 2L * as.integer(iter)
  c(train = s - 1L, test = s)
}
all_seeds <- unlist(lapply(grid$design_id, function(d)
  as.vector(vapply(seq_len(B), function(i) seed_pair(d, i), integer(2)))))
stopifnot(!anyDuplicated(all_seeds), max(all_seeds) < .Machine$integer.max)
cat(sprintf("Seed check: %d seeds over 162 designs x %d iterations, all unique.\n",
            length(all_seeds), B))

# ---------------------------------------------------------------------------
# 3. 자료 생성
# ---------------------------------------------------------------------------
make_param <- function(p, target_auc, prev, corr = CORR, variance_diff = 0) {
  corr0 <- matrix(0, p, p)
  m <- round(p * 0.7)
  corr0[1:m, 1:m] <- corr
  diag(corr0) <- 0
  corr1 <- (1 - variance_diff) * corr0
  diag(corr1) <- 0
  sigma0 <- diag(p) + corr0
  sigma1 <- diag(p) - diag(rep(variance_diff, p)) + corr1
  dmu <- qnorm(target_auc) / sqrt(sum(solve(sigma0 + sigma1)))
  list(p = p, prev = prev, dmu = dmu,
       mu0 = rep(0, p), mu1 = rep(dmu, p),
       R0 = chol(sigma0), R1 = chol(sigma1),
       inv0 = solve(sigma0), inv1 = solve(sigma1),
       ld0 = as.numeric(determinant(sigma0, logarithm = TRUE)$modulus),
       ld1 = as.numeric(determinant(sigma1, logarithm = TRUE)$modulus))
}

gen_data <- function(n, par, seed, fixed_events = TRUE, kind = "Mersenne-Twister") {
  set.seed(seed, kind = kind, normal.kind = "Inversion", sample.kind = "Rejection")
  p <- par$p
  if (fixed_events) {
    n1 <- floor(n * par$prev + 0.5)
    n1 <- max(1, min(n - 1, n1))
  } else {
    n1 <- rbinom(1, n, par$prev)
  }
  n0 <- n - n1
  draw <- function(nn, mu, R) {
    if (nn == 0) return(matrix(numeric(0), nrow = 0, ncol = p))
    Z <- matrix(rnorm(nn * p), nrow = nn, ncol = p)
    sweep(Z %*% R, 2, mu, "+")
  }
  X <- rbind(draw(n1, par$mu1, par$R1), draw(n0, par$mu0, par$R0))
  y <- c(rep(1, n1), rep(0, n0))
  ord <- sample(seq_len(n))
  y <- y[ord]
  X <- X[ord, , drop = FALSE]
  colnames(X) <- paste0("x", seq_len(p))
  logdens <- function(mu, inv, ld) {
    Xm <- sweep(X, 2, mu, "-")
    -0.5 * (p * log(2 * pi) + ld + rowSums((Xm %*% inv) * Xm))
  }
  true <- plogis(qlogis(par$prev) + logdens(par$mu1, par$inv1, par$ld1) -
                   logdens(par$mu0, par$inv0, par$ld0))
  list(X = X, y = y, true = true, n1 = n1)
}

# ---------------------------------------------------------------------------
# 4. 보정지표
# ---------------------------------------------------------------------------
ece_calc <- function(p, y, K) {
  n <- length(p)
  o <- order(p)
  bin <- integer(n)
  bin[o] <- pmin(K, ceiling(seq_len(n) * K / n))
  cnt <- tabulate(bin, nbins = K)
  used <- cnt > 0L
  s_p <- as.numeric(rowsum(p, bin, reorder = TRUE))
  s_y <- as.numeric(rowsum(y, bin, reorder = TRUE))
  sum((cnt[used] / n) * abs(s_y / cnt[used] - s_p / cnt[used]))
}

ici_calc <- function(p, y, span) {
  if (length(unique(p)) < 2L) return(NA_real_)
  tryCatch({
    fit <- suppressWarnings(stats::loess(y ~ p, span = span, degree = 1,
                                         family = "gaussian",
                                         control = stats::loess.control(surface = "interpolate")))
    cal <- suppressWarnings(stats::predict(fit, newdata = data.frame(p = p)))
    cal <- pmin(pmax(cal, 0), 1)
    mean(abs(cal - p), na.rm = TRUE)
  }, error = function(e) NA_real_)
}

ecce_calc <- function(p, y) {
  o <- order(p)
  ck <- c(0, cumsum(y[o] - p[o]) / length(p))
  c(max(abs(ck)), max(ck) - min(ck))
}

auc_mw <- function(p, y) {
  n1 <- sum(y == 1); n0 <- sum(y == 0)
  if (n1 == 0 || n0 == 0) return(NA_real_)
  r <- rank(p)
  (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

# ---------------------------------------------------------------------------
# 5. 변형 시나리오
# ---------------------------------------------------------------------------
main_name <- c(over = "Overestimation", under = "Underestimation", extreme = "Extreme_cutExpected")
SCEN <- rbind(
  data.frame(scenario = "Original", type = "none", movement_fraction = NA_real_,
             center_lambda = NA_real_, stringsAsFactors = FALSE),
  do.call(rbind, lapply(c("over", "under", "extreme"), function(tp) data.frame(
    scenario = ifelse(MOVEMENT_FRACTIONS == 1, main_name[[tp]],
                      paste(tp, if (tp == "extreme") "expected" else "none",
                            sprintf("f%.2f", MOVEMENT_FRACTIONS), sep = "_")),
    type = tp, movement_fraction = MOVEMENT_FRACTIONS, center_lambda = NA_real_,
    stringsAsFactors = FALSE))),
  data.frame(scenario = ifelse(CENTER_LAMBDAS == 0.5, "Central_cutExpected",
                               paste0("Central_cutExpected_lambda", sprintf("%.2f", CENTER_LAMBDAS))),
             type = "center", movement_fraction = NA_real_, center_lambda = CENTER_LAMBDAS,
             stringsAsFactors = FALSE))
SCEN$is_main <- (SCEN$type %in% c("over", "under", "extreme") & SCEN$movement_fraction %in% 1) |
  (SCEN$type == "center" & SCEN$center_lambda %in% 0.5)
SCEN$is_default <- SCEN$type == "none" | SCEN$is_main
stopifnot(nrow(SCEN) == 16L, sum(SCEN$is_main) == 4L, !anyDuplicated(SCEN$scenario))
write.csv(SCEN, file.path(OUT_DIR, "scenario_dictionary.csv"), row.names = FALSE)

transform_prob <- function(p, cut, type, fr, lam) {
  q <- switch(type,
    none    = p,
    over    = p + fr * (1 - max(p)),
    under   = p - fr * min(p),
    extreme = { d <- fr * min(min(p), 1 - max(p)); ifelse(p < cut, p - d, p + d) },
    center  = cut + lam * (p - cut),
    stop("unknown type: ", type))
  if (any(!is.finite(q)) || any(q < -1e-12 | q > 1 + 1e-12)) stop("probability out of [0,1]: ", type)
  q
}

SET_COLS <- c(paste0("ECE_K", ECE_BINS_EXTRA), paste0("ICI_span", sprintf("%.2f", ICI_SPANS_EXTRA)))

# ---------------------------------------------------------------------------
# 6. 반복 1회
# ---------------------------------------------------------------------------
run_iteration <- function(dz, par, iter) {
  sds <- seed_pair(dz$design_id, iter)
  tr <- gen_data(N_TRAIN, par, sds[["train"]], fixed_events = TRUE)
  te <- gen_data(dz$n_test, par, sds[["test"]], fixed_events = identical(TEST_EVENTS, "fixed"))

  fit <- glm(y ~ ., data = data.frame(y = tr$y, tr$X), family = binomial())
  p0 <- as.numeric(predict(fit, newdata = data.frame(te$X), type = "response"))
  if (any(!is.finite(p0)) || any(p0 < 0 | p0 > 1)) stop("invalid predicted probability")
  y <- te$y
  auc0 <- auc_mw(p0, y)
  r0 <- rank(p0)

  k <- nrow(SCEN)
  mv <- ece <- ici <- mad <- rng <- aucq <- qmin <- qmax <- numeric(k)
  ext <- matrix(NA_real_, k, length(SET_COLS), dimnames = list(NULL, SET_COLS))
  for (j in seq_len(k)) {
    q <- transform_prob(p0, dz$prev, SCEN$type[j], SCEN$movement_fraction[j], SCEN$center_lambda[j])
    if (!identical(rank(q), r0)) stop("rank not preserved: ", SCEN$scenario[j])
    aucq[j] <- auc_mw(q, y)
    if (is.finite(auc0) && abs(aucq[j] - auc0) > 1e-12) stop("AUC changed: ", SCEN$scenario[j])
    mv[j]  <- mean(abs(q - p0))
    ece[j] <- ece_calc(q, y, 10L)
    ici[j] <- ici_calc(q, y, 0.75)
    e2 <- ecce_calc(q, y); mad[j] <- e2[1]; rng[j] <- e2[2]
    qmin[j] <- min(q); qmax[j] <- max(q)
    if (SCEN$is_default[j]) {
      ext[j, ] <- c(vapply(ECE_BINS_EXTRA, function(K) ece_calc(q, y, K), 0),
                    vapply(ICI_SPANS_EXTRA, function(s) ici_calc(q, y, s), 0))
    }
  }
  met <- data.frame(design_id = dz$design_id, iter = iter,
                    seed_train = sds[["train"]], seed_test = sds[["test"]],
                    n_event_test = sum(y == 1), glm_converged = isTRUE(fit$converged),
                    glm_iter = fit$iter, auc_pred = auc0, auc_true = auc_mw(te$true, y),
                    scenario = SCEN$scenario, type = SCEN$type,
                    movement_fraction = SCEN$movement_fraction, center_lambda = SCEN$center_lambda,
                    is_main = SCEN$is_main, mean_movement = mv,
                    ECE = ece, ICI = ici, ECCE_MAD = mad, ECCE_R = rng, ext,
                    auc_contam = aucq, min_prob = qmin, max_prob = qmax,
                    stringsAsFactors = FALSE)
  pred <- data.frame(design_id = dz$design_id, iter = iter, prev = dz$prev,
                     y = y, true = te$true, predicted = p0)
  list(metrics = met, pred = pred)
}

run_chunk <- function(task) {
  out_fp <- file.path(CHUNK_DIR, sprintf("d%03d_i%04d_%04d.rds", task$design_id, task$from, task$to))
  if (RESUME && file.exists(out_fp)) return(out_fp)
  dz  <- DES[DES$design_id == task$design_id, ]
  par <- make_param(dz$p, dz$target_auc, dz$prev, CORR, dz$variance_diff)
  its <- task$from:task$to
  mets <- preds <- vector("list", length(its))
  errs <- character(0)
  for (i in seq_along(its)) {
    r <- tryCatch(run_iteration(dz, par, its[i]), error = function(e) e)
    if (inherits(r, "error")) {
      errs <- c(errs, sprintf("design %d iter %d: %s", task$design_id, its[i], conditionMessage(r)))
    } else {
      mets[[i]] <- r$metrics; preds[[i]] <- r$pred
    }
  }
  saveRDS(list(metrics = do.call(rbind, mets), pred = do.call(rbind, preds), errors = errs), out_fp)
  out_fp
}


# ---------------------------------------------------------------------------
# 8. 병렬 실행 (base R parallel, PSOCK: Windows 사용 가능)
# ---------------------------------------------------------------------------
tasks <- list()
for (d in DES$design_id) for (s in seq(1L, MAX_ITER, by = CHUNK_SIZE))
  tasks[[length(tasks) + 1L]] <- list(design_id = d, from = s, to = min(s + CHUNK_SIZE - 1L, MAX_ITER))
cat(sprintf("Designs: %s\nTasks: %d (iterations per design: %d, workers: %d)\n",
            paste(DES$design_id, collapse = ","), length(tasks), MAX_ITER, WORKERS))

t0 <- Sys.time()
export_names <- c("DES", "SCEN", "SET_COLS", "N_TRAIN", "CORR", "SEED_BASE", "TEST_EVENTS",
                  "ECE_BINS_EXTRA", "ICI_SPANS_EXTRA", "CHUNK_DIR", "RESUME",
                  "seed_pair", "make_param", "gen_data", "ece_calc", "ici_calc", "ecce_calc",
                  "auc_mw", "transform_prob", "run_iteration", "run_chunk")
if (WORKERS > 1L) {
  cl <- parallel::makeCluster(WORKERS)
  chunk_files <- tryCatch({
    parallel::clusterExport(cl, export_names, envir = globalenv())
    unlist(parallel::parLapplyLB(cl, tasks, run_chunk))
  }, finally = parallel::stopCluster(cl))
} else {
  chunk_files <- unlist(lapply(tasks, run_chunk))
}
elapsed_min <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
cat(sprintf("Simulation finished: %.1f minutes\n", elapsed_min))

# ---------------------------------------------------------------------------
# 9. 결과 결합·저장
# ---------------------------------------------------------------------------
# 설계별로 읽어 예측확률은 설계당 1파일로 저장 
task_design <- vapply(tasks, `[[`, 0, "design_id")
M_list <- list(); ERRORS <- character(0)
for (d in DES$design_id) {
  ch <- lapply(chunk_files[task_design == d], readRDS)
  M_list[[as.character(d)]] <- do.call(rbind, lapply(ch, `[[`, "metrics"))
  pr <- do.call(rbind, lapply(ch, `[[`, "pred"))
  if (!is.null(pr)) saveRDS(pr, file.path(PRED_DIR, sprintf("design_%03d.rds", d)))
  ERRORS <- c(ERRORS, unlist(lapply(ch, `[[`, "errors")))
  rm(ch, pr)
}
M <- do.call(rbind, M_list); rm(M_list)
M <- M[order(M$design_id, M$iter, match(M$scenario, SCEN$scenario)), ]
rownames(M) <- NULL
saveRDS(M, file.path(OUT_DIR, "metric_iteration_all.rds"))
if (length(ERRORS)) writeLines(ERRORS, file.path(OUT_DIR, "errors.txt"))

DES_INFO <- DES[, c("design_id", "n_test", "auc_level", "target_auc", "prev")]

# ---------------------------------------------------------------------------
# 10. 요약
# ---------------------------------------------------------------------------
ratio_stats <- function(dd, D) {
  ok <- is.finite(dd) & is.finite(D); dd <- dd[ok]; D <- D[ok]; n <- length(dd)
  na <- c(B = n, mean_delta = NA, mean_abs_delta = NA, mean_movement = NA, response = NA,
          mcse_response = NA, ci_lower = NA, ci_upper = NA,
          positive_fraction = NA, negative_fraction = NA, zero_fraction = NA)
  if (n == 0L || mean(D) <= 0) return(na)
  th <- mean(dd) / mean(D)
  mc <- if (n > 1L) sd(dd - th * D) / (sqrt(n) * mean(D)) else NA_real_
  c(B = n, mean_delta = mean(dd), mean_abs_delta = mean(abs(dd)), mean_movement = mean(D),
    response = th, mcse_response = mc, ci_lower = th - 1.96 * mc, ci_upper = th + 1.96 * mc,
    positive_fraction = mean(dd > 0), negative_fraction = mean(dd < 0), zero_fraction = mean(dd == 0))
}

METRICS  <- c("ECE", "ICI", "ECCE_MAD", "ECCE_R")
ALL_COLS <- c(METRICS, SET_COLS)
M0 <- M[M$type == "none", c("design_id", "iter", ALL_COLS)]
names(M0)[-(1:2)] <- paste0(ALL_COLS, "_orig")
MM <- merge(M[M$type != "none", ], M0, by = c("design_id", "iter"), sort = FALSE)
grp <- split(MM, interaction(MM$design_id, MM$scenario, drop = TRUE))

key_of <- function(z) z[1, c("design_id", "scenario", "type", "movement_fraction",
                             "center_lambda", "is_main")]

# 10-1. 검증 AUC ([표 2])
auc_tab <- do.call(rbind, lapply(split(M[M$type == "none", ], M$design_id[M$type == "none"]), function(z)
  data.frame(design_id = z$design_id[1], B = nrow(z),
             auc_pred_mean = mean(z$auc_pred), auc_pred_mcse = sd(z$auc_pred) / sqrt(nrow(z)),
             auc_true_mean = mean(z$auc_true, na.rm = TRUE),
             n_event_test_mean = mean(z$n_event_test), n_event_test_min = min(z$n_event_test),
             glm_nonconverged = sum(!z$glm_converged))))
auc_tab <- merge(DES_INFO, auc_tab, by = "design_id")
write.csv(auc_tab, file.path(OUT_DIR, "table2_validation_auc.csv"), row.names = FALSE)

# 10-2. 네 지표 반응계수: 16개 변형(주 분석 + 변형 강도 민감도), 변형 전 값·변화량 포함
resp <- do.call(rbind, lapply(grp, function(z) do.call(rbind, lapply(METRICS, function(mt) {
  st <- ratio_stats(z[[mt]] - z[[paste0(mt, "_orig")]], z$mean_movement)
  data.frame(key_of(z), metric = mt,
             original_mean = mean(z[[paste0(mt, "_orig")]]), transformed_mean = mean(z[[mt]]),
             t(st), row.names = NULL)
}))))
base <- resp[resp$is_main, c("design_id", "type", "metric", "response")]
names(base)[4] <- "main_response"
resp <- merge(resp, base, by = c("design_id", "type", "metric"), sort = FALSE)
resp$direction_matches_main <- sign(resp$response) == sign(resp$main_response)
resp <- merge(DES_INFO, resp, by = "design_id")
resp <- resp[order(resp$design_id, match(resp$scenario, SCEN$scenario), match(resp$metric, METRICS)), ]
write.csv(resp[resp$is_main, ], file.path(OUT_DIR, "main_response_summary.csv"), row.names = FALSE)
write.csv(resp, file.path(OUT_DIR, "response_summary.csv"), row.names = FALSE)

mv_tab <- aggregate(cbind(mean_movement, ECE, ICI, ECCE_MAD, ECCE_R) ~ design_id + scenario + type,
                    data = M[M$type != "none", ], FUN = mean)
write.csv(merge(DES_INFO, mv_tab, by = "design_id"),
          file.path(OUT_DIR, "movement_summary.csv"), row.names = FALSE)

# 10-3. 지표 계산 설정 민감도: ECE 5·10·15구간, ICI span 0.50·0.75·1.00 (주 분석 4개 변형)
set_map <- data.frame(col = c("ECE_K5", "ECE", "ECE_K15", "ICI_span0.50", "ICI", "ICI_span1.00"),
                      metric_setting = c("ECE_K5", "ECE_K10", "ECE_K15",
                                         "ICI_span0.50", "ICI_span0.75", "ICI_span1.00"),
                      metric = rep(c("ECE", "ICI"), each = 3), stringsAsFactors = FALSE)
grp_main <- grp[vapply(grp, function(z) z$is_main[1], logical(1))]
sets <- do.call(rbind, lapply(grp_main, function(z) do.call(rbind, lapply(seq_len(nrow(set_map)), function(k) {
  cc <- set_map$col[k]
  st <- ratio_stats(z[[cc]] - z[[paste0(cc, "_orig")]], z$mean_movement)
  data.frame(key_of(z), metric = set_map$metric[k], metric_setting = set_map$metric_setting[k],
             original_mean = mean(z[[paste0(cc, "_orig")]]), transformed_mean = mean(z[[cc]]),
             t(st), row.names = NULL)
}))))
ref <- sets[sets$metric_setting %in% c("ECE_K10", "ICI_span0.75"),
            c("design_id", "scenario", "metric", "mean_delta")]
names(ref)[4] <- "baseline_mean_delta"
sets <- merge(sets, ref, by = c("design_id", "scenario", "metric"), sort = FALSE)
sets$is_baseline_setting <- sets$metric_setting %in% c("ECE_K10", "ICI_span0.75")
sets$direction_matches_baseline <- sign(sets$mean_delta) == sign(sets$baseline_mean_delta)
sets <- merge(DES_INFO, sets, by = "design_id")
write.csv(sets, file.path(OUT_DIR, "metric_settings_summary.csv"), row.names = FALSE)

# 10-4. 같은 반복에서 계산한 두 지표 반응계수의 차이 (A − B)
pairs <- t(combn(METRICS, 2))
pd <- do.call(rbind, lapply(grp_main, function(z) do.call(rbind, lapply(seq_len(nrow(pairs)), function(k) {
  a <- pairs[k, 1]; b <- pairs[k, 2]
  dd <- (z[[a]] - z[[paste0(a, "_orig")]]) - (z[[b]] - z[[paste0(b, "_orig")]])
  st <- ratio_stats(dd, z$mean_movement)
  data.frame(key_of(z), metric_A = a, metric_B = b, t(st), row.names = NULL)
}))))
names(pd)[names(pd) == "response"] <- "response_diff_A_minus_B"
pd$ci_excludes_zero <- with(pd, ci_lower > 0 | ci_upper < 0)
pd <- merge(DES_INFO, pd, by = "design_id")
write.csv(pd, file.path(OUT_DIR, "paired_difference.csv"), row.names = FALSE)

# ---------------------------------------------------------------------------
# 11. 점검 보고서
# ---------------------------------------------------------------------------
c2 <- resp[!resp$is_main, ]
c2$level <- ifelse(c2$type == "center", c2$center_lambda, c2$movement_fraction)
c2_tab <- aggregate(direction_matches_main ~ type + level, data = c2,
                    FUN = function(x) sprintf("%d/%d", sum(x), length(x)))
s_alt <- sets[!sets$is_baseline_setting, ]
c6_tab <- aggregate(direction_matches_baseline ~ metric_setting, data = s_alt,
                    FUN = function(x) sprintf("%d/%d", sum(x), length(x)))
c6_tot <- aggregate(direction_matches_baseline ~ metric, data = s_alt,
                    FUN = function(x) sprintf("%d/%d", sum(x), length(x)))
n_iter_design <- table(M$design_id[M$type == "none"])

report <- c(
  paste("Completed:", format(Sys.time())),
  sprintf("Elapsed: %.1f minutes (workers=%d)", elapsed_min, WORKERS),
  paste("Designs:", paste(DES$design_id, collapse = ",")),
  paste("n_test:", paste(N_TEST_VALUES, collapse = ","), "/ test events:", TEST_EVENTS),
  paste("Iterations per design (completed):", paste(names(n_iter_design), n_iter_design, sep = "=", collapse = ", ")),
  paste("Failed iterations:", length(ERRORS)),
  "Seed rule: train = 500000000 + design_id*10000 + 2*iter - 1, test = ... + 2*iter (all unique)",
  "RNG: Mersenne-Twister / Inversion / Rejection (set explicitly in every data generation)",
  paste("Seed overlap train-test within or across iterations:",
        anyDuplicated(c(M$seed_train[M$type == "none"], M$seed_test[M$type == "none"])) > 0),
  paste("Rank/AUC check failures are listed as failed iterations; max |AUC change| among completed:",
        signif(max(abs(M$auc_contam - M$auc_pred), na.rm = TRUE), 3)),
  paste("Transformed probability range:", signif(min(M$min_prob), 6), "to", signif(max(M$max_prob), 6)),
  paste("glm non-converged iterations:", sum(!M$glm_converged[M$type == "none"])),
  paste("Iterations with 0 test events:", sum(M$n_event_test[M$type == "none"] == 0)),
  "", "Transformation intensity: direction matches main analysis (alternative intensities only)",
  paste0("  ", c2_tab$type, " level=", c2_tab$level, ": ", c2_tab$direction_matches_main),
  "", "Metric settings: direction matches ECE K=10 / ICI span=0.75 (alternative settings only)",
  paste0("  ", c6_tab$metric_setting, ": ", c6_tab$direction_matches_baseline),
  paste0("  total ", c6_tot$metric, ": ", c6_tot$direction_matches_baseline),
  "", sprintf("Paired differences whose 95%% MC interval excludes 0: %d / %d",
              sum(pd$ci_excludes_zero, na.rm = TRUE), nrow(pd)))
writeLines(report, file.path(OUT_DIR, "analysis_check.txt"))
writeLines(capture.output(sessionInfo()), file.path(OUT_DIR, "sessionInfo.txt"))
cat(paste(report, collapse = "\n"), "\n")
cat("Output folder:", OUT_DIR, "\n")
