# ============================================================
# Real-data split-repetition analysis
# UCI Bank Marketing / stratified 70:30 / logistic regression
# 2,000 independently seeded splits, parallel by batches
# IMPORTANT: the SAME validation outcomes/probabilities are reused
#            for all transformations within each repetition.
# ============================================================

# ---- USER SETTINGS ---------------------------------------------------------
ROOT_DIR <- "."   # bank_data/bank-full.csv 를 둔 폴더
DATA_CSV <- file.path(ROOT_DIR, "bank_data", "bank-full.csv")
OUT_DIR <- file.path(ROOT_DIR, "real_parallel_2000")
B <- 2000L
WORKERS <- 8L          # 8 recommended initially; 28 possible if memory allows
BATCH_SIZE <- 25L      # saved checkpoint every 25 repetitions
BASE_SEED <- 2026L
# TRUE: manuscript's 5 rows (Original, Over, Under, Extreme/Central_expected)
# FALSE: original real_final.R's 7 rows (adds Extreme/Central_cut0.5)
MANUSCRIPT_EXPECTED_ONLY <- FALSE
# FALSE: skip completed batch files when resuming, TRUE: recalculate
REPLACE_BATCHES <- FALSE

# Dry run: B <- 10L; WORKERS <- 1L; change OUT_DIR to a test location
# Before running all 2,000 with an existing test folder,
# set REPLACE_BATCHES <- TRUE or use a fresh OUT_DIR.

if (!requireNamespace("pROC", quietly=TRUE)) stop("install.packages('pROC')")
if (WORKERS > 1L && !requireNamespace("future", quietly=TRUE))
  stop("install.packages(c('future','future.apply'))")
if (WORKERS > 1L && !requireNamespace("future.apply", quietly=TRUE))
  stop("install.packages(c('future','future.apply'))")

 dir.create(ROOT_DIR, recursive=TRUE, showWarnings=FALSE)
 dir.create(OUT_DIR, recursive=TRUE, showWarnings=FALSE)
 dir.create(file.path(OUT_DIR,"batches"), recursive=TRUE, showWarnings=FALSE)

# ---- ACQUIRE DATA ONCE -----------------------------------------------------
# Prefer existing user data; download once only when no local file exists.
if (!file.exists(DATA_CSV)) {
  found <- list.files(ROOT_DIR, pattern="^bank-full\\.csv$", recursive=TRUE,
                      full.names=TRUE)
  if (length(found)) DATA_CSV <- found[1L]
}
if (!file.exists(DATA_CSV)) {
  url <- "https://archive.ics.uci.edu/static/public/222/bank%2Bmarketing.zip"
  zip_outer <- file.path(ROOT_DIR,"bank_marketing.zip")
  if (!file.exists(zip_outer)) download.file(url,zip_outer,mode="wb")
  outer_dir <- file.path(ROOT_DIR,"bank_outer")
  inner_dir <- file.path(ROOT_DIR,"bank_data")
  dir.create(outer_dir,showWarnings=FALSE,recursive=TRUE)
  dir.create(inner_dir,showWarnings=FALSE,recursive=TRUE)
  unzip(zip_outer,exdir=outer_dir)
  inner_zip <- list.files(outer_dir,"^bank\\.zip$",recursive=TRUE,full.names=TRUE)
  if (!length(inner_zip)) stop("Could not find inner bank.zip")
  unzip(inner_zip[1L],exdir=inner_dir)
  found <- list.files(inner_dir,"^bank-full\\.csv$",recursive=TRUE,full.names=TRUE)
  if (!length(found)) stop("Could not find bank-full.csv")
  DATA_CSV <- found[1L]
}

# Original read / encoding / variables / duration removal / factor levels
 dat <- read.csv(DATA_CSV,sep=";",stringsAsFactors=FALSE)
 if (!"y" %in% names(dat)) stop("Missing outcome y")
 if (!all(dat$y %in% c("yes","no"))) stop("Unexpected outcome categories")
 dat$y <- as.integer(dat$y=="yes")
 dat$duration <- NULL
 char_var <- vapply(dat,is.character,logical(1))
 dat[char_var] <- lapply(dat[char_var],factor)
 if (anyNA(dat)) stop("Actual NA values detected; original code did not impute. NA count=",sum(is.na(dat)))
 if (!all(c(0,1) %in% dat$y)) stop("Both outcome classes required")
 id0 <- which(dat$y==0L); id1 <- which(dat$y==1L)
 ntrain0 <- floor(length(id0)*0.70)
 ntrain1 <- floor(length(id1)*0.70)
 cat("Data:",DATA_CSV,"\nN:",nrow(dat),"\nNA:",sum(is.na(dat)),
     "\nTrain target:",ntrain0+ntrain1,"\nTest target:",
     nrow(dat)-ntrain0-ntrain1,"\n")

# ---- ORIGINAL METRIC IMPLEMENTATIONS ---------------------------------------
calc_auc <- function(p,y) {
  x <- pROC::roc(response=y,predictor=p,levels=c(0,1),direction="<",quiet=TRUE)
  as.numeric(pROC::auc(x))
}
calc_ece <- function(p,y,K=10L) {
  n <- length(p); ord <- order(p); bin <- integer(n)
  bin[ord] <- ceiling(seq_len(n)*K/n)
  ans <- 0
  for(k in seq_len(K)) {
    idx <- which(bin==k)
    if (length(idx)) ans <- ans + (length(idx)/n)*abs(mean(y[idx])-mean(p[idx]))
  }
  ans
}
calc_ici <- function(p,y) {
  fit <- stats::loess(y ~ p,span=0.75,degree=1,family="gaussian",
                      control=stats::loess.control(surface="interpolate",statistics="approximate"))
  cal <- stats::fitted(fit)
  cal <- pmin(pmax(cal,0),1)
  mean(abs(cal-p),na.rm=TRUE)
}
calc_ecce <- function(p,y) {
  ord <- order(p)
  Ck <- c(0,cumsum(y[ord]-p[ord])/length(p))
  c(ECCE_MAD=max(abs(Ck)),ECCE_R=max(Ck)-min(Ck))
}
calc_metrics <- function(p,y) {
  ecce <- calc_ecce(p,y)
  c(AUC=calc_auc(p,y),ECE=calc_ece(p,y),ICI=calc_ici(p,y),
    ECCE_MAD=unname(ecce["ECCE_MAD"]), ECCE_R=unname(ecce["ECCE_R"]))
}
transform_prob <- function(p,type,cutoff=NA_real_,lambda=0.5) {
  if(type=="Original") return(p)
  if(type=="Over") return(p+(1-max(p)))
  if(type=="Under") return(p-min(p))
  if(type=="Extreme") {
    d <- min(min(p),1-max(p))
    return(ifelse(p<cutoff,p-d,p+d))
  }
  if(type=="Center") return(cutoff+lambda*(p-cutoff))
  stop("Unknown type ",type)
}

scenarios_all <- data.frame(
  Scenario=c("Original","Overestimation","Underestimation",
             "Extreme_cut0.5","Extreme_cutExpected",
             "Central_cut0.5","Central_cutExpected"),
  Type=c("Original","Over","Under","Extreme","Extreme","Center","Center"),
  Cutoff_type=c("NA","NA","NA","fixed_0.5","expected","fixed_0.5","expected"),
  stringsAsFactors=FALSE)
if (MANUSCRIPT_EXPECTED_ONLY) {
  scenarios <- scenarios_all[!scenarios_all$Cutoff_type %in% "fixed_0.5",,drop=FALSE]
} else scenarios <- scenarios_all
write.csv(scenarios,file.path(OUT_DIR,"scenarios_used.csv"),row.names=FALSE)

# ---- ONE INDEPENDENT SPLIT --------------------------------------------------
run_one <- function(iter) {
  # iter=1 uses same set.seed(2026) as original real_final.R
  set.seed(BASE_SEED+iter-1L)
  train0 <- sample(id0,ntrain0)
  train1 <- sample(id1,ntrain1)
  train_id <- c(train0,train1)
  train <- dat[train_id,,drop=FALSE]
  test <- dat[-train_id,,drop=FALSE]
  prev <- mean(train$y)

  # exact original glm() settings, no regularization or normalization
  fit <- stats::glm(y ~ ., data=train, family=stats::binomial())
  if (!isTRUE(fit$converged)) stop("glm did not converge")
  p_original <- as.numeric(stats::predict(fit,newdata=test,type="response"))
  y <- test$y
  if (length(p_original)!=length(y) || any(!is.finite(p_original)) ||
      any(p_original<0 | p_original>1)) stop("Invalid predictions")

  out <- vector("list",nrow(scenarios))
  for (j in seq_len(nrow(scenarios))) {
    sc <- scenarios[j,]
    cutoff <- if(sc$Cutoff_type=="expected") prev else
              if(sc$Cutoff_type=="fixed_0.5") 0.5 else NA_real_
    q <- transform_prob(p_original,sc$Type,cutoff)
    if (any(!is.finite(q)) || any(q<0|q>1)) stop("Probability outside [0,1]")
    met <- calc_metrics(q,y)
    out[[j]] <- data.frame(iter=iter,Scenario=sc$Scenario,Cutoff=cutoff,
      Shift=mean(abs(q-p_original)),AUC=unname(met["AUC"]),
      ECE=unname(met["ECE"]),ICI=unname(met["ICI"]),
      ECCE_MAD=unname(met["ECCE_MAD"]),ECCE_R=unname(met["ECCE_R"]),
      Rank_preserved=identical(order(p_original),order(q)),
      glm_converged=fit$converged,glm_iter=fit$iter,
      n_train=nrow(train),n_test=nrow(test),n_event_test=sum(y),
      prev_train=prev,prev_test=mean(y),stringsAsFactors=FALSE)
  }
  ans <- do.call(rbind,out)
  for(m in c("ECE","ICI","ECCE_MAD","ECCE_R"))
    ans[[paste0("d_",m)]] <- ans[[m]]-ans[[m]][1L]
  ans
}

# ---- BATCH-LEVEL PARALLELIZATION AND RESUME --------------------------------
batches <- split(seq_len(B),ceiling(seq_len(B)/BATCH_SIZE))
process_batch <- function(batch_id) {
  ids <- batches[[batch_id]]
  fp <- file.path(OUT_DIR,"batches",sprintf("batch_%04d.rds",batch_id))
  if (file.exists(fp) && !REPLACE_BATCHES) {
    old <- readRDS(fp)
    if (identical(as.integer(old$requested),as.integer(ids))) return(fp)
    stop("Existing batch has different repetition ids: ",fp)
  }
  res <- vector("list",length(ids)); errs <- vector("list",length(ids))
  for(k in seq_along(ids)) {
    it <- ids[k]
    val <- tryCatch(suppressWarnings(run_one(it)),error=function(e)e)
    if (inherits(val,"error"))
      errs[[k]] <- data.frame(iter=it,error=conditionMessage(val))
    else res[[k]] <- val
  }
  result <- list(requested=ids,
    results=if(any(lengths(res)>0L)) do.call(rbind,Filter(Negate(is.null),res)) else NULL,
    errors=if(any(lengths(errs)>0L)) do.call(rbind,Filter(Negate(is.null),errs)) else NULL)
  temp <- paste0(fp,".tmp")
  saveRDS(result,temp,compress=TRUE)
  if (file.exists(fp)) file.remove(fp)
  if (!file.rename(temp,fp)) stop("Could not save checkpoint ",fp)
  fp
}

if (WORKERS > 1L) {
  future::plan(future::multisession,workers=WORKERS)
  # one task per batch, memory bounded and resume-capable
  files <- future.apply::future_lapply(seq_along(batches),process_batch,
                                       future.seed=TRUE,
                                       future.scheduling=1)
} else {
  files <- lapply(seq_along(batches),process_batch)
}
all_batches <- lapply(unlist(files),readRDS)
results <- do.call(rbind,Filter(Negate(is.null),lapply(all_batches,`[[`,"results")))
errors <- Filter(Negate(is.null),lapply(all_batches,`[[`,"errors"))
errors <- if (length(errors)) do.call(rbind,errors) else data.frame(iter=integer(),error=character())
write.csv(results,file.path(OUT_DIR,"bank_marketing_2000_repetitions.csv"),row.names=FALSE)
write.csv(errors,file.path(OUT_DIR,"errors.csv"),row.names=FALSE)

# ---- RESPONSE SUMMARIES ----------------------------------------------------
metrics <- c("ECE","ICI","ECCE_MAD","ECCE_R")
original <- results[results$Scenario=="Original",c("iter",metrics)]
if (anyDuplicated(original$iter)) stop("Duplicate Original iteration")
completed <- sort(unique(original$iter))
if (length(completed)!=B) warning("Completed ",length(completed)," of ",B," repetitions")

# ratio of means, with paired ratio-of-means delta-method MCSE
summary_rows <- list(); z <- 0L
for (sc in unique(results$Scenario)) {
  sub <- results[results$Scenario==sc,,drop=FALSE]
  for(mt in metrics) {
    d <- sub[[paste0("d_",mt)]]
    D <- sub$Shift
    ok <- is.finite(d)&is.finite(D)
    dd <- d[ok]; DS <- D[ok]
    theta <- if(mean(DS)>0) mean(dd)/mean(DS) else NA_real_
    se <- if(length(dd)>1L && is.finite(theta))
      stats::sd(dd-theta*DS)/(sqrt(length(dd))*mean(DS)) else NA_real_
    z <- z+1L
    summary_rows[[z]] <- data.frame(Scenario=sc,metric=mt,B=length(dd),
      original_mean=mean(original[[mt]][match(sub$iter[ok],original$iter)]),
      transformed_mean=mean(sub[[mt]][ok]),mean_delta=mean(dd),
      mean_abs_delta=mean(abs(dd)),mean_movement=mean(DS),
      response_coefficient=theta,mcse_response=se,
      ci_lower=theta-1.96*se,ci_upper=theta+1.96*se,
      positive_fraction=mean(dd>0),negative_fraction=mean(dd<0),
      q025_delta=unname(stats::quantile(dd,.025)),
      median_delta=stats::median(dd),q975_delta=unname(stats::quantile(dd,.975)))
  }
}
summary_result <- do.call(rbind,summary_rows)
write.csv(summary_result,file.path(OUT_DIR,"response_summary.csv"),row.names=FALSE)

# within-split direction disagreement across the four metrics
split_by_iter_scenario <- split(results[results$Scenario!="Original",],
  interaction(results$iter[results$Scenario!="Original"],
              results$Scenario[results$Scenario!="Original"],drop=TRUE))
direction <- do.call(rbind,lapply(split_by_iter_scenario,function(x) {
  ds <- as.numeric(x[1,paste0("d_",metrics)])
  data.frame(iter=x$iter[1],Scenario=x$Scenario[1],
    any_direction_disagreement=(any(ds>0) && any(ds<0)),
    n_positive=sum(ds>0),n_negative=sum(ds<0))
}))
write.csv(direction,file.path(OUT_DIR,"direction_by_split.csv"),row.names=FALSE)
rate <- aggregate(any_direction_disagreement ~ Scenario,direction,mean)
names(rate)[2] <- "direction_disagreement_fraction"
write.csv(rate,file.path(OUT_DIR,"direction_agreement_summary.csv"),row.names=FALSE)

check <- c(
  paste("Data file:",DATA_CSV),
  paste("Completed:",as.character(Sys.time())),
  paste("Requested B:",B),
  paste("Completed unique iterations:",length(completed)),
  paste("Result rows:",nrow(results)),
  paste("Errors:",nrow(errors)),
  paste("Original scenario first split AUC:",results$AUC[results$iter==1L & results$Scenario=="Original"][1L]),
  paste("All ranks preserved:",all(results$Rank_preserved)),
  paste("All GLMs converged:",all(results$glm_converged)),
  paste("Scenario list:",paste(unique(results$Scenario),collapse=", ")),
  paste("R:",R.version.string),
  paste("pROC:",as.character(utils::packageVersion("pROC"))),
  paste("future:",if(requireNamespace("future",quietly=TRUE)) as.character(utils::packageVersion("future")) else "not installed"),
  paste("future.apply:",if(requireNamespace("future.apply",quietly=TRUE)) as.character(utils::packageVersion("future.apply")) else "not installed")
)
writeLines(check,file.path(OUT_DIR,"analysis_check.txt"))
cat(paste(check,collapse="\n"),"\n")
