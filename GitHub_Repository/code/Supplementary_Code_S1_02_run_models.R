# Supplementary Code S1 (part 2): multiple imputation, overlap-weight balance diagnostics,
# survey-weighted Cox models, and summary tables for the present analysis.
# Run from the repository root after part 1; part 2 reads files from 'results/'.
# R version 4.6.0; packages: survey, survival, mice, WeightIt, cobalt, nnet, pROC, dplyr, tidyr.

out_dir <- 'results'

suppressPackageStartupMessages({
  library(survey); library(survival); library(mice); library(WeightIt); library(cobalt);
  library(nnet); library(pROC); library(dplyr); library(tidyr)
})
options(survey.lonely.psu='adjust', stringsAsFactors=FALSE)
set.seed(20260711)

fmt_mean_sd <- function(x, digits=1) { x <- x[!is.na(x)]; sprintf(paste0('%.',digits,'f (%.',digits,'f)'), mean(x), sd(x)) }
fmt_med_iqr <- function(x, digits=1) { x <- x[!is.na(x)]; q <- quantile(x, c(.25,.5,.75), na.rm=TRUE, names=FALSE); sprintf(paste0('%.',digits,'f (%.',digits,'f\u2013%.',digits,'f)'), q[2], q[1], q[3]) }
fmt_n_pct <- function(x) { x <- x[!is.na(x)]; sprintf('%d (%.1f)', sum(x), 100*mean(x)) }
smd_unw <- function(x, g) { ok <- !is.na(x) & !is.na(g); a <- x[ok & g==1]; b <- x[ok & g==0]; (mean(a)-mean(b))/sqrt((var(a)+var(b))/2) }
wmean <- function(x,w) sum(w*x)/sum(w)
wvar <- function(x,w){ m <- sum(w*x)/sum(w); sum(w*(x-m)^2)/sum(w) }
pair_smd <- function(x,w,g,a,b){ ia <- g==a; ib <- g==b; (wmean(x[ia],w[ia])-wmean(x[ib],w[ib]))/sqrt((wvar(x[ia],w[ia])+wvar(x[ib],w[ib]))/2) }
max_pair_smd <- function(x,w,g){ lv <- levels(g); pr <- combn(lv,2); max(abs(apply(pr,2,function(p) pair_smd(x,w,g,p[1],p[2])))) }
wquant <- function(x,w,p){ o <- order(x); x <- x[o]; w <- w[o]; cw <- cumsum(w)/sum(w); x[which(cw>=p)[1]] }
pool_rubin <- function(est_list, se_list, n_list=NULL, e_list=NULL) {
  m <- length(est_list); E <- do.call(rbind, est_list); S <- do.call(rbind, se_list)
  Qbar <- colMeans(E); Ubar <- colMeans(S^2); B <- apply(E, 2, var)
  Tv <- Ubar + (1 + 1/m) * B; se <- sqrt(Tv); lam <- (1 + 1/m) * B / Tv
  df <- ifelse(lam < 1e-12, Inf, (m - 1) / lam^2)
  out <- data.frame(term=colnames(E), logHR=Qbar, se=se, df=df, HR=exp(Qbar), lower=exp(Qbar - qt(.975, df)*se), upper=exp(Qbar + qt(.975, df)*se), row.names=NULL)
  if(!is.null(n_list)) out$n <- median(n_list); if(!is.null(e_list)) out$events <- median(e_list)
  out
}
strat_folds <- function(y, k=5, seed=1){ set.seed(seed); f <- integer(length(y)); for(cl in unique(y)){ ii <- which(y==cl); f[ii] <- sample(rep(1:k, length.out=length(ii))) }; f }
macro_auc <- function(y, prob){ cls <- levels(y); mean(sapply(cls, function(cl) as.numeric(pROC::auc(pROC::roc(response=as.integer(y==cl), predictor=prob[,cl], levels=c(0,1), direction='<', quiet=TRUE))))) }
na_fun <- function(dat,time="time",event="mortstat"){ y <- Surv(dat[[time]], dat[[event]]); bh <- basehaz(coxph(y ~ 1), centered=FALSE); idx <- findInterval(dat[[time]], bh$time); ifelse(idx==0, 0, bh$hazard[pmax(idx,1)]) }

## ---------------- data ----------------
d <- read.csv(file.path(out_dir,'analysis84.csv'))
r <- read.csv(file.path(out_dir,'retain107.csv'))
allfull <- read.csv(file.path(out_dir,'all_analysis_vars.csv'))
d$time <- d$permth_exm; r$time <- r$permth_exm
allfull$time <- allfull$permth_exm
allfull$w10 <- allfull$wt_mec/5
allfull$domain <- with(allfull, !is.na(highspec)&!is.na(age)&age>=40&!is.na(vitd)&!non_nmsc&eligstat==1&time>0)
allfull$domain_retain <- with(allfull, !is.na(highspec)&!is.na(age)&age>=40&!is.na(vitd)&eligstat==1&time>0)
allfull$pa_log <- log1p(allfull$pa); allfull$supp <- as.integer(allfull$vdsupp)
vlevels <- c('Deficient','Insufficient','Sufficient')
d$vitd_cat <- factor(d$vitd_cat, levels=vlevels); r$vitd_cat <- factor(r$vitd_cat, levels=vlevels)
d$sexf <- factor(d$sex); d$seasonf <- factor(d$season); d$supp <- as.integer(d$vdsupp); d$pa_log <- log1p(d$pa); d$w10 <- d$wt_mec/5
r$sexf <- factor(r$sex); r$seasonf <- factor(r$season); r$supp <- as.integer(r$vdsupp); r$pa_log <- log1p(r$pa); r$w10 <- r$wt_mec/5
cat('Domain counts:', sum(allfull$domain), sum(allfull$domain_retain),'\n')

## ---------------- MICE primary ----------------
d$cumhaz <- na_fun(d)
dmi <- data.frame(age=d$age, sex=d$sex, season=d$season, race=d$race, educ=d$educ, pir=d$pir, bmi=d$bmi,
 pa_log=d$pa_log, egfr=d$egfr, vdsupp=as.integer(d$vdsupp), hypertension=as.integer(d$hypertension),
 diabetes=as.integer(d$diabetes), chd=as.integer(d$chd), stroke=as.integer(d$stroke), hf=as.integer(d$hf),
 vitd_cat=as.integer(d$vitd_cat), vitd=d$vitd, mortstat=d$mortstat, time=d$time, cumhaz=d$cumhaz,
 w10=d$w10, strata=d$strata, psu=d$psu, highspec=as.integer(d$highspec))
meth <- make.method(dmi); meth[] <- ''; meth[c('pir','bmi','pa_log','egfr')] <- 'pmm'
imp <- mice(dmi, m=20, maxit=20, method=meth, seed=20260711, printFlag=FALSE)
cat('Primary MICE logged:\n'); print(imp$loggedEvents)

## ---------------- MICE malignancy-retained ----------------
r$cumhaz <- na_fun(r)
rmi <- data.frame(age=r$age, sex=r$sex, season=r$season, race=r$race, educ=r$educ, pir=r$pir, bmi=r$bmi,
 pa_log=r$pa_log, egfr=r$egfr, vdsupp=as.integer(r$vdsupp), hypertension=as.integer(r$hypertension),
 diabetes=as.integer(r$diabetes), chd=as.integer(r$chd), stroke=as.integer(r$stroke), hf=as.integer(r$hf),
 vitd_cat=as.integer(r$vitd_cat), vitd=r$vitd, mortstat=r$mortstat, time=r$time, cumhaz=r$cumhaz,
 w10=r$w10, strata=r$strata, psu=r$psu, highspec=as.integer(r$highspec))
rmeth <- make.method(rmi); rmeth[] <- ''; rmeth[c('pir','bmi','pa_log','egfr')] <- 'pmm'
rimp <- mice(rmi, m=20, maxit=20, method=rmeth, seed=20260711, printFlag=FALSE)
cat('Retain MICE logged:\n'); print(rimp$loggedEvents)

## ---------------- main loop ----------------
est <- list(); ses <- list(); nn <- list(); ee <- list()
bal_list <- list(); ess_list <- list(); auc_mat <- NULL; ov_stats <- list()
for(i in 1:20){
  di <- complete(imp, i)
  full_i <- allfull; idx2 <- match(d$SEQN, full_i$SEQN)
  full_i$pir[idx2] <- di$pir; full_i$bmi[idx2] <- di$bmi; full_i$egfr[idx2] <- di$egfr; full_i$pa_log[idx2] <- di$pa_log
  full_i$sex[idx2] <- di$sex; full_i$season[idx2] <- di$season
  full_i$vitd_num <- match(full_i$vitd_cat, vlevels); full_i$vitd_num[idx2] <- di$vitd_cat
  full_i$supp[idx2] <- di$vdsupp
  full_i$sexf <- factor(full_i$sex); full_i$seasonf <- factor(full_i$season); full_i$vitd_cat <- factor(full_i$vitd_num, levels=1:3, labels=vlevels)
  des <- svydesign(ids=~psu, strata=~strata, weights=~w10, data=full_i, nest=TRUE)
  fits <- list(
    unadjusted=tryCatch(svycoxph(Surv(time,mortstat)~vitd_cat, design=des, subset=domain==1), error=function(e) NULL),
    age_sex=tryCatch(svycoxph(Surv(time,mortstat)~vitd_cat+age+sexf, design=des, subset=domain==1), error=function(e) NULL),
    limited=tryCatch(svycoxph(Surv(time,mortstat)~vitd_cat+age+sexf+seasonf+egfr+supp+pa_log, design=des, subset=domain==1), error=function(e) NULL),
    continuous=tryCatch(svycoxph(Surv(time,mortstat)~I(vitd/10)+age+sexf+seasonf+egfr+supp+pa_log, design=des, subset=domain==1), error=function(e) NULL),
    early_death=tryCatch(svycoxph(Surv(time,mortstat)~vitd_cat+age+sexf+seasonf+egfr+supp+pa_log, design=des, subset=domain==1 & time>24), error=function(e) NULL),
    non_supp=tryCatch(svycoxph(Surv(time,mortstat)~vitd_cat+age+sexf, design=des, subset=domain==1 & supp==0), error=function(e) NULL),
    high_spec=tryCatch(svycoxph(Surv(time,mortstat)~vitd_cat+age+sexf, design=des, subset=domain==1 & highspec==1), error=function(e) NULL)
  )
  for(nm in names(fits)){
    if(is.null(fits[[nm]])) next
    if(is.null(est[[nm]])){ est[[nm]] <- list(); ses[[nm]] <- list(); nn[[nm]] <- c(); ee[[nm]] <- c() }
    k <- length(est[[nm]]) + 1
    est[[nm]][[k]] <- coef(fits[[nm]]); ses[[nm]][[k]] <- sqrt(diag(vcov(fits[[nm]]))); nn[[nm]][k] <- fits[[nm]]$n; ee[[nm]][k] <- fits[[nm]]$nevent
  }
  # retained malignancy
  ri <- complete(rimp, i)
  full_r <- allfull; idxr <- match(r$SEQN, full_r$SEQN)
  full_r$pir[idxr] <- ri$pir; full_r$bmi[idxr] <- ri$bmi; full_r$egfr[idxr] <- ri$egfr; full_r$pa_log[idxr] <- ri$pa_log
  full_r$sex[idxr] <- ri$sex; full_r$season[idxr] <- ri$season
  full_r$vitd_num <- match(full_r$vitd_cat, vlevels); full_r$vitd_num[idxr] <- ri$vitd_cat
  full_r$supp[idxr] <- ri$vdsupp
  full_r$sexf <- factor(full_r$sex); full_r$seasonf <- factor(full_r$season); full_r$vitd_cat <- factor(full_r$vitd_num, levels=1:3, labels=vlevels)
  des_r <- svydesign(ids=~psu, strata=~strata, weights=~w10, data=full_r, nest=TRUE)
  fit_r <- tryCatch(svycoxph(Surv(time,mortstat)~vitd_cat+age+sexf+seasonf+egfr+supp+pa_log, design=des_r, subset=domain_retain==1), error=function(e) NULL)
  if(!is.null(fit_r)){
    if(is.null(est$malignancy_retained)){ est$malignancy_retained <- list(); ses$malignancy_retained <- list(); nn$malignancy_retained <- c(); ee$malignancy_retained <- c() }
    k <- length(est$malignancy_retained)+1
    est$malignancy_retained[[k]] <- coef(fit_r); ses$malignancy_retained[[k]] <- sqrt(diag(vcov(fit_r))); nn$malignancy_retained[k] <- fit_r$n; ee$malignancy_retained[k] <- fit_r$nevent
  }
  # overlap-weighted balance
  di2 <- d
  di2$pir <- di$pir; di2$bmi <- di$bmi; di2$egfr <- di$egfr; di2$pa_log <- di$pa_log
  di2$sexf <- factor(di$sex); di2$seasonf <- factor(di$season); di2$supp <- as.integer(di$vdsupp); di2$vitd_cat <- factor(di$vitd_cat, levels=1:3, labels=vlevels)
  w <- tryCatch(weightit(vitd_cat~age+sexf+seasonf+egfr+supp+pa_log, data=di2, method='glm', estimand='ATO', s.weights=di2$w10), error=function(e) NULL)
  if(!is.null(w)){
    W <- w$weights * di2$w10
    ess_list[[i]] <- tapply(W, di2$vitd_cat, function(x) sum(x)^2/sum(x^2))
    # proper SMDs manually, since binary variables are not standardized by cobalt default
    covs <- list(age=di2$age, female=as.numeric(di2$sexf==2), season_may_oct=as.numeric(di2$seasonf==2),
                 egfr=di2$egfr, supplement=di2$supp, pa_log=di2$pa_log)
    bman <- data.frame(covariate=names(covs),
                       smd_unweighted=sapply(covs, function(x) max_pair_smd(x, rep(1,nrow(di2)), di2$vitd_cat)),
                       smd_weighted=sapply(covs, function(x) max_pair_smd(x, W, di2$vitd_cat)))
    # cobalt KS for distributional balance
    bks <- bal.tab(w, un=TRUE, stats=c('mean.diffs','ks'), disp=c('means','ks'))$Balance
    bman$ks_unweighted <- bks$Max.KS.Un[match(bman$covariate, c('age','female','season_may_oct','egfr','supplement','pa_log'))]
    # above mapping won't match cobalt names; instead use cobalt rows by order
    bks_names <- c('age','sexf_2','seasonf_2','egfr','supp','pa_log')
    bman$ks_unweighted <- bks$Max.KS.Un[match(bks_names, rownames(bks))]
    bman$ks_weighted <- bks$Max.KS.Adj[match(bks_names, rownames(bks))]
    bman$imputation <- i; bal_list[[i]] <- bman
    # weighted group summaries using split indices (avoid tapply recycling)
    idxg <- split(seq_len(nrow(di2)), di2$vitd_cat)
    pa_imp <- expm1(di2$pa_log)
    ov_stats[[i]] <- data.frame(
      imputation=i, group=levels(di2$vitd_cat),
      supp=sapply(idxg, function(ii) wmean(di2$supp[ii], W[ii])),
      pa_med=sapply(idxg, function(ii) wquant(pa_imp[ii], W[ii], 0.5)),
      pa_q1=sapply(idxg, function(ii) wquant(pa_imp[ii], W[ii], 0.25)),
      pa_q3=sapply(idxg, function(ii) wquant(pa_imp[ii], W[ii], 0.75)),
      pa_mean=sapply(idxg, function(ii) wmean(pa_imp[ii], W[ii])),
      nhw=sapply(idxg, function(ii) wmean(as.numeric(di2$race[ii]==3), W[ii])),
      nhb=sapply(idxg, function(ii) wmean(as.numeric(di2$race[ii]==4), W[ii])),
      age=sapply(idxg, function(ii) wmean(di2$age[ii], W[ii])),
      egfr=sapply(idxg, function(ii) wmean(di2$egfr[ii], W[ii]))
    )
  }
  # 5-fold CV macro AUC, 5 repeats per imputation
  reps <- 5; auc_rep <- c()
  for(rp in 1:reps){
    folds <- strat_folds(di2$vitd_cat, k=5, seed=1000*i+rp)
    preds <- matrix(NA, nrow(di2), 3, dimnames=list(NULL, vlevels)); ok <- TRUE
    for(k in 1:5){
      tr <- di2[folds!=k,]; te <- di2[folds==k,]
      fitm <- tryCatch(multinom(vitd_cat~age+sexf+seasonf+egfr+supp+pa_log, data=tr, weights=w10, trace=FALSE, maxit=1000, decay=0.1), error=function(e) NULL)
      if(is.null(fitm)){ ok <- FALSE; break }
      pr <- predict(fitm, newdata=te, type='probs')
      if(is.null(dim(pr))) pr <- matrix(pr, nrow=nrow(te), ncol=3, byrow=TRUE, dimnames=list(NULL,vlevels))
      preds[folds==k,] <- pr[,vlevels,drop=FALSE]
    }
    if(ok) auc_rep <- c(auc_rep, macro_auc(di2$vitd_cat, preds))
  }
  auc_mat <- rbind(auc_mat, data.frame(imputation=i, auc=mean(auc_rep)))
}

## ---------------- summarize ----------------
model_res <- bind_rows(lapply(names(est), function(nm) pool_rubin(est[[nm]], ses[[nm]], nn[[nm]], ee[[nm]])), .id='model')
write.csv(model_res, file.path(out_dir,'model_results.csv'), row.names=FALSE)
cat('\n================ MODEL RESULTS ================\n'); print(model_res, row.names=FALSE)

ball <- bind_rows(bal_list)
bal_sum <- ball %>% group_by(covariate) %>% summarise(
  smd_unweighted_median=median(smd_unweighted), smd_weighted_median=median(smd_weighted), smd_weighted_worst=max(smd_weighted),
  ks_unweighted_median=median(ks_unweighted), ks_weighted_median=median(ks_weighted), ks_weighted_worst=max(ks_weighted), .groups='drop')
write.csv(bal_sum, file.path(out_dir,'balance_summary.csv'), row.names=FALSE)
cat('\n================ CORRECTED BALANCE SUMMARY ================\n'); print(bal_sum, row.names=FALSE)
overall <- ball %>% group_by(imputation) %>% summarise(max_weighted=max(smd_weighted, na.rm=TRUE), .groups='drop')
write.csv(data.frame(metric=c('median_max_weighted_abs_SMD','worst_max_weighted_abs_SMD','minimum_max_weighted_abs_SMD'),
                     value=c(median(overall$max_weighted), max(overall$max_weighted), min(overall$max_weighted))),
          file.path(out_dir,'overall_balance.csv'), row.names=FALSE)
ess_mat <- do.call(rbind, ess_list); colnames(ess_mat) <- vlevels
ess_sum <- data.frame(group=vlevels,
                      median_ess=apply(ess_mat, 2, median),
                      min_ess=apply(ess_mat, 2, min),
                      max_ess=apply(ess_mat, 2, max),
                      row.names=NULL)
write.csv(ess_sum, file.path(out_dir,'ess_summary.csv'), row.names=FALSE)
cat('\nESS (median [range]):\n'); for(g in vlevels) cat(g, ':', sprintf('%.1f (%.1f\u2013%.1f)', median(ess_mat[,g]), min(ess_mat[,g]), max(ess_mat[,g])), '\n')
print(ess_sum, row.names=FALSE)
auc_sum <- data.frame(mean_auc=mean(auc_mat$auc), min_auc=min(auc_mat$auc), max_auc=max(auc_mat$auc))
write.csv(auc_sum, file.path(out_dir,'cv_auc_summary.csv'), row.names=FALSE)
cat('CV macro AUC mean', sprintf('%.3f', mean(auc_mat$auc)), 'range', sprintf('%.3f\u2013%.3f', min(auc_mat$auc), max(auc_mat$auc)), '\n')
print(auc_sum, row.names=FALSE)
write.csv(auc_mat, file.path(out_dir,'cv_auc.csv'), row.names=FALSE)
ov <- bind_rows(ov_stats); ov_sum <- ov %>% group_by(group) %>% summarise(
  supp_median=median(supp), supp_min=min(supp), supp_max=max(supp),
  pa_med_median=median(pa_med), pa_q1_median=median(pa_q1), pa_q3_median=median(pa_q3), pa_mean_median=median(pa_mean),
  nhw_median=median(nhw), nhb_median=median(nhb), age_median=median(age), egfr_median=median(egfr), .groups='drop')
write.csv(ov_sum, file.path(out_dir,'overlap_weighted_stats.csv'), row.names=FALSE)
cat('\n================ OVERLAP-WEIGHTED GROUP SUMMARIES ================\n'); print(ov_sum, row.names=FALSE)

## ---------------- descriptive Table 1 / Table 4 ----------------
groups <- vlevels; tab1 <- list()
add_mean <- function(lbl, x, digits=1){ tab1[[length(tab1)+1]] <<- c(Variable=lbl, sapply(groups, function(g) fmt_mean_sd(x[d$vitd_cat==g],digits)), Total=fmt_mean_sd(x,digits)) }
add_med <- function(lbl, x, digits=1){ tab1[[length(tab1)+1]] <<- c(Variable=lbl, sapply(groups, function(g) fmt_med_iqr(x[d$vitd_cat==g],digits)), Total=fmt_med_iqr(x,digits)) }
add_np <- function(lbl, x){ tab1[[length(tab1)+1]] <<- c(Variable=lbl, sapply(groups, function(g) fmt_n_pct(x[d$vitd_cat==g])), Total=fmt_n_pct(x)) }
add_mean('Age, years', d$age, 1); add_np('Female', d$sex==2)
add_np('Non-Hispanic White', d$race==3); add_np('Non-Hispanic Black', d$race==4); add_np('Other race/ethnicity', !(d$race %in% c(3,4)))
add_np('Education: <high school', d$educ %in% c(1,2)); add_np('Education: high school/GED', d$educ==3); add_np('Education: some college or above', d$educ %in% c(4,5))
add_mean('Family income-to-poverty ratio', d$pir, 2); add_mean('BMI, kg/m2', d$bmi, 1); add_mean('eGFR, mL/min/1.73 m2', d$egfr, 1)
add_np('Vitamin D supplement use', d$vdsupp)
add_mean('Physical activity, min/week, mean (SD)', d$pa, 0); add_med('Physical activity, min/week, median (IQR)', d$pa, 0)
add_np('Hypertension', d$hypertension); add_np('Diabetes', d$diabetes); add_np('Coronary heart disease', d$chd); add_np('Stroke', d$stroke); add_np('Heart failure', d$hf)
add_np('Examination season: Nov-Apr', d$season==1); add_mean('Antiparkinsonian medication classes', d$nclasses, 1); add_np('All-cause death', d$mortstat)
tab1 <- as.data.frame(do.call(rbind, tab1), stringsAsFactors=FALSE); write.csv(tab1, file.path(out_dir,'table1_baseline_by_vitd.csv'), row.names=FALSE)

g2 <- ifelse(d$highspec==1, 1, 0); tab4 <- list()
add2_mean <- function(lbl, x, digits=1){ tab4[[length(tab4)+1]] <<- c(Variable=lbl, HighSpecificity=fmt_mean_sd(x[g2==1],digits), DAMono=fmt_mean_sd(x[g2==0],digits), SMD=sprintf('%.2f',smd_unw(x,g2))) }
add2_med <- function(lbl, x, digits=1){ tab4[[length(tab4)+1]] <<- c(Variable=lbl, HighSpecificity=fmt_med_iqr(x[g2==1],digits), DAMono=fmt_med_iqr(x[g2==0],digits), SMD='—') }
add2_np <- function(lbl, x){ tab4[[length(tab4)+1]] <<- c(Variable=lbl, HighSpecificity=fmt_n_pct(x[g2==1]), DAMono=fmt_n_pct(x[g2==0]), SMD=sprintf('%.2f',smd_unw(as.numeric(x),g2))) }
add2_mean('Age, years', d$age, 1); add2_np('Female', d$sex==2); add2_np('Non-Hispanic White', d$race==3); add2_np('Non-Hispanic Black', d$race==4)
add2_np('Education: some college or above', d$educ %in% c(4,5)); add2_mean('Family income-to-poverty ratio', d$pir, 2); add2_mean('BMI, kg/m2', d$bmi, 1); add2_mean('25(OH)D, nmol/L', d$vitd, 1)
add2_np('Vitamin D deficiency (<50 nmol/L)', d$vitd<50); add2_mean('eGFR, mL/min/1.73 m2', d$egfr, 1); add2_np('Vitamin D supplement use', d$vdsupp)
add2_mean('Physical activity, min/week, mean (SD)', d$pa, 0); add2_med('Physical activity, min/week, median (IQR)', d$pa, 0)
add2_np('Hypertension', d$hypertension); add2_np('Diabetes', d$diabetes); add2_np('Coronary heart disease', d$chd); add2_np('Stroke', d$stroke); add2_np('Heart failure', d$hf)
add2_np('Examination season: Nov-Apr', d$season==1); add2_mean('Follow-up, months', d$time, 1); add2_np('All-cause death', d$mortstat)
tab4 <- as.data.frame(do.call(rbind, tab4), stringsAsFactors=FALSE); write.csv(tab4, file.path(out_dir,'table4_medication_group.csv'), row.names=FALSE)
cat('\nDONE.\n')
