rbind_data=function( dat1,dat2){
  name=intersect(colnames(dat1),colnames(dat2))
  dat1=dat1[,name]
  dat2=dat2[,name]
  dat=rbind(dat1,dat2)
  return(dat)
}

results_ALL_out=function (dat = dat, res_mr = res_mr, res_mrpresso = Extract_res_mrpresso, 
                          outfilename = "default", pic = FALSE) 
{
  res = res_mr
  dat_df = dat
  res_hete = TwoSampleMR::mr_heterogeneity(dat_df)
  res_ple <- TwoSampleMR::mr_pleiotropy_test(dat_df)
  res_leave_allIV <- TwoSampleMR::mr_leaveoneout(dat_df)
  res <- TwoSampleMR::generate_odds_ratios(res)
  res$estimate <- paste0(round(res$or, 3), " (", round(res$or_lci95, 
                                                       3), "-", round(res$or_uci95, 3), ")")
  res_2 <- TwoSampleMR::subset_on_method(res)
  res_2$p_FDR <- p.adjust(res_2$pval, method = "BH")
  res <- res_2 %>% dplyr::select(  id.exposure, id.outcome, 
                                   p_FDR, method) %>% dplyr::left_join(res, .)
  res_leave_allIV2 <- list()
  res_leave_allIV_list = split(res_leave_allIV, list(res_leave_allIV$id.exposure, 
                                                     res_leave_allIV$id.outcome))
  for (ii in 1:length(res_leave_allIV_list)) {
    dd2 = res_leave_allIV_list[[ii]]
    bool = stringr::str_detect(string = dd2$SNP, pattern = "^rs")
    dd2 <- dd2[bool, ]
    an = length(dd2$p[dd2$p < 0.05])
    c_SNP = paste(dd2$SNP, collapse = " ")
    c_p = paste(round(dd2$p, 3), collapse = " ")
    dd3 = dd2[1, ]
    dd3$under0.05 <- an
    dd3$c_p = c_p
    dd3$c_SNP = c_SNP
    dd3 <- subset(dd3, select = -c(b, se, SNP, p, samplesize))
    rownames(dd3) <- NULL
    res_leave_allIV2[[ii]] <- dd3
  }
  res_leave_allIV <- do.call(rbind, res_leave_allIV2)
  if (is.null(res_mrpresso)) {
    res_mrpresso <- data.frame(A1 = "NULL")
  }
  openxlsx::write.xlsx(x = list(main = res, MRPRESSO = res_mrpresso, 
                                pleiotropy = res_ple, heterogeneity = res_hete, leaveone = res_leave_allIV), 
                       overwrite = TRUE, file = paste0("outcome_", outfilename, 
                                                       ".xlsx"))
  res_ivw = subset(res, res$method == "Inverse variance weighted" & 
                     res$pval < 0.05)
  CAS = paste0(res_ivw$id.exposure, "_", res_ivw$id.outcome)
  CAS2 <- paste0(res_ivw$id.exposure, res_ivw$id.outcome)
  if (!length(CAS2) > 0) {
    print("无有意义的图片可以导出")
    return(CAS)
  }
  if (pic & length(CAS2) > 0) {
    res_ivw = subset(res, res$method == "Inverse variance weighted" & 
                       res$pval < 0.05)
    CAS = paste0(res_ivw$id.exposure, "_", res_ivw$id.outcome)
    res$CAS1 <- paste0(res$id.exposure, "_", res$id.outcome)
    resCAS = subset(res, res$CAS1 %in% CAS)
    dat_df$CAS2 <- paste0(dat_df$id.exposure, "_", dat_df$id.outcome)
    dat_df_CAS <- subset(dat_df, dat_df$CAS2 %in% CAS)
    if (length(CAS) > 0) {
      p1 <- mr_scatter_plot(resCAS, dat_df_CAS)
      library(ggplot2)
      purrr::walk(.x = seq_along(CAS), .f = ~ggsave(p1[[.x]], 
                                                    file = paste0("ScatterPlot_", CAS[.x], ".pdf"), 
                                                    width = 7, height = 7))
      
      res_single <- mr_singlesnp(dat_df_CAS)
      p2 <- mr_forest_plot(res_single)
      purrr::walk(.x = seq_along(CAS), .f = ~ggsave(p2[[.x]], 
                                                    file = paste0("Forest_", CAS[.x], ".pdf"), 
                                                    width = 7, height = 7))
      
      res_loo <- TwoSampleMR::mr_leaveoneout(dat_df_CAS)
      p3 <- TwoSampleMR::mr_leaveoneout_plot(res_loo)
      purrr::walk(.x = seq_along(CAS), .f = ~ggsave(p3[[.x]], 
                                                    file = paste0("LeaveOne_", CAS[.x], ".pdf"), 
                                                    width = 7, height = 7))
      
      p4 <- mr_funnel_plot(res_single)
      purrr::walk(.x = seq_along(CAS), .f = ~ggsave(p4[[.x]], 
                                                    file = paste0("Funnel_", CAS[.x], ".pdf"), 
                                                    width = 7, height = 7))
      
    }
  }
}
parallel_MRPRESSO=function (dat, NbD = 1000, core = 4) 
{
  if (TRUE) {
    data <- .parallel_MRPRESSO(dat, NbD, core)
  }
  return(data)
}
.parallel_MRPRESSO=function (dat, NbD, core) 
{
  `%+%` <- function(x, y) paste0(x, y)
  library(doParallel)
  list_dat <<- split(dat, list(dat$id.exposure, dat$id.outcome))
  run_MRPRESSO_res <<- function(dat = dat) {
    if (nrow(dat) < 4) {
      resMRPRESSO <- c(dat$id.exposure[1], dat$id.outcome[1], 
                       "dat<4SNP")
      return(resMRPRESSO)
    }
    else {
      res_presso <- TwoSampleMR::run_mr_presso(dat, NbDistribution = NbD)
      return(res_presso)
    }
  }
  cl <- makeCluster(core)
  registerDoParallel(cl)
  clusterExport(cl = cl, varlist = c("run_MRPRESSO_res", "list_dat"))
  start1 = Sys.time()
  res_MRPRESSO = parLapply(cl = cl, X = list_dat, fun = run_MRPRESSO_res)
  end1 = Sys.time()
  stopCluster(cl)
  print("MRPRESSO()耗时" %+% round(end1 - start1, 3))
  res_MRPRESSO2 = .Extract_res_mrpresso(dat, res_MRPRESSO)
  rownames(res_MRPRESSO2) <- NULL
  return(res_MRPRESSO2)
}
.Extract_res_mrpresso=function (dat = dat, res_mrpresso = res_mrpresso) 
{
  list_dat <<- split(dat, list(dat$id.exposure, dat$id.outcome))
  all = list()
  for (qaq in seq_along(res_mrpresso)) {
    if (length(res_mrpresso[[qaq]]) > 1) {
      res_presso = res_mrpresso[[qaq]]
      resMRPRESSO <- data.frame(check.names = FALSE, Exposure = list_dat[[qaq]][["exposure"]][1], 
                                Outcome = list_dat[[qaq]][["outcome"]][1], `MR Analysis` = "Outlier-corrected", 
                                `Causal Estimate` = NA, Sd = NA, `T-stat` = NA, 
                                `P-value` = NA, Outlier = NA, globalP = NA)
      resMRPRESSO[1, 8] = "dat<4SNP"
      all[[qaq]] = resMRPRESSO
    }
    if (length(res_mrpresso[[qaq]]) == 1) {
      res_presso <- res_mrpresso[[qaq]]
      resMRPRESSO = res_presso[[1]][["Main MR results"]]
      resMRPRESSO$Exposure = list_dat[[qaq]][["exposure"]][1]
      resMRPRESSO$Outcome = list_dat[[qaq]][["outcome"]][1]
      if (is.null(res_presso[[1]][[2]][["Outlier Test"]])) {
        resMRPRESSO$Outlier[2] = NA
        resMRPRESSO$globalP[2] = res_presso[[1]][[2]][[1]][["Pvalue"]]
      }
      aaa = res_presso[[1]][["MR-PRESSO results"]][["Distortion Test"]][["Outliers Indices"]]
      outliers <- dat$SNP[aaa]
      resMRPRESSO$Outlier[2] = paste(outliers, collapse = ",")
      resMRPRESSO$globalP[2] = res_presso[[1]][[2]][[1]][["Pvalue"]]
      resMRPRESSO <- as.data.frame(resMRPRESSO)
      all[[qaq]] = resMRPRESSO
    }
  }
  allc = do.call(rbind, all)
  allc <- dplyr::select(allc, Exposure, Outcome, everything())
  return(allc)
}

res_MRPRESSO_1by1=function(dat,res_MRPRESSO_1by1 ){
  ids=unique(dat$id)
  for (id in ids ) {
    a=res[[id]][[1]]
    if(id==ids[1]){dat=a}else{dat=rbind(dat,a)}
    b=res[[id]][[2]][[1]][["Main MR results"]]
    b=data.frame(Exposure=strsplit(id,'[.]')[[1]][1],
                 Outcome=strsplit(id,'[.]')[[1]][2],
                 `MR Analysis`=b$`MR Analysis`,`Causal Estimate`=b$`Causal Estimate`,
                 Sd=b$Sd,`T-stat`=b$`T-stat`,`P-value`=b$`P-value`,Outlier=NA,
                 globalP=c(NA,res[[id]][[2]][[1]][["MR-PRESSO results"]][["Global Test"]][["Pvalue"]]) )
    if(id==unique(paste(dat$id.exposure,dat$id.outcome,sep = '.'))[1]){res_mrpresso=b 
    }else{res_mrpresso=rbind(res_mrpresso,b)}}
  return(res_mrpresso)
}
dat_MRPRESSO_1by1=function(dat,res_MRPRESSO_1by1 ){
  ids=unique(dat$id)
  for (id in ids ) {
    a=res[[id]][[1]]
    if(id==ids[1]){dat=a}else{dat=rbind(dat,a)}
  }
  return(dat)
}
MRPRESSO_1by1_2=function(dat,res_mrpresso){
  dat$id=paste(dat$id.exposure,dat$id.outcome,sep='.')
  res_mrpresso$id=paste(res_mrpresso$Exposure,res_mrpresso$Outcome,sep='.')
  res_mrpresso0.05=subset(res_mrpresso,res_mrpresso$globalP<0.05 & res_mrpresso$Outlier!='NA' )
  res_mrpresso1=subset(res_mrpresso,!(res_mrpresso$id %in% res_mrpresso0.05$id ))
  
  res_mrpresso0.05$id=paste(res_mrpresso0.05$Exposure,res_mrpresso0.05$Outcome,sep='.')
  dat1=subset(dat,dat$id %in%res_mrpresso0.05$id)#需要删除离群值
  dat2=subset(dat,!(dat$id %in%res_mrpresso0.05$id))#不需要删除离群值
  
  res <- easyMR::MRPRESSO_1by1(dat = dat1)#运行删除离群值
  res_mrpresso2=res_MRPRESSO_1by1(dat1,res)
  res_mrpresso2$id=paste(res_mrpresso2$Exposure,res_mrpresso2$Outcome,sep='.')
  colnames(res_mrpresso2)=colnames(res_mrpresso1)
  dat_MRPRESSO_1by1=dat_MRPRESSO_1by1(dat1,res)
  
  dat=rbind(dat2,dat_MRPRESSO_1by1)
  res_mrpresso=rbind(res_mrpresso1,res_mrpresso2)
  
  result=list(dat,res_mrpresso)
  names(result)=c('harmonise_data','mrpresso')
  return(result)
}

get_f<-function(dat,F_value=10)
{
  log<-is.na(dat$eaf.exposure)
  log<-unique(log)
  if(length(log)==1)
  {if(log==TRUE){
    print("数据不包含eaf，无法计算F统计量")
    return(dat)}
  }
  if(is.null(dat$beta.exposure[1])==T || is.na(dat$beta.exposure[1])==T){print("数据不包含beta，无法计算F统计量")
    return(dat)}
  if(is.null(dat$se.exposure[1])==T || is.na(dat$se.exposure[1])==T){print("数据不包含se，无法计算F统计量")
    return(dat)}
  if(is.null(dat$samplesize.exposure[1])==T || is.na(dat$samplesize.exposure[1])==T){print("数据不包含samplesize(样本量)，无法计算F统计量")
    return(dat)}
  if("FALSE"%in%log && is.null(dat$beta.exposure[1])==F && is.na(dat$beta.exposure[1])==F && is.null(dat$se.exposure[1])==F && is.na(dat$se.exposure[1])==F && is.null(dat$samplesize.exposure[1])==F && is.na(dat$samplesize.exposure[1])==F){
    R2<-(2*(1-dat$eaf.exposure)*dat$eaf.exposure*(dat$beta.exposure^2))/((2*(1-dat$eaf.exposure)*dat$eaf.exposure*(dat$beta.exposure^2))+(2*(1-dat$eaf.exposure)*dat$eaf.exposure*(dat$se.exposure^2)*dat$samplesize.exposure))
    F<- (dat$samplesize.exposure-2)*R2/(1-R2)
    dat$R2<-R2
    dat$F<-F
    dat<-subset(dat,F>F_value)
    return(dat)
  }
}

get_f2<-function(dat,F_value=10){
  R2<-2*(dat$beta.exposure^2)/(2*(dat$beta.exposure^2)+(dat$se.exposure^2)*2*dat$samplesize.exposure)
  F<- (dat$samplesize.exposure-2)*R2/(1-R2)
  dat$R2<-R2
  dat$F<-F
  dat<-subset(dat,F>F_value)
  return(dat)
}

#####################easyMR########################

MRPRESSO_1by1=function (dat, NbDistribution = 1000) 
{
  if (TRUE) {
    data <- .MRPRESSO_1by1_2(dat, NbDistribution)
  }
  return(data)
}

.MRPRESSO_1by1_1=function (dat, NbDistribution) 
{
  set.seed(1234)
  res_presso <- TwoSampleMR::run_mr_presso(dat, NbDistribution = NbDistribution)
  p1 = res_presso[[1]][["MR-PRESSO results"]][["Global Test"]][["Pvalue"]]
  p2 = gsub(p1, pattern = "<", replacement = "")
  p2 = as.numeric(p2)
  p2
  if (p2 >= 0.05) {
    message("第一次MRPRESSO的P>=0.05")
    return(list(dat, res_presso))
  }
  if (nrow(dat) == 4) {
    message("dat只有4个SNP")
    return(list(dat, res_presso))
  }
  if (p2 < 0.05) {
    message(paste0("第一次MRPRESSO的P<0.05"))
    if (is.null(res_presso[[1]][["MR-PRESSO results"]][["Distortion Test"]][["Outliers Indices"]])) {
      message("没有异常值,但此时 P < 0.05")
      return(list(dat, res_presso))
    }
    outliers <- data.frame(dat$SNP, res_presso[[1]][["MR-PRESSO results"]][["Outlier Test"]])
    names(outliers)[1] <- "SNP"
    outliers$Pvalue <- gsub(outliers$Pvalue, pattern = "<", 
                            replacement = "")
    outliers <- dplyr::arrange(outliers, Pvalue)
    noutliers <- nrow(outliers)
    for (ii in 1:noutliers) {
      message(paste0("第__", ii, "__次去除"))
      dat_new <- subset(dat, !(dat$SNP %in% outliers$SNP[1]))
      set.seed(1234)
      res_presso <- TwoSampleMR::run_mr_presso(dat_new, 
                                               NbDistribution = NbDistribution)
      p = res_presso[[1]][[2]][[1]][["Pvalue"]]
      p2 <- gsub(p, pattern = "<", replacement = "")
      p2 = as.numeric(p2)
      if (p2 >= 0.05) {
        message(paste0("___", ii, "__", "P>=0.05"))
        return(list(dat_new, res_presso))
      }
      if (nrow(dat_new) <= 4) {
        message(paste0("___", ii, "__", "小于4个SNP"))
        return(list(dat_new, res_presso))
      }
      dat = dat_new
      outliers <- data.frame(dat$SNP, res_presso[[1]][["MR-PRESSO results"]][["Outlier Test"]])
      names(outliers)[1] <- "SNP"
      outliers$Pvalue <- gsub(outliers$Pvalue, pattern = "<", 
                              replacement = "")
      outliers <- dplyr::arrange(outliers, Pvalue)
    }
  }
}

.MRPRESSO_1by1_2=function (dat, NbDistribution) 
{
  dat <- subset(dat, mr_keep)
  dat = delete_less_than_n_SNP_dat(dat, nSNP = 4)
  res = purrr::map(.x = split(dat, list(dat$id.exposure, dat$id.outcome)), 
                   .f = ~.MRPRESSO_1by1_1(.x, NbDistribution))
  dat_1by1 <<- purrr::map_df(.x = res, .f = ~.x[[1]])
  res_mrpresso2 <- purrr::map(.x = res, .f = ~.x[[2]])
  mrpresso_1by1 <<- .Extract_res_mrpresso(dat = dat_1by1, 
                                          res_mrpresso = res_mrpresso2)
  return(res)
}

delete_less_than_n_SNP_dat=function (dat, nSNP = 3) 
{
  if (TRUE) {
    data <- .delete_less_than_n_SNP_dat(dat, nSNP)
  }
  return(data)
}

.delete_less_than_n_SNP_dat=function (dat, nSNP) 
{
  `%+%` <- function(x, y) paste0(x, y)
  print("subset(dat, mr_keep)后")
  dat <- subset(dat, mr_keep)
  stopifnot(nrow(dat) >= 1)
  dat_list <- split(dat, list(dat$id.exposure, dat$id.outcome))
  print("delete nrow(dat)" %+% " < " %+% nSNP %+% " count")
  deleteSNP = names(dat_list)[sapply(dat_list, nrow) < nSNP]
  for (deleteSNPid in deleteSNP) {
    dat_list[[deleteSNPid]] <- NULL
  }
  dat <- do.call(rbind, dat_list)
  rownames(dat) <- NULL
  return(dat)
}

.Extract_res_mrpresso=function (dat = dat, res_mrpresso = res_mrpresso) 
{
  list_dat <<- split(dat, list(dat$id.exposure, dat$id.outcome))
  all = list()
  for (qaq in seq_along(res_mrpresso)) {
    if (length(res_mrpresso[[qaq]]) > 1) {
      res_presso = res_mrpresso[[qaq]]
      resMRPRESSO <- data.frame(check.names = FALSE, Exposure = list_dat[[qaq]][["exposure"]][1], 
                                Outcome = list_dat[[qaq]][["outcome"]][1], `MR Analysis` = "Outlier-corrected", 
                                `Causal Estimate` = NA, Sd = NA, `T-stat` = NA, 
                                `P-value` = NA, Outlier = NA, globalP = NA)
      resMRPRESSO[1, 8] = "dat<4SNP"
      all[[qaq]] = resMRPRESSO
    }
    if (length(res_mrpresso[[qaq]]) == 1) {
      res_presso <- res_mrpresso[[qaq]]
      resMRPRESSO = res_presso[[1]][["Main MR results"]]
      resMRPRESSO$Exposure = list_dat[[qaq]][["exposure"]][1]
      resMRPRESSO$Outcome = list_dat[[qaq]][["outcome"]][1]
      if (is.null(res_presso[[1]][[2]][["Outlier Test"]])) {
        resMRPRESSO$Outlier[2] = NA
        resMRPRESSO$globalP[2] = res_presso[[1]][[2]][[1]][["Pvalue"]]
      }
      aaa = res_presso[[1]][["MR-PRESSO results"]][["Distortion Test"]][["Outliers Indices"]]
      outliers <- dat$SNP[aaa]
      resMRPRESSO$Outlier[2] = paste(outliers, collapse = ",")
      resMRPRESSO$globalP[2] = res_presso[[1]][[2]][[1]][["Pvalue"]]
      resMRPRESSO <- as.data.frame(resMRPRESSO)
      all[[qaq]] = resMRPRESSO
    }
  }
  allc = do.call(rbind, all)
  allc <- dplyr::select(allc, Exposure, Outcome, everything())
  return(allc)
}

parallel_mr=function (dat, core = 4) 
{
  if (TRUE) {
    data <- .parallel_mr(dat, core)
  }
  return(data)
}

.parallel_mr=function (dat, core) 
{
  library(doParallel)
  `%+%` <- function(x, y) paste0(x, y)
  dat_list <<- split(dat, list(dat$id.exposure, dat$id.outcome))
  cl <- makeCluster(core)
  registerDoParallel(cl)
  clusterExport(cl = cl, varlist = c("dat_list"))
  start1 = Sys.time()
  res_mr = parLapply(cl = cl, X = dat_list, fun = mr)
  end1 = Sys.time()
  stopCluster(cl)
  print("mr()耗时__" %+% round(end1 - start1, 3) %+% "__")
  res_mr <- do.call(rbind, res_mr)
  rownames(res_mr) <- NULL
  return(res_mr)
}

results_one_table=function (dat_df, res, res_mrpresso2) 
{
  if (TRUE) {
    data <- .results_one_table(dat_df, res, res_mrpresso2)
  }
  openxlsx::write.xlsx(data, "res_OnaTable.xlsx", overwrite = T)
  return(data)
}

.results_one_table=function (dat_df, res, res_mrpresso2) 
{
  res = dplyr::relocate(res, nsnp, .before = method)
  res2 = tidyr::pivot_wider(data = res, id_cols = c(1:5), 
                            names_from = "method", names_sort = TRUE, names_vary = "slowest", 
                            values_from = c("b", "se", "pval"))
  names(res_mrpresso2) <- c("exposure", "outcome", "method", 
                            "b_MRPRESSO", "se_MRPRESSO", "Tstat", "pval_MRPRESSO", 
                            "Outlier", "globalP")
  res_mrpresso2 <- dplyr::select(res_mrpresso2, -Tstat)
  res_mrpresso2 <- dplyr::select(res_mrpresso2, Outlier, everything())
  res_mrpresso2 <- subset(res_mrpresso2, res_mrpresso2$method == 
                            "Outlier-corrected")
  res_mrpresso2 <- dplyr::select(res_mrpresso2, -method)
  res_mrpresso2$Outlier[nchar(res_mrpresso2$Outlier) == 0] <- "NA"
  res3 <- dplyr::full_join(res2, res_mrpresso2)
  res_plei <- TwoSampleMR::mr_pleiotropy_test(dat_df)
  names(res_plei)[c(6:7)] <- c("se_egger_intercept", "pval_egger_intercept")
  res4 <- dplyr::full_join(res3, res_plei)
  res_hete <- TwoSampleMR::mr_heterogeneity(dat_df)
  library(magrittr)
  res_hete2 <- res_hete %>% dplyr::filter(method == "Inverse variance weighted") %>% 
    dplyr::select(-Q_df, -method) %>% dplyr::rename(Q_heterogeneity = "Q", 
                                                    Q_pval_heterogeneity = "Q_pval")
  res5 <- dplyr::full_join(res4, res_hete2)
  res5[, c(5:16, 18:20, 22:26)] <- purrr::map(.x = res5[, 
                                                        c(5:16, 18:20, 22:26)], .f = ~round(as.numeric(.x), 
                                                                                            3))
  return(res5)
}














































