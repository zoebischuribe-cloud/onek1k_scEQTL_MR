#!/usr/bin/env Rscript
# run_MR_v22_Hermes.R
# 关键修复: 完全去掉rm(list=ls()) + 去掉ieugwasr + Steiger方向过滤 + source函数库
# 理论依据: COVID-19原始脚本 + OneK1K数据特性

REMOTE_HOME <- "/mnt/DATA/home/s545911830"
WORK_TEMP <- paste0(REMOTE_HOME, "/onek1k_scEQTL_MR/temp")
dir.create(WORK_TEMP, showWarnings = FALSE, recursive = TRUE)
Sys.setenv(TMPDIR = WORK_TEMP)

# 不使用 rm(list=ls())，改用显式清理
rm_objs <- ls(envir = globalenv())
rm(list = rm_objs[ !rm_objs %in% c("REMOTE_HOME", "WORK_TEMP") ], envir = globalenv())
gc(); gc(); gc()

# 加载R包（去掉ieugwasr，本地MR不需要）
suppressPackageStartupMessages({
  library(data.table)
  library(TwoSampleMR)
  library(tidyverse)
  library(openxlsx)
  library(vroom)
})

workpath0 <- paste0(REMOTE_HOME, "/onek1k_scEQTL_MR")
setwd(workpath0)

# ===== 关键: source函数库 =====
func_file <- paste0(workpath0, "/scripts/MR/00.\u672c\u5730\u6279\u91cfMR\u51fd\u6570\u6c47\u603b(\u4e0d\u9700\u8fd0\u884c).R")
cat("[v22]", format(Sys.time(), "%H:%M:%S"), "Sourcing function library\n")
source(func_file)
cat("[v22] Function library loaded\n")

# ===== 参数配置 =====
outcome_name <- "Hypertension"
core <- 16
run_MRPRESSO_1by1 <- TRUE

# ===== 目录准备 =====
workpath <- paste0(workpath0, "/results/MR")
dir.create(workpath, showWarnings = FALSE, recursive = TRUE)
dir.create(outcome_name, showWarnings = FALSE, recursive = TRUE)
setwd(paste0(workpath, "/", outcome_name))
cat("[v22] Working directory:", getwd(), "\n")

# ===== Step 1: 读取暴露数据 =====
exp_files <- list.files(paste0(workpath0, "/data/exposure"), pattern = "expdata_clump", full.names = TRUE)
if (length(exp_files) == 0) stop("No exposure file found!")
exp_file <- exp_files[length(exp_files)]
cat("[v22]", format(Sys.time(), "%H:%M:%S"), "Reading:", basename(exp_file), "\n")
expdata1 <- fread(exp_file)
cat("[v22] Raw exposure SNPs:", nrow(expdata1), "\n")

# ===== Step 2: F统计量过滤 =====
if (all(c("eaf.exposure", "beta.exposure", "se.exposure", "samplesize.exposure") %in% colnames(expdata1))) {
  R2 <- 2 * (expdata1$beta.exposure^2) * expdata1$eaf.exposure * (1 - expdata1$eaf.exposure)
  F_val <- (expdata1$samplesize.exposure - 2) * R2 / (1 - R2)
  expdata1$F_value <- F_val
  expdata1$R2 <- R2
  expdata1 <- expdata1[expdata1$F_value >= 10, ]
  cat("[v22] F>=10 filtered SNPs:", nrow(expdata1), "\n")
} else {
  fval <- (expdata1$beta.exposure / expdata1$se.exposure)^2
  expdata1$F_value <- fval
  expdata1 <- expdata1[fval >= 10, ]
  cat("[v22] (beta/se)^2>=10 filtered SNPs:", nrow(expdata1), "\n")
}

# ===== Step 3: 读取结局数据 =====
outfile <- paste0(workpath0, "/data/outcome_MR/", outcome_name, ".gz")
if (!file.exists(outfile)) stop("Outcome file not found: ", outfile)
cat("[v22]", format(Sys.time(), "%H:%M:%S"), "Reading outcome:", outcome_name, "\n")
outdata1 <- fread(outfile)
cat("[v22] Raw outcome SNPs:", nrow(outdata1), "\n")

# ===== Step 4: 共享SNP过滤 =====
outdata1 <- subset(outdata1, outdata1$SNP %in% expdata1$SNP)
outdata1$id.outcome <- outdata1$outcome <- outcome_name
cat("[v22] Shared SNPs:", nrow(outdata1), "\n")

# ===== Step 5: Harmonise =====
cat("[v22]", format(Sys.time(), "%H:%M:%S"), "Harmonising...\n")
dat <- suppressMessages(harmonise_data(expdata1, outdata1))
dat <- subset(dat, mr_keep == TRUE)
dat <- as.data.frame(unique(dat))
fwrite(dat, "01.harmonise_data.csv")
cat("[v22] Harmonised SNPs:", nrow(dat), "\n")
if (nrow(dat) == 0) stop("No SNPs after harmonisation!")

gc(); gc()

# ===== Step 6: Steiger方向过滤（核心修复） =====
cat("[v22]", format(Sys.time(), "%H:%M:%S"), "Steiger direction test...\n")
Steiger_filtering <- steiger_filtering(dat)
write.xlsx(Steiger_filtering, "02.Steiger_filtering.xlsx", overwrite = TRUE)

# 关键: 必须用 steiger_dir 过滤！
Steiger <- subset(Steiger_filtering, Steiger_filtering$steiger_dir == TRUE)
cat("[v22] Steiger total:", nrow(Steiger_filtering), "\n")
cat("[v22] Steiger passed (direction correct):", nrow(Steiger), "\n")

if (nrow(Steiger) > 0) {
  dat <- dat[dat$SNP %in% Steiger$SNP, ]
} else {
  cat("[v22] ERROR: No SNPs passed Steiger!\n")
  quit(status = 1)
}
fwrite(dat, "03.steiger_filtered.csv")
cat("[v22] After Steiger filter:", nrow(dat), "\n")

if (nrow(dat) == 0) stop("No SNPs after Steiger filtering!")

# ===== Step 7: Directionality检验 =====
cat("[v22]", format(Sys.time(), "%H:%M:%S"), "Directionality test...\n")
Steiger_test <- suppressMessages(directionality_test(dat))
write.xlsx(Steiger_test, "04.directionality.xlsx", overwrite = TRUE)

# ===== Step 8: MRPRESSO Global Test =====
snp_counts <- dat %>% dplyr::group_by(id.exposure, id.outcome) %>% dplyr::summarise(n_snp = dplyr::n(), .groups = "drop")
cat("[v22] Gene pairs >=4 SNPs:", sum(snp_counts$n_snp >= 4), "\n")
cat("[v22] Gene pairs <4 SNPs:", sum(snp_counts$n_snp < 4), "\n")

cat("[v22]", format(Sys.time(), "%H:%M:%S"), "MRPRESSO global test...\n")
res_mrpresso <- parallel_MRPRESSO(dat = dat, NbD = 1000, core = core)
write.xlsx(res_mrpresso, "05.res_mrpresso_global.xlsx", overwrite = TRUE)
cat("[v22] MRPRESSO global done\n")

# ===== Step 9: MRPRESSO Outlier Removal =====
dat$id <- paste(dat$id.exposure, dat$id.outcome, sep = ".")
res_mrpresso$id <- paste(res_mrpresso$Exposure, res_mrpresso$Outcome, sep = ".")
res_mrpresso0.05 <- subset(res_mrpresso, res_mrpresso$globalP < 0.05 & !is.na(res_mrpresso$Outlier) & res_mrpresso$Outlier != "NA" & res_mrpresso$Outlier != "dat<4SNP")
res_mrpresso1 <- subset(res_mrpresso, !(res_mrpresso$id %in% res_mrpresso0.05$id))
cat("[v22] Gene pairs with globalP<0.05:", nrow(res_mrpresso0.05), "\n")

if (nrow(res_mrpresso0.05) > 0) {
  res_mrpresso0.05$id <- paste(res_mrpresso0.05$Exposure, res_mrpresso0.05$Outcome, sep = ".")
  dat1 <- subset(dat, dat$id %in% res_mrpresso0.05$id)
  dat2 <- subset(dat, !(dat$id %in% res_mrpresso0.05$id))
} else {
  dat1 <- data.frame()
  dat2 <- dat
}
fwrite(dat2, "06.harmonise_after_outlier_removal.csv")

if (nrow(dat1) > 0 && run_MRPRESSO_1by1) {
  cat("[v22]", format(Sys.time(), "%H:%M:%S"), "MRPRESSO 1by1...\n")
  res <- MRPRESSO_1by1(dat = dat1, NbDistribution = 1000)
  res_mrpresso2 <- res_MRPRESSO_1by1(dat1, res)
  res_mrpresso2$id <- paste(res_mrpresso2$Exposure, res_mrpresso2$Outcome, sep = ".")
  colnames(res_mrpresso2) <- colnames(res_mrpresso1)
  MRPRESSO_1by1_dat <- dat_MRPRESSO_1by1(dat1, res)
  dat <- rbind(dat2, MRPRESSO_1by1_dat)
  res_mrpresso <- rbind(res_mrpresso1, res_mrpresso2)
  fwrite(dat, "07.after_outlier_removal_harmonise_data.csv")
  write.xlsx(res_mrpresso[, 1:9], "08.res_mrpresso_after_outlier.xlsx", overwrite = TRUE)
  cat("[v22] MRPRESSO outlier removal done\n")
} else {
  cat("[v22] Skipping MRPRESSO 1by1\n")
  res_mrpresso <- res_mrpresso1
}

# ===== Step 10: MR分析 =====
cat("[v22]", format(Sys.time(), "%H:%M:%S"), "MR methods...\n")
res_ivw_fe_mre <- suppressMessages(mr(dat = dat, method_list = c("mr_ivw_fe", "mr_ivw_mre")))
write.xlsx(res_ivw_fe_mre, "09.ivw_fe_mre.xlsx", overwrite = TRUE)

res_main <- parallel_mr(dat = dat, core = core)
write.xlsx(res_main, "10.MR_all_methods.xlsx", overwrite = TRUE)
cat("[v22] MR methods done\n")

# ===== Step 11: 结果汇总 =====
cat("[v22]", format(Sys.time(), "%H:%M:%S"), "Generating summary...\n")
tryCatch({
  res_All <- suppressMessages(results_ALL_out(dat = dat, res_mr = res_main, res_mrpresso = res_mrpresso, pic = FALSE))
  cat("[v22] Results saved\n")
}, error = function(e) {
  cat("[v22] results_ALL_out error:", conditionMessage(e), "\n")
  write.xlsx(res_main, "11.MR_results.xlsx", overwrite = TRUE)
})

res_main$p_FDR <- p.adjust(res_main$pval, method = "BH")
res_FDR05 <- subset(res_main, res_main$p_FDR < 0.05)
write.xlsx(res_FDR05, "12.MR_FDR05.xlsx", overwrite = TRUE)
write.xlsx(res_main, "13.MR_all.xlsx", overwrite = TRUE)

cat("\n[v22]========== SUMMARY ==========\n")
cat("[v22] Harmonised SNPs:", nrow(dat), "\n")
cat("[v22] Steiger passed:", nrow(Steiger), "\n")
cat("[v22] MR results (FDR<0.05):", nrow(res_FDR05), "\n")
if ("method" %in% colnames(res_main)) {
  cat("[v22] By method:\n")
  print(table(res_main$method))
}
cat("[v22]==============================\n")
cat("[v22]", format(Sys.time(), "%H:%M:%S"), "COMPLETED!\n")

setwd(workpath)
