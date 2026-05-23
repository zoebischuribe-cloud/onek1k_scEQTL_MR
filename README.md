# OneK1K sc-eQTL MR Pipeline

## 项目说明

OneK1K 单细胞 eQTL 孟德尔随机化分析流水线。

**理论依据**：COVID-19 原始脚本 + OneK1K 数据特性

## 目录结构

```
scripts/MR/
  run_MR_v22_Hermes.R   ← 当前稳定版本
  00.本地批量MR函数汇总(不需运行).R
logs/
  MR_v18.log            ← v18 运行日志（含原始错误记录）
```

## MR 方法

| 方法 | 用途 |
|------|------|
| IVW (Inverse Variance Weighted) | 主分析，固定效应 meta |
| MR-Egger | 水平多效性检验 |
| Wald ratio | 单 SNP 估计 |
| Weighted median | 稳健估计 |
| Weighted mode / Simple mode | 稳健估计 |

## 版本历史

- **v22** (2026-05-24)：修复 Steiger 方向过滤 + rm(list=ls()) 问题 + 去除 ieugwasr
- **v18** (2026-05-23)：原始版本，存在 Steiger 方向检验缺失等 5 个核心问题

## 使用方法

```bash
Rscript scripts/MR/run_MR_v22_Hermes.R
```

## 协作流程

1. 修改脚本后 → `git add` → `git commit -m "描述"`
2. 查看历史 → `git log --oneline`
3. 版本回滚 → `git revert <commit>` 或 `git reset --hard <commit>`
4. 推送 → `git push`

## 远程服务器路径

```
jcswkj:/mnt/DATA/home/s545911830/onek1k_scEQTL_MR/
```
