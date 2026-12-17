# BCG Vaccination and Tuberculosis — Random-Effects Meta-Analysis in R

**A fully reproducible meta-analysis of 13 BCG vaccine trials: effect-size pooling with REML + Knapp–Hartung, heterogeneity, prediction intervals, meta-regression, subgroup analysis and small-study tests.**

[English](#english) | [中文](#中文)

![R](https://img.shields.io/badge/R-4.x-276DC3?logo=r&logoColor=white)
![Data](https://img.shields.io/badge/data-metafor%3A%3Adat.bcg%20(13%20trials)-1b3a5c)
![Method](https://img.shields.io/badge/method-REML%20%2B%20Knapp--Hartung-2a9d8f)
![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)
[![Reproduce analysis](https://github.com/renguangxi202-glitch/bcg-meta-analysis/actions/workflows/reproduce.yml/badge.svg)](https://github.com/renguangxi202-glitch/bcg-meta-analysis/actions/workflows/reproduce.yml)

---

## English

### Overview

Does BCG vaccination reduce the incidence of tuberculosis, and does its protection depend on the latitude of the trial? This repository is a complete, script-based meta-analysis of the classic **BCG vaccine dataset** (13 trials, shipped in the R package `metafor` / `metadat`, originally compiled by Colditz et al., 1994). It is written as a teaching-to-professional template for evidence-synthesis work in R:

1. **Effect sizes** — risk ratio (primary outcome), odds ratio and risk difference with sampling variances on the log scale;
2. **Pooling** — random-effects model with REML heterogeneity variance and the Knapp–Hartung adjustment, plus a 95% prediction interval;
3. **Heterogeneity** — τ², I², H² and Cochran's Q;
4. **Sensitivity analyses** — leave-one-out re-estimation of every study;
5. **Meta-regression** — absolute latitude as a continuous moderator;
6. **Subgroup analysis** — by the method of treatment allocation (random / alternate / systematic);
7. **Small-study effects** — mixed-effects Egger regression, Begg–Mazumdar rank test and trim-and-fill;
8. **Figures** — forest plot, funnel plot, bubble plot and leave-one-out plot (all produced from data in `outputs/tables/`).

### Research question

Across the 13 BCG vaccine trials, what is the pooled effect of BCG vaccination on tuberculosis risk, how heterogeneous are the trial results, and to what extent is vaccine efficacy explained by the absolute latitude of the trial site?

### Data and methods

**Data:** `dat.bcg` (package `metadat`; for `metafor` < 5 the dataset is loaded from `metafor` itself). The dataset contains 13 trials with the number of tuberculosis cases and non-cases in the vaccinated and control groups (`tpos`, `tneg`, `cpos`, `cneg`), absolute latitude in degrees (`ablat`) and the allocation method (`alloc`). No raw data files are stored in this repository — the dataset is bundled with the R package.

**Effect-size calculation:** risk ratio (RR, primary), odds ratio (OR) and risk difference (RD) computed from the 2 × 2 tables with `metafor::escalc()`; each study is weighted by its inverse variance (random-effects weights after pooling).

**Pooling:** random-effects model `rma(yi, vi, method = "REML", test = "knha")` — heterogeneity variance estimated by restricted maximum likelihood, inferences based on the Knapp–Hartung adjustment (t distribution, k − 1 df), and a 95% prediction interval for the true effect in a new trial. The conventional Wald-type random-effects model is reported alongside for comparison.

**Heterogeneity:** τ² (with standard error), I², H² and Cochran's Q.

**Sensitivity analysis:** leave-one-out (`metafor::leave1out()`) — the model is re-fitted omitting each trial in turn; the table reports the pooled RR, 95% CI, I² and the percentage change relative to the overall estimate.

**Meta-regression:** `rma(yi, vi, mods = ~ ablat, method = "REML", test = "knha")`; the slope on log RR is also expressed per 10 degrees of latitude and as an RR ratio (multiplicative change per 10 degrees). Explained heterogeneity is summarised by R², residual τ² and residual I².

**Subgroup analysis:** trials grouped by allocation method (`random`, `alternate`, `systematic`), separate random-effects pooled RR within each subgroup, and a moderator test for subgroup differences (`mods = ~ factor(alloc)`).

**Small-study effects:** Egger's regression test using the mixed-effects model with the standard error as predictor (`regtest()`), Begg–Mazumdar rank correlation test (`ranktest()`) and trim-and-fill (`trimfill()`, L0 estimator, random-effects model).

### Results

#### Main pooled estimates

| Measure | k | Estimate (95% CI) | 95% prediction interval | τ² | I² | Q (df), p |
|---|---:|---|---|---:|---:|---|
| **Risk ratio (REML + Knapp–Hartung)** | 13 | **0.49 (0.33–0.73)**, p = 0.0019 | 0.14–1.76 | 0.313 | 92.2% | 152.23 (12), p < 0.001 |
| Risk ratio (REML, Wald) | 13 | 0.49 (0.34–0.70) | 0.15–1.55 | 0.313 | 92.2% | 152.23 (12), p < 0.001 |
| Odds ratio (REML + Knapp–Hartung) | 13 | 0.47 (0.32–0.71) | 0.13–1.79 | 0.338 | 92.1% | 163.16 (12), p < 0.001 |
| Risk difference (REML + Knapp–Hartung) | 13 | −0.025 (−0.049 to −0.001) | −0.111 to 0.060 | 0.0014 | 99.9% | 276.47 (12), p < 0.001 |

BCG vaccination reduced the risk of tuberculosis by about half on average (pooled RR 0.49, 95% CI 0.33–0.73; t = −3.95, df = 12, p = 0.0019). Heterogeneity is substantial (I² = 92.2%, τ² = 0.313, Q(12) = 152.23): the prediction interval (0.14–1.76) is much wider than the confidence interval and crosses 1, meaning that **a new trial in a different setting could plausibly show no benefit or even harm** — the average effect is not a universal effect. The odds-ratio and risk-difference analyses tell the same story (RD ≈ −2.5 percentage points per vaccinated group; note that I² is very high for RD because RD is strongly related to baseline risk).

![Forest plot of study-level and pooled risk ratios](outputs/figures/fig1_forest_rr.png)

*Figure 1 — Forest plot. Square area is proportional to the random-effects weight; the diamond is the pooled RR (REML + Knapp–Hartung); the dashed coral bar is the 95% prediction interval. Study-level RRs range from 0.20 (Ferguson & Simes 1949; Vandiviere et al. 1973) to 1.56 (Comstock & Webster 1969).*

#### Heterogeneity and sensitivity analyses

| Analysis | Pooled RR (95% CI) | I² |
|---|---|---:|
| Main analysis (all 13 trials) | 0.49 (0.33–0.73) | 92.2% |
| Leave-one-out range (13 re-fits) | 0.45–0.53 | 87.0–93.2% |
| Omitting TPT Madras (1980) — largest single-trial weight | 0.45 (0.30–0.67) | 87.0% |
| Omitting Hart & Sutherland (1977) — strongest single-trial effect | 0.53 (0.36–0.80) | 90.4% |

No single trial drives the result: the pooled RR stays between 0.45 and 0.53 (percentage change −7.7% to +9.0%), and heterogeneity remains high (I² > 85%) in every re-analysis. Omitting TPT Madras (RR ≈ 1.01) moves the estimate furthest to the left, omitting Hart & Sutherland (RR ≈ 0.24) furthest to the right. The full table is in `outputs/tables/leave_one_out.csv`.

![Leave-one-out sensitivity analysis](outputs/figures/fig4_leave_one_out.png)

*Figure 4 — Leave-one-out sensitivity analysis. Each row re-estimates the pooled RR after omitting one trial; the dashed line is the overall pooled RR (0.49).*

#### Meta-regression on absolute latitude

| Term | log RR (SE) | p | RR ratio (95% CI) |
|---|---:|---:|---|
| Intercept (latitude 0°) | 0.251 (0.284) | 0.395 | 1.29 (0.69–2.40) |
| Absolute latitude, per 1 degree | −0.0291 (0.0082) | 0.0046 | 0.97 (0.95–0.99) |
| Absolute latitude, per 10 degrees | −0.291 (0.082) | 0.0046 | **0.75 (0.62–0.90)** |

Latitude explains a large share of the between-trial heterogeneity: **R² = 75.6%**, residual τ² = 0.076 (down from 0.313), residual I² = 68.4%; residual heterogeneity is still present (Q_E(11) = 30.73, p = 0.001), and the moderator test is significant (Wald Q_M = 16.36, p < 0.001; Knapp–Hartung F(1, 11) = 12.59, p = 0.0046). Each 10 degrees further from the equator is associated with an RR ratio of 0.75 — i.e. the RR for tuberculosis among vaccinated vs. unvaccinated declines as latitude increases.

| Absolute latitude | Predicted RR (95% CI) | 95% prediction interval |
|---:|---|---|
| 10° | 0.96 (0.60–1.54) | 0.45–2.07 |
| 20° | 0.72 (0.51–1.01) | 0.36–1.44 |
| 30° | 0.54 (0.41–0.70) | 0.28–1.04 |
| 40° | 0.40 (0.29–0.55) | 0.20–0.79 |
| 50° | 0.30 (0.20–0.46) | 0.14–0.63 |
| 60° | 0.22 (0.13–0.40) | 0.10–0.52 |

![Bubble plot of the meta-regression on absolute latitude](outputs/figures/fig3_bubble_latitude.png)

*Figure 3 — Meta-regression: absolute latitude and BCG vaccine efficacy. Bubble area is proportional to the model weight; the band is the 95% CI of the fitted line.*

#### Subgroup analysis: allocation method

| Allocation method | k | Pooled RR (95% CI) | I² | τ² |
|---|---:|---|---:|---:|
| Random | 7 | 0.38 (0.22–0.65) | 89.9% | 0.393 |
| Alternating | 2 | 0.58 (0.34–1.01) | 82.0% | 0.133 |
| Systematic | 4 | 0.65 (0.32–1.32) | 86.4% | 0.400 |

Trials with random allocation show the strongest protective effect, but the test for subgroup differences is not significant (Q_M(2) = 1.77, p = 0.413; R² = 0%), and heterogeneity remains high within every subgroup. Allocation method therefore does not explain the heterogeneity in this dataset.

#### Small-study effects and publication bias

| Test | Statistic | p | Result |
|---|---|---:|---|
| Egger regression (mixed-effects, SE predictor) | t(11) = −0.78 | 0.451 | Limit estimate (SE → 0): log RR −0.510 (95% CI −1.212 to 0.191) |
| Begg–Mazumdar rank correlation | Kendall τ = 0.026 | 0.952 | No evidence of rank correlation |
| Trim-and-fill (L0 estimator) | 1 study imputed | — | Adjusted pooled RR 0.52 (95% CI 0.37–0.74), k = 14 |

There is no statistical evidence of funnel-plot asymmetry (Egger p = 0.45; Begg p = 0.95), and trim-and-fill would impute only one study, shifting the pooled RR from 0.49 to 0.52. With k = 13 and extreme heterogeneity, however, these tests have limited power, so a small-study effect cannot be ruled out — the funnel plot is shown in Figure 2.

![Funnel plot with pseudo 95% confidence limits](outputs/figures/fig2_funnel_egger.png)

*Figure 2 — Funnel plot of study-level risk ratios. The shaded region shows the pseudo 95% limits around the pooled estimate.*

### Reproducing the analysis

```bash
git clone https://github.com/renguangxi202-glitch/bcg-meta-analysis.git
cd bcg-meta-analysis
Rscript R/run_all.R          # refits all models, writes tables + figures (~15 s)
Rscript tests/check_outputs.R  # sanity checks on the generated outputs
```

Requirements: R ≥ 4.1 and the packages `metafor` (tested with 5.2.1), `metadat`, `ggplot2` and `patchwork`.

### Repository structure

```
bcg-meta-analysis/
├── R/
│   ├── 01_meta_analysis.R   # effect sizes, pooling, heterogeneity, LOO, meta-regression, subgroup, small-study tests
│   ├── 02_figures.R         # fig1-fig4 (PNG, 220 dpi)
│   └── run_all.R            # one-command pipeline
├── outputs/
│   ├── figures/             # fig1_forest_rr.png, fig2_funnel_egger.png, fig3_bubble_latitude.png, fig4_leave_one_out.png
│   └── tables/              # effect_sizes, main_results, leave_one_out, meta_regression_*, subgroup_*, small_study_tests, ...
├── tests/
│   └── check_outputs.R      # sanity checks on the generated outputs
├── LICENSE
└── README.md
```

### Limitations

- **Illustrative, not a new evidence synthesis.** The dataset (`dat.bcg`) was compiled by Colditz et al. (1994) and is used here to demonstrate a complete, reproducible meta-analytic workflow; the numbers reproduce what `metafor` produces for this dataset and should not be read as current clinical or policy guidance.
- **Old trials, old vaccine products.** The 13 trials were conducted between 1948 and 1980 with different BCG strains, doses and populations; strain differences are not captured by the latitude moderator.
- **Observational/ecological moderator.** Latitude is an ecological proxy for many unmeasured factors (climate, prior exposure to environmental mycobacteria, host genetics, socioeconomic conditions, trial quality); the meta-regression is associational and cannot identify the mechanism.
- **Few studies per subgroup.** Allocation subgroups contain 2–7 trials; subgroup tests are underpowered, and subgroup pooled estimates are imprecise.
- **Small-study tests are underpowered with k = 13** and high heterogeneity, and Egger's test assumes a linear relationship between effect size and standard error.
- **Design heterogeneity remains large** even after accounting for latitude (residual I² = 68.4%).

### Data source and references

- Colditz GA, Brewer TF, Berkey CS, et al. Efficacy of BCG vaccine in the prevention of tuberculosis: meta-analysis of the published literature. *JAMA*. 1994;271(9):698–702. doi:10.1001/jama.1994.03510330076038
- Viechtbauer W. Conducting meta-analyses in R with the metafor package. *Journal of Statistical Software*. 2010;36(3):1–48. doi:10.18637/jss.v036.i03
- Knapp G, Hartung J. Improved tests for a random effects meta-regression with a single covariate. *Statistics in Medicine*. 2003;22(17):2693–2710. doi:10.1002/sim.1482
- Higgins JPT, Thompson SG. Quantifying heterogeneity in a meta-analysis. *Statistics in Medicine*. 2002;21(11):1539–1558. doi:10.1002/sim.1186
- Egger M, Davey Smith G, Schneider M, Minder C. Bias in meta-analysis detected by a simple, graphical test. *BMJ*. 1997;315(7109):629–634. doi:10.1136/bmj.315.7109.629
- Begg CB, Mazumdar M. Operating characteristics of a rank correlation test for publication bias. *Biometrics*. 1994;50(4):1088–1101.
- Duval S, Tweedie R. Trim and fill: a simple funnel-plot-based method of testing and adjusting for publication bias in meta-analysis. *Biometrics*. 2000;56(2):455–463. doi:10.1111/j.0006-341X.2000.00455.x

### Related open-source projects

- [wviechtb/metafor](https://github.com/wviechtb/metafor) — the R package used here for meta-analysis and meta-regression
- [MathiasHarrer/Doing-Meta-Analysis-in-R](https://github.com/MathiasHarrer/Doing-Meta-Analysis-in-R) — open book/code for doing meta-analysis in R
- [guido-s/meta](https://github.com/guido-s/meta) — authoritative R package for meta-analysis of binary and continuous outcomes
- [prisma-flowdiagram/PRISMA2020](https://github.com/prisma-flowdiagram/PRISMA2020) — PRISMA 2020 flow diagrams in R
- [nealhaddaway/citationchaser](https://github.com/nealhaddaway/citationchaser) — automated literature searching / citation chasing
- [elizagrames/litsearchr](https://github.com/elizagrames/litsearchr) — reproducible systematic-search queries in R

---

## 中文

### 项目简介

卡介苗（BCG）接种能否降低结核病发病风险？其保护效果是否与试验所在地的纬度有关？本仓库基于经典的 **BCG 疫苗数据集**（13 项试验，随 R 包 `metafor` / `metadat` 发布，原始整理见 Colditz 等，1994）完成了一项完整的、脚本化的 meta 分析，可作为 R 语言循证合成工作的模板：

1. **效应量** — 相对危险度（RR，主要指标）、比值比（OR）和危险差（RD），并计算对数尺度上的抽样方差；
2. **合并** — 随机效应模型：REML 估计异质性方差 + Knapp–Hartung 校正，并报告 95% 预测区间；
3. **异质性** — τ²、I²、H² 与 Cochran's Q；
4. **敏感性分析** — 逐一剔除单项研究的 leave-one-out 再估计；
5. **Meta 回归** — 以绝对纬度为连续调节变量；
6. **亚组分析** — 按随机化分配方法（random / alternate / systematic）分组；
7. **小样本效应** — 混合效应 Egger 回归、Begg–Mazumdar 秩相关检验与剪补法（trim-and-fill）；
8. **图表** — 森林图、漏斗图、气泡图与 leave-one-out 图（全部由 `outputs/tables/` 中的表格数据生成）。

### 研究问题

在 13 项 BCG 疫苗试验中，接种 BCG 对结核病发病风险的合并效应有多大？各试验结果之间异质性有多高？试验地点的绝对纬度能在多大程度上解释疫苗保护效果的差异？

### 数据与方法

**数据：** `dat.bcg`（来自 `metadat` 包；`metafor` < 5 时从 `metafor` 自身加载）。数据集包含 13 项试验：接种组与对照组的结核病发病数与非发病数（`tpos`、`tneg`、`cpos`、`cneg`）、试验地点的绝对纬度（`ablat`，单位：度）以及分配方法（`alloc`）。本仓库不存放原始数据文件——数据随 R 包提供。

**效应量计算：** 由 2 × 2 表用 `metafor::escalc()` 计算相对危险度（RR，主要指标）、比值比（OR）与危险差（RD）；每项研究按方差的倒数加权（合并后为随机效应权重）。

**合并模型：** 随机效应模型 `rma(yi, vi, method = "REML", test = "knha")`——异质性方差用限制性最大似然（REML）估计，推断基于 Knapp–Hartung 校正（t 分布，k − 1 自由度），并给出新试验真实效应的 95% 预测区间。同时报告传统的 Wald 型随机效应模型作为对照。

**异质性：** τ²（含标准误）、I²、H² 与 Cochran's Q。

**敏感性分析：** leave-one-out（`metafor::leave1out()`）——逐一剔除每项试验后重新拟合模型，表中报告合并 RR、95% CI、I² 以及相对总体估计的变化百分比。

**Meta 回归：** `rma(yi, vi, mods = ~ ablat, method = "REML", test = "knha")`；对数 RR 上的斜率同时换算为"每 10 度纬度"的效应及 RR 比值（每 10 度的乘性变化）。用 R²、残差 τ² 与残差 I² 概括被解释的异质性。

**亚组分析：** 按分配方法（`random`、`alternate`、`systematic`）分组，分别在组内做随机效应合并，并对亚组差异做调节变量检验（`mods = ~ factor(alloc)`）。

**小样本效应：** Egger 回归检验，采用以标准误为预测变量的混合效应模型（`regtest()`）；Begg–Mazumdar 秩相关检验（`ranktest()`）；剪补法（`trimfill()`，L0 估计量，随机效应模型）。

### 结果

#### 主要合并结果

| 指标 | k | 效应量 (95% CI) | 95% 预测区间 | τ² | I² | Q (df), p |
|---|---:|---|---|---:|---:|---|
| **相对危险度（REML + Knapp–Hartung）** | 13 | **0.49 (0.33–0.73)**，p = 0.0019 | 0.14–1.76 | 0.313 | 92.2% | 152.23 (12), p < 0.001 |
| 相对危险度（REML，Wald） | 13 | 0.49 (0.34–0.70) | 0.15–1.55 | 0.313 | 92.2% | 152.23 (12), p < 0.001 |
| 比值比（REML + Knapp–Hartung） | 13 | 0.47 (0.32–0.71) | 0.13–1.79 | 0.338 | 92.1% | 163.16 (12), p < 0.001 |
| 危险差（REML + Knapp–Hartung） | 13 | −0.025 (−0.049 至 −0.001) | −0.111 至 0.060 | 0.0014 | 99.9% | 276.47 (12), p < 0.001 |

总体来看，接种 BCG 可使结核病发病风险平均降低约一半（合并 RR 0.49，95% CI 0.33–0.73；t = −3.95，df = 12，p = 0.0019）。但异质性很大（I² = 92.2%，τ² = 0.313，Q(12) = 152.23）：预测区间（0.14–1.76）远宽于置信区间且跨越 1，意味着**在不同地区开展的新试验完全可能显示无效甚至有害**——平均效应并不等于普遍效应。OR 与 RD 分析的结论一致（每个接种组的危险差约为 −2.5 个百分点；注意 RD 的 I² 极高，因为 RD 与基线风险高度相关）。

![各研究与合并 RR 的森林图](outputs/figures/fig1_forest_rr.png)

*图 1 — 森林图。方块面积与随机效应权重成正比；菱形为合并 RR（REML + Knapp–Hartung）；珊瑚色虚线横杠为 95% 预测区间。单研究 RR 介于 0.20（Ferguson & Simes 1949；Vandiviere 等 1973）与 1.56（Comstock & Webster 1969）之间。*

#### 异质性与敏感性分析

| 分析 | 合并 RR (95% CI) | I² |
|---|---|---:|
| 主分析（全部 13 项试验） | 0.49 (0.33–0.73) | 92.2% |
| Leave-one-out 范围（13 次重新拟合） | 0.45–0.53 | 87.0–93.2% |
| 剔除 TPT Madras (1980)——权重最大的单项研究 | 0.45 (0.30–0.67) | 87.0% |
| 剔除 Hart & Sutherland (1977)——单项效应最强的研究 | 0.53 (0.36–0.80) | 90.4% |

没有任何单项研究主导结果：合并 RR 始终在 0.45–0.53 之间（变化百分比 −7.7% 至 +9.0%），每次重新分析异质性仍然很高（I² > 85%）。剔除 TPT Madras（RR ≈ 1.01）使估计向左移动最多，剔除 Hart & Sutherland（RR ≈ 0.24）向右移动最多。完整表格见 `outputs/tables/leave_one_out.csv`。

![Leave-one-out 敏感性分析](outputs/figures/fig4_leave_one_out.png)

*图 4 — Leave-one-out 敏感性分析。每一行表示剔除一项试验后重新估计的合并 RR；虚线为总体合并 RR（0.49）。*

#### 绝对纬度的 Meta 回归

| 项 | log RR (SE) | p | RR 比值 (95% CI) |
|---|---:|---:|---|
| 截距（纬度 0°） | 0.251 (0.284) | 0.395 | 1.29 (0.69–2.40) |
| 绝对纬度，每 1 度 | −0.0291 (0.0082) | 0.0046 | 0.97 (0.95–0.99) |
| 绝对纬度，每 10 度 | −0.291 (0.082) | 0.0046 | **0.75 (0.62–0.90)** |

纬度解释了试验间异质性的很大一部分：**R² = 75.6%**，残差 τ² = 0.076（由 0.313 降至），残差 I² = 68.4%；但仍存在残余异质性（Q_E(11) = 30.73，p = 0.001），调节变量检验显著（Wald Q_M = 16.36，p < 0.001；Knapp–Hartung F(1, 11) = 12.59，p = 0.0046）。距赤道每远 10 度，RR 比值为 0.75——即接种组相对未接种组的结核病 RR 随纬度升高而下降。

| 绝对纬度 | 预测 RR (95% CI) | 95% 预测区间 |
|---:|---|---|
| 10° | 0.96 (0.60–1.54) | 0.45–2.07 |
| 20° | 0.72 (0.51–1.01) | 0.36–1.44 |
| 30° | 0.54 (0.41–0.70) | 0.28–1.04 |
| 40° | 0.40 (0.29–0.55) | 0.20–0.79 |
| 50° | 0.30 (0.20–0.46) | 0.14–0.63 |
| 60° | 0.22 (0.13–0.40) | 0.10–0.52 |

![绝对纬度 Meta 回归的气泡图](outputs/figures/fig3_bubble_latitude.png)

*图 3 — Meta 回归：绝对纬度与 BCG 疫苗保护效果。气泡面积与模型权重成正比；阴影带为拟合直线的 95% CI。*

#### 亚组分析：分配方法

| 分配方法 | k | 合并 RR (95% CI) | I² | τ² |
|---|---:|---|---:|---:|
| 随机（random） | 7 | 0.38 (0.22–0.65) | 89.9% | 0.393 |
| 交替（alternate） | 2 | 0.58 (0.34–1.01) | 82.0% | 0.133 |
| 系统（systematic） | 4 | 0.65 (0.32–1.32) | 86.4% | 0.400 |

随机分配试验显示的保护作用最强，但亚组差异检验不显著（Q_M(2) = 1.77，p = 0.413；R² = 0%），且每个亚组内异质性仍然很高。因此在本数据集中，分配方法并不能解释异质性。

#### 小样本效应与发表偏倚

| 检验 | 统计量 | p | 结果 |
|---|---|---:|---|
| Egger 回归（混合效应，预测变量 = SE） | t(11) = −0.78 | 0.451 | 极限估计（SE → 0）：log RR −0.510（95% CI −1.212 至 0.191） |
| Begg–Mazumdar 秩相关检验 | Kendall τ = 0.026 | 0.952 | 无秩相关证据 |
| 剪补法（L0 估计量） | 补入 1 项研究 | — | 校正后合并 RR 0.52（95% CI 0.37–0.74），k = 14 |

没有统计学证据提示漏斗图不对称（Egger p = 0.45；Begg p = 0.95），剪补法仅补入 1 项研究，合并 RR 由 0.49 变为 0.52。但在 k = 13 且异质性极高的情况下，这些检验效能有限，不能排除小样本效应的存在——漏斗图见图 2。

![带伪 95% 置信限的漏斗图](outputs/figures/fig2_funnel_egger.png)

*图 2 — 研究水平 RR 的漏斗图。阴影区域为合并估计周围的伪 95% 界限。*

### 复现方法

```bash
git clone https://github.com/renguangxi202-glitch/bcg-meta-analysis.git
cd bcg-meta-analysis
Rscript R/run_all.R            # 重新拟合全部模型，生成表格与图（约 15 秒）
Rscript tests/check_outputs.R  # 对生成结果的合理性检查
```

环境要求：R ≥ 4.1，以及 `metafor`（在 5.2.1 下测试）、`metadat`、`ggplot2`、`patchwork` 包。

### 目录结构

```
bcg-meta-analysis/
├── R/
│   ├── 01_meta_analysis.R   # 效应量、合并、异质性、LOO、meta 回归、亚组、小样本检验
│   ├── 02_figures.R         # fig1-fig4（PNG，220 dpi）
│   └── run_all.R            # 一条命令跑通全流程
├── outputs/
│   ├── figures/             # fig1_forest_rr.png, fig2_funnel_egger.png, fig3_bubble_latitude.png, fig4_leave_one_out.png
│   └── tables/              # effect_sizes, main_results, leave_one_out, meta_regression_*, subgroup_*, small_study_tests 等
├── tests/
│   └── check_outputs.R      # 对生成结果的合理性检查
├── LICENSE
└── README.md
```

### 局限性

- **教学/展示性质，并非新的证据合成。** 数据集（`dat.bcg`）由 Colditz 等（1994）整理，此处用于演示一套完整、可复现的 meta 分析流程；数字为 `metafor` 在该数据集上的复现结果，不应作为当前的临床或政策依据。
- **试验年代久远、疫苗产品各异。** 13 项试验开展于 1948–1980 年，所用 BCG 菌株、剂量与人群不同；纬度调节变量无法刻画菌株差异。
- **生态学层面的调节变量。** 纬度是许多未测量因素（气候、环境分枝杆菌暴露、宿主遗传、社会经济状况、试验质量等）的生态学替代指标；meta 回归只反映关联，无法识别机制。
- **亚组内研究数少。** 各分配方法亚组仅 2–7 项试验，亚组检验效能不足，组内合并估计不精确。
- **k = 13 且异质性高时小样本检验效能有限**，且 Egger 检验假设效应量与标准误呈线性关系。
- **即使校正纬度后，研究间异质性仍然较大**（残差 I² = 68.4%）。

### 数据来源与参考文献

- Colditz GA, Brewer TF, Berkey CS, et al. Efficacy of BCG vaccine in the prevention of tuberculosis: meta-analysis of the published literature. *JAMA*. 1994;271(9):698–702. doi:10.1001/jama.1994.03510330076038
- Viechtbauer W. Conducting meta-analyses in R with the metafor package. *Journal of Statistical Software*. 2010;36(3):1–48. doi:10.18637/jss.v036.i03
- Knapp G, Hartung J. Improved tests for a random effects meta-regression with a single covariate. *Statistics in Medicine*. 2003;22(17):2693–2710. doi:10.1002/sim.1482
- Higgins JPT, Thompson SG. Quantifying heterogeneity in a meta-analysis. *Statistics in Medicine*. 2002;21(11):1539–1558. doi:10.1002/sim.1186
- Egger M, Davey Smith G, Schneider M, Minder C. Bias in meta-analysis detected by a simple, graphical test. *BMJ*. 1997;315(7109):629–634. doi:10.1136/bmj.315.7109.629
- Begg CB, Mazumdar M. Operating characteristics of a rank correlation test for publication bias. *Biometrics*. 1994;50(4):1088–1101.
- Duval S, Tweedie R. Trim and fill: a simple funnel-plot-based method of testing and adjusting for publication bias in meta-analysis. *Biometrics*. 2000;56(2):455–463. doi:10.1111/j.0006-341X.2000.00455.x

### 相关开源项目

- [wviechtb/metafor](https://github.com/wviechtb/metafor) — 本仓库使用的 meta 分析与 meta 回归 R 包
- [MathiasHarrer/Doing-Meta-Analysis-in-R](https://github.com/MathiasHarrer/Doing-Meta-Analysis-in-R) — 用 R 做 meta 分析的开放教材与代码
- [guido-s/meta](https://github.com/guido-s/meta) — 二分类与连续型结局 meta 分析的权威 R 包
- [prisma-flowdiagram/PRISMA2020](https://github.com/prisma-flowdiagram/PRISMA2020) — 用 R 绘制 PRISMA 2020 流程图
- [nealhaddaway/citationchaser](https://github.com/nealhaddaway/citationchaser) — 自动化文献检索与引文追踪
- [elizagrames/litsearchr](https://github.com/elizagrames/litsearchr) — 在 R 中构建可重复的系统检索式

---

*Educational / portfolio meta-analysis on a public, bundled teaching dataset; not clinical or policy guidance. 本项目为基于公开教学数据集的展示性 meta 分析，不构成临床或政策建议。*