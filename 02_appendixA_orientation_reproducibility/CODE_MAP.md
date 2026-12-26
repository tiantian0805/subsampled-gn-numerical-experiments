# 附录 A（Sketch orientation）数值实验代码对照表

对应 `v12_SIAM/Subsampled_Generalized_Nystrom_revised_annotated_v12.tex`
1946--2002 行 `\section{Sketch orientation}\label{sub:alg}`（附录第一节）。
主代码：`matlab/exp_gN_vs_rSVD.m`（Version 3，自包含，未改动一字）。

## 1. 正文逐句 → 代码 / 图表

| 附录 A 原文 | 代码 / 产物 |
|---|---|
| "This appendix records the orientation experiment and the cost table used in Section 3." | 整个 `exp_gN_vs_rSVD.m`；成本表由 `print_cost_table`（E4，508 行）打印；§3 的 `tab:unified-four` 另有正文引用（519、1438、1567、1607 行） |
| "With matched starting matrices and QR conventions this is the transpose of column-mode gN applied to $A^T$." | E0 恒等式检查（147--179 行）：`F1` $gN_c(A)=A\Omega_c\Omega_c^T$、`$gN_r(A)=\Omega_r\Omega_r^TA$`、`F2` 转置对偶 $\\|gN_c(A)-gN_r(A^T)^T\\|_F$，量级 $10^{-15}$；`F3` rSVD 不满足对偶（0.19） |
| Algorithm A-1（gNr 行模式伪代码，1949--1967 行） | `alg_gn(A,k,l,side,mode)`（347 行）与 `gn_core`（322 行），`side='r'`、`mode='gauss'`；`qr_econ`（279 行） |
| "We use a $4000\times100$ matrix with Haar singular frames and its transpose. Set $k=10$, $\ell=10$, and $\sigma_i=10^{-2(i-1)/99}$." | `cfg.mTall=4000`、`cfg.nTall=100`、`cfg.k=10`、`cfg.ells=[2 5 10]`（Fig1 取最后一项 $\ell=10$）；`make_test_matrix`（366 行）用 `qr(randn(...),0)` 生成 Haar 正交框架、指数谱 `10^{-2(j-1)/(r-1)}`（$r=100$ 即 $10^{-2(j-1)/99}$）；转置矩阵由同一函数构造 |
| "Figure~\ref{fig:accuracy-efficiency} compares 15 Gaussian trials per shape with the optimum computed from the common singular values." | `cfg.nTrial=15`；`run_block`（427 行）对每个 $(\text{algo},\ell)$ 平均 15 次独立草图；`Rt.best`/`Rw.best` 即 Eckart--Young 最优 rank-$k$ 误差；Fig1 (a) 中黑色虚线 |
| "Each approximation is evaluated after rank-$k$ truncation. The timing excludes explicit reconstruction and evaluation-only SVDs." | `finalize`（359 行）与 `eval_one`/`eval_fast`（402/419 行）；`run_block` 内 `tic/toc` 只计算法时间，显式 $m\times n$ 装配与评估用 SVD 在计时区外；脚本 SUMMARY 第 7 条明说 |
| `fig:accuracy-efficiency` = `legacy7.pdf`（2×2 四面板：relative rank-10 errors / product counts / timings / accuracy vs time） | `plot_figure1`（542 行）→ `Fig1_accuracy_efficiency.png`，$\ell=10$，(a) accuracy bars、(b) theoretical dominant cost、(c) measured algorithm time、(d) accuracy--cost trade-off；与 `figures/legacy7.pdf` 四面板一一对应 |
| "The power iteration uses four full products, compared with three for gN and two for uniterated rSVD (Table~\ref{tab:cost})." | `print_cost_table`（508 行）与 `alg_rsvd`/`gn_core` 写入、`run_block` 汇总的 `Rt.npass=[2 4 3 3]`、`Rt.nqr=[1 3 2 2]`（`plot_figure1` 548--549 行使用）；`tab:cost` 三行：rSVD $q=0$ 2/1、$q=1$ 4/3、gNc/gNr 3/2 + $s\times s$ 伪逆 |
| "Under uniform coordinate sampling the relevant issue is how leverage is distributed ... a row sample of size $t$ misses this coordinate with probability $1-t/m$ ... Matrix shape alone therefore does not determine the preferable orientation." | E2（192--209 行）与 `plot_coherence`（616 行）→ `Fig2_subsample_coherence.png`；`make_test_matrix` 的 `cohType='row'/'spiky'`（12 行 $\times1$ / 10 个稀疏左奇异向量，`cfg.pSpike=10`）；`get_sketch`（283 行）做不放回均匀坐标抽样并按 $\sqrt{d/s}$ 缩放 |
| `\ifarchival` 的 `fig:subsample` = `legacy8.pdf`（"Archived orientation experiment. The upper panels use a different observed optimum from the nominal $1/j$ spectrum and require revalidation."） | E3（210--231 行）与 `plot_aspect`（664 行）→ `Fig3_aspect_ratio.png`；`cfg.ratios=[1 2 5 10 20 40]`、`cfg.nTrialE3=8`；`\archivalfalse` 时该图不出现在正文 PDF。v7 源码包 README 亦注明"图 8 的上排基准与所列奇异值不一致" |

## 2. 参数对照（正文 / notes / 脚本）

| 项 | 值 | 出处 |
|---|---|---|
| 矩阵尺寸 | TALL $4000\times100$，WIDE 为其转置 | `cfg.mTall/cfg.nTall`；`figure_notes_EN.md` "Reproducibility notes" |
| 奇异值 | 指数谱 $10^{-2(j-1)/99}$（Fig1）；$1/j$（Fig2/3，代数谱） | `make_test_matrix(...,'exp'/'poly',...)` |
| 目标秩 / 超采样 | $k=10$，$\ell=2,5,10$（正文主图 $\ell=10$） | `cfg.k/cfg.ells` |
| 试验次数 | 15（Fig1--2）、8（Fig3 aspect sweep） | `cfg.nTrial/cfg.nTrialE3` |
| 相干性 | 中等：12 行 $\times1$ vs $\times0.005$；强：10 个稀疏主导左奇异向量 | `make_test_matrix` 的 `cohType`；`cfg.pSpike=10` |
| 基线 | Eckart--Young--Mirsky rank-$k$ 误差 | `Rt.best` |
| 随机种子 | `rng(20261201)`（Octave 分支 `rand('state',20261201)`） | 脚本 126--130 行。**与 §4.7 主表的 `rng(20261222,'twister')` 不是同一套实验** |
| 输出 | `figs_gN/Fig1_accuracy_efficiency.png`, `Fig2_subsample_coherence.png`, `Fig3_aspect_ratio.png` + 控制台 E0--E4 表 | `cfg.outDir`、`saveas` 三处 |

## 3. 文件来源与版本沿革

- `matlab/exp_gN_vs_rSVD.m`：来自 `~/Desktop/2/exp_gN_vs_rSVD.m`（2026-12-01 20:44，Version 3，"streamlined, consecutive three-figure set"）；Fig1 已把旧 Fig2（归一化 y 轴）与旧 Fig5（效率）合并为 2×2 复合图，正好对应附录 A 的 `legacy7.pdf`。
- `historical/exp_gN_vs_rSVD_v2.m`：来自 `~/Desktop/1/exp_gN_vs_rSVD.m`（Version 2，五张图版本），仅作版本对照，不建议用来复现正文四面板图。
- `notes/figure_notes_*`：来自 `~/Desktop/2/`，含实验协议、LaTeX 图注、结果分析、复现参数表（中英双份 + 英文 PDF）。
- `notes/v7_source_README.md`：来自 `~/Desktop/Google-Download/gN_v7_source.zip/README.md`。它明确写道：`legacy1.pdf`--`legacy8.pdf` 是从上传 v7 PDF 原页截取的对应图形，**原始 EPS、图片源数据和历史试验日志不在上传件内**；新增图 1 来自数值复核包的 Python 数据，旧图 1--7 在修订稿中为图 2--8。
- `figures/legacy7.pdf`、`figures/legacy8.pdf`：直接复制 `v12_SIAM/` 下正文所用图，便于与脚本输出对照。

**因此**：包内脚本是"同一实验设计的可复现实现"（相同矩阵构造、谱、宽度、试验次数、成本模型与绘图面板），能重做出四面板等价图；它不是生成正文 PDF 位图的原始绘图脚本，`run/` 里的 PNG 也不能逐位替换 `legacy7.pdf`。

## 4. 未打包的相关资料（仅登记路径）

- `~/Desktop/26:10:15Subsampled ... /figures/`（2026-09/10）：`1.eps/.fig`、`2-1new.eps/.fig`、`2-2new.eps/.fig`、`3-ldt.eps/.fig`、`4-1new.eps/.fig`、`5-11.eps/.fig`。这是更早一批的 `.fig`/`.eps` 图源，其中 `5-11.fig` 为 426 MB；与 v7 上传 PDF 的截图不是同一批，且无法确认与 `legacy7.pdf` 的逐图对应，故不纳入本包。
- `~/Desktop/Google-Download/gN_v7_MATLAB.zip`、`v12_SIAM/reproducibility/`：属于 §4.7/§5 的新参数实验代码（r=40,n=120 等），与本附录 A 的方向实验无关，已在上一轮单独打包。
- `~/Desktop/Google-Download/gN_v7_source.zip`：v7 LaTeX 源码包（含 `legacy1--8.pdf`、`new_experiments.tex` 等），本包只取其中 README 与两张图。

## 5. 运行方式

```
cd appendixA_reproducibility/matlab
matlab -batch "exp_gN_vs_rSVD" > ../run/run_log.txt 2>&1
```

或在 MATLAB 命令窗执行 `exp_gN_vs_rSVD`。脚本不依赖任何外部数据文件；控制台会依次打印 E0 恒等式、E1/E2 表格、E3 aspect sweep、E4 成本表与 SUMMARY/VERDICT。

**本次实跑（2026-12-27，MATLAB R2022a，`-batch`，退出码 0，约 77 秒）**：
`run/` 内为三张 PNG 与 `run_log.txt`。E0 结果：F1 = 1.046e-15 / 8.960e-16，F2（转置对偶）= 4.009e-15，F3（rSVD 非对偶）= 0.658，F5=F6=0；E1/E2/E3/E4 与 SUMMARY 与 `notes/figure_notes_EN.md` 的记载一致；`Fig1_accuracy_efficiency.png` 四面板与 `figures/legacy7.pdf` 一一对应（数值为本次种子下的重算，不是原图逐位复刻）。

日志中另有 MATLAB 图形文本解释器警告（"更新 Text 时出错：字符串标量或字符向量必须具备有效的解释器语法"，调用栈指向 `saveas`/`print`），来自含 `\ell` 的标题与坐标标签（Fig1 的 (a)/(c)、Fig2 的横轴标签），仅影响这些文本在无图形桌面环境下的渲染，不影响数值、表格和图主体，三张 PNG 均已写出。计时数值与机器相关，本就不要求与历史截图一致。
