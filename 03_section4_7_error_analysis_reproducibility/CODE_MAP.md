# §4.7 与代码的对应关系（中文速查）

本表把 §4.7 的每一处数值/表述对应到本包的具体文件。"状态"栏说明该文件能否直接复现文中结果。

| §4.7 位置 | 文中提到的东西 | 对应文件 | 运行环境 / 随机源 | 状态 |
|---|---|---|---|---|
| 导语、通用设置 | 四个算法、`column mode`、`\sqrt{n/t}` 归一化 | `matlab/gn_family.m`（四算法共用实现）、`matlab/gN.m` / `psgN.m` / `ssgN.m` / `sgN.m` 入口 | MATLAB R2022a | 源码齐备；`matlab/README.md` 声明本包 MATLAB 代码**当时未实跑** |
| "A fixed-sample test of the conditional bounds" 主表 `tab:fixedpilot` | `\texttt{gn\_family}`, `\texttt{gn\_metrics}`, `\texttt{gn\_bounds}` | `matlab/gn_family.m`, `matlab/gn_metrics.m`, `matlab/gn_bounds.m`；新参数重算脚本 `section47/fixedpilot_replay.m` | MATLAB R2022a，`rng(20261222,'twister')` | **本次已逐位复现**该表全部数值（含谱均值/谱上界/两个 defect 上界）；参数 $r=40,n=120,k=6,\ell=4,s=10,t=12,24,48,90,119$，512 draws。详见 `section47/README.md` |
| 主表 caption、表后议论 | $c_*$, $b$, 畸变、Weighted/Scalar、谱上界 | `matlab/gn_bounds.m`（`cstar`,`ambient`,`dist`,`weighted`,`simple`,`spectral`,`best2`）、`matlab/gn_metrics.m`（`F2`,`E2`,`gram`,`truncDefect`,`point`） | 同上 | 定义齐备；文中未给这些字段与代码名的对应，见 `REVIEW_Section4.7.md` B6 |
| "the fixed inputs are saved for replay" | replay 输入 | `checks/fixture.mat`, `checks/draws.csv`, `checks/pilot.csv`, `checks/replay.txt`, `checks/independent.py` | Python 3.12 / NumPy 2.3.5 / SciPy 1.17.0，`default_rng(73129)` | **旧参数**（$r=32,n=64,k=5,s=8,t=12,24,48,63$），与主表新参数**不一致**；`replay.txt` 是旧表 4 行的舍入核对 |
| "Verification of the decomposition"（2048 次、Gram defect） | 分解缺陷、独立投影量 | `checks/verify.py`（`run()`, `check()`）、`checks/independent.py` | Python，`default_rng(73129)` | 2048 = 旧 pilot 的 4 个 $t$ × 512 draws；`results.txt` 里 "max Gram defect 7.496e-16" 与文中 "< 8e-16" 对应 |
| "To exercise rank loss" $I_4$、$[B,I_6]$ 的 $6-d$ | 小构造 | `checks/verify.py` 的 `check()`、`matlab/rank_cases.m` | Python / MATLAB | 文中缺算法、范数、$s,k,\ell$ 的说明；源码里 $[B,I_6]$ 实际是**矩阵 $A$ 本身**（6×10），且针对 **sgN** |
| "Attainment and second-order growth" | 端点构造、$(R_F-1)/\varepsilon^2$ | `checks/verify.py` 的 `check()`（端点循环）、`checks/results.txt`；MATLAB 侧对照 `matlab/run_all.m` 的 `endpoints()` | Python，`default_rng(73129)`；MATLAB 侧 `rng(20261222,'twister')` | 0.500038 / 0.5000004 / 0.500000004 与 `results.txt` 一致 |
| "A sample singular on the row space" | $\lambda\in\{1,10,100\}$、$1+4(1+\lambda^2)$ | `checks/verify.py` 的 `check()` 中 `for lam in (1,10,100)` | Python | 源码明确是 **sgN** 且断言 $\|D\|_F<10^{-10}$；文中未说算法 |
| "The tail of the error distribution" / "in NumPy" | 4096 次、99 分位、理论均值、图 (b) | `checks/moments.py` → `checks/moments.csv`, `checks/quantiles.csv`, `checks/diagnostics.pdf/png` | **Python 3.12 / NumPy 2.3.5 / SciPy 1.17.0 / Matplotlib，`default_rng(28643)`，`OPENBLAS_NUM_THREADS=1`** | 与文中四个 99 分位数、272、59.43、32 完全一致 |
| 图 `fig:diagnostics` | 两面板 | 交付目录 `../../diagnostics.pdf`（t=12,24,48,90,119）；`checks/diagnostics.pdf`（t=12,24,48,63，旧） | 见上 | **两份图不同**：交付版 (a) 已按新主表重算，(b) 仍由 `moments.py` 产生 |
| §5 与 §4.8 的计时/协议 | benchmark、protocol | `matlab/benchmark.m`, `matlab/run_all.m`, `gN_v7_source.zip` 中的 `extended_protocol.tex`、`new_experiments.tex` | MATLAB | 属 §4.8/§5，不在 §4.7 复核范围，但保留供查阅 |

## 三个必须知道的"不一致"

1. **参数代际**：`checks/` 里的数据是旧参数（$32\times64$，$t$ 结尾为 63）；§4.7 主表是新参数（$40\times120$，$t$ 结尾为 119）。`checks/` 的 `fixture.mat`、`pilot.csv`、`replay.txt` 不能用来重放当前主表。
2. **环境代际（已澄清）**：`matlab/README.md` 与 `checks/README.md` 都声明"论文新增的实算值来自 Python"，这是 v7 上传时的旧自述；正文主表段的 MATLAB 声明属实——本次 `section47/fixedpilot_replay.m` 已逐位复现主表。需要在正文或补充材料里写明"主表/条件界由 MATLAB、独立校验与尾部实验由 Python"，并更新补充材料 README，否则读者会误判正文声明不实。
3. **图代际**：交付的 `diagnostics.pdf` 与包内 `checks/diagnostics.pdf` 横轴不同，不要混用。

## 运行方式

```sh
# Python（尾部实验、独立校验、图 b）
cd checks
OPENBLAS_NUM_THREADS=1 python3 verify.py
OPENBLAS_NUM_THREADS=1 python3 independent.py
OPENBLAS_NUM_THREADS=1 python3 moments.py
```

```matlab
% MATLAB（四算法、旧 pilot 回放、benchmark 等）
cd matlab
gn_selftest
run_all('quick')       % 小规模流程检查
run_all('paper')       % 完整参数
```

```matlab
% MATLAB（§4.7 主表新参数重算）
cd section47
fixedpilot_replay('.') % 写出 fixedpilot_replay.csv
```

`run_all.m` 与 `moments.py` 会覆盖同目录下的同名输出文件，建议在副本中运行。
