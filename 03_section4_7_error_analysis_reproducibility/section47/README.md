# fixedpilot_replay.m — 重放 §4.7 主表 `tab:fixedpilot`

## 用途

正文写道 "The runs use MATLAB R2022a ... started at seed 20261222"、"Table~\ref{tab:fixedpilot} was computed with \texttt{gn\_family}, \texttt{gn\_metrics} and \texttt{gn\_bounds}"，但随文代码包里没有与新参数对应的重放脚本（`checks/` 里是旧的 32×64 参数）。本脚本补上这一环，用包内原有的三个函数重建主表。

## 参数与随机顺序

```
rng(20261222,'twister');
n=120; r=40; k=6; ell=4; s=10;
[V,~] = qr(randn(n,r),0);              % 120x40 orthonormal frame
sg = (1:r)'.^(-.75);
A = diag(sg)*V';                        % 40x120
perm = randperm(n);
t = 12,24,48,90,119;  J = perm(1:t);
512 draws per t:  O = randn(t,s);
[L,R,z] = gn_family(A,k,ell,'sgN',t,'col',J,O);
d = gn_metrics(A,L,R,z,k,V);
b = gn_bounds(A,J,k,ell,V,sg);
```

随机抽取顺序（frame → permutation → 每个 $t$ 的 512 个 $\Omega$）是文中未写明、但能逐位复现主表的一种顺序；本次实跑即按此顺序。界（$c_*, b$, distortion, Weighted/Scalar, spectral bound）只依赖 $A$ 与 $J$，与抽取顺序无关；Monte Carlo 均值与 SE 依赖该顺序。

## 实跑对照（MATLAB R2022a 9.12.0.2327980 Update 7）

| $t$ | $d$ | $c_*$ | $b$ | distortion | Mean$\|F\|_F^2$ | Mean$\|E\|_F^2$ | SE | Weighted / Scalar |
|---|---|---|---|---|---|---|---|---|
| 12 | 12 | 2.587999 | 4.834813 | 5.423391 | 0.390934 | 0.598578 | 0.000563 | 2.611148 / 2.727128 |
| 24 | 24 | 2.935960 | 6.186253 | 2.844838 | 0.395149 | 0.504343 | 0.000950 | 3.734846 / 3.819551 |
| 48 | 40 | 4.635353 | 9.536519 | 1.307271 | 0.398100 | 0.450863 | 0.000843 | 8.945610 / 9.649007 |
| 90 | 40 | 1.328553 | 2.203226 | 0.725324 | 0.397946 | 0.412963 | 0.000863 | 0.905031 / 0.905031 |
| 119 | 40 | 1.012778 | 1.173152 | 0.267301 | 0.396296 | 0.396480 | 0.000768 | 0.567687 / 0.576080 |

与文中表（四位小数）逐项一致。表后议论中的其余数值也全部复现：

- sgN 平方谱误差均值 `meanSpec2` = 0.103769 / 0.074604 / 0.064503 / 0.059274 / 0.055086 → 文中 0.1038 / 0.0746 / 0.0645 / 0.0593 / 0.0551。
- 谱上界 `b.spectral` = 0.991398 / 1.113758 / 2.435673 / 0.199163 / 0.113917 → 文中 0.9914 / 1.1138 / 2.4357 / 0.1992 / 0.1139。
- 最大 normalized Gram defect = 2.11e-16（文中 "$<2.2\times10^{-16}$"）；最大 truncation defect = 1.45e-16（文中 "$<1.5\times10^{-16}$"）。

## 运行

```matlab
cd section47
fixedpilot_replay('.')            % 写出 fixedpilot_replay.csv 到当前目录
% 或指定输出目录： fixedpilot_replay('/tmp/fixedpilot_out')
```

脚本自动把当前目录切到 `../matlab` 以加载 `gn_*` 函数（交付目录名含冒号 `26:11:24`，在 macOS 上会被 MATLAB 的 `pathsep` 拆开，故不能用 `addpath`），结束时恢复。输出 CSV 的 14 列依次为：
`t, d, cstar, ambient, dist, meanF2, meanE2, seE2, meanSpec2, weighted, scalar, spectralBound, maxGram, maxTrunc`。

## 与 `checks/` 的区别

`checks/fixture.mat`、`pilot.csv`、`replay.txt` 是旧参数（$r=32,n=64,k=5,s=8,t=12,24,48,63$）的固定输入与回放记录，由 Python `verify.py`/`independent.py` 生成，不能用来重放本表。本脚本直接按正文参数在 MATLAB 中重新生成 $V$、排列与高斯抽样，正是正文 "seed 20261222" 所指的那一次运行。
