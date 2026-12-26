# §4.7 "Fixed-sample illustrations of the error analysis" 复核报告

复核对象：`Subsampled_Generalized_Nystrom_revised_annotated_v12.tex` 第 1169–1320 行。
复核依据：交付目录内 `reproducibility/matlab/`、`reproducibility/checks/` 的全部源码与数据、`checks/README.md`、`matlab/README.md`、`diagnostics.pdf`、`section47/fixedpilot_replay.m` 的实跑结果，以及正文 §4.1–§4.6、附录 B.3 的定理编号。

**总评**：数值本身自洽（已逐项反算，见文末"数值复核"），理论归因大体正确；主要问题集中在**复现信息不完整**、**两套运行环境混用未交代**、**若干句的事实归属与逻辑衔接**，以及**段落重复**。这正是 `in NumPy`、`\texttt{gn\_family}` 等表述让人疑惑的根源：文中提到了代码名和环境，却没有给出文件名、路径、版本、随机种子，且所提到的数据文件与当前主表参数并不一致。

---

## A. 事实 / 逻辑问题（建议修改）

**A1 "closing subsection" 不成立。** §4 在本节之后还有 `\subsection{Additional tests of sample size, moments and work}`（tex 1322 行）。改为 "The tests in this subsection ..."。

**A2 代码包 README 的自述已过时，正文的两套环境分工未写清（本次实跑已澄清）。**
- 文中：`The runs use MATLAB R2022a in double precision with a Mersenne Twister started at seed 20261222`、`Table~\ref{tab:fixedpilot} was computed with \texttt{gn\_family}, \texttt{gn\_metrics} and \texttt{gn\_bounds}`。
- `matlab/README.md`：「当前环境没有 MATLAB 或 Octave，**尚未执行 MATLAB 代码**。论文新增的实算值来自 checks 中的独立 Python 程序」；`checks/README.md`：「The English manuscript reports **Python results only** for the new experiments」。这两句是 `gN_v7_MATLAB.zip` 上传时（v7 阶段）的自述，对应旧的 32×64 参数集。
- **本次实跑结论**：用 `rng(20261222,'twister')` 调用 `gn_family.m`/`gn_metrics.m`/`gn_bounds.m`，按文中参数可**逐位复现** `tab:fixedpilot` 的全部数值（含 $c_*$、$b$、畸变、两个均值、SE、Weighted/Scalar、谱均值与谱上界、以及 Gram/truncation defect 的上界），见 `section47/fixedpilot_replay.m` 与 `section47/README.md`。因此正文关于 MATLAB 的声明属实，**过时的是代码包 README**。

真正的问题是：正文只在主表段声明 MATLAB、只在尾部段写 "in NumPy"，其余段落（分解验证、端点、行空间奇异）没有交代运行环境；而随文提供的代码包 README 又自称"只用 Python"。读者据此会认为正文声明不实。建议在 §4.7 开头或补充材料说明中明确分工：主表与条件界由 MATLAB R2022a 计算，独立校验与尾部实验由 Python/NumPy 计算，并各自指向具体脚本；同时更新补充材料的 README。

（可写入正文的一句：\emph{The main table and the conditional bounds were computed in MATLAB R2022a with the Mersenne Twister started at 20261222; the independent verification, the endpoint and rank-loss constructions, and the tail experiment were computed with Python 3.12 and NumPy 2.3.5. Scripts and seeds are listed in the supplementary material.}）

**A3 `or, for $d\le s$, by the exact residual of Theorem~\ref{thm:reuse}` 挂错位置。** 表中 $d=12,24,40,40,40$，全部 $>s=10$，没有任何一行落在 $d\le s$；且它紧跟在"前三行由条件界处理"之后，读者会以为前三行里有 $d\le s$ 的情形。改为独立的一般说明，例如 "For $d\le s$ the exact residual of Theorem~\ref{thm:reuse} applies instead; that case does not occur in this table."（此问题 v12 已以蓝色建议标注）。

**A4 两句关于 primary sketch 的话表面矛盾。** 通用设置段说 "In each pair (gN, ssgN) and (psgN, sgN), the primary Gaussian matrix and the QR completion are **shared**"，紧接着 "The pair (gN, ssgN) uses an **independent** primary sketch, while (psgN, sgN) **reuses** the sample"。两者其实分别指"pair 内共享同一 $\Omega$"与"primary 是否依赖 $J$"，但字面读起来冲突。建议后句改为：

> In (gN, ssgN) the primary sketch is independent of the column set $J$, whereas in (psgN, sgN) the same sample $J$ determines both stages; comparing the two pairs exposes the cancellation described in Theorem~\ref{thm:reuse}.

**A5 "The projector identities of Section~\ref{sub:common} predict four mechanisms" 归属不准。** 四个机制分别来自：Gram 分解（§4.1 / Theorem 4.1）、放大因子的二阶行为（推论 4.1 与 §4.4）、可达子空间上的最小一致因子 $c_*$（§4.3 / Theorem 4.3）、独立 primary sketch 的矩阈值（附录 B.3.1 / Theorem B.5）。仅 §4.1 的 projector identities 无法"predict"后三者。建议改为 "The analysis of Sections 4.1–4.5 together with Appendix B.3.1 identifies four mechanisms ..."。

**A6 "the truncation convention is stated with each result" 不实。** 后续各段（分解验证、端点、行空间奇异、尾部）并未逐一给出截断约定；`tab:fixedpilot` 的 caption 只说 "before truncation"。要么逐段补，要么删去该承诺。

---

## B. 不完整 / 不具体（用户疑惑的核心）

**B1 `in NumPy`。** 全句 "We generate 4096 independent Gaussian sketches per method and value of $t$ in NumPy" 没有：脚本名、Python/NumPy/SciPy 版本、随机数生成器与种子、"per method" 具体指哪几个方法、线程/BLAS 设置。实际来源是 `checks/moments.py`：`np.random.default_rng(28643)`、4096 draws、`OPENBLAS_NUM_THREADS=1`、Python 3.12 / NumPy 2.3.5 / SciPy 1.17.0 / Matplotlib；脚本对 **ssgN 与 sgN 两种**方法各跑 4096 次，`quantiles.csv` 的 `q99` 列即文中四个 99 分位数。建议改为：

> We generate 4096 independent Gaussian sketches for each of ssgN and sgN at each $t$ with NumPy (`checks/moments.py`, Python 3.12, NumPy 2.3.5, \texttt{default\_rng(28643)}, one BLAS thread); the raw draws and quantiles are in `checks/moments.csv` and `checks/quantiles.csv`.

**B2 `\texttt{gn\_family}`, `\texttt{gn\_metrics}`, `\texttt{gn\_bounds}`。** 文中只给函数名，无扩展名、无路径、无"见补充材料"式指向；也没说明 `gn_bounds` 仅适用于列模式 sgN 的条件界（`matlab/README.md`）。建议写成 `\texttt{gn\_family.m}`, `\texttt{gn\_metrics.m}`, `\texttt{gn\_bounds.m}` 并指向补充材料目录；或统一改成"见补充材料 `reproducibility/`"。

**B3 "the fixed inputs are saved for replay" 与现有数据不匹配。** 包内的 `checks/fixture.mat`（32×64 矩阵）、`draws.csv`、`pilot.csv`、`replay.txt`、`independent.py` 全是**旧参数**：$r=32,n=64,k=5,s=8,t=12,24,48,63$，`default_rng(73129)`。`replay.txt` 的四行（t=12,24,48,63，误差 4.44e-16 量级）与 `pilot.csv` 的 $c_*$（2.7700, 3.8128, 2.2668, 1.0359）都与当前主表（$r=40,n=120,s=10,t=12,24,48,90,119$，$c_*=2.588,\ldots$）不同。若保留 "saved for replay"，必须说明保存的是哪一套输入、放在哪里，并提供与新表对应的输入。

**B4 图 `diagnostics.pdf` 的生成脚本/版本未交代，且新旧两份图不一致。** `checks/diagnostics.pdf` 的横轴是 12/24/48/63（旧参数，由 `moments.py` 生成）；交付目录 `v12_SIAM/diagnostics.pdf` 的横轴是 12/24/48/90/119（与当前主表一致，由 v8 阶段另一次重算得到）。文中未说明图由哪个脚本产生、两幅面板是否来自同一次计算。建议补一句图注或脚注说明面板 (a) 与 (b) 的数据来源。

**B5 试验次数口径不一致且未解释。** 主表段 "Across the $2560$ paired sgN draws"（$5\times512$）与下一段 "Over the four methods and all $2048$ paired trials"（$4\times512$，旧 pilot 的 4 个 $t$）相邻出现，两个数字没有交代关系；`checks/README.md` 说 `independent.py` "verifies the paired rank-k inequality on all 2048 sgN/psgN trials"，说明 2048 属旧参数那一组。建议各自定义清楚，或统一口径。

**B6 诊断量的定义缺失。** "normalized Gram defect"、"truncation defect"、前一段的 "the largest defect $\|EE^T-FF^T-LL^T-DD^T\|_F/\|A\|_F^2$" 中，只有最后一个给了公式；前两个对应 `gn_metrics.m` 的 `gram` 与 `truncDefect` 字段（均以 $\|A\|_F^2$ 归一），文中未定义。建议至少在首次出现处给出定义或指向补充材料。

**B7 分解验证段的做法与实现不符。** 文中说 "evaluate the orthogonal projectors independently using the singular vectors of $Z$ and $Y$"；`gn_metrics.m` 与 `checks/verify.py` 实际用的是 $Z$ 与 **secondary 三角因子 $R$**（`W=qrthin(z.Z*V(:,1:z.q))`，$V$ 来自 `svd(z.R)`），而不是 $Y$ 的奇异向量。建议改为 "using the singular vectors of $Z$ and of the secondary triangular factor"。

**B8 各小实验缺"哪个算法 / 哪个量 / 哪些参数"。** 逐条对照源码后，可补全如下（括号内为实际来源）：

| 文中句子 | 源码中的实际设定 |
|---|---|
| "take $A=I_4$, $J=(1,2,3)$ and the deterministic primary matrix $[e_1,e_2,e_4]$ in ssgN" | `checks/verify.py` 的 `A=eye(4); J=arange(3); O=A[:,[0,1,3]]`；$s=3$（$k=1,\ell=2$），$O$ 是 primary sketch；断言 $q=2,\ \|L\|_F^2=1,\ \|E[:,2]\|=1$。文中未给 $s,k,\ell$，且 "deterministic primary matrix" 非标准说法。 |
| "the matrices $[B,I_6]$ ... give squared error $6-d$" | `checks/verify.py`：`A=zeros((6,10)); A[:,4:]=eye(6); A[:d,:d]=eye(d)`。即 $[B,I_6]$ 是**矩阵 $A$ 本身**（6×10），$B$ 是 6×4；$s=3$，误差是 **sgN 的 $\|A-\widehat A\|_F^2$**。文中没说这是 $A$、没说算法、没说范数、没说截断前后，是全节最不具体的一句。 |
| "the prescribed sketches $H^{-1/2}Z_*$ for sgN and $A^TZ_*$ for ssgN" | `checks/verify.py` 的 `Z/np.sqrt(h)[:,None]` 与 `A.T@Z` 作为 primary 高斯矩阵的位置；$H$ 为 9×9（$r=s+1=9$），$n=18$。文中未给 $H$ 尺寸，也未说明 "prescribed sketches" 是 primary 高斯矩阵的指定取值。 |
| "the computed squared residuals agree with $1+4(1+\lambda^2)$" | `checks/verify.py`：`for lam in (1,10,100)`，`run(...,'sgN')`，断言 $\|D\|_F<10^{-10}$ 且 $\|E\|_F^2=1+4(1+\lambda^2)$。文中未说是 **sgN**、未说"agree with"的参照是 $D=0$ 时的精确残差公式。 |
| "spectral upper bounds of 0.9914, ..." | 未说明是哪个界（`gn_bounds.m` 的 `spectral`/`best2`）。 |
| "The two means refer to psgN and sgN" | 列名却是 $\|F\|_F^2$ 与 $\|E\|_F^2$：$F=A-AP$ 是两者共用的正交参考残差（psgN 的误差），$E=A-\widehat A$ 是 sgN 总残差。caption 应点明，否则读者会以为是两个不同量的比较。 |

**B9 "scaled by $\sqrt{n/t}$" 修饰对象漂移。** 语法上修饰 "the same ordered set $J$ of distinct columns"，实际被缩放的是 selector / sampled matrix（$S=\sqrt{n/t}\,[\text{coordinate columns}]$，即 $\sqrt{n/t}A(:,J)$），不是集合 $J$。建议 "with the column selector normalized by $\sqrt{n/t}$"。这与前文讨论过的"同一个词挂着两个对象"是同类问题。

---

## C. 冗杂 / 重复

- **C1** 通用设置段 "We first evaluate the width-$s$ product; a separate rank-$k$ result is obtained from thin QR factorizations of its two factors and the SVD of the resulting small core." 与 "A fixed-sample test of the conditional bounds" 段 "Before truncation the width-$s$ product is evaluated; a separate rank-$k$ result uses thin QR of its two factors and the SVD of the small core." 几乎逐字重复，保留其一。
- **C2** 通用设置段的 pair 共享 Gaussian 说明与 "What the controlled tests isolate" 段 "with the shared primary sketch fixed as described above" 重复。
- **C3** "What the controlled tests isolate" 整段与导语 "illustrate the identities and the constants derived above" 语义重叠（v12 已对开头段作过蓝色建议）。

---

## D. 数值复核（已逐项反算，均一致）

- $0.5986/0.3909=1.5313$，$0.3965/0.3963=1.0005$，与 "falls from 1.531 to 1.000" 一致。
- $b/c_*$ 前三行 $=4.835/2.588=1.868$、$6.186/2.936=2.107$、$9.537/4.635=2.058$，与 "nearly a factor of two" 一致。
- $1-8.9456/9.6490=7.29\%$，$8.9456/0.4509=19.84$，与 "about 7.3%"、"near twenty" 一致。
- 畸变列 $1.307\to0.725$ 在 $t=48$ 与 $t=90$ 之间越过 1，与 "crosses one between $t=48$ and $t=90$"、"below one only from $t=90$ onwards" 一致。
- 端点段：$\rho=1/\sqrt{1-0.6^2}=1.25$，与 "both ratios equal 1.25" 一致；$(R_F-1)/\varepsilon^2$ 的 0.500038 / 0.5000004 / 0.500000004 与 `checks/results.txt` 的 0.500037503125261 / 0.5000003750001198 / 0.5000000037477101 一致。
- 尾部段：`checks/quantiles.csv` 的 `q99` 列 = 1.848e6 / 1.336e4 / 1.417e3 / 92.5198，与文中四个约数一致；`theoryMean2` = inf / inf / 272 / 59.42857，与 "infinite for $t=8,9$"、"equals 272"、"$32+192/7\approx59.43$" 一致；矩阈值 $a<|j-s|+1$ 在 $t=10$ 给出 $a<3$，故二阶矩有限而四阶（方差）发散，与 "infinite variance" 一致。
- $\lceil0.99\cdot4096\rceil=4056$，与 "the order statistic of index" 一致。
- $A=I_8$ 的正文例子（tex 1136 行）用 \eqref{eq:identity-mean} 得 $4+4(8-6)/(6-4-1)=12$，与附录公式一致。

- **主表逐位复现**（本次新增 `section47/fixedpilot_replay.m` 实跑，MATLAB R2022a / `rng(20261222,'twister')`）：$c_*=2.587999/2.935960/4.635353/1.328553/1.012778$，$b=4.834813/6.186253/9.536519/2.203226/1.173152$，畸变 $5.423391/2.844838/1.307271/0.725324/0.267301$，$\text{Mean}\|F\|_F^2=0.390934/0.395149/0.398100/0.397946/0.396296$，$\text{Mean}\|E\|_F^2=0.598578/0.504343/0.450863/0.412963/0.396480$，SE、Weighted/Scalar 全与表中四位小数一致；谱均值 $0.103769/0.074604/0.064503/0.059274/0.055086$ 与谱上界 $0.991398/1.113758/2.435673/0.199163/0.113917$ 亦一致；最大 Gram defect $2.11\times10^{-16}$（$<2.2\times10^{-16}$）、最大 truncation defect $1.45\times10^{-16}$（$<1.5\times10^{-16}$）。**即文中主表及其后所有数值均可由交付脚本逐位重放。**

**结论：没有发现数值错误或数学错误；需要修的是复现信息的完整性、环境/来源的一致性（正文与补充材料 README 之间）、若干事实归属与段落重复。** 文中之所以让人疑惑，不是因为结果不可信，而是因为"谁用什么环境、哪个脚本、哪套输入算了哪一段"从未在文中或补充材料里说清楚。
