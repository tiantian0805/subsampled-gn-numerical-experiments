# gN family · v7 复现实验

全部源文件采用 MATLAB R2022a 可用的基础语法编写。建议解压后保留 matlab 和 checks 两个同级文件夹。在 MATLAB 中进入 matlab 目录。

~~~matlab
gn_selftest
run_all('quick')
run_all('paper')
~~~

quick 是小规模流程检查，仍会回放论文表格。paper 使用完整参数，输出分别写入当前目录的 results_quick 和 results_paper。第二次使用相同目录会改写同名结果，可用 run_all('paper', 'my_results') 指定新目录。运行后请保留 config.mat 和终端信息。写硬件计时结论前还需记录 CPU、线程、内存、BLAS 和 MATLAB 版本。

本包的 MATLAB 文件经过结构检查，当前环境没有 MATLAB 或 Octave，尚未执行 MATLAB 代码。论文新增的实算值来自 checks 中的独立 Python 程序。端点和重尾复现实验使用新的 MATLAB 随机序列。只要求固定输入的 replay 表在舍入范围内一致。

## 算法入口

~~~matlab
rng(12,'twister')
A = randn(60,120);
k=5; ell=3; t=25; s=k+ell;
J=randperm(size(A,2),t);
O0=randn(size(A,2),s); Op=randn(t,s);
[L0,V0,z0]=gN(A,k,ell,'col',O0);
[Lp,Vp,zp]=psgN(A,k,ell,t,'col',J,Op);
[Ls,Vs,zs]=ssgN(A,k,ell,t,'col',J,O0);
[L,V,z]=sgN(A,k,ell,t,'col',J,Op);
[U,S,W]=small_svd(L,V,k);
metrics=gn_metrics(A,L,V,z,k);
bounds=gn_bounds(A,J,k,ell);
~~~

- L*V' 是截断前的乘积，U*S*W' 是秩至多为 k 的结果。gn_family.m 是四个入口共用的实现。没有用简化后的正交投影取代算法中的二次 QR 和伪逆回代。
- auto 对宽矩阵和方阵选 col，对高矩阵选 row。gN 原文允许指定方向，封装默认用相同形状规则。row 对 A' 执行列模式并交换输出因子，传入 J 时给原矩阵行号。诊断信息 z 中的 Phi、Psi、R、Z 均为工作坐标中的量。
- 对 gN 和 ssgN，Omega 的行数等于工作矩阵的列数。对 psgN 和 sgN，行数等于 t。J 为一组无重复的 MATLAB 下标，保留顺序。列选择归一化为 sqrt(n/t)，n 是工作矩阵的列数。sgN 的同一份采样矩阵用于两个阶段。
- QR 固定保留 s 列。若要重现秩亏情形，成对的两个算法须使用同一 QR 实现。默认核容差为 s*eps(norm(R,2))。最后一个可选参数 rtol 指定相对于最大核奇异值的容差。改变阈值会改变拟合，尤其在非常病态时。精确 Moore–Penrose 理论与有限精度实现须分开解读。
- gn_metrics 支持两种方向。gn_bounds 专用于列模式 sgN 的条件界，行模式传入 A'。在 d<=s 时返回精确残差的范数平方，cstar 留空。若给出可选 V 和 sg，它们需来自工作矩阵同一紧 SVD，按降序排列。使用全矩阵 SVD 和特征值的诊断不进入算法计时。

## 对应关系

|输出|内容|
|---|---|
|replay.csv、pilot_ratios.csv|固定 32×64 矩阵、同一排列和 4×512 个已保存的主草图，核对英文表格。|
|endpoint.csv、endpoint.png|method 1 为 sgN，2 为 ssgN。draw 0 是达到等号的指定构造，其余为独立高斯样本。记录谱比、Frobenius 比、二阶项和上界。|
|ranks.csv、separation.csv|秩亏边界、最后一行的确定性插值反例、环境因子与受限因子的分离。|
|sweep.csv、bounds.csv、sweep.png|跨越 t=r 的嵌套列集，先保存每次结果，再按 t 汇总。不同列集下的单次误差不能与条件均值界作逐样本比较。|
|moments.csv、quantiles.csv、diagnostics.png|I40 的右尾，经验分位数采用排序后向上取整。理论均值无穷时表中样本均值为 NaN。图左侧复用固定输入，右侧独立抽样。|
|comparison.csv|panel 1 为共同宽度，panel 2 为近似等全乘积预算。每个方法先预热，计时排除随机输入生成和诊断，包含采样提取和输出因子，另计截断。|

sweep 的 F2、L2、D2、E2 表示平方 Frobenius 能量，rawSpec 和 rankSpec 为相对谱误差。gram 和 pyth 以输入平方 Frobenius 范数归一。rankShare 和 obliqueShare 是不同的误差占比。缺少有效分母时保留 NaN。数值上 h 和 q 采用各自的尺度判断，接近秩切换点应同时查看容差、最小奇异值与分解缺陷。

## 比较方法及工作量

benchmark 中的 gN、psgN、ssgN、sgN 对应算法 3-2 至 3-5。rSVD0 对应算法 2-1，rSVD1 增加一次重正交化的幂迭代。GN 对应算法 2-2 的三角求解，主宽度用 h 表示，原算法的参数 k 在此作为宽度传入。GNrc 为算法 3-1 的第一种 QR 选择。threeView 为匹配起点的三视角未截断乘积。RRSVD、Rsub 用右基、左基和小核 SVD，Rsub 在原矩阵上抽 min(t,m) 行。若要比较相同采样比例，须另行匹配抽取的行列比例。SGNtol 是明确给出相对阈值的 GN 对照，singleQR 是用两个草图完成的 QR 最小二乘基线，二者均不宣称复现特定软件包的稳定化与数据流实现。

fullUnits 表示按列宽加权的全矩阵乘积数，sampleUnits 为采样块的同类计数。Rsub 需用行块维度核算实际成本。此表不能替代峰值内存、实际 I/O 或真实单遍流式实现的测量。约束最小宽度为 k+2，因此四乘积方法可能超出标称预算。算力允许时建议独立重复计时并报告中位数。

## 原实验的辅助入口

~~~matlab
A = legacy_matrix(1000,400,2,91);
T = application_trial(A,30,10,100,517,'auto','cur');
Tmatrix = application_trial(A,30,10,100,517,'auto','matrix');
% For a supplied grayscale image X converted to double in [0,1]:
% Timage = application_trial(X,80,2,300,517,'auto','image');
~~~

legacy_matrix 允许改为原稿尺寸。原 v7 没有提供精确的稀疏非零值分布和归一化，故这里明确采用固定支持数、独立高斯非零值与列归一化，返回稠密矩阵。示例不代表原图底层数据。gn_cur 按算法 5-1 用全局 DEIM 和 C^dagger*A*R^dagger。application_trial 每次返回五种方法的一次成对试验，建议用不同种子重复至少 20 次。图像新版协议按峰值 1、无裁剪、SSIM 半径 1.5。若没有图像处理工具箱，SSIM 输出为 NaN。请勿将这些约定倒推为原有图像实验的实际设置。
