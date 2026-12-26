# gN 论文 v7 英文修订工作稿

主文件为 gN_v7_revised.tex。将本目录完整解压到同一路径后用 pdfLaTeX 编译两到三次，无需 BibTeX。参考文献已嵌入。主文件使用 article 类与可移植的伪代码排版，稿件尚未套用期刊投稿模板。

~~~sh
pdflatex -halt-on-error gN_v7_revised.tex
pdflatex -halt-on-error gN_v7_revised.tex
pdflatex -halt-on-error gN_v7_revised.tex
~~~

## 三个导言区开关

- 默认 \originaltextfalse 显示新摘要与结论。将该行改为 \originaltexttrue 可切换到 v7 旧文。原文已经逐字保留在主文件内，同时另存为 original_abstract.tex 与 original_conclusion.tex。无需替换原始上传件。
- 默认 \protocolfalse 只报告已有历史结果与已实际执行的新增实验。改为 \protocoltrue 可查看扩展 MATLAB 实验设计，复核实际运行环境和试验结果后再写入正式投稿稿件。
- 默认 \archivalfalse 隐藏旧图 8。其上排基准与所列奇异值不一致。改为 \archivaltrue 仅用于审阅该图。

新摘要、新结论、可直接使用的新增实验段和补充实验方案另存为 new_abstract.tex、new_conclusion.tex、new_experiments.tex、extended_protocol.tex。主文件已内嵌这些内容，单独修改片段不会自动同步。单独移植新实验段到原稿时需要把 diagnostics.pdf 放在 TeX 可搜索的图形目录，若采用原稿的 [H] 图环境也需 float 宏包。

## 图号与复核

新增图 1 来自数值复核包中的 Python 数据。旧图 1 至 7 在修订稿中为图 2 至 8。legacy1.pdf 至 legacy8.pdf 为从上传 v7 PDF 原页截取的对应图形，没有改写图中的数值、图例或横轴。原始 EPS、图片源数据和历史试验日志不在上传件内。旧图的 gNc、sgNc 等标注和图 1 横轴仍须在原绘图程序中统一。图 8 的上排不建议恢复到投稿稿中，直至重新核验真实谱和试验资料。

## 修改范围

保留四个核心算法的输入分支、两次 QR 和最终伪逆乘积。精简长篇背景和重复引理，修复秩亏插值、样本复用消项、最优性量词、逆矩与尾界，新增成对截断比较，重排附录 A 至 C。SISC 的投稿决定和硬件实测性能均不由这些修改保证。保留原作者、单位与致谢，该工作副本供作者最后核准。
