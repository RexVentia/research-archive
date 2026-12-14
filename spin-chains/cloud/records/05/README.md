# 边界淬火后局域对称性恢复的首次交叉与晚时排序

中英文全文使用相同的公式、编号、图和数据。直接阅读 paper-zh.pdf 或 paper-en.pdf。英文题目为 *First crossings and late-time ordering in symmetry restoration after a boundary quench*。

## 投稿源文件

paper-en.tex 和 paper-zh.tex 是两个排版入口。paper-body.tex 是主文档。bulk-xx.tex、bulk-xxx.tex、bulk-certificate.tex 和 observables.tex 是由主文档引入的双向链、残差证明及观测量小节。figures/ 中的两幅矢量图可单独提交。使用带 fontspec、unicode-math、amsmath、amsthm、booktabs、caption、geometry、graphicx、placeins、xcolor、hyperref 的 XeLaTeX，例如在解压目录运行下列命令。中文字体为 Noto Serif CJK SC 和 Noto Sans CJK SC，另需 Latin Modern 和 DejaVu Sans Mono。

~~~sh
xelatex paper-en.tex
xelatex paper-en.tex
xelatex paper-zh.tex
xelatex paper-zh.tex
~~~

本稿采用通用、未署名的理论物理期刊格式。投稿作者须补入真实作者、单位和通讯信息，按照选定期刊填写作者贡献、资助及利益冲突的实际情况。两种语言的正文均包含生成式人工智能使用说明。作者信息可在 paper-body.tex 的标题下注释处添加。

## 计算与数据

复核环境为 Python 3.12。依赖版本列在 requirements.txt。以下命令均从本目录运行。熵采用自然对数，无量纲时间为 θ=Jt。相互作用链的距离 d 从纵场所在格点起算，半无限链的场在端点，双向链的场在原点。

~~~sh
python -m pip install -r requirements.txt
python baseline/quantum_study.py
python code/global_threshold.py
python baseline/optimize_packet.py
python baseline/finite_optimum.py
python code/figures.py
python code/passage_check.py
python code/xxx_certificate.py
python code/xxx_crosscheck.py
python code/xxx_bulk_certificate.py
python code/xxx_bulk_certificate.py --half-line
python code/xxx_bulk_crosscheck.py
python code/xxx_bulk_crosscheck.py --half-line
python code/observable_check.py
~~~

| 正文结果 | 对应文件 | 复算方式 |
|---|---|---|
| 定理 1 与图 1 的阈值 | baseline/results/thresholds.csv、data/threshold_certificate.csv | 在 ln(1/x) 坐标上求根。小于 \(10^{-4}\) 的区间用显式余项界，其余区间用单调性和向外舍入区间算术。 |
| 图 1 的有限区块首次交叉与表 1 的最优编码 | baseline/results/finite_blocks.csv、finite_optimum.csv、finite_optimal_states.csv（同目录） | 镜像传播子与独立离散正弦谱演化，保留前序时间网格的下界检查。最优时间为浮点数值。 |
| 图 2 与定理 2 的固定区块包络 | data/fixed_block_crosscheck.csv、data/fixed_block_envelope.csv | 直接动量积分、镜像传播子、贝塞尔导数闭式三种方法分别核对。CSV 中 r=0 和 1 分别表示单格和三格编码。 |
| 固定三格区块的首末通过 | data/passage_check.csv | 以解析晚时上界确定搜索上限，两种网格独立求根。该表是数值检验，首末通过的渐近定理由正文证明。 |
| 表 2 的半无限 XXX 链符号 | data/xxx_halfline_certificate.csv | 14 格、192 阶矩阵指数多项式、整数振幅、有理数熵界，并叠加半无限链截断误差。上下界均向外取整。 |
| XXX 链独立核验 | data/xxx_independent_propagation.csv | 独立构造 14 自旋稀疏哈密顿量，以矩阵指数作用于两种初态后取偏迹。 |
| 两种无限几何的 XXX 符号和表 3 | data/xxx_bulk_certificate.csv、data/xxx_extended_halfline.csv | 分段时间多项式、向外舍入与全空间残差界。双向链认证 25 项，半无限链另给 15 项。CSV 中的 state_error 为归一化前态向量误差上界，gap_error 已计入归一化和两次制备的熵误差。 |
| 两种 XXX 几何的独立数值复核 | data/xxx_bulk_crosscheck.csv、data/xxx_extended_halfline_crosscheck.csv | 在原始自旋基底对 19 格开链的中央场、端点场分别做稀疏矩阵指数传播。两种几何的 25 项、15 项数值均落入相应的无限链区间。 |
| 双向 XX 与观测量 | data/xx_bulk_envelope.csv、data/observable_check.csv | 贝塞尔包络及 85 位精度的直接密度矩阵对角化，列出交叉处与偏离阈值一半时的不同信号。 |
| 原研究稿的有限链对照 | baseline/results/xxx18*.csv、baseline/tilted*.csv | 保留原有 10、14、16、18 格结果。18 格整段演化可用下列可选命令复算。 |

~~~sh
python baseline/interacting.py
python baseline/interacting.py --steps 16
~~~

两条命令的时间间隔分别为 1/8 和 1/16，比有理数验证所需的计算量更大。整数证据独立于这些既有轨迹。SHA256SUMS.txt 可用于核对压缩包内各项文件。

## Reproduction notes

Compile either language twice with XeLaTeX using the commands above. The Python commands regenerate the entropy root, the first two figures, finite-block optima, first and last passages, and the sign enclosures in both infinite geometries. The sign certificate uses arbitrary-precision integers and rational bounds for square roots and logarithms. The separate sparse propagation is a numerical cross-check. In the XX tables, the legacy column “order” is the sine power \(2r+1\), and T3 and T7 denote the ballistic coefficients with speed-tail exponents 3 and 7. The half-line field is at the end, and the full-line field is at the origin. Distance counts bonds away from the field. The 18-site data are retained finite-chain reference runs. The 14-site certificate establishes the original half-line signs at distances one to three. For distances through eight on the half-line and for the two-sided infinite line, rerun code/xxx_bulk_certificate.py with the corresponding option above. The reported infinite-system errors come from integrating the residual on all retained and discarded configurations. Separate 19-site calculations in the original spin basis land in all 25 full-line and 15 half-line enclosures.

## 审稿意见与公式复制

审稿答复与公式核对.md 逐项写明采纳、更正和保留原值的理由。中文公式校读.txt 按源稿导出，公式以 LaTeX 线性写法保留上下标。重新编译中文 PDF 后，可用 `python code/copy_text.py` 根据最新交叉引用重建该文本。

## 联合通过律与相互作用远端修订

第 3.3、5.4、5.5 节和附录 D、E 已并入两种语言的源稿。完整补充数据与复算入口见 [research/README.md](research/README.md)。其中包括第 1 至 27 格的原始见证索引和生成图 3 的脚本。研究路线图及其可编辑源文件在 roadmap/。单独的 JSTAT_submission.zip 是保持期刊排版的英文源稿。
