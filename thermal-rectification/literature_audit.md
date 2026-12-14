# 双段热整流器的优先权核查记录

核查日期为 2026 年 11 月 26 日。核查对象为常截面、无侧向热损失、理想接触、一维稳态傅里叶导热的两段串联材料。比较长度优化时，两热浴和两条局部热导率曲线固定。比较材料设计时，固定两材料的温区平均值、上半区和下半区积分及幅值范围。这些量决定什么构成“同一个结果”。

## 已公开的结果和最接近的命题

| 记录与核到的位置 | 原工作的对象 | 与本文的关系 |
|---|---|---|
| Lv C（正文署名 Lyu），2026-09-17，Research Square v1，定理 3.1、4.1、推论 4.2、第 5.1 节式 (20)—(22) | 固定整套材料曲线限制所有可容许几何。热导率之比相对一阈值单次交叉时，匹配双段实现上界。比值单调是充分条件。另有多材料交替温区构造。 | 单调比值保证匹配最优、四个温区交替已有先例。其材料库下的全几何界使用完整曲线。本文定理 1 跨不同材料对仅固定 R₀ 和相对几何。定理 3 在相同半区积分和幅值限制下保持全区间最优恒值。本文从式 (21) 另行推出 C/A 双段的全局峰 9/7。 [原文 PDF](https://assets-eu.researchsquare.com/files/rs-11058050/v1_covered_261361c7-f881-49a0-9318-87ccbbf59bbb.pdf) |
| Shih 等，2015，期刊全文第 6 页 Nonlinear Thermal Rectifiers 段 (a)—(i)、图 4，另查式 (25)、(29) | 由各段内两方向温度场的点态排序论证最优时界温重合。线性器件上限 3 与非线性导热率极值界另行建立。 | 等温命题与幅值性能界均有先例。设定材料曲线后，非线性证明中期望的温序并非全长比值最优的必要条件。本文第 2 节用光滑曲线分离两个条件。 [期刊全文](https://www.nature.com/articles/srep12677.pdf) |
| Huang 与 Liao，2024，臺大典藏摘要、期刊亮点、引言、第 2 节起始段、材料应用、图 9 与结论预览 | 摘要称不同方向等界温是任意温变热导率下的充分条件。应用涉及通过改变石墨烯纳米网几何来改变有效热导率。 | 固定物性的长度反例可检验上述概括的普适解释。第 2.2 节在应用段被明确关联到一段近恒定物性。图 9 固定两段等长、冷热端温差 100 K，改变平均温度。结论同时提到长度比和孔隙尺寸。完整推导未逐式取得，文中也未对具体纳米器件的结果作否定。 [臺大记录](https://scholars.lib.ntu.edu.tw/entities/publication/4631827e-4746-4c5b-b604-fb4b77001488) · [期刊预览](https://www.sciencedirect.com/science/article/abs/pii/S1359431124005246) |
| Wang、Zheng 与 Wang，2025，摘要、出版预览及公开图 1—4 的图注 | 摘要定义正反热流比，并称等界温可取得最大值。图注涉及热导率曲线面积、不同阶数函数、氧化镓材料与器件仿真。 | 对任意曲线的概括与本文直接相关。公开图注足以辨认算例，无法据此重建全部证明假设。首页明确提到在线补充材料。图 2 的操作温区可变，图 4 同时研究冷端温度与温差变化。完整内文和补充材料仍待核对。 [DOI](https://doi.org/10.1088/1361-648X/ae05e0) · [摘要与图注](https://www.researchgate.net/publication/395411889_Generalized_thermal_rectifier_model_with_optimal_thermal_rectification_ratio_and_its_application_to_Ga2O3-based_semiconductors) |
| Kang、Yang 与 Urban，2018，作者接收稿表 I—II、式 (9)—(11)、图 3—5 | 用相变温区分情形求解双段异质结。图 3 联合扫描长度比与热偏置。图 4 在给定长度比下给出热偏置、相变温度的平台，图 5 取两条分相曲线交点优化长度比。 | 分相区求解、阶梯材料和平台均有先例。本文定理 3 的区间自变量为长度比，材料满足半区积分和幅值约束，证明全类最优的恒定值。 [接收稿全文](https://link.aps.org/accepted/10.1103/PhysRevApplied.10.024034) |
| Zhang、Tong、Lin 等，2021，期刊摘要 | 掺铁硫化镍与氧化铝热二极管的实验证明长度比、冷端温度和相变陡峭程度均可影响性能。 | 长度比影响器件性能已有实验依据。本文式 (11)—(13) 针对允许独立幅值的材料类，精确给出区间内的保证值与允许的最大尺寸偏差。[出版社](https://doi.org/10.1103/PhysRevApplied.16.014031) |
| Yang 等，2018，期刊摘要及图示概述。Kobayashi，2020，期刊正文与函数族分析 | 二者分别计算不同阶数或指定类型温变热导率的性能，并使用各自的整流系数。 | 设计材料曲线以提高整流已有相关成果。不同归一化下的极值数字需通过热流定义转换。本文定理 1 固定匹配整流比和相对长度比，定理 2 明确固定幅值与半区积分。 [Yang 等](https://doi.org/10.1103/PhysRevE.98.042131) · [Kobayashi 全文](https://tsukuba.repo.nii.ac.jp/record/2005066/files/PRE_102-3.pdf) |
| Peyrard，2006，全文图 4。Dames，2009，公开摘要。Naso、Vuk 与 Zullo，2019，正文引言及第 2 节 | 分别讨论通过导热率选材构造整流器、幂律近似的小温差匹配，以及给定材料成分关系时沿空间改变成分和几何。 | 本文沿用稳态傅里叶方程与材料选择背景。其条件性能界与长度容差定理使用不同的固定量。 [Peyrard 全文](https://perso.ens-lyon.fr/michel.peyrard/ARTICLES/eplrectif.pdf) · [Dames](https://doi.org/10.1115/1.3089552) · [Naso 等](https://doi.org/10.1016/j.ijheatmasstransfer.2019.118520) |
| 赵建宁等，2020，正文模型和算例 | 同时考虑几何、温变热导率与界面接触热阻。 | 本文的界温连续性依赖理想接触。铜硅算例的物性误差界不含样件接触热阻。 [全文记录](https://doi.org/10.7498/aps.69.20191409) |
| McShane，1934，实值 Lipschitz 延拓 | 节点值与斜率限制可给出函数的点值上下包络。 | 定理 2 用到这一经典构造。热输运中的逐点最优性还需要证明同一对累积包络提高正向热流、降低反向热流。 [原文 DOI](https://doi.org/10.1090/S0002-9904-1934-05978-0) · [公式与出处](https://mathworld.wolfram.com/LipschitzExtensionProblem.html) |

**前稿辅助来源的复查。** 前稿曾收录一项臺大学位论文。2026 年 11 月 26 日通过典藏入口重查时未取得可独立核验的题录，因此将这条记录移出正式参考文献。石墨烯纳米网格算例的变量现直接依据 Huang 与 Liao 的期刊论文及作者机构所列摘要。第 2 节完整假设仍待逐式核对。[前稿典藏定位](https://tdr.lib.ntu.edu.tw/handle/123456789/87270) · [臺大期刊记录](https://scholars.lib.ntu.edu.tw/entities/publication/4631827e-4746-4c5b-b604-fb4b77001488) · [期刊预览](https://www.sciencedirect.com/science/article/abs/pii/S1359431124005246)

**局部最优的核查。** 另检索了双段长度比曲线的多峰、局部最大及恒定单段导热率。相变材料文献亦讨论随热偏置的局部峰。本文附录 B 固定两端热浴、一对材料，证明在 [2/3, 3/2] 内只有匹配长度为最优，全长比域却有更高峰值。其温度重参数化给出一段严格恒定的物性。上述证据支持对无附加条件固定物性命题的反例；两篇期刊论文各自证明的剩余条件仍未知。

## 任意长度区间与独立加工误差的补充核查

热浴固定、半温区的积分分别固定，可在给定上下界内改变两条温变热导率。正文式 (9) 求此类所有设计在每一长度比上的上界。式 (10) 证明在同侧等值端点对应的两个温区中分别取平均，可令两方向热流具有相同的长度因子。定理 3 因而能用同一对材料在整个目标区间达到最高可保证值，并给出该分支全部可行长度。在允许两段各自发生独立尺寸偏差时，式 (13) 还给出可实现目标的最大公差。对于任意其他材料、固定实测物性、热浴扰动或非理想接触，需要重新界定可行集。

Lv 预印本定理 6.2 已对指定三材料六层器件，在物性、层长和接触电阻扰动下证明相对两材料竞争类的严格优势，式 (34) 明确允许各层长度误差不相抵。其结论覆盖的扰动类型更多。本文在双段理想模型中进一步比较所有符合积分和幅值约束的材料，推出最优性能恒值以及目标性能下的完整允许长度区间。与 Kang 图 3—5 和 Zhang 等实物结果一起，这些资料表明，几何优化、性能平台和尺寸扰动的验证均有直接先例。候选贡献限定在上述同一组约束、优化问题和闭式构造。[Lv 定理 6.2（PDF 第 10 页，含封面）](https://assets-eu.researchsquare.com/files/rs-11058050/v1_covered_261361c7-f881-49a0-9318-87ccbbf59bbb.pdf) · [Kang 等作者接收稿](https://link.aps.org/accepted/10.1103/PhysRevApplied.10.024034) · [Zhang 等期刊摘要](https://doi.org/10.1103/PhysRevApplied.16.014031)

数值复核使用 22 对有理幅值和 198 个目标区间，覆盖单段幅值为零、两段均恒定、两种切换顺序、峰值平台缩为一点、左侧分支、跨匹配区间与单点区间。累计比对 3 692 个事件或区间内的长度值，另检查 456 个物性平均值不同的有量纲热流状态。固定材料窗口以解析证明为依据，抽查计数用于检出实现错误。

## 可复查的检索方法

使用公开学术网页、出版社及大学机构典藏、PubMed 与 arXiv 全文检索。以 Shih、Huang、Wang 论文的题名与 DOI 定位，检查公开引用、被引用线索、预览和可取得的全文，并用下列概念组合追查。另检索作者稿、学位论文、订正及评论。索引覆盖不完整，记录中的“未见等价结果”只适用于此次检索。

| 核查的问题 | 代表性检索词 |
|---|---|
| 等温充分条件及反例 | two-segment thermal rectifier / equal interface temperatures / optimal length ratio / unequal junction temperatures / counterexample / monotonic conductivity ratio |
| 两条条件性能界 | thermal rectifier / sharp upper bound / matched length ratio / fixed material pair / arbitrary temperature-dependent conductivity |
| 材料设计及恒定最优值 | thermal rectification / length-ratio tolerance / constant rectification plateau / robust optimization / maximin / step-function conductivity |
| 反推几何与尺寸扰动 | bilayer thermal rectifier / length ratio plateau / geometry tolerance / independent layer dimensions / robust optimal conductivity / constant rectification across a range of length ratios |
| 中文资料与相邻模型 | 双段热整流 / 界面温度相等 / 长度比 / 最优 / 反例 / 接触热阻 / 热导率曲线 / 相变温差平台 |

判据为逐项比对所固定的物性、约束、整流指标、优化自变量和结论的量词。在所核公开材料中，未发现同时具有正文式 (4) 两端可逼近界的等价结果。Lv 定理 3.1 对固定材料全几何成立。另未发现与定理 3 同约束、同自变量、同最优恒值及达到该值的构造。对式 (3) 的独立推导足以用于正文，检索尚不能判定该微分恒等式的历史优先权。对分段表格算法也只主张本文给出的候选集合与证明。

## 输入数据的核对

NIST 无氧高导铜 RRR = 300 列中，系数按 a 至 i 依次为 1.357、0.3981、2.669、−0.1346、−0.6683、0.01342、0.05773、0.0002147、0。与 rectifier.py 中按分子、分母分别排列的系数一致。适用温区 4—300 K，1% 是拟合对其所用数据的误差。[NIST 铜物性表](https://trc.nist.gov/cryogenics/materials/OFHC%20Copper/OFHC_Copper_rev1.htm)

Ho、Powell 与 Liley 原表印刷页 395、PDF 第 117 页给出高纯硅热导率，单位为 W/(cm·K)。已将原页所列 4—300 K 的 35 个节点与 silicon.csv 对照。例如 15 K 对应 41.6、25 K 对应 51.3、273.2 K 对应 1.68。换算至 W/(m·K) 需乘 100。原页说明 300 K 以下是典型值，两种插值均使用这一组节点。[原表第 117 页](https://srd.nist.gov/jpcrdreprint/1.3253100.pdf#page=117)
