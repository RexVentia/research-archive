# 边界淬火研究短报与原倾角推进资料

## 两份报告

随本包对外提供两份独立 PDF。稀薄极限是相同哈密顿量、改变初态的定理。原倾角报告研究的是另一组不能调整的原始参数。两个报告的可编辑 Markdown 和绘图脚本分别在 late-paper/、main-report/ 中。late-paper/figure.py 使用 SciPy 三对角矩阵对图中解析曲线进行了独立复算。

## 快速检验

- 原倾角四时刻界、3.02 的真实熵差界：阅读 primary-now/four-times.md，运行 python primary-now/check_four_times.py。整数能量矩使用 NumPy 的 object 数组，投影计算使用 SymPy。
- 原倾角任意晚时的端点刚性、局域输运判据与长度增长：阅读 mainproof/endpoint-rigidity.md，运行 python mainproof/moments.py 和 python mainproof/check_local_algebra.py。边界失配向外传播的加强证明见 boundary-new/shortest-path.md。
- 低能谱权重排序：latebound/low_energy.md 及 python latebound/verify_edge.py。
- 稀薄反转区与一致剖面：dilute-new/dilute-sector-proof.md。dilute-new/verification.md 推导有限时例子的半线误差。运行 python dilute-new/check_finite_pair.py 以及 python dilute-new/check_contacts.py，前者不依赖任何旧的轨迹。另附 N=15 的独立检验表，格号从 0 起。
- 理想门电路的移动右端界、全态分裂误差障碍：primary-now/moving-boundary.md 与 primary-now/split-obstruction.md，均有配套 .py 和 .csv。primary-now/shadow-charge.md 给出理想双程扫描精确守恒的哈密顿量，改变仅在前两格。primary-now/check_split_coefficients.py 从门多项式直接核对第 24 格证书所用对称扫描生成元的低阶系数。
- 时间 200 的单格熵裕量及反例：sharp200/README.md。local200/README.md 给出精确连续演化的五时间单位转移证明及可复现候选态。实、虚时间的谱结果和指定参考态的后段验证均不等同于原轨道时间 200 的符号证明。
- 两份真实倾角的壳层序、逐格首次负序和续算：work24/README.md 给出依赖、精度假设及运行顺序。work24/tube/continuous.csv 每一行对应一个完整的有理时间单元。完整原始时间标签按各文件中的记号读取。θ120 的高秩张量保留以便续算。d=24 的实际判号来自 work24/sharp_targets.csv、work24/sharp_windows.csv、work24/split_note.md，不依赖较高秩桥接的试验。latebound/d25-note.md 量化第 25 格单一双副本观测还欠缺的余量。

## 复用此前的轨迹

本包中的无浮点谱证书和稀薄短报的计算均可独立运行。复核原倾角长时矩阵积态、其父格上界和原九组基准中心时，先将上一次的 Boundary_Quench_Evidence.zip 解压到与本包相同的顶层目录。原始源目录 next-certs/ 和 next-geo/ 将与本包中的 work24/、local200/ 并列。此前归档及主报告可从下列位置取得。

参见本库第 25 号研究包。

部分长时重构检验需单线程标准 IEEE 浮点、NumPy、SciPy；几何和熵界随后使用外向算术。复跑所有轨迹的时间明显长于直接从归档数据检查区间。根目录 SHA256SUMS 记录本轮文件逐项摘要。

相关文献中，Vanicat、Zadnik、Prosen 的 Integrable Trotterization: Local Conservation Laws and Boundary Driving 讨论 XXX 链可积步进的守恒律（Phys. Rev. Lett. 121, 030606，DOI 10.1103/PhysRevLett.121.030606）。本包对指定双向门序和边界场给出直接的局部算符恒等式。稀薄短报的参考文献列在 PDF 末页。
