# 半无限 XXX 链：本轮证明与复算说明

使用原边界交换强度、自然对数及无量纲时间。原倾角固定为 A 的 1/2、B 的 1/4。邻近制备与相同能量的其他制备各自写在独立说明中。以下命令均从解压目录执行，使用 Python、NumPy、SciPy、SymPy。大步时演为可重现的候选张量生成器。决定符号的包络包含前一轮标准 IEEE 二进制浮点重构模型下的单门误差；最终判号用向外取整的算术。无需重新做所有 SVD 即可检查随附记录。所有哈希的对象是实际文件内容。

## 原固定倾角

- `next-certs/continuation/README.md` 说明长轨迹续算、时间平移 Gram 矩阵、整段早期正号证明及 θ=200 精度要求。
- `next-geo/reflection.md` 给出半线与有限开链单格的双程误差界及首项，`next-geo/echo.py` 给有理数计算工具，`next-geo/jet.py` 给独立的有限长度回归检验。
- `next-certs/continuation/prefix_summary.csv` 是基础连续正号区间。它给出的只是早期下界。更精细的逐段验证见 `next-geo/combined_prefix.csv` 以及同目录内本轮追加的证明和表。每份表都须与此前连续成立的区间拼接；含零的区间不能判号。
- `next-certs/continuation/restart.py` 记录从 θ=50 的 N=72 积态延长到 N=114、保留键维 58(A)/48(B) 的演化。两种制备在新段的原始读数、残差以及 θ=100 快照均随附，可用于后续推进。两套 θ=50 文件名里的 48 是起始快照的保留维数。早期数据在 `next-certs/next-shell`、`next-certs/next-distance` 和 `next-certs/shortpaper-d15`。
- 核验 θ=200 的条件预算，可依次运行 `python next-certs/continuation/accuracy_budget.py` 和 `python next-certs/continuation/fidelity_budget.py`。原有九组轨迹只作数值中心。决定有限尺寸误差时可运行 `PYTHONPATH=next-geo python -c "from echo import product_bound,F; print(float(product_bound(180,27,200,F(1,2))))"`。新判号必须同时控制时间分裂及张量误差。
- `next-phase/proof.md` 证明对任何相干大小都成立的两量比较判据，`python next-phase/phase_order.py next-certs` 重算三个原倾角的例子。`next-motion/proof.md` 证明共同去极化下的单交叉规则，`python next-motion/depolarization.py next-certs --scan` 复算有限时间的例子。两个读出通道有不同含义。另运行 `python next-phase/integer_check.py` 可完全用整数及有理数独立核验第 0 格的实例，无需载入张量轨迹。

- `next-truncation/local-compression.md` 给出原交换门下的小丢弃权重反例，以及基于逐门位置和时间估计局域读出误差的公式。

## 解析分支

- `next-analytic/dilute.md` 给出同一边界哈密顿量下，另一族倾角的远、晚时空反转区域。边界镜像公式可用 `python next-analytic/check_images.py` 作有限链数值交叉验证。正文定理依赖解析误差估计。
- `next-edge/boundary_ladder.md` 给出同一哈密顿量的显式边界束缚态、相同能量的不同排序实例，以及界面拼接逼近中的谱权重估计。`next-front/surface-pole-response.md` 为单空穴机制提供独立推导。
- `next-front/entanglement-summability.md` 证明有限交换能状态的全链双格负性四次可和界。结论是固定时刻的空间限制。

## 本次最直接的核验

运行 `OPENBLAS_NUM_THREADS=1 python next-certs/continuation/standalone_checks.py` 重算 d=23 在 94.5、97、97.5 的端点区间，或 `python next-certs/continuation/common_window.py` 重算闭时间窗。第 20 格见证量与真实熵序的首达分离由 `next-certs/continuation/m_direct.csv` 和 `witness_separation.csv` 给出。要复核最终连续正号截止点，先用 `merge_prefix.py` 合并基础格拉姆单元，再在 `next-geo` 内检查 `combined_prefix.csv` 与 `signed_prefix.csv` 的相接端点。所有边界编号从 0 起算。d=23 的高精度节点需使用 `standalone_checks.py` 指定的分片数；粗分片表可能含零。
