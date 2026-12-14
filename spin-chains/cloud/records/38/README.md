# 半无限 XXX 链的远端反转与时间持续性

对应研究增补《远端反转能维持多久？》，2026-12-02。场点为 0，原始积态的激发概率分别为 1/2 和 1/4，所有熵以 nat 计。论文源文件在 paper/note.tex，主图在同一目录。

## 复算

在本目录运行以下命令。建议 Python 3.11 或以上，并安装 NumPy、SciPy、SymPy 与 mpmath。重画图另需 Matplotlib。标准数值环境取 IEEE 就近舍入，不启用 fast-math。脚本会重新计算有限轨迹的误差、半线熵包络和时间覆盖，并检查关键结果。

```sh
python replay.py
```

默认从包内两条新生成的 80 格原始读数、归档的历史读数和两个 114 格态的前缀张量开始。若要从初始积态重新生成这两条 80 格轨迹，可运行以下命令。不同的合规 LAPACK 后端可能选择另一组奇异向量，此时应以新运行的实测残差和复算结果为准。

```sh
OPENBLAS_NUM_THREADS=1 python new/early28.py 2 80 32 44 52
OPENBLAS_NUM_THREADS=1 python new/early28.py 1 80 32 40 52
python replay.py
```

## 文件与来源

| 文件 | 检验对象 |
| --- | --- |
| new/early28.py，early_proof.py，cell_envelope28.py | 新演化、误差传播、从零开始的连续正序 |
| new/mid28.py | 原有 114 格记录的时间平移 Gram 插值，逐段覆盖至 589/6 |
| new/early28.csv，mid28.csv | 闭时间格及每格的严格下界 |
| new/shells.py，independent120.py | 各单格的半线包络及其空间均值 |
| new/joint_shell.py，new/inputs | 第 18 至 35 格的关联方差证明与张量源数据 |
| new/cert28.py，cap28.json | 第 28 格的候选时刻、两个显式符号及按比例缩小误差的测试 |
| precision.md | 张量与标量的数值精度预算 |
| large，original | 前期研究的开链记录、有理数计算、有限体积误差与局域熵几何程序 |

原 114 格快照对应无序号混淆的工作路径 work24/checkpoint_2_120.npz（A）与 work24/checkpoint_1_120.npz（B）。包内逐项复制了每份快照的前 36 个存储张量。后缀是极修复后的右等距，计算这些格点上任一算符时，后缀收缩为恒等算符。原文件与前缀的散列见 new/inputs/provenance.json。转移误差来自 large/results/bridge_120_{1,2}.csv。large/work/method.md 与 large/input/prior 中的原始证明记载了前序数据的误差假设。历史完整轨迹的证明沿用既有证据，本包可从归档读数及这两个张量前缀重复本次全部核验。

`python new/figure.py` 重画图。安装含 Noto Serif CJK SC、Noto Sans CJK SC 及 Latin Modern Math 的 XeLaTeX 后，可在 paper 目录用 `xelatex note.tex` 编译正文。
