# 边界淬火后的 XX / XXX 自旋链

[19 份研究稿件](papers/) · [独立预印稿及后续论证](../local/)

本目录收录早期云端研究的报告源稿、解析推导、数值程序和复算数据。建议从 [XX / XXX 论文](records/35/main.tex)和[数值补充说明](records/36/README.md)开始，再读[远端反转的时间持续性](records/38/README.md)和[固定磁化重建](records/40/README.md)。

在半无限 XXX 链的基准问题中，场点编号为 0，初始激发概率分别为 1/2 和 1/4，时间取 θ = Jt，熵取自然对数。比较量是两种制备在第 d 格的纠缠不对称度之差。核对结论时需区分某一时刻的符号、连续时间区间的符号、空间平均及远场极限。稀薄极限、其他制备和无限直链各自有独立的假设。

## 如何恢复计算目录

[records](records/) 按内容去重，同一脚本或检查点通常只存一份。阅读单篇文稿可以直接点下表。运行脚本或编译含有交叉引用的源稿前，先通过 [restore.py](restore.py) 还原相应目录。以下命令从仓库根目录执行，重建仅需 Python 标准库。

```sh
# 只校验全部 17 个公开包，不写文件
python -X utf8 spin-chains/cloud/restore.py --all --check

# 为本地研究恢复默认的七个输入包
python -X utf8 spin-chains/cloud/restore.py

# 单独恢复英文论文和数值补充
python -X utf8 spin-chains/cloud/restore.py 35 36 --output replay
python -m zipfile -e replay/JSTAT_submission.zip replay/paper
python -m zipfile -e replay/JSTAT_supplement.zip replay/supplement
```

默认七包为 16、22、28、32、36、38、40，输出目录为 `spin-chains/local/资料库原件/`。若目标存在且内容不同，脚本会停止，请改用空目录。完整目录由[清单](manifests/)指定，包含嵌套包内的原路径、成员的 SHA-256 和重建版 ZIP 的 SHA-256。重建使用固定时间戳且不压缩，所需空间会大于仓库中的去重数据。每个包建议单独解压，按其说明配置依赖和执行命令。

## 资料编号与复算入口

左列沿用早期归档编号。各次记录反映撰写时的证明范围，后续增补可扩大已核验的范围。

| 报告编号 | 主题与阅读入口 | 配套公开包 |
| --- | --- | --- |
| 01、03 | [一维声峰和边界姆潘巴效应](../../fput/)及早期文献核查 | [02，独立目录](../../fput/ORIGINAL.md) |
| 04、06 | 边界淬火与对称性恢复，[中文](records/05/paper-zh.tex)与[英文](records/05/paper-en.tex) | [05](manifests/05.json) |
| 07 | [三个延拓与晚时判据](records/08/README.md) | [08](manifests/08.json) |
| 09 | [固定倾角的半线 XXX 链](records/10/README.md) | [10](manifests/10.json) |
| 11 | [远端反转阶段结果](records/12/README.md) | [12](manifests/12.json) |
| 13 | [远场纠缠与排序](records/14/README.md) | [14](manifests/14.json) |
| 15 | [排序前沿与纠缠尾](records/16/README.md) | [16](manifests/16.json) |
| 17、18 | [边界纠缠短文与后续推导](records/19/README.md) | [19](manifests/19.json) |
| 20、21 | [到达与排序](records/22/next-report/README.md)、[弹道尺度的密度界](records/21/ballistic-density.md) | [22](manifests/22.json) |
| 24 | [传播界与邻近制备](records/25/Reproduction.md) | [25](manifests/25.json) |
| 26、27 | [稀薄极限与原倾角的分别研究](records/28/README.md) | [28](manifests/28.json) |
| 29 | [第 25 格反转与半线传播界](records/30/START_HERE.md) | [30](manifests/30.json) |
| 31 | [反转时间窗](records/32/README.md) | [32](manifests/32.json) |
| 33 | [半无限铁磁 XXX 链反转札记](records/34/README.md) | [34](manifests/34.json) |
| 35 | [论文 TeX 源稿](records/35/main.tex)与[数值补充](records/36/README.md) | [35 源稿](manifests/35.json)、[36 代码](manifests/36.json) |
| 37 | [远端反转能维持多久](records/38/README.md) | [38](manifests/38.json) |
| 39 | [固定磁化重建两组倾角的局域排序](records/40/README.md) | [40](manifests/40.json) |

第 23 项是历史路线说明，无独立代码。第 21 项可单独阅读。套件编号与原包名只用于追溯研究版本，期刊缩写不代表录用或发表。

## 复算示例与范围

按上面的示例解压 36 号包后，可在独立环境中运行两项检查。第一项比较 XX 链的贝塞尔函数计算和联合极限，第二项核验 XXX 链在连续时间窗中的两个端点判据。

```sh
cd replay/supplement
python -m pip install -r requirements.txt
python research/xx_crossover/check_joint.py
python research/diagnostic/continuous_order.py --d 26 --out test.csv
```

公开整理时这两项均完成。第二项在 θ ∈ [133, 135] 上给出约 −0.00490011 和 −0.04431416 的一致上界。第 28 包的 `local200/audit_inputs.py` 还核对了两份 281 格张量快照和残差记录。该局部转移估计的初值条件见[相应说明](records/28/local200/README.md)。

第 38、40 包解压后，各自进入含 `replay.py` 的子目录执行 `python replay.py`。请保留 Python 默认断言。各版本的原说明可能提到随附 PDF、运行日志和旧校验单，公开包移除了私人资料库链接、历史日志、旧校验单和重复的整篇 PDF。插图保留在原文稿需要的位置。公开包的校验范围以本目录清单为准。历史数据和复算结果不能替代对解析证明的审阅。
