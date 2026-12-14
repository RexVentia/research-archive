# 研究论文与复现代码

这里汇集六个方向的研究稿、证明、数值程序和复核数据。每个课题都有独立的运行说明。想先读结论，可以从下表的论文进入，想复算某项结果，可以打开对应的课题目录。

| 课题与复现入口 | 研究问题 | 论文与数据 |
| --- | --- | --- |
| [XX / XXX 自旋链](spin-chains/) | 边界淬火后，两种倾斜初态的单格熵排序能否在任意远处反转？ | [中文预印稿](spin-chains/local/论文/半无限铁磁XXX链的熵排序反转.pdf) · [证明全文](spin-chains/local/论文/论文.md) · [早期稿件](spin-chains/cloud/papers/) |
| [双段热整流器](thermal-rectification/) | 正反向界温相等的长度比何时偏离全局最优？加工误差下能保证多大的整流比？ | [论文](thermal-rectification/热整流器性能界与长度容差设计.pdf) · [图表](thermal-rectification/results/) |
| [背包与弱约束子集和](subset-sum/) | 传递约简为星的有向图上，重量种类和前驱结构如何改变精确填充与近似难度？ | [中文稿](subset-sum/extended/弱约束子集和的复杂性分界.pdf) · [English](subset-sum/extended/Rank_Thresholds.pdf) · [有限拓扑短稿源码](subset-sum/topology.html) |
| [一维非谐链 FPUT](fput/) | 声峰高度和平方和的衰减指数怎样随观测时窗变化？ | [研究报告](fput/papers/) · [时窗估计](fput/results/summary.csv) |
| [新疆光伏制氢调峰](power-hydrogen/) | 连续供氢条件下，多少工作储氢容量可以避免峰时购电？ | [论文](power-hydrogen/论文正文.pdf) · [补充图](power-hydrogen/补充图.pdf) · [年度结果](power-hydrogen/results/annual_comparison.csv) |
| [中国科技资本周期](tech-capital/) | 如何分别考察技术普及、企业经营和股东收益？选择不同观察窗口会怎样改变比较？ | [调查报告](tech-capital/调查报告.pdf) · [经济学论文](tech-capital/经济学论文.pdf) · [数据口径](tech-capital/复核附件/跨市场比较/数据与窗口说明.md) |

## 先做一次小规模复核

在仓库根目录运行以下命令。使用 Python 3.10 或以上版本并保留默认断言。这四项检查只需标准库。

```sh
python -B -X utf8 thermal-rectification/review_checks.py
python -B -X utf8 subset-sum/extended/verify_rank_reductions.py
python -B -X utf8 tech-capital/verify_summary.py
python -B -X utf8 spin-chains/cloud/restore.py --all --check
```

第一项用有理数核查热流、界温及构造中的若干界。第二项核查子集和归约的有限实例。第三项从 65 条明细复算 5 个比较窗口。最后一项检查 17 个研究包的文件内容及重建关系。

## 复现范围

- 自旋链的主结论见 **2026 年 12 月 8 日**预印稿。较早的报告保留其各自的符号和假设。算法穷举、数值模型和常数核验的适用范围见对应文稿。
- 各目录的依赖版本不同。运行完整模拟前请阅读分目录说明，使用独立环境。部分脚本会重写同名结果，建议在副本中重算。为保留原始校验值，仓库不自动转换换行符。
- 电氢调峰采用给定输入和约束下的模拟。科技资本研究附公开汇总表与处理代码，从底层行情重建全部数据需要另行取得相应数据源的访问权。
- 文稿为研究稿和阶段记录。归档时抽查了关键程序，未重算全部历史轨迹或年度优化。引用时请说明采用的文稿版本、假设和数据截止日期。

归档日期为 2026 年 12 月 14 日。可用 [SHA256SUMS](SHA256SUMS) 核对仓库中除清单自身以外的文件。
