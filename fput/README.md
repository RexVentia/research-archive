# 一维非谐链中的声峰衰减

[研究报告与文献核查](papers/) · [时窗估计](results/summary.csv)

这组工作比较弹簧链动量关联峰的高度与平方和，考察时窗、链长和积分步长对拟合指数的影响。早期研究把经典链与量子链放在一起，因而这里也保留了 XX、XXX 链的两份对照程序。后续研究见[自旋链归档](../spin-chains/cloud/)。

## 从表格复核

在 [summary.csv](results/summary.csv) 中选择同一批样本的时间窗。用 [runs.csv](results/runs.csv) 核对计算参数和能量偏移，再用 [jackknife_metrics.csv](results/jackknife_metrics.csv) 的逐轨迹删一结果计算误差。重叠时窗的估计有相关性。这里的幂律指数只描述相应的有限时间窗。

| 文件 | 用途 |
| --- | --- |
| [simulate.py](simulate.py)、[verlet.c](verlet.c) | 生成初态，积分经典链并记录空间关联 |
| [analyze.py](analyze.py)、[figures.py](figures.py) | 计算峰顶、平方和、时窗指数和图表 |
| [sanity.py](sanity.py)、[controls.py](controls.py) | 检查积分器、配对步长与统计估计 |
| [boundary.py](boundary.py)、[tilted.py](tilted.py) | 计算 XX 链边界交叉和有限 XXX 链单格交叉 |

## 运行

在本目录的独立 Python 环境中执行以下命令。绘图直接使用 [results](results/) 中的归档数据。

```sh
python -m pip install -r requirements.txt
python boundary.py
python figures.py
```

公开整理时复算了 `boundary.py`。两种制备的阈值约为 0.96382456 和 0.00533374，有限链传播核与完整自旋偏迹的独立检查误差均低于 1e−14。经典链的完整轨迹未在本次整理中重跑。

更小的试算、全量模拟所需的 C 编译器、种子、分批命令和误差定义见[原始复算说明](ORIGINAL.md)。重新生成样本请使用独立副本，以免混用不同批次。
