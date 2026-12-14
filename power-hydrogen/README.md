# 连续供氢约束下新疆并网光伏制氢的调峰边界与储氢价值

[论文正文](论文正文.pdf) · [纯文本](论文正文.txt) · [补充图](补充图.pdf) · [年度对比](results/annual_comparison.csv)

第五版研究稿。以库车附近代表性点位 2021—2025 年的 43,824 小时气象数据为输入，模拟 10 MW 电解、12.5 MW 光伏及每小时 100 kg 连续供氢。研究通过连续时段的累计产氢缺口求储氢下界，用线性规划核对可行性及成本。

在无损耗、无爬坡约束的连续模型中，500 kg 工作储氢容量能实现五年全部峰时零购电。2025 年只看时段和库存的 R1 规则，相比恒定生产节约了 25.44% 的供电机会成本。使用当期小时平均光伏的 R0 和全年优化分别节约 26.09% 和 40.04%。三种方案掌握的信息不同。以上为模拟结果，不能直接当作运营场站的实测能力、现场控制效果或全投资回报。

## 离线复核

建议在本目录的副本中使用 Python 3.11–3.13。重算会改写同名结果。仅运行模型测试、调度及附加分析时只需 NumPy 和 SciPy。

```bash
python -m pip install -r requirements.txt
python verify_model.py
python rule_dispatch.py
python supplement_r1.py
python reviews/reviewer_B_R1_check.py
python analyze_v2.py
```

- `model.py` 定义供氢、购电、储氢与电价约束。`verify_model.py` 检验库存守恒、边界可行性、累计缺口和二级优化。
- `rule_dispatch.py` 与 `supplement_r1.py` 重建 R0、R1 排程。独立检查脚本核对 R1 是否只使用规定信息。`analyze_v2.py` 利用随附的调度结果重算成本分解、年度循环及真实跨年窗口的累计缺口。
- 完整年度优化和敏感性分析另运行 `python run_experiments.py`，再依次执行上述调度、复核与分析命令。该脚本使用 SciPy 的 HiGHS 求解器，记录版本时依赖其内部接口及 highspy。求解器版本可能影响多重最优解对应的逐时路径。
- 运行 `python build_figures.py` 生成五幅图。原排版依赖宋体与 Times New Roman。公开版去除了旧版目录、历史图片比对和本机依赖路径。

## 数据来源

输入表见 [weather_hourly.csv](data/weather_hourly.csv)，由 [Open-Meteo 历史气象接口](https://open-meteo.com/en/docs/historical-weather-api) 提供的 [ECMWF / Copernicus ERA5 再分析数据](https://cds.climate.copernicus.eu/datasets/reanalysis-era5-single-levels) 加工而来。时间采用北京时间，辐照记录从区间末端移至起点，气温取区间两端瞬时值的平均。详见[数据说明](data/weather_provenance.json)及[校验记录](data/weather_validation.json)。

原始年度 API 响应未随包提供。需要更新原始数据时可在单独副本中联网运行 `python fetch_weather.py --download`，服务方回溯修订可能改变结果。再使用时应保留原始来源、加工说明并遵循数据提供方条款。
