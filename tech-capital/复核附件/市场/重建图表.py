"""从同一数据包的 CSV 与 JSON 复算正文图表。Python 3，需 matplotlib 和中文字体。"""
import csv
import json
from datetime import date
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager, ticker

HERE = Path(__file__).resolve().parent
DATA = HERE.parent
for family in ["Microsoft YaHei", "Noto Sans CJK SC", "SimHei"]:
    if any(f.name == family for f in font_manager.fontManager.ttflist):
        plt.rcParams["font.family"] = family
        break
plt.rcParams.update({"axes.unicode_minus": False, "font.size": 10, "axes.spines.top": False, "axes.spines.right": False})
ink, green, orange = "#20374B", "#126B69", "#A24520"

def read(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))

def export(fig, name):
    fig.savefig(HERE / name, dpi=215, bbox_inches="tight", facecolor="white")
    plt.close(fig)

annual = read(DATA / "历史" / "annual_history.csv")
daily = read(DATA / "历史" / "nasdaq_daily.csv")
date_key, level_key = list(daily[0])[:2]
fig, axes = plt.subplots(2, 1, figsize=(7.1, 4.1), sharex=True, constrained_layout=True)
x = [date.fromisoformat(r[date_key]) for r in daily]
axes[0].plot(x, [float(r[level_key]) for r in daily], color=ink, lw=1.25)
axes[0].set_ylabel("纳斯达克综指（点）")
axes[0].annotate("2000.03  5,049", (date(2000,3,10),5048.62), xytext=(-73,-4), textcoords="offset points", fontsize=9)
axes[0].annotate("2002.10  1,114", (date(2002,10,9),1114.11), xytext=(8,-4), textcoords="offset points", fontsize=9)
survey=read(DATA / "历史" / "cnnic_users.csv")
dk,uk = list(survey[0])[:2]
axes[1].plot([date.fromisoformat(r[dk]) for r in survey], [float(r[uk])/10000 for r in survey], "o-", color=green, markersize=3.3)
axes[1].set_ylabel("中国网民（亿人）")
for ax in axes:
    ax.grid(axis="y",alpha=.2)
export(fig,"图1_股价与普及.png")

facts=read(HERE / "指数月报截面.csv")
fig, ax=plt.subplots(figsize=(7.0,2.8), constrained_layout=True)
fields=["2023全年","2024全年","2025全年","年初至今百分比","近三月百分比"]
for i,(r,color) in enumerate(zip(facts[:2],[green,ink])):
    labels=[float(r[f]) for f in fields]
    bars=ax.bar([k+(i-.5)*.34 for k in range(len(fields))],labels,.33,color=color,label=r["指数"])
    ax.bar_label(bars,fmt="%.1f",padding=2,fontsize=8)
ax.set_xticks(range(5),["2023年","2024年","2025年","2026年前十月","截至10月底近三月"])
ax.axhline(0,color="#8B949B",lw=.8)
ax.set_ylim(-37,85)
ax.set_ylabel("价格收益（%）")
ax.legend(loc="upper left", frameon=False, ncols=2)
ax.grid(axis="y",alpha=.16)
export(fig,"图2_板块与宽基.png")

# A chronology diagram: columns are economic events, not equal spans of calendar time.
fig, ax=plt.subplots(figsize=(7.25,2.9),constrained_layout=True)
ax.set_xlim(-.55,3.58)
ax.set_ylim(-.64,1.95)
ax.axis("off")
for i,title in enumerate(["基础与普及","预期与融资扩张","价格重估","融资与经营分化"]):
    ax.text(i,1.74,title,ha="center",size=10.6,weight="bold",color=ink)
scenes=[(1.13,ink,["1994 年全功能接入","1999 年发行溢价高","2000 年春纳指回落","2001—02 年 IPO 骤减"]),
        (.00,green,["2018—22 年既有业务","2025 年主题指数大涨","2026 年主题指数回落","2026 年现金兑现分化"])]
for y,color,titles in scenes:
    ax.plot([0,3],[y,y],lw=2,color=color,zorder=1)
    ax.scatter(range(4),[y]*4,s=48,color=color,zorder=2)
    for x,label in enumerate(titles):
        ax.text(x,y-.16,label,va="top",ha="center",size=8.3,color=color)
ax.text(-.51,1.38,"互联网",color=ink,size=11,weight="bold")
ax.text(-.51,.25,"中国 AI",color=green,size=11,weight="bold")
export(fig,"图3_两轮周期的可比节点.png")

periods=json.loads((DATA/"上交所市场基准_选定观察日.json").read_text(encoding="utf-8-sig"))["报告"]
pair=[p for p in periods if p["报告期末日期"] in ["2026-06-12","2026-11-20"]]
levels=[{r["指数"]:r["收盘点位"] for r in p["行情"]} for p in pair]
report={"AI主题相对沪深300三个月_百分点":round(float(facts[0]["近三月百分比"])-float(facts[1]["近三月百分比"]),2),
        "AI主题相对沪深300年初以来_百分点":round(float(facts[0]["年初至今百分比"])-float(facts[1]["年初至今百分比"]),2),
        "两指数同日滚动市盈率之比":round(float(facts[0]["滚动市盈率"])/float(facts[1]["滚动市盈率"]),4),
        "6月12日至11月20日价格变动百分比":{k:round(100*(levels[1][k]/v-1),4) for k,v in levels[0].items() if k in levels[1]}}
print(json.dumps(report,ensure_ascii=False,indent=2))
