"""Rebuild the research summary figure from the two saved analyses."""
import json
from fractions import Fraction
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.special import entr

HERE = Path(__file__).resolve().parent
MOMENTS = HERE.parent / "双副本判据"


def load(file):
    return json.loads(file.read_text(encoding="utf8"))


def main():
    comparison = load(HERE / "classical_comparison.json")
    shells = load(MOMENTS / "shell_results.json")
    lower = load(MOMENTS / "margin_results.json")["window_moment_lowers"]
    ink, green, red, blue = "#182D3B", "#007365", "#AF4423", "#365DAD"
    plt.rcParams.update({"font.family": ["Microsoft YaHei", "DejaVu Sans"],
                         "font.size": 11, "axes.spines.top": False, "axes.spines.right": False,
                         "text.color": ink, "axes.labelcolor": ink, "axes.unicode_minus": False})
    fig, (left, right) = plt.subplots(1, 2, figsize=(12, 5.2), layout="constrained")
    y = np.linspace(.68, 1, 600)
    q = (1-np.sqrt(y))/2
    boundary = (entr(q)+entr(1-q))/np.log(2)
    left.fill_between(y, 1-y, boundary, color="#F5E6C6")
    left.fill_between(y, boundary, .62, color="#DFEFE9")
    left.plot(y, 1-y, color="#886328", lw=1.5)
    left.plot(y, boundary, color=green, lw=1.5)
    left.text(.705, .54, "可保证区域平均为负", color=green)
    left.text(.744, .305, "可保证至少一格反转", color="#684709", rotation=-23,
              ha="center", va="center", rotation_mode="anchor")
    left.text(.71, .08, "两项均值不足以判号", color="#626B72")
    point = tuple(float(Fraction(lower[key])) for key in ("Y", "X"))
    left.scatter(*point, color=ink, marker="s", s=40, zorder=5)
    left.annotate("第 6、7 格全窗下界", point, xytext=(.885,.262),
                  arrowprops=dict(arrowstyle="-", color=ink), fontsize=10)
    for row in shells:
        if row["belt"] != "inner":
            continue
        values = row["runs"]
        xs, ys = [r["Y"] for r in values], [r["X"] for r in values]
        left.scatter(xs, ys, facecolors="white", edgecolors=blue, s=24, zorder=4)
        if row["theta"] in (50, 200, 1000):
            left.annotate(str(row["theta"]), (max(xs), max(ys)), xytext=(5, 2),
                          textcoords="offset points", color=blue, fontsize=9)
    left.set(xlim=(.68, 1), ylim=(0,.6), xlabel="B 的横向相干平方均值  Y", ylabel="A 的混合度均值  X")
    left.set_title("两项区域均值能保证什么", loc="left", pad=14, weight="bold")
    left.text(0,-.20,"实心方块取严格下界。空心圆为量子近似轨迹，数字为时间。", transform=left.transAxes, fontsize=9)

    times = ["50", "100", "200", "400"]
    grid = np.arange(len(times))
    for key, sign, label, color in (("diagonal",1,"对角熵差 D",blue),
                                     ("mixed",-1,"单格混合项 −M",red),
                                     ("gap",1,"量子熵差 G",green)):
        data = np.array([[sign*r[key] for r in comparison["quantum"][t]] for t in times])
        center = data.mean(axis=1)
        right.plot(grid, center, "o-", lw=2, ms=5, color=color, label=label)
        right.fill_between(grid, data.min(axis=1), data.max(axis=1), color=color, alpha=.21)
    right.plot(grid, [comparison["classical"][-1]["mean_gap"][t] for t in times],
               "s--", color=ink, ms=4, label="经典单位自旋")
    right.axhline(0, color="#9CA8AF", lw=.7, zorder=0)
    right.set(xticks=grid, xticklabels=times, xlabel="无量纲时间  θ", ylabel="区域平均熵差（nat）",
              ylim=(-.38,.06), xlim=(-.12,3.12))
    right.legend(loc="lower left", bbox_to_anchor=(0,.01), frameon=False, fontsize=9)
    right.set_title("远区参考轨迹中，混合项决定负号", loc="left", pad=14, weight="bold")
    right.text(0,-.20,"区间随时间移动。量子曲线取九组均值，色带表示组间范围。",transform=right.transAxes,fontsize=9)
    fig.savefig(HERE/"远区判据与熵差.png", dpi=180)


if __name__ == "__main__":
    main()
