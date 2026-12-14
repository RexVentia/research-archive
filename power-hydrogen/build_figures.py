"""Build publication figures from completed result CSVs, without solving models.

Run only after run_experiments.py has completed its lexicographic rerun.
Outputs: 16 cm-wide figures as 600 dpi PNG, vector SVG and embedded-TrueType
PDF, together with provenance and physical-size typography audits.
"""
from pathlib import Path
import csv
import hashlib
import json
import math
import os
import sys
import xml.etree.ElementTree as ET

ROOT = Path(__file__).resolve().parent
os.environ.setdefault("MPLCONFIGDIR", str(ROOT / "figures" / ".plot_cache"))
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle
from matplotlib.text import Text
from PIL import Image
from pypdf import PdfReader
from model import load_data, tariff, DEFAULT

OUT = ROOT / "figures"
RESULTS = ROOT / "results"
COLORS = ["#176B9C", "#B65A20", "#252525", "#6C6C6C", "#4E7D8C"]
LINESTYLES = ["-", "--", "-.", ":", (0, (5, 1, 1, 1, 1, 1))]
INPUTS = set()
OUTPUTS = []
DPI = 600
WIDTH_CM = 16.0
WIDTH_IN = WIDTH_CM / 2.54
STYLE_AUDIT = []


def setup_style():
    for name in ("simsun.ttc", "times.ttf", "timesi.ttf", "timesbd.ttf", "timesbi.ttf"):
        font_manager.fontManager.addfont(str(Path(os.environ.get("WINDIR", ".")) / "Fonts" / name))
    fonts = {family: font_manager.findfont(font_manager.FontProperties(family=family),
             fallback_to_default=False) for family in ("SimSun", "Times New Roman")}
    plt.rcParams.update({
        "font.family": ["Times New Roman", "SimSun"], "font.size": 9,
        "axes.labelsize": 9, "axes.titlesize": 9.5,
        "xtick.labelsize": 9, "ytick.labelsize": 9,
        "legend.fontsize": 9, "axes.unicode_minus": False,
        "mathtext.fontset": "custom", "mathtext.rm": "Times New Roman",
        "mathtext.it": "Times New Roman:italic", "mathtext.bf": "Times New Roman:bold",
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.linewidth": .6, "lines.linewidth": 1.25,
        "lines.markersize": 4, "axes.grid": False,
        "hatch.linewidth": .35,
        "figure.facecolor": "white", "axes.facecolor": "white",
        "savefig.facecolor": "white", "svg.fonttype": "path",
        "pdf.fonttype": 42, "ps.fonttype": 42, "axes.formatter.useoffset": False,
    })
    return fonts


def read_csv(name):
    path = RESULTS / name
    if not path.exists():
        raise FileNotFoundError(f"待结果重算完成后运行：缺少 {path}")
    INPUTS.add(path)
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def number(row, key, default=float("nan")):
    raw = row.get(key, "")
    return float(raw) if raw not in ("", None) else default


def success(row):
    return str(row.get("success", "")).lower() == "true"


def ordered(rows, key):
    return sorted(rows, key=lambda row: number(row, key))


def require_lexicographic(rows, source):
    b1 = [r for r in rows if r.get("label", "").startswith("B1") and success(r)]
    if not b1 or any(r.get("objective") != "min_peak" for r in b1):
        raise RuntimeError(f"{source} 尚未完成 B1 词典序重算；停止出图。")


def save(fig, stem):
    OUT.mkdir(exist_ok=True)
    # Mathtext lacks the normal text renderer's CJK fallback. The non-math
    # parts of mixed labels are Chinese; all Latin portions use mathtext TNR.
    for t in fig.findobj(Text):
        if "$" in t.get_text() and any("\u4e00" <= c <= "\u9fff" for c in t.get_text()):
            t.set_fontfamily("SimSun")
    fig.canvas.draw()
    outside_ticks = set()
    for ax in fig.axes:
        for axis, limits in ((ax.xaxis, ax.get_xlim()), (ax.yaxis, ax.get_ylim())):
            lo, hi = sorted(limits)
            for tick in axis.get_major_ticks() + axis.get_minor_ticks():
                if not lo <= tick.get_loc() <= hi:
                    outside_ticks.update((tick.label1, tick.label2))
    texts = [t for t in fig.findobj(Text)
             if t.get_visible() and t.get_text().strip() and t not in outside_ticks]
    minimum_font = min(t.get_fontsize() for t in texts)
    if minimum_font < 8.5:
        raise ValueError(f"{stem}: text smaller than 8.5 pt")
    renderer = fig.canvas.get_renderer()
    frame = fig.bbox
    clipped = []
    for t in texts:
        box = t.get_window_extent(renderer)
        if box.x0 < frame.x0 - 1 or box.y0 < frame.y0 - 1 or box.x1 > frame.x1 + 1 or box.y1 > frame.y1 + 1:
            clipped.append(t.get_text())
    if clipped:
        raise ValueError(f"{stem}: text outside canvas: {clipped}")
    for suffix in ("png", "svg", "pdf"):
        path = OUT / f"{stem}.{suffix}"
        kwargs = {"dpi": DPI} if suffix == "png" else (
            {"metadata": {"Date": None}} if suffix == "svg" else
            {"metadata": {"CreationDate": None, "ModDate": None}})
        # Preserve physical width; tight bounding boxes would silently rescale type in Word.
        fig.savefig(path, bbox_inches=None, **kwargs)
        OUTPUTS.append(path)
    svg = ET.parse(OUT / f"{stem}.svg").getroot()
    raster_nodes = sum(el.tag.endswith("image") for el in svg.iter())
    page = PdfReader(OUT / f"{stem}.pdf").pages[0]
    pdf_fonts = []
    for ref in page["/Resources"].get("/Font", {}).get_object().values():
        font = ref.get_object()
        descendants = font.get("/DescendantFonts", [])
        physical = descendants[0].get_object() if descendants else font
        descriptor = physical.get("/FontDescriptor", {}).get_object()
        pdf_fonts.append({"name": str(font.get("/BaseFont")),
                          "type": str(physical.get("/Subtype")),
                          "embedded_truetype": "/FontFile2" in descriptor})
    pdf_images = len(page.images)
    if raster_nodes or pdf_images or any(not f["embedded_truetype"] for f in pdf_fonts):
        raise ValueError(f"{stem}: vector/font export check failed")
    with Image.open(OUT / f"{stem}.png") as im:
        png = {"pixels": list(im.size), "dpi": list(im.info["dpi"])}
    STYLE_AUDIT.append({
        "figure": stem, "width_cm": WIDTH_CM,
        "height_cm": round(fig.get_figheight() * 2.54, 3),
        "minimum_base_text_font_pt": minimum_font,
        "minimum_base_text_at_16cm_pt": minimum_font,
        "text_outside_canvas": clipped, "svg_raster_nodes": raster_nodes,
        "svg_width_cm": round(float(svg.attrib["width"].replace("pt", "")) / 72 * 2.54, 6),
        "pdf_raster_images": pdf_images,
        "pdf_width_cm": round(float(page.mediabox.width) / 72 * 2.54, 6),
        "pdf_fonts": pdf_fonts, "png": png,
        "formats": ["PNG", "SVG", "PDF"],
        "background_grid": False,
        "manual_visual_review": "pending",
    })
    plt.close(fig)


def grid(ax):
    ax.grid(False)
    ax.set_axisbelow(True)


def spans(ax, mask, color, alpha=1, hatch=None):
    """Shade unit-hour intervals, merging adjacent intervals."""
    edges = np.flatnonzero(np.diff(np.r_[False, mask, False].astype(int)))
    for start, end in zip(edges[::2], edges[1::2]):
        ax.axvspan(start, end, facecolor=color, alpha=alpha, lw=0,
                   edgecolor="#AAAAAA", hatch=hatch, zorder=0)


def figure1():
    data = load_data(2025)
    INPUTS.add(ROOT / "data" / "weather_hourly.csv")
    dates = data["dates"]
    month = np.array([int(str(t)[5:7]) for t in dates])
    hour = np.array([int(str(t)[11:13]) for t in dates])
    _, peak, mult = tariff(dates)
    pv = DEFAULT["pv_mw"] * data["cf"]
    seasons = [("春季", [3, 4, 5]), ("夏季", [6, 7, 8]),
               ("秋季", [9, 10, 11]), ("冬季", [12, 1, 2])]
    highest_mean = max(pv[np.isin(month, months) & (hour == h)].mean()
                       for _, months in seasons for h in range(24))
    fig, axs = plt.subplots(2, 2, figsize=(WIDTH_IN, 12.6 / 2.54), sharex=True, sharey=True)
    for idx, (ax, (name, months)) in enumerate(zip(axs.flat, seasons)):
        keep = np.isin(month, months)
        mean_pv = np.array([pv[keep & (hour == h)].mean() for h in range(24)])
        is_peak = np.array([peak[keep & (hour == h)].any() for h in range(24)])
        is_valley = np.array([(mult[keep & (hour == h)] < 1).any() for h in range(24)])
        spans(ax, is_peak, "#EEEEEE", hatch="///")
        spans(ax, is_valley, "#FFFFFF", hatch="...")
        ax.plot(np.arange(24) + .5, mean_pv, color=COLORS[0], marker="o", markevery=3)
        equivalent = DEFAULT["demand_kgph"] * DEFAULT["sec_kwhkg"] / 1000
        ax.axhline(equivalent, color="#555555", linestyle="--", linewidth=1.1)
        ax.set_title(f"({chr(97 + idx)}) {name}", loc="left")
        ax.set_xlim(0, 24)
        ax.set_ylim(0, 1.15 * max(highest_mean, equivalent))
        ax.set_xticks([0, 4, 8, 12, 16, 20, 24])
        grid(ax)
    for ax in axs[:, 0]:
        ax.set_ylabel("平均功率 / MW")
    for ax in axs[-1, :]:
        ax.set_xlabel("时刻 / h（北京时间）")
    handles = [Line2D([], [], color=COLORS[0], marker="o", label="光伏平均出力"),
               Line2D([], [], color="#555555", linestyle="--", label="连续供氢等效功率"),
               Patch(facecolor="#EEEEEE", edgecolor="#AAAAAA", hatch="///", label="峰时（含尖峰）"),
               Patch(facecolor="white", edgecolor="#AAAAAA", hatch="...", label="谷时（含深谷）")]
    fig.legend(handles=handles, loc="lower center", ncol=2, frameon=False,
               bbox_to_anchor=(.5, .005))
    fig.tight_layout(rect=(0, .115, 1, 1), h_pad=1.5, w_pad=1.5)
    save(fig, "fig01_seasonal_pv_tariff")


def figure2(frontier):
    rows = ordered([r for r in frontier if r["label"] == "B1" and success(r)], "storage_kg")
    h = [number(r, "storage_kg") for r in rows]
    cost = [number(r, "primary_optimal_cost_yuan",
                   number(r, "cost_yuan")) / 1e4 for r in rows]
    peak = [max(0., number(r, "peak_grid_max_mw")) for r in rows]
    fig, axs = plt.subplots(1, 2, figsize=(WIDTH_IN, 8.2 / 2.54))
    for ax, values, color in zip(axs, [cost, peak], COLORS[:2]):
        ax.plot(h, values, marker="o", color=color)
        ax.set_xlabel(r"工作储氢容量 $H\ /\ \mathrm{kg}$", fontfamily="SimSun")
        ax.set_xlim(min(h), max(h))
        ax.set_xticks([0, 400, 800, 1200])
        grid(ax)
    axs[0].set_title("(a) 年供电机会成本", loc="left")
    axs[0].set_ylabel("年成本 / 万元")
    axs[1].set_title("(b) 经济最优内的最小峰时需量", loc="left")
    axs[1].set_ylabel("峰时最大购电 / MW")
    axs[1].set_ylim(bottom=-.12)
    fig.tight_layout(w_pad=2)
    save(fig, "fig02_storage_economic_frontier")


def figure3(frontier):
    fig, ax = plt.subplots(figsize=(WIDTH_IN, 9.4 / 2.54))
    for h, color, marker, ls in zip([200, 300, 400, 500], COLORS, ["o", "s", "^", "D"], LINESTYLES):
        rows = ordered([r for r in frontier if r["label"] == "B2" and success(r)
                        and abs(number(r, "storage_kg") - h) < 1e-6], "peak_cap")
        ax.plot([number(r, "peak_cap") for r in rows],
                [max(0., number(r, "opportunity_cost_yuan")) / 1e4 for r in rows],
                marker=marker, color=color, linestyle=ls,
                markerfacecolor="white", label=rf"$H = {h}\ \mathrm{{kg}}$")
    ax.set_xlim(4.65, -.20)
    ax.set_xticks([4.4, 3.3, 2.2, 1.1, 0])
    ax.set_xlabel(r"峰时购电上限 $G\ /\ \mathrm{MW}$（向右收紧）", fontfamily="SimSun")
    ax.set_ylabel("相对同容量 B1 的年增量成本 / 万元")
    ax.set_ylim(bottom=-.15)
    ax.legend(ncol=2, frameon=False)
    grid(ax)
    fig.tight_layout()
    save(fig, "fig03_service_opportunity_cost")


def figure4():
    rows = [r for r in read_csv("capacity_boundary.csv")
            if abs(number(r, "peak_cap_mw")) < 1e-8]
    years = sorted({int(number(r, "year")) for r in rows})
    utils = sorted({number(r, "utilization") for r in rows})
    fig, axs = plt.subplots(2, 1, figsize=(WIDTH_IN, 13.8 / 2.54),
                            gridspec_kw={"height_ratios": [1.35, 1]})
    markers = ["o", "s", "^", "D", "v"]
    matrix = np.zeros((len(years), len(utils)))
    for i, (year, color, marker, ls) in enumerate(zip(years, COLORS, markers, LINESTYLES)):
        group = ordered([r for r in rows if int(number(r, "year")) == year], "utilization")
        finite = [r for r in group if math.isfinite(number(r, "min_storage_demand_hours"))]
        # Exact analytical point: u=2/3, H/D=5 h. Include it so straight
        # segments do not imply an increase below the proven threshold.
        points=sorted([(100*number(r,"utilization"),number(r,"min_storage_demand_hours")) for r in finite]+[(200/3,5.)])
        axs[0].plot([x for x,y in points], [y for x,y in points],
                    color=color, marker=marker, linestyle=ls, markerfacecolor="white",
                    markevery=(i % 3, 3), label=str(year))
        for j, util in enumerate(utils):
            match = next(r for r in group if abs(number(r, "utilization") - util) < 1e-9)
            matrix[i, j] = math.isfinite(number(match, "min_storage_demand_hours"))
    axs[0].set_title("(a) 可行方案的最低储氢时长", loc="left")
    axs[0].set_xlabel("等效利用率 / %")
    axs[0].set_ylabel("最低储氢时长 / h")
    axs[0].set_xticks([45, 50, 55, 60, 65, 67.5])
    axs[0].set_ylim(bottom=4.6)
    axs[0].axvline(100*2/3, color='#555555', linestyle='--', linewidth=1.2)
    axs[0].text(66.15, .72, r'无光产能上界 $2/3$',
                transform=axs[0].get_xaxis_transform(), fontsize=8.5,
                color='#333333', ha='right', va='center', fontfamily="SimSun")
    axs[0].legend(frameon=False, ncol=5, loc="upper left", columnspacing=1.1)
    grid(axs[0])
    # Rectangle cells remain vector objects in both SVG and PDF.
    for i in range(len(years)):
        for j in range(len(utils)):
            axs[1].add_patch(Rectangle((j-.5, i-.5), 1, 1,
                facecolor="#D0D0D0" if matrix[i, j] else "#FFFFFF",
                edgecolor="#808080", linewidth=.4))
            if matrix[i, j] == 0:
                axs[1].text(j, i, "×", ha="center", va="center", color="#222222", fontsize=10)
    axs[1].set_xlim(-.5, len(utils)-.5)
    axs[1].set_ylim(len(years)-.5, -.5)
    axs[1].set_xticks(range(len(utils)), [f"{u * 100:g}" for u in utils])
    axs[1].set_yticks(range(len(years)), [str(y) for y in years])
    axs[1].set_xlabel("等效利用率 / %")
    axs[1].set_title("(b) 全年最大产氢量是否足够", loc="left")
    axs[1].legend(handles=[Patch(facecolor="#D0D0D0", edgecolor="#808080", label="可行"),
                           Line2D([], [], color="#222222", marker="x", linestyle="none", label="不可行")],
                   loc="upper right", bbox_to_anchor=(1, 1.32), ncol=2, frameon=False)
    fig.tight_layout(h_pad=1.7)
    save(fig, "fig04_multiyear_capacity_boundary")


def figure5():
    labels = ["B0", "B1_H200", "B2_H200_G3p3", "B1_H500"]
    titles = [r"$\mathrm{B0}$：恒定产氢" + "\n ",
              r"$\mathrm{B1}$：经济调度" + "\n" + r"$H = 200\ \mathrm{kg}$",
              r"$\mathrm{B2}$：峰时购电约束" + "\n" + r"$H=200\ \mathrm{kg},\ G=3.3\ \mathrm{MW}$",
              r"$\mathrm{B1}$：经济调度" + "\n" + r"$H = 500\ \mathrm{kg}$"]
    fig = plt.figure(figsize=(WIDTH_IN, 17 / 2.54))
    outer = fig.add_gridspec(2, 2, hspace=.49, wspace=.34,
                            top=.92, bottom=.16, left=.105, right=.975)
    peak = None
    for i, (label, title) in enumerate(zip(labels, titles)):
        annual = read_csv(f"dispatch/2025_{label}.csv")
        selected = [(j, r) for j, r in enumerate(annual)
                    if "2025-01-01 00:00:00" <= r["timestamp_bjt"] < "2025-01-04 00:00:00"]
        if len(selected) != 72:
            raise ValueError(f"{label} 的固定 72 小时窗口不完整")
        ix, rows = zip(*selected)
        inner = outer[i // 2, i % 2].subgridspec(2, 1, height_ratios=[1.7, 1], hspace=.07)
        top = fig.add_subplot(inner[0])
        bottom = fig.add_subplot(inner[1], sharex=top)
        edges = np.arange(73)
        peak = np.array([number(r, "is_peak") > .5 for r in rows])
        for ax in (top, bottom):
            spans(ax, peak, "#F0F0F0", hatch="///")
            ax.set_xlim(0, 72)
            grid(ax)
        pv = np.array([number(r, "pv_mw") for r in rows])
        top.fill_between(edges, np.r_[pv, pv[-1]], step="post",
                         color="#C8C8C8", linewidth=0, zorder=1)
        top.stairs(pv, edges, color="#666666", linestyle=":", linewidth=.8)
        top.stairs([number(r, "electrolyser_mw") for r in rows], edges,
                   color=COLORS[1], linestyle="--", linewidth=1.1)
        top.stairs([max(0., number(r, "grid_mw")) for r in rows], edges,
                   color=COLORS[0], linewidth=1.3)
        initial = number(annual[(ix[0] - 1) % len(annual)], "storage_end_kg")
        stocks = np.r_[initial, [number(r, "storage_end_kg") for r in rows]]
        bottom.plot(edges, np.maximum(stocks, 0), color=COLORS[2], linestyle="-.",
                    marker="o", markevery=12, markerfacecolor="white", linewidth=1.2)
        top.set_ylim(-.15, 1.07 * max(DEFAULT["power_mw"], pv.max()))
        bottom.set_ylim(-10, 530)
        bottom.set_yticks([0, 250, 500])
        top.set_ylabel("功率 / MW", labelpad=2)
        bottom.set_ylabel("库存 / kg", labelpad=2)
        top.set_title(rf"$\mathrm{{({chr(97 + i)})}}$ {title}", loc="left",
                      fontsize=9.5, pad=6, fontfamily="SimSun")
        top.tick_params(labelbottom=False)
        bottom.set_xticks([0, 24, 48, 72])
        bottom.set_xlabel("时间 / h", labelpad=2)
    fig.legend(handles=[
        Patch(facecolor="#C8C8C8", edgecolor="#666666", label="光伏可用出力"),
        Line2D([], [], color=COLORS[1], linestyle="--", label="交流电解功率"),
        Line2D([], [], color=COLORS[0], label="电解单元购电"),
        Line2D([], [], color=COLORS[2], linestyle="-.", marker="o", markerfacecolor="white", label="工作库存"),
        Patch(facecolor="#F0F0F0", edgecolor="#AAAAAA", hatch="///", label="峰时")],
        loc="lower center", bbox_to_anchor=(.5, .023), ncol=3, frameon=False,
        columnspacing=1.5, handlelength=2.8)
    save(fig, "fig05_winter_72h_dispatch")


def figure6(frontier):
    rows = [r for r in read_csv("sensitivity.csv") if r.get("factor") == "sec"
            and r.get("label") == "B2"
            and abs(number(r, "storage_kg") - 200) < 1e-6]
    base = next(r for r in frontier if r.get("label") == "B2" and success(r)
                and abs(number(r, "storage_kg") - 200) < 1e-6
                and abs(number(r, "peak_cap") - 3.3) < 1e-6)
    rows = ordered(rows + [base | {"value": "55"}], "value")
    minima = [r for r in read_csv("minimum_storage_lp.csv")
              if r.get("label") == "min_storage"]
    minima.sort(key=lambda r: (-number(r, "ramp_fraction", float("inf"))))
    fig, axs = plt.subplots(1, 2, figsize=(WIDTH_IN, 8.6 / 2.54))
    for i,r in enumerate(rows):
        if success(r):
            val=max(0., number(r, "opportunity_cost_yuan"))/1e4
            axs[0].bar(i,val,color=COLORS[0],edgecolor="#333333",linewidth=.5,width=.62)
            axs[0].text(i,val+.12,f'{val:.2f}',ha='center',fontsize=9)
        else:
            axs[0].axvspan(i-.31,i+.31,facecolor='#F1F1F1',hatch='///',edgecolor='#BBBBBB',linewidth=0)
            axs[0].text(i,.55,'不可行',transform=axs[0].get_xaxis_transform(),ha='center',va='center',fontsize=10,bbox=dict(facecolor='white',edgecolor='none',pad=2))
    axs[0].set_xticks(np.arange(len(rows)), [f"{number(r, 'value'):g}" for r in rows])
    axs[0].set_xlabel(r"交流电解比耗 / ($\mathrm{kW}\cdot\mathrm{h}\cdot\mathrm{kg}^{-1}$)", fontfamily="SimSun")
    axs[0].set_ylabel("年增量成本 / 万元")
    axs[0].set_title("(a) 比耗对服务成本的影响", loc="left")
    axs[0].margins(y=.18)
    finite_values = [number(r, "minimum_storage_kg") for r in minima if success(r)]
    ymax = max(finite_values) * 1.22
    for i, r in enumerate(minima):
        if success(r):
            val = number(r, "minimum_storage_kg")
            axs[1].bar(i, val, color=COLORS[2], edgecolor="#333333", linewidth=.5, width=.62)
            axs[1].text(i, val + ymax * .025, f"{val:.1f}", ha="center", fontsize=9)
        else:
            axs[1].axvspan(i - .31, i + .31, facecolor="#F1F1F1",
                          hatch="///", edgecolor="#BBBBBB", linewidth=0)
            axs[1].text(i, .55, "不可行", transform=axs[1].get_xaxis_transform(),
                        ha="center", va="center", fontsize=10, color="#555555",
                        bbox=dict(facecolor="white", edgecolor="none", pad=2))
    ticks = ["无限制" if not r.get("ramp_fraction") else
             f"{100 * number(r, 'ramp_fraction'):g}" for r in minima]
    axs[1].set_xticks(range(len(minima)), ticks)
    axs[1].set_xlabel(r"爬坡限制 / ($\%\cdot\mathrm{h}^{-1}$)", fontfamily="SimSun")
    axs[1].set_ylabel("最低工作储氢 / kg")
    axs[1].set_title("(b) 爬坡情景与零峰取电边界", loc="left")
    axs[1].set_ylim(0, ymax)
    for ax in axs:
        grid(ax)
    fig.tight_layout(w_pad=2)
    save(fig, "fig06_sec_ramp_sensitivity")


def main_capacity_cost_service(frontier):
    rows = ordered([r for r in frontier if r["label"] == "B1" and success(r)], "storage_kg")
    h = [number(r, "storage_kg") for r in rows]
    cost = [number(r, "primary_optimal_cost_yuan", number(r, "cost_yuan")) / 1e6 for r in rows]
    peak = [max(0., number(r, "peak_grid_max_mw")) for r in rows]
    fig = plt.figure(figsize=(WIDTH_IN, 10.4 / 2.54))
    gs = fig.add_gridspec(2, 2, height_ratios=[1, 1.05],
                         left=.11, right=.97, bottom=.14, top=.945, wspace=.39, hspace=.48)
    axes = [fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[1, :])]
    for ax, values, color, ylabel, letter in zip(
            axes[:2], [cost, peak], COLORS[:2],
            ["年供电机会成本 / 百万元", "峰时最大购电 / MW"], ["a", "b"]):
        ax.plot(h, values, marker="o", color=color, markerfacecolor="white")
        ax.axvline(500, color="#B8B8B8", linestyle=":", linewidth=.8, zorder=0)
        ax.set_xlim(0, 1200)
        ax.set_xticks([0, 500, 1200])
        ax.set_xlabel(r"工作储氢容量 $H$ / kg", fontfamily="SimSun")
        ax.set_ylabel(ylabel)
        ax.set_title(f"({letter})", loc="left")
    axes[0].set_ylim(7.7, 14.1)
    axes[1].set_ylim(-.15, 5.9)
    axes[1].set_yticks([0, 2, 4, 5.5])
    ax = axes[2]
    for h0, color, marker, ls in zip([200, 300, 400, 500], COLORS, ["o", "s", "^", "D"], LINESTYLES):
        group = ordered([r for r in frontier if r["label"] == "B2" and success(r)
                         and abs(number(r, "storage_kg") - h0) < 1e-6], "peak_cap")
        ax.plot([number(r, "peak_cap") for r in group],
                [max(0., number(r, "opportunity_cost_yuan")) / 1e4 for r in group],
                color=color, marker=marker, linestyle=ls, markerfacecolor="white",
                label=rf"$H={h0}\ \mathrm{{kg}}$")
    ax.set_title("(c)", loc="left")
    ax.set_xlim(4.6, -.2)
    ax.set_xticks([4.4, 3.3, 2.2, 1.1, 0])
    ax.set_ylim(-.18, 4.85)
    ax.set_yticks([0, 1, 2, 3, 4])
    ax.set_xlabel(r"峰时购电上限 $G$ / MW", fontfamily="SimSun")
    ax.set_ylabel("年增量成本 / 万元")
    ax.legend(loc="upper right", ncol=2, frameon=False, columnspacing=1.2, handlelength=2.3)
    save(fig, "main_fig01_capacity_cost_service")


def main_winter_mechanism():
    labels = ["B1_H200", "B2_H200_G3p3"]
    styles = [(COLORS[0], "-", "o", "B1：经济调度"),
              (COLORS[1], "--", "s", "B2：峰时上限3.3 MW")]
    fig, axes = plt.subplots(2, 1, figsize=(WIDTH_IN, 10.3 / 2.54), sharex=True,
                             gridspec_kw={"height_ratios": [1.25, 1]})
    window_start, window_end = "2025-01-01 00:00:00", "2025-01-02 00:00:00"
    for label, (color, ls, marker, legend) in zip(labels, styles):
        annual = read_csv(f"dispatch/2025_{label}.csv")
        selected = [(i, r) for i, r in enumerate(annual) if window_start <= r["timestamp_bjt"] < window_end]
        if len(selected) != 24:
            raise ValueError("冬季单日窗口缺小时")
        ix, rows = zip(*selected)
        edges = np.arange(25)
        power = np.array([number(r, "grid_mw") for r in rows])
        initial = number(annual[(ix[0] - 1) % len(annual)], "storage_end_kg")
        stocks = np.r_[initial, [number(r, "storage_end_kg") for r in rows]]
        # h0 is the previous year's end inventory under the annual cyclic boundary;
        # h1 ... h24 are the ends of the displayed hourly dispatch intervals.
        if power.min() < -1e-6 or stocks.min() < -1e-5 or stocks.max() > 200 + 1e-5:
            raise ValueError("图示轨迹超出模型物理范围")
        axes[0].stairs(power, edges, baseline=None, color=color, linestyle=ls, linewidth=1.25, label=legend)
        axes[1].plot(edges, stocks, color=color, linestyle=ls, marker=marker,
                     markerfacecolor="white", markevery=2, markersize=3.7)
        if label == labels[0]:
            peak = np.array([number(r, "is_peak") > .5 for r in rows])
            critical = np.array([number(r, "price_yuanmwh") == 600 for r in rows])
            for ax in axes:
                spans(ax, peak & ~critical, "#F0F0F0")
                spans(ax, critical, "#D8D8D8")
    axes[0].set_title("(a)", loc="left")
    axes[1].set_title("(b)", loc="left")
    axes[0].set_ylabel("电解单元购电 / MW")
    axes[1].set_ylabel("工作库存 / kg")
    axes[0].set_ylim(-.2, 10.5)
    axes[0].set_yticks([0, 3.3, 5.5, 10])
    axes[1].set_ylim(-7, 215)
    axes[1].set_yticks([0, 100, 200])
    axes[1].set_xlim(0, 24)
    axes[1].set_xticks([0, 4, 8, 12, 16, 20, 24])
    axes[1].set_xlabel("时刻 / h（北京时间）")
    handles, labels = axes[0].get_legend_handles_labels()
    handles += [Patch(facecolor="#F0F0F0", edgecolor="#AAAAAA", linewidth=.4),
                Patch(facecolor="#D8D8D8", edgecolor="#AAAAAA", linewidth=.4)]
    labels += ["普通峰时", "尖峰时"]
    fig.legend(handles, labels, loc="lower center", ncol=2, frameon=False,
               bbox_to_anchor=(.5, .012), columnspacing=1.7, handlelength=2.8)
    fig.subplots_adjust(left=.12, right=.97, bottom=.24, top=.95, hspace=.24)
    save(fig, "main_fig02_winter_mechanism")


def main_multiyear_storage():
    rows = [r for r in read_csv("capacity_boundary.csv") if abs(number(r, "peak_cap_mw")) < 1e-8]
    years = sorted({int(number(r, "year")) for r in rows})
    fig, axes = plt.subplots(1, 2, figsize=(WIDTH_IN, 8.9 / 2.54), sharey=True,
                             gridspec_kw={"width_ratios": [1, 1.15]})
    markers = ["o", "s", "^", "D", "v"]
    for year, color, marker, ls in zip(years, COLORS, markers, LINESTYLES):
        group = ordered([r for r in rows if int(number(r, "year")) == year
                         and math.isfinite(number(r, "min_storage_demand_hours"))], "utilization")
        xs = [100 * number(r, "utilization") for r in group]
        ys = [number(r, "min_storage_demand_hours") for r in group]
        points = sorted(list(zip(xs, ys)) + [(200/3, 5.)])
        for ax in axes:
            ax.plot([x for x, y in points], [y for x, y in points], color=color, linestyle=ls,
                    linewidth=1.1, label=str(year))
            ax.plot(xs, ys, linestyle="none", marker=marker, color=color,
                    markerfacecolor="white", markersize=4.5, clip_on=True)
    for ax in axes:
        ax.axvline(200/3, color="#888888", linestyle=":", linewidth=.8, zorder=0)
        ax.plot([200/3], [5.], marker="x", linestyle="none", color="#111111", markersize=6, zorder=8)
        ax.set_ylim(4.75, 8.1)
        ax.set_yticks([5, 6, 7, 8])
        ax.set_xlabel("等效利用率 / %")
    axes[0].set_xlim(44, 68)
    axes[0].set_xticks([45, 55, 65])
    axes[0].set_ylabel("最低工作储氢时长 / h")
    axes[0].set_title("(a) 可行计算区间", loc="left")
    axes[1].set_xlim(64.8, 67.65)
    axes[1].set_xticks([65, 200/3, 67.5], ["65", "66.67", "67.5"])
    axes[1].set_title("(b) 65%—67.5%局部", loc="left")
    handles = [Line2D([], [], color=c, marker=m, markerfacecolor="white", linestyle=ls,
                      label=str(y)) for y, c, m, ls in zip(years, COLORS, markers, LINESTYLES)]
    handles.append(Line2D([], [], color="#111111", marker="x", linestyle="none", label="解析点：2/3，5 h"))
    fig.legend(handles=handles, loc="lower center", ncol=3, frameon=False,
               bbox_to_anchor=(.5, .005), columnspacing=1.2, handlelength=2.7)
    fig.subplots_adjust(left=.105, right=.98, top=.91, bottom=.27, wspace=.21)
    save(fig, "main_fig03_multiyear_storage")


def supplement_seasonal_resource():
    data = load_data(2025)
    INPUTS.add(ROOT / "data" / "weather_hourly.csv")
    dates = data["dates"]
    month = np.array([int(str(t)[5:7]) for t in dates])
    hour = np.array([int(str(t)[11:13]) for t in dates])
    _, peak, _ = tariff(dates)
    pv = DEFAULT["pv_mw"] * data["cf"]
    fig, ax = plt.subplots(figsize=(WIDTH_IN, 8.8 / 2.54))
    seasons = [("春季", [3, 4, 5]), ("夏季", [6, 7, 8]), ("秋季", [9, 10, 11]), ("冬季", [12, 1, 2])]
    for (label, months), color, marker, ls in zip(seasons, COLORS, ["o", "s", "^", "D"], LINESTYLES):
        mean_pv = np.array([pv[np.isin(month, months) & (hour == h)].mean() for h in range(24)])
        ax.plot(np.arange(24)+.5, mean_pv, color=color, marker=marker, linestyle=ls,
                markevery=3, markerfacecolor="white", label=label)
    spans(ax, np.array([peak[hour == h].any() for h in range(24)]), "#EFEFEF")
    equivalent = DEFAULT["demand_kgph"] * DEFAULT["sec_kwhkg"] / 1000
    ax.axhline(equivalent, color="#444444", linestyle=(0, (6, 3)), linewidth=.9)
    ax.set_xlim(0, 24)
    ax.set_xticks([0, 4, 8, 12, 16, 20, 24])
    ax.set_ylim(-.12, 10)
    ax.set_xlabel("时刻 / h（北京时间）")
    ax.set_ylabel("季节平均光伏出力 / MW")
    handles, labels = ax.get_legend_handles_labels()
    handles += [Line2D([], [], color="#444444", linestyle=(0, (6, 3))), Patch(facecolor="#EFEFEF", edgecolor="#AAAAAA", linewidth=.4)]
    labels += ["连续供氢等效功率", "峰时（含尖峰）"]
    fig.legend(handles, labels, loc="lower center", ncol=3, frameon=False,
               bbox_to_anchor=(.5, .005), columnspacing=1.4, handlelength=2.5)
    fig.subplots_adjust(left=.11, right=.98, top=.96, bottom=.28)
    save(fig, "supp_figS1_seasonal_pv_tariff")


def supplement_sensitivity(frontier):
    rows = [r for r in read_csv("sensitivity.csv") if r.get("factor") == "sec"
            and r.get("label") == "B2" and abs(number(r, "storage_kg") - 200) < 1e-6]
    base = next(r for r in frontier if r.get("label") == "B2" and success(r)
                and abs(number(r, "storage_kg") - 200) < 1e-6 and abs(number(r, "peak_cap") - 3.3) < 1e-6)
    rows = ordered(rows + [base | {"value": "55"}], "value")
    minima = [r for r in read_csv("minimum_storage_lp.csv") if r.get("label") == "min_storage"]
    minima.sort(key=lambda r: -number(r, "ramp_fraction", float("inf")))
    fig, axes = plt.subplots(1, 2, figsize=(WIDTH_IN, 8.3 / 2.54))
    for ax, group, key, scale, color in zip(axes, [rows, minima],
            ["opportunity_cost_yuan", "minimum_storage_kg"], [1e4, 1], COLORS[:2]):
        for i, r in enumerate(group):
            if success(r):
                val = max(0., number(r, key)) / scale
                ax.bar(i, val, color=color, edgecolor="#222222", linewidth=.5, width=.55)
            else:
                ax.text(i, .55, "不可行", transform=ax.get_xaxis_transform(), ha="center", va="center")
        ax.set_xlim(-.6, len(group)-.4)
    axes[0].set_xticks(range(len(rows)), [f"{number(r,'value'):g}" for r in rows])
    axes[0].set_ylim(0, 5.2)
    axes[0].set_ylabel("年增量成本 / 万元")
    axes[0].set_xlabel(r"交流电解比耗 / ($\mathrm{kWh}\cdot\mathrm{kg}^{-1}$)", fontfamily="SimSun")
    axes[0].set_title("(a)", loc="left")
    axes[1].set_xticks(range(len(minima)), ["无限制" if not r.get("ramp_fraction") else f"{100*number(r,'ramp_fraction'):g}" for r in minima])
    axes[1].set_ylim(0, 600)
    axes[1].set_ylabel("最低工作储氢 / kg")
    axes[1].set_xlabel(r"爬坡限值 / ($\%\cdot\mathrm{h}^{-1}$)", fontfamily="SimSun")
    axes[1].set_title("(b)", loc="left")
    fig.subplots_adjust(left=.11, right=.98, bottom=.18, top=.91, wspace=.38)
    save(fig, "supp_figS2_sec_ramp_sensitivity")


def main():
    font_paths = setup_style()
    INPUTS.add(Path(__file__))
    INPUTS.add(ROOT / "model.py")
    frontier = read_csv("cost_frontier.csv")
    annual = read_csv("annual_comparison.csv")
    require_lexicographic(frontier, "cost_frontier.csv")
    require_lexicographic(annual, "annual_comparison.csv")
    main_capacity_cost_service(frontier)
    main_winter_mechanism()
    main_multiyear_storage()
    supplement_seasonal_resource()
    supplement_sensitivity(frontier)
    captions = json.loads((OUT / "captions_v5.json").read_text(encoding="utf-8"))
    for item in captions:
        for source in item["sources"]:
            source_path = ROOT / source
            if not source_path.is_file():
                raise FileNotFoundError(source_path)
            INPUTS.add(source_path)
    manifest = {
        "dpi": DPI, "fonts": ["SimSun", "Times New Roman"], "font_paths": font_paths,
        "width_cm": WIDTH_CM,
        "matplotlib_version": matplotlib.__version__,
        "source_files": {str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest()
                         for p in sorted(INPUTS)},
        "outputs": [str(p.relative_to(ROOT)) for p in OUTPUTS],
        "dispatch_window_bjt": ["2025-01-01 00:00:00", "2025-01-02 00:00:00"],
        "result_mutations": False, "model_solved": False,
        "capacity_figure_analytical_point": {"utilization": 2/3, "storage_demand_hours": 5, "basis": "Section 4.3 all-dark construction, validated in rule_validation.json"},
        "captions_file": "figures/captions_v5.json",
    }
    audit_by_stem = {r["figure"]: r for r in STYLE_AUDIT}
    manifest["figures"] = [{**item,
        "width_cm": audit_by_stem[item["stem"]]["width_cm"],
        "height_cm": audit_by_stem[item["stem"]]["height_cm"],
        "minimum_font_pt": audit_by_stem[item["stem"]]["minimum_base_text_font_pt"]}
        for item in captions]
    (OUT / "figure_manifest_v5.json").write_text(
        json.dumps(manifest, ensure_ascii=False, indent=2), encoding="utf-8")
    def contrast_on_white(color):
        channels = [int(color[i:i+2], 16) / 255 for i in (1, 3, 5)]
        linear = [c / 12.92 if c <= .04045 else ((c+.055)/1.055)**2.4 for c in channels]
        luminance = sum(c * w for c, w in zip(linear, (.2126, .7152, .0722)))
        return round(1.05 / (luminance + .05), 3)

    audit = {
        "target_insertion_width_cm": WIDTH_CM,
        "font_rule": "Chinese: SimSun; Latin/digits/upright units: Times New Roman; variables: Times New Roman italic",
        "minimum_base_text_font_pt": 9,
        "note": "Mathematical superscripts use conventional script sizing. High DPI is not used to compensate for small base text.",
        "line_encoding": "Color plus distinct line styles and markers; ordinary and critical peak windows use two light gray values; analytical capacity point uses a cross.",
        "curve_contrast_against_white": {c: contrast_on_white(c) for c in COLORS},
        "background_rule": "White; no coordinate grid or hatch texture. Light gray bands encode tariff periods.",
        "result_mutations": False, "model_solved": False,
        "figures": STYLE_AUDIT,
    }
    (OUT / "figure_style_audit_v5.json").write_text(
        json.dumps(audit, ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"完成 {len(OUTPUTS) // 3} 张图，共 {len(OUTPUTS)} 个图像文件。")


if __name__ == "__main__":
    main()
