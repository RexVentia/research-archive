"""Generate the manuscript figures with Chinese labels when a CJK font is available."""
from datetime import datetime, timezone
import os
import shutil
import subprocess
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
import numpy as np
from rectifier import by_length

INK, TEAL, ORANGE, BLUE, GRAY = "#213747", "#11766f", "#ae501f", "#366397", "#656d77"
COLORS = {"square":ORANGE, "flat":"#77558c", "optimal_flat":TEAL}
STYLES = {"square":"--", "flat":":", "optimal_flat":"-"}
CJK = any(f.name in {"Noto Sans CJK SC","Microsoft YaHei","SimHei","PingFang SC","Noto Sans CJK JP"}
          for f in font_manager.fontManager.ttflist)
def lang(zh, en):
    return zh if CJK else en

def draw(out, syn, real, cu, shapes, spatial):
    fonts = ["Noto Sans CJK SC","Microsoft YaHei","PingFang SC","SimHei","Noto Sans CJK JP","DejaVu Sans"]
    available = {f.name for f in font_manager.fontManager.ttflist}
    plt.rcParams.update({"font.family":[f for f in fonts if f in available],
                         "font.size":9,"axes.labelcolor":INK,"text.color":INK,
                         "axes.edgecolor":"#97a8ac","xtick.color":INK,"ytick.color":INK,
                         "axes.spines.top":False,"axes.spines.right":False,
                         "axes.unicode_minus":False,"lines.linewidth":1.8,
                         "pdf.fonttype":3, "svg.fonttype":"path",
                         "svg.hashsalt":"fourier-bilayer-figures",
                         "legend.frameon":False,"legend.fontsize":8})
    def panel():
        fig,axs=plt.subplots(1,2,figsize=(7.52,3.13))
        for ax in axs:
            ax.grid(axis="y",color="#e3e9e8",lw=.65)
            ax.set_axisbelow(True)
        return fig,axs
    def save(fig,stem):
        # Reserve a separate band below both axes for keys. No point label sits on data.
        has_keys = any(ax.get_legend() is not None for ax in fig.axes)
        fig.subplots_adjust(left=.11, right=.972, bottom=.34 if has_keys else .25,
                            top=.845, wspace=.38)
        for ax in fig.axes:
            if ax.get_legend() is not None:
                handles, labels = ax.get_legend_handles_labels()
                pos = ax.get_position()
                ax.legend(handles, labels, loc="lower center",
                          bbox_to_anchor=(pos.x0 + pos.width / 2, .018),
                          bbox_transform=fig.transFigure, ncols=len(handles),
                          borderaxespad=0, frameon=False, fontsize=8,
                          handlelength=1.45, columnspacing=.95)
        # Check visible tick labels, titles, axis labels, and whole legend boxes.
        fig.canvas.draw()
        renderer = fig.canvas.get_renderer()
        occupied = []
        for ax in fig.axes:
            artists = [ax.xaxis.label, ax.yaxis.label, ax._left_title]
            for axis in (ax.xaxis, ax.yaxis):
                lo, hi = sorted(axis.get_view_interval())
                artists.extend(tick.label1 for tick in axis.get_major_ticks()
                               if lo <= tick.get_loc() <= hi)
            for item in [*artists, ax.get_legend()]:
                if item is None or not item.get_visible():
                    continue
                if hasattr(item, "get_text") and not item.get_text():
                    continue
                box = item.get_window_extent(renderer)
                if not fig.bbox.contains(box.x0, box.y0) or not fig.bbox.contains(box.x1, box.y1):
                    raise ValueError(f"{stem}: label outside canvas: {item}")
                if any(box.overlaps(other.bbox) for other in fig.axes):
                    raise ValueError(f"{stem}: label touches plotting area: {item}")
                for prior, name in occupied:
                    if box.overlaps(prior):
                        raise ValueError(f"{stem}: label collision: {item} / {name}")
                occupied.append((box, str(item)))

        fig.canvas.draw()
        fig.set_layout_engine("none")
        captured = datetime(2026, 11, 26, tzinfo=timezone.utc)
        svg, pdf = out/(stem+".svg"), out/(stem+".pdf")
        fig.savefig(svg, facecolor="white", metadata={"Date":None})
        inkscape = shutil.which("inkscape")
        if inkscape:
            # Preserve the SVG's outlined labels and vector dash patterns.
            env = dict(os.environ, SOURCE_DATE_EPOCH=str(int(captured.timestamp())))
            subprocess.run([inkscape, str(svg), "--export-text-to-path",
                            "--export-filename="+str(pdf)], env=env, check=True,
                           capture_output=True, text=True)
        else:
            fig.savefig(pdf, facecolor="white",
                        metadata={"CreationDate":captured, "ModDate":captured})
        fig.savefig(out/(stem+".png"), dpi=320, facecolor="white")
        plt.close(fig)
    def title(ax,text):
        ax.set_title(text,loc="left",fontsize=10,color=INK,fontweight="bold",pad=7)
    t=np.linspace(0,1,501)
    fig,(left,right)=panel()
    pair=syn["sine"]
    a,b=pair.norm(t)
    left.plot(t,a,color=BLUE,label=r"$a$")
    left.plot(t,b,color=ORANGE,label=r"$b$")
    left.fill_between(t,a,b,color=TEAL,alpha=.13)
    for u in [.25,.5,.75]:
        left.axvline(u,lw=.7,c="#9caaac",ls=":")
    left.set(xlim=(0,1),ylim=(0,1),xlabel=lang("归一化温度 θ","Normalized temperature θ"),
             ylabel=lang("归一化累积热导率","Normalized cumulative conductivity"))
    left.legend(loc="upper left")
    title(left,lang("a   热导率积分与界温","a   Integrated conductivities"))
    r=np.unique(np.r_[np.geomspace(.12,15,281),1,3])
    right.semilogx(r,[by_length(pair,x).ratio for x in r],color=TEAL)
    right.scatter([1,3],[1,1.5],c=[BLUE,ORANGE],zorder=5,s=25)
    right.set(xlim=(.12,15),ylim=(.97,1.56),xticks=[.2,.5,1,3,10],xticklabels=["0.2","0.5","1","3","10"],
              xlabel=lang("长度比 r","Length ratio r"),ylabel=lang("定向整流比 R","Directed ratio R"))
    title(right,lang("b   改变长度比的结果","b   Geometry response"))
    save(fig,"fig1_counterexample")
    fig, axes = panel()
    length = np.unique(np.r_[np.geomspace(.2, 5, 361), .5, 1., 2., 3.])
    departure = np.maximum(length, 1 / length)
    for ax, matched, label in zip(axes, (1., 2.), ("a", "b")):
        lower = np.maximum(matched / departure, matched / (1 + matched))
        upper = np.minimum(matched * departure, 1 + matched)
        ax.fill_between(length, lower, upper, color=TEAL, alpha=.16)
        ax.plot(length, upper, "--", color=TEAL, lw=1.35)
        ax.plot(length, lower, "--", color=TEAL, lw=1.35)
        ax.scatter([1.], [matched], color=INK, s=22, zorder=4)
        ax.set_xscale("log")
        ax.set(xlim=(.2, 5), xticks=[.2,.5,1,2,5], xticklabels=["0.2","0.5","1","2","5"],
               xlabel=lang("相对匹配长度比 ρ","Relative length ratio ρ"),
               ylabel=lang("定向整流比 R","Directed ratio R"))
        title(ax, label + r"   $R_0=" + str(int(matched)) + "$")
    axes[0].plot(length, [by_length(syn["sine"], r).ratio for r in length],
                 color=BLUE, lw=1.3, label=lang("正弦材料","Sine example"))
    axes[0].scatter([3], [33/17], color=ORANGE, s=26, zorder=5,
                    label=lang("四温区构造","Four-bin example"))
    axes[0].legend(loc="lower center", fontsize=7, ncols=2, handlelength=1.3)
    axes[0].set_ylim(.32,2.13)
    axes[1].set_ylim(.45,3.2)
    save(fig, "fig_sharp_bounds")
    names={k:lang(zh,en) for k,zh,en in [
        ("square","方波","Square"),("flat","同高平台","Equal caps"),
        ("optimal_flat","双高度平台","Separate caps")]}
    fig,(left,right)=panel()
    rr=np.unique(np.r_[np.linspace(2.25,3.75,231),2.7,3.,3.3])
    right.axvspan(2.7,3.3,color=TEAL,alpha=.07,lw=0)
    for name in ["square","flat","optimal_flat"]:
        pair=syn[name]
        av,bv=pair.norm(t)
        left.plot(t,bv-av,ls=STYLES[name],c=COLORS[name],label=names[name])
        right.plot(rr,[by_length(pair,x).ratio for x in rr],ls=STYLES[name],c=COLORS[name],
                   label=names[name])
    right.legend(loc="upper left",fontsize=7,frameon=True,
                 facecolor="white",edgecolor="none",framealpha=.88)
    right.scatter([2.7],[by_length(syn["square"],2.7).ratio],s=25,facecolors="white",
                  edgecolors=TEAL,linewidths=1.25,zorder=6)
    left.set(xlim=(0,1),ylim=(-.01,.344),xlabel=lang("归一化温度 θ","Normalized temperature θ"),
             ylabel=lang("累积分布差 d","Cumulative difference d"))
    right.set(xlim=(2.25,3.75),ylim=(1.64,1.95),xticks=[2.4,2.7,3.,3.3,3.6],
              xlabel=lang("长度比 r","Length ratio r"),ylabel=lang("定向整流比 R","Directed ratio R"))
    title(left,lang("a   两个温区的累积差","a   Cumulative difference in each half"))
    title(right,lang("b   容差内的恒定整流比","b   Constant ratio inside the tolerance"))
    save(fig,"fig2_design")
    fig,(left,right)=panel()
    temp=np.linspace(15,275,570)
    pair=real["pchip"]
    left.semilogy(temp,pair.k_a(temp),color=ORANGE,label=lang("无氧铜","Copper"))
    left.semilogy(temp,pair.k_b(temp),color=TEAL,label=lang("高纯硅","Silicon"))
    left.set(xlim=(15,275),xlabel=lang("温度 T / K","Temperature T / K"),
             ylabel=r"$\kappa\,/\,(\mathrm{W}\!\cdot\!\mathrm{m}^{-1}\!\cdot\!\mathrm{K}^{-1})$")
    left.legend(loc="upper right")
    title(left,lang("a   输入的体材料热导率","a   Bulk conductivity inputs"))
    rr=np.geomspace(.075,16,245)
    for m,color,style,label in [("pchip",TEAL,"-","PCHIP"),("linear",BLUE,"--",lang("线性","Linear"))]:
        right.semilogx(rr,[by_length(real[m],x).ratio for x in rr],c=color,ls=style,label=label)
    row=cu[0]
    right.scatter([row["r0"],row["r_feasible"]],[row["matched_R"],row["feasible_R"]],
                  c=[GRAY,ORANGE],s=24,zorder=5)
    right.set(xlim=(rr[0],rr[-1]),xticks=[.1,.3,1,3,10],xticklabels=["0.1","0.3","1","3","10"],
              xlabel=lang("铜 / 硅长度比 r","Copper / silicon length ratio r"),
              ylabel=lang("定向整流比 R","Directed ratio R"))
    right.legend(loc="upper left",fontsize=7)
    title(right,lang("b   两种硅插值下的几何响应","b   Sensitivity to silicon interpolation"))
    save(fig,"fig3_copper_silicon")

    from geometry_audit import smooth_state
    fig, ax = plt.subplots(figsize=(6.4,2.42))
    grid = np.unique(np.r_[np.geomspace(.52,4.65,321), 2/3, 1, 1.5, 3])
    currents = [smooth_state(r)[2:] for r in grid]
    ax.plot(grid,[jf/jr for jf,jr in currents],color=TEAL,lw=2.1)
    ax.axvspan(2/3, 1.5, color=TEAL, alpha=.085, lw=0)
    ax.axhline(1, color=GRAY, lw=.7)
    ax.scatter([1,3],[33/31,17/15],c=[BLUE,ORANGE],s=25,zorder=5)
    ax.set(xlim=(.52,4.65),ylim=(.99,1.16),xticks=[2/3,1,1.5,2,3,4],
           xticklabels=["2/3","1","3/2","2","3","4"],
           xlabel=lang("长度比 r","Length ratio r"),
           ylabel=lang("定向整流比 R","Directed ratio R"))
    ax.grid(axis="y",color="#e3e9e8",lw=.65)
    ax.set_axisbelow(True)
    save(fig,"fig4_local_global")

    # Independent amplitudes. Evaluate both currents directly from temperature
    # bins; dashed line is the envelope, solid line the equal-endpoint design.
    from fractions import Fraction as F
    from robust_lengths import (at_temperature, optimal_constant, physical_transport,
                                square_profile)
    alpha, beta = F(1,5), F(3,5)
    lo, hi = F(29,17), F(19,2)
    _, fitted, _ = optimal_constant(alpha,beta,lo,hi)
    sq = square_profile(alpha,beta)
    fig,(left,right) = panel()
    for profile,col,ls,label in [
        (sq,ORANGE,"--",lang("原方波","Square profile")),
        (fitted,TEAL,"-",lang("割线构造","Secant design"))]:
        ts = sorted({t for t,a,b in sq} | {t for t,a,b in fitted})
        # d=b-a exposes the two independently reconstructed temperature intervals.
        ds = [b-a for _,a,b in (at_temperature(profile,t) for t in ts)]
        left.plot([float(t) for t in ts], [float(v) for v in ds],c=col,ls=ls,label=label)
        geom = np.unique(np.r_[np.linspace(1,11,320),float(lo), 2., 7., float(hi)])
        points = []
        for r in geom:
            _,_,f,g = physical_transport(profile,float(r))
            points.append(float(f/g))
        right.plot(geom,points,c=col,ls=ls,label=label)
    left.axvspan(1/16,5/16,color=BLUE,alpha=.07,lw=0)
    left.axvspan(3/5,4/5,color=BLUE,alpha=.07,lw=0)
    left.set(xlim=(0,1),ylim=(0,.235),xticks=[0,.25,.5,.75,1],
             xlabel=lang("归一化温度 θ","Normalized temperature θ"),
             ylabel=lang("累积差 b − a","Cumulative difference b − a"))
    left.legend(loc="upper left",fontsize=7)
    title(left,lang("a   两处割线替换的温区","a   The two secant intervals"))
    right.axvspan(float(lo),float(hi),color=TEAL,alpha=.07,lw=0)
    right.scatter([2,7],[4/3,4/3],color=ORANGE,s=17,zorder=4)
    right.scatter([float(lo),float(hi)],[1.25,1.25],s=23,facecolor="white",edgecolor=TEAL,zorder=5)
    right.set(xlim=(1,11),ylim=(.985,1.39),xticks=[1,2,4,7,9.5,11],
              xlabel=lang("归一化长度比 ρ","Normalized length ratio ρ"),
              ylabel=lang("定向整流比 R","Directed ratio R"))
    title(right,lang("b   峰值平台与目标恒值区间","b   Peak and target plateaus"))
    save(fig,"fig_general_lengths")
