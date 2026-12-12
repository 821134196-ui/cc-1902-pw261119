#!/usr/bin/env python3
# make_plots.py — 漫顶冲刷验证曲线绘制
# 数据来自 /workspace/results（本求解器自身输出），图件写回同目录。
# 设计规则（dataviz skill）：每面板单一纵轴（小倍数，绝无双轴）；2px 细线；
# 类别色固定次序（蓝 slot1 / 橙 slot2，已通过 CVD/对比校验）；
# 参考解额外用虚线做次级编码，身份不依赖颜色；单序列不设图例，标题即命名。
import csv
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

RES = "/workspace/results"

# 已校验调色板（light surface #fcfcfb）
BLUE = "#2a78d6"      # slot 1：数值解 / 1D
ORANGE = "#eb6834"    # slot 2：理论解 / 2D
SURFACE = "#fcfcfb"
INK = "#0b0b0b"
INK2 = "#52514e"
MUTED = "#898781"
GRID = "#e1e0d9"
BASE = "#c3c2b7"

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans"],
    "font.size": 11,
    "text.color": INK,
    "axes.edgecolor": BASE,
    "axes.labelcolor": INK2,
    "axes.titlecolor": INK,
    "xtick.color": MUTED,
    "ytick.color": MUTED,
    "axes.grid": True,
    "grid.color": GRID,
    "grid.linewidth": 0.8,
    "axes.axisbelow": True,
    "figure.facecolor": SURFACE,
    "axes.facecolor": SURFACE,
    "savefig.facecolor": SURFACE,
    "legend.frameon": False,
})


def read_csv(name):
    with open(os.path.join(RES, name), newline="") as f:
        rows = list(csv.DictReader(f))
    return rows


def col(rows, key, cast=float):
    return [cast(r[key]) for r in rows]


def style_ax(ax, xlabel, ylabel, title):
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    ax.set_title(title, fontsize=12, pad=10, loc="left")
    for spine in ("top", "right"):
        ax.spines[spine].set_visible(False)
    ax.spines["left"].set_color(BASE)
    ax.spines["bottom"].set_color(BASE)


# ---------------------------------------------------------------------------
# 图 1：漫顶冲刷 —— 水跃位置 & 坝顶高程（验收项 2 的两条曲线，双面板、各自单轴）
# ---------------------------------------------------------------------------
br = read_csv("breach_curves.csv")
t_br = col(br, "time")
jump = col(br, "jump_x")
crest1d = col(br, "crest_z")
# jump_x == -1 为“水跃尚未形成”哨兵，绘图时剔除
tj = [tt for tt, jx in zip(t_br, jump) if jx >= 0.0]
jx = [jx for jx in jump if jx >= 0.0]

b2 = read_csv("breach2d_curves.csv")
t2 = col(b2, "time")
crest2d = col(b2, "crest_z")

fig1, (axA, axB) = plt.subplots(2, 1, figsize=(8.2, 8.6), sharex=False)

# 面板 A：水跃位置（单序列，蓝色；标题命名，不设图例）
axA.plot(tj, jx, color=BLUE, linewidth=2.0, marker="o", markersize=4.5,
         markerfacecolor=BLUE, markeredgecolor=SURFACE, markeredgewidth=0.8,
         label="Hydraulic-jump position")
style_ax(axA, "time t (s)", "jump position x (m)",
         "Hydraulic-jump position vs time (overtopping breach, 1D)")
axA.annotate(f"{len(jx)} tracked positions", xy=(0.02, 0.95), xycoords="axes fraction",
             va="top", ha="left", fontsize=9.5, color=INK2)

# 面板 B：坝顶高程（两序列：1D 蓝实线 / 2D 橙实线，图例 + 直接末端标注）
axB.plot(t_br, crest1d, color=BLUE, linewidth=2.0, label="1D solver")
axB.plot(t2, crest2d, color=ORANGE, linewidth=2.0, linestyle="--", label="2D solver")
axB.scatter([t_br[-1]], [crest1d[-1]], color=BLUE, s=42, zorder=5,
            edgecolor=SURFACE, linewidth=0.8)
axB.scatter([t2[-1]], [crest2d[-1]], color=ORANGE, s=42, zorder=5,
            edgecolor=SURFACE, linewidth=0.8)
axB.annotate(f"1D {crest1d[-1]:.4f} m", xy=(t_br[-1], crest1d[-1]),
             xytext=(-8, 8), textcoords="offset points", ha="right",
             fontsize=9.5, color=INK2)
axB.annotate(f"2D {crest2d[-1]:.4f} m", xy=(t2[-1], crest2d[-1]),
             xytext=(-8, -14), textcoords="offset points", ha="right",
             fontsize=9.5, color=INK2)
style_ax(axB, "time t (s)", "dam-crest elevation z_b (m)",
         "Dam-crest elevation vs time (1D vs 2D)")
axB.legend(loc="upper right", fontsize=10)

fig1.tight_layout(h_pad=3.2)
out1 = os.path.join(RES, "breach_curves.png")
fig1.savefig(out1, dpi=150)
plt.close(fig1)
print("wrote", out1)

# ---------------------------------------------------------------------------
# 图 2：Stoker 湿底溃坝 —— 水激波位置 数值解 vs 理论解（精度验证）
# ---------------------------------------------------------------------------
jk = read_csv("jump_curves.csv")
t_jk = col(jk, "time")
x_num = col(jk, "jump_x_numerical")
x_th = col(jk, "jump_x_theory")

fig2, ax = plt.subplots(figsize=(8.2, 5.0))
ax.plot(t_jk, x_num, color=BLUE, linewidth=2.0, marker="o", markersize=6,
        markerfacecolor=BLUE, markeredgecolor=SURFACE, markeredgewidth=0.8,
        label="numerical (WENO5-FV)")
ax.plot(t_jk, x_th, color=ORANGE, linewidth=2.0, linestyle="--",
        label="Stoker theory (shock S = 2.946)")
err = max(abs(a - b) for a, b in zip(x_num, x_th))
ax.annotate(f"max |numerical − theory| = {err:.4f} m  (dx = 0.05 m)",
            xy=(0.02, 0.06), xycoords="axes fraction", va="bottom", ha="left",
            fontsize=10, color=INK2)
style_ax(ax, "time t (s)", "shock position x (m)",
         "Wet-bed dam-break shock position: numerical vs Stoker theory (1D)")
ax.legend(loc="upper left", fontsize=10)
fig2.tight_layout()
out2 = os.path.join(RES, "stoker_jump_validation.png")
fig2.savefig(out2, dpi=150)
plt.close(fig2)
print("wrote", out2)
