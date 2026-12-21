"""Build both numerical figures. On macOS, prefer Heiti, then any available CJK face."""

from pathlib import Path
import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.font_manager as fm
import numpy as np
import pandas as pd

R = Path(__file__).resolve().parents[1] / "results"
out = R.parent
for file in [
    "/System/Library/Fonts/STHeiti Medium.ttc",
    "/System/Library/Fonts/Hiragino Sans GB.ttc",
    "/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc",
]:
    if Path(file).exists():
        fm.fontManager.addfont(file)
        plt.rcParams["font.family"] = fm.FontProperties(fname=file).get_name()
        break
plt.rcParams.update(
    {
        "axes.unicode_minus": False,
        "font.size": 12,
        "figure.facecolor": "#FAF9F5",
        "axes.facecolor": "#FAF9F5",
        "text.color": "#112943",
        "axes.labelcolor": "#112943",
        "xtick.color": "#485B6F",
        "ytick.color": "#485B6F",
    }
)
teal = "#00776B"
navy = "#142C46"
red = "#CC4D32"
light = "#D7DFE2"


def style(ax):
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0, pad=7, labelsize=11)
    ax.grid(axis="y", color=light, alpha=0.7)
    ax.set_axisbelow(True)


def label(fig, x, y, txt, size, c=navy):
    fig.text(x, y, txt, fontsize=size, color=c, ha="left", va="center")


fig = plt.figure(figsize=(14, 8.4))
label(
    fig,
    0.056,
    0.943,
    "01     /     GLM     +     NOAA                                      火流星档案复核     ·     公开数据",
    12,
    teal,
)
label(fig, 0.055, 0.863, "两次火流星观测中，部分强光信号被写成了负值", 26)
label(
    fig,
    0.056,
    0.796,
    "每 40 毫秒汇总一次，同一组观测点，两套读数。纵轴为卫星接收的分组能量和，单位为皮焦耳。",
    14,
)
label(fig, 0.059, 0.733, "━━   NOAA 标准解码", 13, teal)
label(fig, 0.275, 0.733, "━━   NASA 事件接口的数值", 13, red)
for k, (yr, txt, ratio) in enumerate(
    [
        (2022, "2022.07.07    新西兰上空    /    GOES-17", "11.76"),
        (2023, "2023.08.05    北太平洋上空    /    GOES-16", "28.03"),
    ]
):
    x = 0.084 + 0.475 * k
    ax = fig.add_axes([x, 0.252, 0.391, 0.332])
    style(ax)
    tab = pd.read_csv(R / f"bins_{yr}.csv")
    label(fig, x - 0.013, 0.649, txt, 15)
    for col, c in [("lcfa", teal), ("public", red)]:
        ax.step(tab.t_ms / 1000, tab[col], where="mid", color=c, lw=2)
    ax.axhline(0, color=navy, lw=0.9)
    ax.set(
        ylim=(-76, 162),
        xlim=(-0.6, 2.05),
        xticks=[-0.5, 0, 0.5, 1, 1.5, 2],
        yticks=[-50, 0, 50, 100, 150],
    )
    label(fig, x + 0.007, 0.178, "源文件总和 / 接口总和", 12)
    label(fig, x + 0.205, 0.178, ratio + " 倍", 18, teal)
label(
    fig,
    0.056,
    0.098,
    "横轴为相对 CNEOS 报告整秒的时间（秒）。0 秒分别对应 UTC 01:49:25 和 19:54:49。",
    12,
)
label(
    fig,
    0.056,
    0.051,
    "部分读数触及上限，底层像素存在缺测。图中倍数只比较同一传感器的两种读法，不能用于修订撞击当量。",
    12,
)
fig.savefig(out / "energy.png", dpi=150)
plt.close(fig)
fig = plt.figure(figsize=(14, 7.6))
label(
    fig,
    0.056,
    0.936,
    "02     /     GOES-16     +     GOES-17                                      双星观测位置核对",
    12,
    teal,
)
label(fig, 0.055, 0.85, "204 条记录中，两颗卫星被放在了同一个位置", 26)
label(
    fig,
    0.056,
    0.773,
    "按事件时间分组。左图只看双星记录，右图只看两侧源文件都能核对的位置异常记录。",
    14,
)
a = pd.read_csv(R / "dual_catalog.csv")
b = pd.read_csv(R / "geometry.csv")
sub = b[b.group.str.contains("same") & b.raw_files_complete]
ax = fig.add_axes([0.097, 0.264, 0.35, 0.35])
style(ax)
ix = np.arange(2018, 2027)
num = a.groupby(a.utc.str[:4].astype(int)).same_location.agg(["sum", "size"])
ax.bar(ix, num["size"], color="#B5CBD6", width=0.72)
ax.bar(ix, num["sum"], color=red, width=0.72)
ax.set(
    xticks=ix,
    xticklabels=[str(n)[-2:] for n in ix],
    ylim=(0, 580),
    yticks=[0, 150, 300, 450],
)
label(fig, 0.058, 0.68, "按年份计数      2018 至 2026 年", 15)
label(fig, 0.095, 0.186, "●  位置相同", 13, red)
label(fig, 0.23, 0.186, "●  位置不同", 13, "#567A90")
ax = fig.add_axes([0.56, 0.264, 0.376, 0.35])
style(ax)
for col, c, labelx in [("catalog", red, "公开接口"), ("source", teal, "源文件")]:
    y = 0 if col == "catalog" else 1
    if y == 1:
        ax.plot([-137.2, -75.2], [y, y], color=c, linewidth=2)
        ax.scatter([-137.2, -75.2], [y, y], s=[180, 180], color=c)
        ax.text(-106, y + 0.18, "经度相隔 62°", ha="center", color=teal, fontsize=13)
    else:
        ax.scatter([-137.2, -75.2], [y, y], s=[190, 90], color=c)
        for z, t, side in [
            (-137.2, "192 条重合", "left"),
            (-75.2, "3 条重合", "right"),
        ]:
            ax.text(z, y + 0.18, t, ha=side, fontsize=13, color=red)
ax.set(
    xlim=(-145, -67),
    ylim=(-0.32, 1.48),
    xticks=[-137.2, -75.2],
    xticklabels=["137.2° W", "75.2° W"],
    yticks=[0, 1],
    yticklabels=["接口", "源文件"],
)
label(fig, 0.524, 0.68, "195 条完整记录的名义星下点经度", 15)
label(
    fig,
    0.056,
    0.100,
    "首条双星记录至 2020 年 4 月 23 日，209 条中有 204 条重合。此后至快照末尾，2,617 条中未再观察到重合。",
    12,
)
label(
    fig,
    0.056,
    0.05,
    "另 9 条只取得一侧源文件。2026 年快照止于 10 月 6 日。图中位置来自文件头，不代表逐时精密星历。",
    12,
)
fig.savefig(out / "origins.png", dpi=150)
plt.close(fig)
