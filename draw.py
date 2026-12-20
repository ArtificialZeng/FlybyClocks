"""Regenerate the figures from the evidence tables. Requires matplotlib and a Chinese font."""

import csv
from datetime import datetime, timedelta
import math
import os
from pathlib import Path
import matplotlib

matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib import patches as m
from matplotlib.font_manager import FontProperties
from matplotlib.lines import Line2D

root = Path(__file__).resolve().parent


def rows(name):
    with open(root / "data" / (name + ".csv"), encoding="utf-8-sig", newline="") as s:
        return list(csv.DictReader(s))


cn = next(
    (
        p
        for p in [
            os.environ.get("CJK_FONT", ""),
            "/System/Library/Fonts/STHeiti Medium.ttc",
            "/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc",
            "C:/Windows/Fonts/msyh.ttc",
        ]
        if p and Path(p).is_file()
    ),
    None,
)
if not cn:
    raise RuntimeError("Set CJK_FONT to a local font supporting Chinese.")
font = FontProperties(fname=cn)
navy, paper, ink, dim, slate, ivory = (
    "#0b2132",
    "#f8f8f4",
    "#102d3b",
    "#536a72",
    "#b1c8d4",
    "#f4f8fa",
)
aqua = "#64dfce"
gold = "#f7be59"


def canvas(h, bg):
    global fig, ax
    fig = plt.figure(figsize=(12, h / 100), dpi=170, facecolor=bg)
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set(xlim=(0, 1200), ylim=(h, 0))
    ax.axis("off")


def text(x, y, s, size=15, c=ink, a="left", mono=False, bold=False):
    opts = (
        dict(family="DejaVu Sans Mono", weight="bold" if bold else "normal")
        if mono
        else dict(fontproperties=font)
    )
    ax.text(x, y, str(s), va="center", ha=a, fontsize=size, color=c, **opts)


def rule(x, y, x2, y2, c, w=1, style="-"):
    ax.add_line(
        Line2D([x, x2], [y, y2], lw=w, c=c, ls=style, solid_capstyle="round", zorder=1)
    )


def circ(x, y, r, c, edge="none", width=1):
    ax.add_patch(m.Circle((x, y), r, fc=c, ec=edge, lw=width, zorder=2))


def box(x, y, w, h, c):
    ax.add_patch(m.Rectangle((x, y), w, h, color=c, linewidth=0))


def save(name):
    file = root / "figures" / (name + ".png")
    file.parent.mkdir(exist_ok=True)
    fig.savefig(file, dpi=170)
    if os.getenv("PREVIEW"):
        fig.savefig(Path(os.environ["PREVIEW"]) / (name + ".png"), dpi=73)
    plt.close(fig)


def lh1():
    d = next(r for r in rows("pairs") if r["des"] == "2024 LH1")
    parse = datetime.fromisoformat
    times = [
        parse(d["min2a"]),
        max(parse(d["max2a"]), parse(d["max2b"])),
        parse(d["approach"]),
        parse(d["published"]),
    ]
    x = (
        lambda t: 100
        + 976 * (t - times[0]).total_seconds() / (times[-1] - times[0]).total_seconds()
    )
    canvas(524, navy)
    text(
        56,
        48,
        "FLYBY CLOCKS    /    2024 LH1     06 JUN 2024     UTC",
        13,
        aqua,
        mono=True,
        bold=True,
    )
    text(55, 111, "小行星飞过地球时，公报还没发出", 28, ivory)
    text(
        57,
        167,
        "两地在最近点前约 3 小时 26 分已各有两条观测。专门公报在最近点后约 2 小时 34 分刊出。",
        15.3,
        slate,
    )
    mid = x(times[2])
    rule(65, 333, mid, 333, aqua, 2.0)
    rule(mid, 333, 1140, 333, gold, 2.0)
    for i, (t, name) in enumerate(
        zip(times, ["发现标记", "两站达到复测条件", "到达最近点", "公报发布"])
    ):
        pos = x(t)
        c = aqua if i < 2 else gold if i == 3 else ivory
        if i in (0, 2):
            rule(pos, 305, pos, 328, c, 1.4)
            text(pos, 244, name, 15, c, "center")
            text(
                pos,
                280,
                (t + timedelta(seconds=0.5)).strftime("%H:%M:%S"),
                17,
                ivory,
                "center",
                True,
                True,
            )
        else:
            rule(pos, 339, pos, 363, c, 1.4)
            text(
                pos,
                389,
                (t + timedelta(seconds=0.5)).strftime("%H:%M:%S"),
                17,
                ivory,
                "center",
                True,
                True,
            )
            text(pos, 425, name, 15, c, "center")
        circ(pos, 333, 10, navy, c, 2)
        circ(pos, 333, 4, c)
    rule(55, 462, 1145, 462, "#385562")
    text(
        55,
        494,
        "按世界时等比例排列，时刻取至秒。ESA 未给出提示的确切时间，图中未标。",
        12.7,
        slate,
    )
    text(1146, 494, "JPL  /  MPC  2024-L71", 12.3, ivory, "right", True)
    save("lh1")


def pairplot():
    data = [r for r in rows("pairs") if r["cohort"] == "2016-25"]
    assert len(data) == 94
    canvas(640, paper)
    text(52, 53, "94 次双站观测，离飞掠还有多久？", 23)
    text(
        54,
        111,
        "每个点是一次飞掠。左上方的点代表双站复测距飞掠很近，但公报很晚才刊出。",
        14.5,
        dim,
    )
    x = lambda u: 166 + math.log(u / 0.75) / math.log(96 / 0.75) * 956
    y = lambda u: 540 - math.log(u / 0.4) / math.log(40000 / 0.4) * 357
    text(60, 158, "公报晚于最近点", 12, dim)
    for t, name in [
        (1, "1 小时"),
        (6, "6 小时"),
        (24, "1 天"),
        (168, "7 天"),
        (720, "30 天"),
        (8760, "1 年"),
    ]:
        rule(165, y(t), 1125, y(t), "#cfdbdb")
        text(133, y(t), name, 12, dim, "right")
    for t, name in [
        (1, "1 小时"),
        (3, "3 小时"),
        (6, "6 小时"),
        (12, "12 小时"),
        (24, "1 天"),
        (48, "2 天"),
        (72, "3 天"),
    ]:
        rule(x(t), 177, x(t), 540, "#cfdbdb")
        text(x(t), 567, name, 12, dim, "center")
    rule(165, 540, 1125, 540, "#67838a")
    for r in data:
        p = x(float(r["paired_lead"]))
        post = (
            datetime.fromisoformat(r["published"])
            - datetime.fromisoformat(r["approach"])
        ).total_seconds() / 3600
        v = y(post)
        circ(p, v, 5.1, "#007e74b0")
        if r["des"] in ["2024 LH1", "2021 KB22", "2018 SD2"]:
            circ(p, v, 6.6, "#b84024")
            dx = 17 if p < 850 else -17
            text(
                p + dx,
                v - 5,
                r["des"],
                12,
                "#942e20",
                "left" if dx > 0 else "right",
                True,
                True,
            )
    text(
        647,
        613,
        "两站达到复测条件时，距离最近点还有多长时间（两轴均为对数刻度）",
        13.7,
        ink,
        "center",
    )
    save("pairs")


def gates():
    main = [e for e in rows("events") if e["cohort"] == "2016-25"]
    assert len(main) == 1144
    groups = [
        sum(
            datetime.fromisoformat(t["flag_minute"])
            < datetime.fromisoformat(t["ca_utc"])
            for t in main
        ),
        sum(int(t["cross"]) for t in main),
        sum(int(t["pair"]) for t in main),
    ]
    canvas(415, paper)
    text(48, 50, "从 1,144 次飞掠中选出双站案例", 23)
    text(49, 101, "2016–2025 年，每条横柱都是上一组的子集。", 14, dim)
    for i, (label, total) in enumerate(
        zip(
            [
                "全部已编目的近距离飞掠",
                "发现标记早于最近点",
                "且专门公报晚于最近点",
                "再要求两站复测及索引匹配",
            ],
            [len(main)] + groups,
        )
    ):
        yy = 166 + i * 66
        text(49, yy, label, 15)
        width = 687 * total / len(main)
        box(375, yy - 15, width, 30, ["#9ab0b3", "#437b8c", "#115a72", "#b54224"][i])
        text(1139, yy, format(total, ","), 17, ink, "right", True, True)
    save("selection")


if __name__ == "__main__":
    lh1()
    gates()
    pairplot()
