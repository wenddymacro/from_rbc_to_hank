"""读取模型结果与 data/ 中的数据，生成书中全部插图的中英两版 PDF，存入 figures/；--svg 另存网页版用的 SVG。

用法：python3 python/figures.py [图名 ...] [--png] [--svg]
"""

import json
import sys
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib import font_manager

import store

ROOT = Path(__file__).resolve().parents[1]
DATA, OUT = ROOT / "data", ROOT / "figures"
# 前三色在各种色觉下两两可分；线型与空心标记使黑白打印时也能区分
COLORS = ["#257de0", "#f47230", "#00b894", "#191919", "#6a4ce2"]
STYLES = ["-", (0, (4.2, 1.6)), (0, (1.4, 1.3)), (0, (6, 1.5, 1.3, 1.5)), (0, (3, 1))]
MARKERS = [None, "o", "^", "s", "D"]
SIZES = [0, 3.7, 4.2, 3.4, 3.2]
HATCHES = [None, "//////", "....."]
INK, SOFT, GRID = "#191919", "#666666", "#e4e4e4"
LANG = "zh"


def T(zh, en):
    return zh if LANG == "zh" else en


def setup(lang):
    global LANG
    LANG = lang
    # 书中用 macOS 自带的冬青黑体；其他系统依次换用已安装的中文字体
    chinese = ("Hiragino Sans GB", "Microsoft YaHei", "Noto Sans CJK SC", "Source Han Sans SC", "SimHei") if lang == "zh" else ()
    fonts = [name for name in (*chinese, "Arial", "DejaVu Sans") if name in font_manager.get_font_names()]
    plt.rcParams.update({
        "font.family": fonts, "font.size": 7.6, "axes.unicode_minus": False, "pdf.fonttype": 42,
        "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": "#b5b5b5", "axes.linewidth": 0.6,
        "axes.titlesize": 8, "axes.titlelocation": "left", "axes.labelcolor": SOFT, "axes.labelsize": 7.2,
        "text.color": INK, "xtick.color": SOFT, "ytick.color": SOFT, "xtick.labelsize": 6.8, "ytick.labelsize": 6.8,
        "xtick.major.width": 0.5, "ytick.major.width": 0.5, "xtick.major.size": 2.4, "ytick.major.size": 0,
        "axes.grid": True, "axes.grid.axis": "y", "grid.color": GRID, "grid.linewidth": 0.5, "axes.axisbelow": True,
        "lines.linewidth": 1.5, "legend.frameon": False, "legend.fontsize": 7.4, "legend.handlelength": 3.2, "hatch.linewidth": 0.7,
    })


# ---- 读取 ----

@lru_cache(None)
def raw(name):
    return store.load(name, squeeze_me=True, struct_as_record=False)


@lru_cache(None)
def result(name):
    m = raw(name)
    steady = dict(zip(m["names"], np.atleast_1d(m["steady"])))
    if "hank" in name:  # 异质性模块不写 oo_.steady_state，由参数还原所需稳态
        p = dict(zip(m["pnames"], m["params"]))
        k = p["nss"] * (p["alpha"] * (p["eps"] - 1) / p["eps"] / (1 / p["beta"] - 1 + p["delta"])) ** (1 / (1 - p["alpha"]))
        y = p["yss"]
        steady.update(y=y, x=p["delta"] * k, k=k, n=p["nss"], g=p["gss"], c=y - p["delta"] * k - p["gss"], q=1)
        if name == "ch12_hank2":
            steady["c"] = households()["hank2"]["css"]
        steady["w"] = (1 - p["alpha"]) * (p["eps"] - 1) / p["eps"] * y / p["nss"]
    return m["irfs"], steady


@lru_cache(None)
def households():
    return json.loads(store.path("households.json").read_text())


def keep(name, key):
    return np.atleast_1d(getattr(raw(name)["keep"], key))


def irf(name, var, shock, scale=1.0, unit="pct"):
    irfs, steady = result(name)
    r = np.asarray(getattr(irfs, f"{var}_{shock}", np.zeros(40))).ravel() * scale
    return {"pct": 100, "ann": 400, "pp": 100, "gdp": 100}[unit] * r / {"pct": steady.get(var, 1) or 1, "gdp": steady.get("y", 1)}.get(unit, 1)


@lru_cache(None)
def table(name):
    return pd.read_csv(DATA / f"{name}.csv")


def series(name, key):
    d = table(name)
    d = d[d.series == key]
    return pd.Series(d.value.values, index=pd.to_datetime(d.date.astype(str).str.replace(r"-Q(\d)", lambda m: f"-{3 * int(m[1]) - 2:02d}", regex=True)))


def quarterly(s):
    return s.resample("QS").mean()


# ---- 画图骨架 ----

def line(ax, j, *data, color=None, marks=7, **kw):
    """同一幅图中的第 j 条线：0 为实线，其余为不同的虚线加空心标记。标记每条约 marks 个，彼此错开。"""
    n = len(data[-1])
    step = max(2, round(n / marks))
    look = dict(color=color or COLORS[j], ls=STYLES[j], marker=MARKERS[j], ms=SIZES[j], mfc="white", mew=0.9, zorder=3 + 0.1 * j)
    if j:
        look["markevery"] = slice(1 + round((j - 1) * step / 3) % step, n - 1, step)    # 不标末点，免得被图边切去一半
    return ax.plot(*data, **{**look, **kw})[0]


LABEL = {
    "y": ("产出", "Output"), "c": ("消费", "Consumption"), "x": ("投资", "Investment"), "n": ("工时", "Hours"),
    "w": ("实际工资", "Real wage"), "infl": ("通胀", "Inflation"), "rn": ("名义利率", "Nominal rate"), "rr": ("实际利率", "Real rate"),
    "q": ("资本价格 $q$", "Price of capital $q$"), "u": ("资本利用率", "Utilisation"), "k": ("资本", "Capital"), "mc": ("实际边际成本", "Real marginal cost"),
    "spread": ("信贷利差", "Credit spread"), "nw": ("银行净值", "Bank net worth"), "piw": ("工资通胀", "Wage inflation"), "g": ("政府购买", "Government purchases"),
    "cs": ("储蓄者消费", "Savers' consumption"), "ch": ("月光族消费", "Hand-to-mouth consumption"), "rer": ("实际汇率", "Real exchange rate"),
    "em": ("排放", "Emissions"), "ab": ("减排率", "Abatement rate"), "b": ("政府债务", "Public debt"), "v": ("股权价值", "Value of equity"),
    "a": ("生产率", "Productivity"), "lev": ("银行杠杆", "Bank leverage"), "rk": ("资本租金", "Rental rate"), "liq": ("流动资产", "Liquid assets"),
    "gap": ("产出缺口", "Output gap"), "rm": ("实际货币余额", "Real balances"), "pc": ("碳价", "Carbon price"),
}
UNIT = {"pct": ("%", "%"), "ann": ("年化百分点", "annual pp"), "pp": ("百分点", "pp"), "gdp": ("占产出 %", "% of output")}
RATES = {"infl": "ann", "rn": "ann", "rr": "ann", "piw": "ann", "spread": "ann", "ab": "pp"}


def finish(fig, name, handles=None, labels=None, top=None):
    if handles:
        many = len(labels) > 4
        fig.legend(handles, labels, loc="upper center", ncol=min(len(labels), 5), bbox_to_anchor=(0.5, 1.0), handlelength=2.9 if many else 3.4, columnspacing=1.2 if many else 1.8)
    fig.tight_layout(rect=(0, 0, 1, top or (0.94 if handles else 1)), w_pad=1.4, h_pad=1.2)
    folder = OUT / LANG
    folder.mkdir(parents=True, exist_ok=True)
    fig.savefig(folder / f"{name}.pdf")
    if "--png" in sys.argv:
        fig.savefig(folder / f"{name}.png", dpi=130)
    if "--svg" in sys.argv:  # 网页版用
        fig.savefig(folder / f"{name}.svg", transparent=True, metadata={"Date": None})
    plt.close(fig)


def title(ax, zh, en, unit=None):
    tail = f"（{UNIT[unit][0]}）" if LANG == "zh" else f" ({UNIT[unit][1]})"
    ax.set_title(T(zh, en) + (tail if unit else ""))


def grid(name, panels, runs, columns=3, width=6.1, height=1.55, horizon=24, xlabel=("季度", "Quarters")):
    """panels：（变量, 单位或 None, 取数函数）；runs：（图例中文, 图例英文, 取数参数）。"""
    rows = -(-len(panels) // columns)
    fig, axes = plt.subplots(rows, columns, figsize=(width, height * rows + 0.25), squeeze=False)
    for ax in axes.flat[len(panels):]:
        ax.set_visible(False)
    for i, (ax, (names, unit, get)) in enumerate(zip(axes.flat, panels)):
        ax.axhline(0, color="#9a9a9a", lw=0.6, zorder=1)
        for j, (_, _, run) in enumerate(runs):
            y = np.asarray(get(run))[:horizon]
            line(ax, j, np.arange(len(y)), y)
        title(ax, *names, unit)
        ax.margins(x=0.01)
        ax.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(5, integer=True))
        ax.yaxis.set_major_locator(matplotlib.ticker.MaxNLocator(4))
        if i >= len(panels) - columns:
            ax.set_xlabel(T(*xlabel))
    lines = axes.flat[0].get_lines()[1:]
    several = len(runs) > 1
    finish(fig, name, lines if several else None, [T(a, b) for a, b, _ in runs], top=1 - 0.24 / (height * rows + 0.25) if several else None)


def responses(name, variables, runs, **kw):
    """runs：（中文, 英文, (文件, 冲击, 倍数)）。变量可写成 '名:单位'。"""
    panels = []
    for item in variables:
        var, _, unit = item.partition(":")
        unit = unit or RATES.get(var, "pct")
        panels.append((LABEL[var], unit, lambda run, v=var, u=unit: irf(run[0], v, run[1], run[2], u)))
    grid(name, panels, runs, **kw)


def paths(name, variables, runs, **kw):
    """案例文件 keep 中的路径。"""
    panels = [((zh, en), unit, lambda run, v=v: keep(run, v)) for v, zh, en, unit in variables]
    grid(name, panels, runs, **kw)


def dated(ax, years=None):
    ax.xaxis.set_major_locator(matplotlib.dates.YearLocator(years) if years else matplotlib.dates.AutoDateLocator(maxticks=6))
    ax.xaxis.set_major_formatter(matplotlib.dates.DateFormatter("%Y"))


def hp(x, smooth=1600):
    n = len(x)
    d = np.diff(np.eye(n), 2, axis=0)
    return x - np.linalg.solve(np.eye(n) + smooth * d.T @ d, x)


# ---- 由数据算出的案例输入，tables.py 也用 ----

def japan():
    """第 1 章案例：日本人均产出的分解。alpha=0.36，z=A^(1/(1-alpha))，人口为 15 至 64 岁。"""
    d = table("japan").assign(year=lambda x: x.date.astype(str).str[:4].astype(int)).pivot(index="year", columns="series", values="value")
    y, k, jobs, hours = (d[key] for key in ("RGDPNAJPA666NRUG", "RKNANPJPA666NRUG", "EMPENGJPA148NRUG", "AVHWPEJPA065NRUG"))
    pop = table("japan_pop").set_index("date").value.reindex(d.index)
    tfp = y / (k**0.36 * (jobs * hours) ** 0.64)
    return pd.DataFrame(dict(y=y / pop, z=tfp ** (1 / 0.64), ky=k / y, n=jobs * hours / pop, hours=hours, pop=pop))


def rule_deviations():
    """第 3 章案例：联邦基金利率对泰勒规则的偏离，年化百分点。中性实际利率 0.5，通胀目标 2。"""
    rate, price = quarterly(series("us_macro", "FEDFUNDS")), quarterly(series("us_macro", "PCEPILFE"))
    core = 400 * np.log(price / price.shift())
    gap = 100 * (series("us_macro", "GDPC1") / series("us_macro", "GDPPOT") - 1)
    return (rate - 2.5 - 0.8 * (rate.shift() - 2.5) - 0.2 * (1.7 * (core - 2) + 0.5 * gap)).loc["2021":"2023"], core


def price_loss(annual):
    """附录 C.2：稳态年通胀（%）造成的产出损失（%），依次为 Calvo 与 Rotemberg。"""
    eps, theta, beta = 6, 0.75, 0.99
    phi = (eps - 1) * theta / ((1 - theta) * (1 - beta * theta))
    pi = (1 + np.asarray(annual) / 100) ** 0.25
    reset = ((1 - theta * pi ** (eps - 1)) / (1 - theta)) ** (1 / (1 - eps))
    spread = (1 - theta) * reset**-eps / (1 - theta * pi**eps)
    return [100 * (1 - 1 / spread), 100 * phi / 2 * (pi - 1) ** 2]


def fiscal_sizes():
    """第 5 章：各项冲击的倍数，使首季成本为产出的 1%。冲击的标准差都是 0.01。"""
    _, s = result("ch05_fiscal")
    return {"eg": s["y"] / s["g"], "etc": -s["y"] / s["c"], "etl": -s["y"] / (s["w"] * s["n"]), "etk": -s["y"] / (s["rk"] * s["k"])}


# ---- 各图 ----

def f01_cycle():
    fig, axes = plt.subplots(3, 1, figsize=(6.1, 3.4), sharex=True)
    gdp = np.log(series("us_macro", "GDPC1").loc["1960":"2019"])
    base = 100 * hp(gdp.values)
    items = [("PCECC96", "消费", "Consumption"), ("GPDIC1", "投资", "Investment"), ("HOANBS", "工时", "Hours")]
    for ax, (key, zh, en) in zip(axes, items):
        s = np.log(series("us_macro", key).loc["1960":"2019"])
        ax.axhline(0, color="#9a9a9a", lw=0.6)
        a = line(ax, 0, gdp.index, base, color=COLORS[3], lw=1.0)
        b = line(ax, 1, s.index, 100 * hp(s.values), color=COLORS[0], lw=1.2, marks=40)
        title(ax, zh, en, "pct")
        ax.margins(x=0.01)
        ax.yaxis.set_major_locator(matplotlib.ticker.MultipleLocator(10 if key == "GPDIC1" else 2))
        dated(ax, 10)
    finish(fig, "f01_cycle", [a, b], [T("实际国内生产总值", "Real GDP"), T("各分项", "Component in the panel title")], top=0.95)


def f01_irf():
    responses("f01_irf", ["y", "c", "x", "n", "w", "k"], [("", "", ("ch01_rbc", "ea", 1))], horizon=40)


def f01_japan():
    d = japan()
    fig, axes = plt.subplots(1, 3, figsize=(6.1, 2.15))
    years = np.arange(1991, 2001)
    for ax, (s, key, zh, en) in zip(axes, [(d.y, "y", "人均产出", "Output per adult"), (d.n, "n", "人均工时", "Hours per adult"), (d.ky, "ky", "资本产出比", "Capital-output ratio")]):
        lines = [line(ax, 0, years, 100 * (s / s[1991]).loc[1991:2000], color=COLORS[3], lw=1.8)]
        lines += [line(ax, j + 1, years, keep(f"ch01_japan__{v}", key), color=COLORS[j]) for j, v in enumerate(("tfp", "hours"))]
        ax.set_title(T(zh, en))
        ax.set_xticks([1991, 1994, 1997, 2000])
    axes[0].set_ylabel(T("1991 年 = 100", "1991 = 100"))
    finish(fig, "f01_japan", lines, [T("数据", "Data"), T("模型：只有生产率", "Model: productivity only"), T("模型：加上工时缩短", "Model: plus shorter hours")], top=0.89)


def f02_irf():
    runs = [("第 1 章：无摩擦", "Chapter 1: no frictions", ("ch01_rbc", "ea", 1)), ("第 2 章：实际摩擦", "Chapter 2: real frictions", ("ch02_frictions", "ea", 1))]
    responses("f02_irf", ["y", "c", "x", "n", "w", "rr"], runs, horizon=32)


def f02_invest():
    responses("f02_invest", ["y", "c", "x", "n", "q", "u"], [("", "", ("ch02_frictions", "ei", 1))], horizon=32)


def bars(ax, groups, rows, unit=None):
    """groups：横轴分组名；rows：（图例, 数值）。"""
    width = 0.8 / len(rows)
    ax.axhline(0, color="#9a9a9a", lw=0.7)
    out = []
    for j, (_, values) in enumerate(rows):
        x = np.arange(len(groups)) + (j - (len(rows) - 1) / 2) * width
        out.append(ax.bar(x, values, width * 0.9, color=COLORS[j], hatch=HATCHES[j], edgecolor="white", lw=0, zorder=3))
        for a, v in zip(x, values):
            ax.annotate(f"{v:.1f}" if abs(v) < 10 else f"{v:.0f}", (a, v), (0, 2 if v >= 0 else -2), textcoords="offset points", ha="center", va="bottom" if v >= 0 else "top", fontsize=6.6)
    ax.set_xticks(range(len(groups)), groups)
    ax.margins(y=0.16)
    return out


def f02_china():
    fig, axes = plt.subplots(1, 2, figsize=(6.1, 2.3), gridspec_kw={"width_ratios": [1.15, 1]})
    names = [T("最终消费", "Consumption"), T("资本形成", "Capital\nformation"), T("净出口", "Net exports")]
    a = bars(axes[0], names, [("2008", [4.2, 4.6, 0.8]), ("2009", [4.4, 8.4, -3.6]), ("2010", [3.8, 5.6, 0.9])])
    axes[0].set_title(T("各需求对增长的拉动（百分点）", "Contributions to growth (pp)"))
    axes[0].legend(a, ["2008", "2009", "2010"], loc="lower left", ncol=1)
    w, o = keep("ch02_china", "with"), keep("ch02_china", "without")
    b = bars(axes[1], [T("产出", "GDP"), T("消费", "Consumption"), T("投资", "Investment")], [("", [-0.4, 0.2, 3.8]), ("", w), ("", o)])
    axes[1].set_title(T("2009 年相对 2008 年（百分点）", "2009 relative to 2008 (pp)"))
    axes[1].legend(b, [T("数据", "Data"), T("模型：有投资扩张", "Model: with the drive"), T("模型：没有投资扩张", "Model: without it")], loc="upper left")
    finish(fig, "f02_china")


def f03_irf():
    responses("f03_irf", ["y", "c", "x", "infl", "rn", "rr", "n", "w", "mc"], [("", "", ("ch03_nk", "er", 1))], horizon=20)


def f03_compare():
    runs = [("第 2 章：弹性价格", "Chapter 2: flexible prices", ("ch02_frictions", "ea", 1)), ("第 3 章：粘性价格", "Chapter 3: sticky prices", ("ch03_nk", "ea", 1))]
    responses("f03_compare", ["y", "n", "w"], runs, horizon=24, height=1.7)


def f03_data():
    fig, axes = plt.subplots(1, 2, figsize=(6.1, 2.1))
    rate, price = quarterly(series("us_macro", "FEDFUNDS")), quarterly(series("us_macro", "PCEPILFE"))
    core = 100 * (price / price.shift(4) - 1)
    a = line(axes[0], 0, rate.loc["2015":"2025-06"])
    b = line(axes[0], 1, core.loc["2015":"2025-06"])
    axes[0].set_title(T("联邦基金利率与核心通胀（%）", "Federal funds rate and core inflation (%)"))
    axes[0].legend([a, b], [T("联邦基金利率", "Federal funds rate"), T("核心 PCE 通胀，同比", "Core PCE inflation, year on year")], loc="upper left")
    dated(axes[0], 2)
    dev = rule_deviations()[0]
    axes[1].axhline(0, color="#9a9a9a", lw=0.7)
    axes[1].bar(dev.index, dev, 62, color=COLORS[0], zorder=3)
    axes[1].set_title(T("规则偏离 $e_{r,t}$（年化百分点）", "Rule deviations $e_{r,t}$ (annual pp)"))
    dated(axes[1], 1)
    finish(fig, "f03_data")


def f03_fed():
    panels = [((("对通胀的贡献"), "Contribution to inflation"), "ann", lambda r: keep(r, "pi")), (("对产出的贡献", "Contribution to output"), "pct", lambda r: keep(r, "y")), (("对利率的贡献", "Contribution to policy rate"), "ann", lambda r: keep(r, "r"))]
    runs = [("第 3 章：粘性价格", "Chapter 3: sticky prices", "ch03_fed__prices"), ("第 4 章：再加粘性工资", "Chapter 4: sticky wages as well", "ch03_fed__wages")]
    grid("f03_fed", panels, runs, height=1.8, xlabel=("2021 年一季度起的季度", "Quarters from 2021Q1"))


def f04_irf():
    runs = [("第 3 章：弹性工资", "Chapter 3: flexible wages", ("ch03_nk", "er", 1)), ("第 4 章：粘性工资", "Chapter 4: sticky wages", ("ch04_wages", "er", 1))]
    responses("f04_irf", ["y", "c", "x", "n", "w", "infl"], runs, horizon=20)


def f04_data():
    fig, axes = plt.subplots(1, 2, figsize=(6.1, 2.1))
    axes[0].plot(series("euro_unemployment", "ES").loc["2009":"2016"], color=COLORS[0])
    axes[0].set_title(T("西班牙失业率（%）", "Unemployment rate, Spain (%)"))
    for j, (geo, zh, en) in enumerate((("ES", "西班牙", "Spain"), ("DE", "德国", "Germany"))):
        s = series("euro_wages", geo)
        line(axes[1], j, (100 * s / s.loc["2008-01-01"]).loc["2005":"2016"], label=T(zh, en))
    axes[1].set_title(T("每小时名义工资，2008 年一季度 = 100", "Nominal hourly wages, 2008Q1 = 100"))
    axes[1].legend(loc="upper left")
    dated(axes[0], 2), dated(axes[1], 3)
    finish(fig, "f04_data")


def f04_spain():
    variables = [("y", "产出", "Output", "pct"), ("n", "工时", "Hours", "pct"), ("infl", "通胀", "Inflation", "ann")]
    fig, axes = plt.subplots(2, 3, figsize=(6.1, 3.5), sharey="col")
    for i, (regime, zh, en) in enumerate((("peg", "利率固定", "Fixed rate"), ("rule", "泰勒规则", "Taylor rule"))):
        for ax, (v, a, b, unit) in zip(axes[i], variables):
            ax.axhline(0, color="#9a9a9a", lw=0.6)
            lines = [line(ax, j, keep(f"ch04_spain__{regime}_{kind}", v)[:25]) for j, kind in enumerate(("sticky", "flexible"))]
            tail = f"（{UNIT[unit][0]}）" if LANG == "zh" else f" ({UNIT[unit][1]})"
            ax.set_title(T(zh + "：" + a, en + ": " + b.lower()) + tail)
            if i:
                ax.set_xlabel(T("季度", "Quarters"))
    finish(fig, "f04_spain", lines, [T("工资粘性 $\\theta_w=0.75$", "Sticky wages $\\theta_w=0.75$"), T("工资较灵活 $\\theta_w=0.5$", "More flexible wages $\\theta_w=0.5$")], top=0.93)


def f05_irf():
    shocks = [("政府购买增加", "Higher purchases", "eg"), ("增值税下调", "Consumption tax cut", "etc"), ("劳动税下调", "Labour tax cut", "etl"), ("资本税下调", "Capital tax cut", "etk")]
    size = fiscal_sizes()
    runs = [(zh, en, ("ch05_fiscal", s, size[s])) for zh, en, s in shocks]
    responses("f05_irf", ["y", "c", "x", "n", "infl", "b:gdp"], runs, horizon=32)


def f05_debt():
    fig, ax = plt.subplots(figsize=(4.6, 2.0))
    ax.plot(series("us_debt", "GFDEGDQ188S").loc["1966":], color=COLORS[0])
    ax.set_title(T("美国联邦债务占国内生产总值的比重（%）", "US federal debt, percent of GDP"))
    dated(ax, 10)
    finish(fig, "f05_debt")


def f05_vat():
    variables = [("c", "消费", "Consumption", "pct"), ("x", "投资", "Investment", "pct"), ("y", "产出", "Output", "pct"), ("rev", "财政收入", "Tax revenue", "gdp"), ("debt", "政府债务，占年产出", "Public debt, annual output", "pct"), ("infl", "税前价格通胀", "Pre-tax price inflation", "ann")]
    runs = [("永久减税", "Permanent", "ch05_vat__permanent"), ("只减一年", "One year only", "ch05_vat__temporary"), ("提前一年宣布", "Announced a year ahead", "ch05_vat__announced")]
    paths("f05_vat", variables, runs)


def f06_data():
    fig, axes = plt.subplots(1, 3, figsize=(6.1, 2.0))
    axes[0].plot(series("us_credit", "BAA10YM").loc["2006":"2012"], color=COLORS[0])
    axes[0].set_title(T("Baa 债券利差（%）", "Baa bond spread (%)"))
    axes[1].plot(series("us_credit", "WALCL").loc["2006":"2012"] / 1e6, color=COLORS[0])
    axes[1].set_title(T("美联储总资产（万亿美元）", "Fed total assets (USD tn)"))
    for j, (key, zh, en) in enumerate((("GDPC1", "国内生产总值", "GDP"), ("GPDIC1", "私人投资", "Private investment"))):
        s = series("us_macro", key)
        line(axes[2], j, (100 * s / s.loc["2007-10-01"]).loc["2006":"2012"], label=T(zh, en))
    axes[2].set_title(T("2007 年四季度 = 100", "2007Q4 = 100"))
    axes[2].legend(loc="upper right")
    axes[2].set_ylim(68, 124)
    for ax in axes:
        dated(ax, 2)
    finish(fig, "f06_data")


def f06_irf():
    runs = [("第 4 章：没有银行", "Chapter 4: no banks", ("ch04_wages", "er", 1)), ("第 6 章：有银行", "Chapter 6: with banks", ("ch06_banks", "er", 1))]
    responses("f06_irf", ["y", "x", "q", "c", "infl", "spread"], runs, horizon=24)


def f06_crisis():
    variables = [("y", "产出", "Output", "pct"), ("x", "投资", "Investment", "pct"), ("spread", "信贷利差", "Credit spread", "ann"), ("nw", "银行净值", "Bank net worth", "pct"), ("q", "资本价格", "Price of capital", "pct"), ("cb", "央行持有的资本占比", "Central bank share", "pp")]
    runs = [("没有信贷政策", "No credit policy", "ch06_crisis__none"), ("央行按利差放贷", "Central bank lends against the spread", "ch06_crisis__qe")]
    paths("f06_crisis", variables, runs)


def f07_data():
    fig, axes = plt.subplots(1, 2, figsize=(6.1, 2.1))
    axes[0].plot(series("trade", "IMPCH").rolling(12).sum().loc["2014":"2024"] / 1e3, color=COLORS[0])
    axes[0].set_title(T("美国自中国进口，12 个月合计（十亿美元）", "US imports from China, 12-month sum (USD bn)"))
    axes[1].plot(series("trade", "DEXCHUS").resample("MS").mean().loc["2014":"2024"], color=COLORS[0])
    axes[1].set_title(T("人民币汇率（元/美元）", "Exchange rate (yuan per dollar)"))
    for ax in axes:
        dated(ax, 2)
    finish(fig, "f07_data")


def f07_irf():
    pick = [(("本国产出", "Home output"), "pct", "gdp_H"), (("外国产出", "Foreign output"), "pct", "gdp_F"), (("实际汇率", "Real exchange rate"), "pct", "rer"), (("本国消费", "Home consumption"), "pct", "c_H"), (("本国进口", "Home imports"), "pct", "im_H"), (("本国通胀", "Home inflation"), "ann", "infl_H")]
    panels = [(n, u, lambda r, v=v, u=u: irf("ch07_open", v, r[0], r[1], u)) for n, u, v in pick]
    runs = [("本国加息", "Home rate rise", ("er_H", 1)), ("本国关税提高 1 个百分点", "Home tariff up by one point", ("et_H", 0.01 / result("ch07_open")[0].tar_H_et_H[0]))]
    grid("f07_irf", panels, runs)


def f07_tariff():
    variables = [("im_H", "美国自中国进口", "Imports from China", "pct"), ("im_F", "中国自美国进口", "Imports from the US", "pct"), ("rer", "实际汇率", "Real exchange rate", "pct"), ("c_H", "美国消费", "US consumption", "pct"), ("c_F", "中国消费", "Chinese consumption", "pct"), ("infl_H", "美国通胀", "US inflation", "ann")]
    runs = [("只有美国加税", "US tariffs only", "ch07_tariff__us_only"), ("双方加税", "Tariffs on both sides", "ch07_tariff__both")]
    paths("f07_tariff", variables, runs, horizon=20)


def f08_data():
    fig, axes = plt.subplots(1, 2, figsize=(6.1, 2.1))
    for ax, name, scale, zh, en in ((axes[0], "carbon_total", 1e-3, "二氧化碳排放（十亿吨）", "CO$_2$ emissions (Gt)"), (axes[1], "carbon", 1, "排放强度（千克/国际元）", "Emission intensity (kg per PPP dollar)")):
        for j, (key, a, b) in enumerate((("CHN", "中国", "China"), ("USA", "美国", "United States"), ("EUU", "欧盟", "European Union"))):
            s = series(name, key).loc["1990":]
            line(ax, j, s.index, s * scale, label=T(a, b))
        ax.set_title(T(zh, en))
        ax.set_ylim(0)
        dated(ax, 10)
    axes[0].legend(loc="upper left")
    finish(fig, "f08_data")


def f08_irf():
    responses("f08_irf", ["y", "c", "x", "infl", "em", "ab"], [("", "", ("ch08_climate", "epc", 1))], horizon=32)


def f08_ets():
    variables = [("ab", "减排率", "Abatement rate", "pp"), ("em", "排放", "Emissions", "pct"), ("y", "产出", "Output", "pct"), ("x", "投资", "Investment", "pct"), ("c", "消费", "Consumption", "pct"), ("crev", "碳价收入", "Carbon revenue", "gdp")]
    runs = [("60 元，两年到位", "60 yuan within two years", "ch08_ets__current"), ("200 元，十年到位", "200 yuan over ten years", "ch08_ets__gradual"), ("200 元，两年到位", "200 yuan within two years", "ch08_ets__fast")]
    paths("f08_ets", variables, runs, horizon=60)


def f09_data():
    fig, axes = plt.subplots(1, 2, figsize=(6.1, 2.1))
    for j, (key, zh, en) in enumerate((("DSPIC96", "实际可支配收入", "Real disposable income"), ("PCEC96", "实际消费", "Real consumption"))):
        s = series("us_income", key)
        line(axes[0], j, (100 * s / s.loc["2008-01-01"]).loc["2007-07":"2009-06"], label=T(zh, en))
    axes[0].set_title(T("2008 年 1 月 = 100", "January 2008 = 100"))
    axes[0].legend(loc="upper left")
    axes[0].set_ylim(top=108.5)
    axes[1].plot(series("us_income", "PSAVERT").loc["2007-07":"2009-06"], color=COLORS[0])
    axes[1].set_title(T("个人储蓄率（%）", "Personal saving rate (%)"))
    for ax in axes:
        ax.xaxis.set_major_locator(matplotlib.dates.MonthLocator((1, 7)))
        ax.xaxis.set_major_formatter(matplotlib.dates.DateFormatter("%Y-%m"))
    finish(fig, "f09_data")


def f09_irf():
    runs = [("加息，代表性家庭", "Rate rise, representative agent", ("ch09_tank__rank", "er", 1)), ("加息，两类家庭", "Rate rise, two agents", ("ch09_tank", "er", 1))]
    responses("f09_irf", ["y", "c", "x"], runs, horizon=20, height=1.7)


def f09_transfer():
    pick = [(("产出", "Output"), "pct", "y"), (("储蓄者消费", "Savers' consumption"), "pct", "cs"), (("月光族消费", "Hand-to-mouth consumption"), "pct", "ch")]
    panels = [(n, u, lambda r, v=v, u=u: irf("ch09_tank", v, r, 1, u)) for n, u, v in pick]
    grid("f09_transfer", panels, [("普遍发放", "Universal transfer", "etr"), ("只发给月光族", "Targeted transfer", "etrh")], horizon=12, height=1.7)


def f09_rebate():
    variables = [("y", "产出", "Output", "pct"), ("c", "消费", "Consumption", "pct"), ("cs", "储蓄者消费", "Savers", "pct"), ("ch", "月光族消费", "Hand-to-mouth", "pct")]
    paths("f09_rebate", variables, [("", "", "ch09_rebate")], columns=4, height=1.8)


def f10_irf():
    runs = [("第 9 章：没有风险", "Chapter 9: no risk", ("ch09_tank", "er", 1)), ("第 10 章：风险不变", "Chapter 10: acyclical risk", ("ch10_thank", "er", 1)), ("第 10 章：衰退时风险上升", "Chapter 10: countercyclical risk", ("ch10_thank__countercyclical", "er", 1))]
    responses("f10_irf", ["y", "c", "infl"], runs, horizon=20, height=1.75)


def f10_risk():
    responses("f10_risk", ["y", "cs", "ch", "x", "infl", "rn"], [("", "", ("ch10_thank", "ev", 1))], horizon=24)


def f10_savings():
    fig, axes = plt.subplots(1, 3, figsize=(6.1, 2.15))
    ax = axes[0]
    ax.bar(["2021", "2022"], [31.4, 33.5], 0.55, color=COLORS[0], zorder=3)
    for i, v in enumerate((31.4, 33.5)):
        ax.annotate(f"{v}", (i, v), (0, 2), textcoords="offset points", ha="center", fontsize=7)
    ax.set_ylim(0, 40)
    ax.set_title(T("居民储蓄率（%）", "Household saving rate (%)"))
    axes[1].axhline(0, color="#9a9a9a", lw=0.6)
    for j, (v, zh, en) in enumerate((("c", "消费", "Consumption"), ("y", "产出", "Output"))):
        line(axes[1], j, keep("ch10_savings", v), label=T(zh, en))
    axes[1].legend(loc="lower right")
    axes[1].set_title(T("模型：风险上升（%）", "Model: higher risk (%)"))
    axes[2].axhline(0, color="#9a9a9a", lw=0.6)
    line(axes[2], 0, keep("ch10_savings", "c_cut")[:9], label=T("降息 1 个百分点", "1-point rate cut"))
    line(axes[2], 1, keep("ch10_savings", "c_tr")[:9], label=T("定向转移 1% 产出", "Transfer, 1% of output"))
    axes[2].legend(loc="upper right")
    axes[2].set_title(T("对消费的作用（%）", "Effect on consumption (%)"))
    for ax in axes[1:]:
        ax.set_xlabel(T("季度", "Quarters"))
    finish(fig, "f10_savings")


def f11_household():
    h = households()["hank1"]
    fig, axes = plt.subplots(1, 3, figsize=(6.1, 2.1))
    axes[0].bar(range(1, 11), h["groups"], 0.72, color=COLORS[0], zorder=3)
    axes[0].axhline(h["mpc"], color=COLORS[3], lw=0.9, ls="--")
    axes[0].annotate(T(f"平均 {h['mpc']:.2f}", f"average {h['mpc']:.2f}"), (10.4, h["mpc"]), (0, 3), textcoords="offset points", ha="right", fontsize=7)
    axes[0].set_title(T("各财富十分位的边际消费倾向", "MPC by wealth decile"))
    axes[0].set_xticks([1, 4, 7, 10])
    axes[0].set_xlabel(T("财富十分位", "Wealth decile"))
    x = np.linspace(0, 100, 41)
    axes[1].plot(x, x, color="#9a9a9a", lw=0.8, ls="--")
    axes[1].plot(x, 100 * np.array(h["lorenz"]), color=COLORS[0])
    axes[1].annotate(T(f"基尼系数 {h['gini']:.2f}", f"Gini {h['gini']:.2f}"), (6, 84), fontsize=7)
    axes[1].set_title(T("财富洛伦兹曲线", "Lorenz curve of wealth"))
    axes[1].set_xlabel(T("家庭累计占比（%）", "Share of households (%)"))
    axes[2].bar(range(12), h["impc"][:12], 0.72, color=COLORS[0], zorder=3)
    axes[2].set_title(T("跨期边际消费倾向", "Intertemporal MPCs"))
    axes[2].set_xlabel(T("收到收入后的季度", "Quarters after receipt"))
    finish(fig, "f11_household")


def split(name, key, pieces):
    h = households()[key]
    fig, ax = plt.subplots(figsize=(4.6, 2.2))
    css = h["css"]
    ax.axhline(0, color="#9a9a9a", lw=0.6)
    line(ax, 0, 100 * np.array(h["c"]["e_rate"][:20]) / css, color=COLORS[3], lw=1.8, label=T("总响应", "Total"))
    for j, (part, zh, en) in enumerate(pieces):
        line(ax, j + 1, 100 * np.array(h["parts"]["e_rate"][part][:20]) / css, color=COLORS[j], label=T(zh, en))
    ax.set_title(T("加息后消费的变动（%）", "Consumption after a rate rise (%)"))
    ax.set_xlabel(T("季度", "Quarters"))
    ax.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(5, integer=True))
    ax.legend(loc="lower right")
    finish(fig, name)


def f11_split():
    split("f11_split", "hank1", [("ra", "资产回报（直接效应）", "Asset returns (direct)"), ("inc", "可支配收入（间接效应）", "Disposable income (indirect)")])


def f11_payments():
    variables = [("c", "消费", "Consumption", "pct"), ("y", "产出", "Output", "pct"), ("infl", "通胀", "Inflation", "ann"), ("atot", "家庭资产", "Assets", "gdp")]
    paths("f11_payments", variables, [("", "", "ch11_payments")], columns=4, height=1.8, xlabel=("2020 年二季度起的季度", "Quarters from 2020Q2"))


def f11_saving():
    fig, ax = plt.subplots(figsize=(4.6, 2.0))
    ax.plot(series("us_income", "PSAVERT").loc["2018":"2024"], color=COLORS[0])
    ax.set_title(T("美国个人储蓄率（%）", "US personal saving rate (%)"))
    dated(ax, 1)
    finish(fig, "f11_saving")


def f12_household():
    h = households()["hank2"]
    share, mpc = keep("ch12_mortgage", "share"), keep("ch12_mortgage", "mpc")
    names = [T("贫穷\n月光族", "Poor\nHtM"), T("富裕\n月光族", "Wealthy\nHtM"), T("其他", "Others")]
    fig, axes = plt.subplots(1, 3, figsize=(6.1, 2.15))
    for ax, values, form, zh, en in ((axes[0], 100 * share, "{:.0f}", "占家庭的比重（%）", "Share of households (%)"), (axes[1], mpc, "{:.2f}", "季度边际消费倾向", "Quarterly MPC")):
        ax.bar(names, values, 0.6, color=COLORS[0], zorder=3)
        for i, v in enumerate(values):
            ax.annotate(form.format(v), (i, v), (0, 2), textcoords="offset points", ha="center", fontsize=7)
        ax.set_title(T(zh, en))
        ax.margins(y=0.14)
    one = households()["hank1"]["impc"]
    line(axes[2], 0, one[:16], label=T("一资产", "One asset"))
    line(axes[2], 1, h["impc"][:16], label=T("两资产", "Two assets"))
    axes[2].set_title(T("跨期边际消费倾向", "Intertemporal MPCs"))
    axes[2].set_xlabel(T("季度", "Quarters"))
    axes[2].legend()
    finish(fig, "f12_household")


def f12_split():
    split("f12_split", "hank2", [("ra", "非流动资产回报", "Illiquid return"), ("inc", "可支配收入", "Disposable income"), ("rb", "流动资产回报", "Liquid return")])


FIVE = [("代表性家庭", "Representative agent", "ch09_tank__rank"), ("两类家庭", "TANK", "ch09_tank"), ("易处理 HANK", "THANK", "ch10_thank"), ("一资产 HANK", "One-asset HANK", "ch11_hank1"), ("两资产 HANK", "Two-asset HANK", "ch12_hank2")]


def f12_compare():
    fig, axes = plt.subplots(2, 3, figsize=(6.1, 3.6))
    for i, (shock, zh, en) in enumerate((("er", "加息", "Rate rise"), ("etr", "普遍发放", "Universal transfer"))):
        for ax, var in zip(axes[i], ("y", "c", "x")):
            ax.axhline(0, color="#9a9a9a", lw=0.6)
            for j, (_, _, name) in enumerate(FIVE):
                if shock == "etr" and name == "ch10_thank":
                    continue
                line(ax, j, irf(name, var, shock)[:16], lw=1.3)
            ax.set_title(T(zh + "：" + LABEL[var][0] + "（%）", en + ": " + LABEL[var][1].lower() + " (%)"))
            if i:
                ax.set_xlabel(T("季度", "Quarters"))
    finish(fig, "f12_compare", axes[0, 0].get_lines()[1:], [T(a, b) for a, b, _ in FIVE], top=0.87)


def f12_mortgage():
    fig, axes = plt.subplots(1, 2, figsize=(6.1, 2.2), sharey=True)
    names = [("贫穷月光族", "Poor hand-to-mouth"), ("富裕月光族", "Wealthy hand-to-mouth"), ("其他家庭", "Other households")]
    for ax, key, zh, en in ((axes[0], "once", "一次性发放", "One-off payment"), (axes[1], "flow", "利息减少，持续十年", "Lower interest for ten years")):
        for j, (a, b) in enumerate(names):
            line(ax, j, keep("ch12_mortgage", f"{key}{j + 1}")[:16], label=T(a, b))
        ax.set_title(T(zh, en))
        ax.set_xlabel(T("季度", "Quarters"))
        ax.set_ylim(0, 1.12)
    axes[0].set_ylabel(T("每一元的消费增量", "Consumption per yuan received"))
    axes[0].legend(loc="upper right")
    finish(fig, "f12_mortgage")


# ---- 附录中的替换设定 ----

BASE4 = ("第 4 章", "Chapter 4", "ch04_wages")


def versus(name, variables, runs, shock, scale=1, **kw):
    """几个模型对同一冲击的响应。runs：（中文, 英文, 结果名）。"""
    responses(name, variables, [(a, b, (n, shock, scale)) for a, b, n in runs], **kw)


def f20_rotemberg():
    annual = np.linspace(0, 12, 121)
    loss = price_loss(annual)
    fig, axes = plt.subplots(1, 3, figsize=(6.1, 1.95))
    names = [("Calvo", "Calvo"), ("Rotemberg", "Rotemberg")]
    for j, r in enumerate(loss):
        line(axes[0], j, annual, r)
    axes[0].set_title(T("稳态的产出损失（%）", "Steady-state output loss (%)"))
    axes[0].set_xlabel(T("年通胀率（%）", "Annual inflation (%)"))
    for ax, v, unit in ((axes[1], "y", "pct"), (axes[2], "infl", "ann")):
        ax.axhline(0, color="#9a9a9a", lw=0.6)
        for j, kind in enumerate(("calvo", "rotemberg")):
            for tail in ("", "_up"):
                line(ax, j, keep(f"alt_largeshock__{kind}{tail}", v)[:16])
        title(ax, *LABEL[v], unit)
        ax.set_xlabel(T("季度", "Quarters"))
    finish(fig, "f20_rotemberg", axes[0].get_lines(), [T(*n) for n in names], top=0.88)


def f21_prices():
    runs = [BASE4, ("Kimball 聚合", "Kimball aggregation", "alt_kimball"), ("部分指数化", "Partial indexation", "alt_indexation")]
    versus("f21_prices", ["infl", "piw", "y"], runs, "er", -1, horizon=20, height=1.75)


def f22_gap():
    fig, axes = plt.subplots(1, 3, figsize=(6.1, 1.95))
    runs = [("自然产出", "Natural output", "alt_gap", {"y": "yf"}), ("利率对产出水平反应", "Rate responds to output", "alt_gap__level", {}), ("利率对产出缺口反应", "Rate responds to the gap", "alt_gap", {})]
    for ax, var, unit in zip(axes, ("y", "gap", "infl"), ("pct", "pp", "ann")):
        ax.axhline(0, color="#9a9a9a", lw=0.6)
        for j, (_, _, name, other) in enumerate(runs):
            if var == "y" or not other:
                line(ax, j, irf(name, other.get(var, var), "ea", 1, unit)[:24])
        title(ax, *LABEL[var], "pct" if var == "gap" else unit)
        ax.set_xlabel(T("季度", "Quarters"))
    finish(fig, "f22_gap", axes[0].get_lines()[1:], [T(a, b) for a, b, *_ in runs], top=0.88)


def f23_habits():
    runs = [("外部习惯（第 4 章）", "External (Chapter 4)", "ch04_wages"), ("内部习惯", "Internal", "alt_habits"), ("固定参照", "Fixed reference", "alt_habits__fixed")]
    versus("f23_habits", ["c", "y", "infl"], runs, "er", -1, horizon=20, height=1.75)


def f24_public():
    runs = [("不影响效用（第 4 章）", "Not in utility (Chapter 4)", "ch04_wages"), ("替代", "Substitutes", "alt_publicgood"), ("互补", "Complements", "alt_publicgood__complement")]
    versus("f24_public", ["c", "y", "infl"], runs, "eg", 1, horizon=20, height=1.75)


def f25_capital():
    runs = [("投资调整成本（第 4 章）", "Investment adjustment costs (Chapter 4)", "ch04_wages"), ("资本调整成本", "Capital adjustment costs", "alt_capital")]
    versus("f25_capital", ["x", "q", "y"], runs, "er", -1, horizon=20, height=1.75)


def f26_utilisation():
    runs = [("资源成本（第 4 章）", "Resource cost (Chapter 4)", "ch04_wages"), ("各占一半", "Half and half", "alt_utilisation__half"), ("折旧", "Depreciation", "alt_utilisation")]
    versus("f26_utilisation", ["u", "infl", "y"], runs, "er", -1, horizon=20, height=1.75)


def f27_materials():
    runs = [BASE4, ("中间投入品", "Intermediate inputs", "alt_materials__nofix"), ("固定成本", "Fixed cost", "alt_materials__fixonly"), ("两者", "Both", "alt_materials")]
    versus("f27_materials", ["mc", "infl", "y"], runs, "er", -1, horizon=20, height=1.75)


def f28_money():
    runs = [("利率规则：降息", "Interest-rate rule: rate cut", "alt_money"), ("货币规则：货币扩张", "Money-growth rule: expansion", "alt_money__quantity")]
    versus("f28_money", ["rn", "rm", "infl", "y"], runs, "er", -1, columns=4, height=1.75, horizon=20)


def f29_growth():
    fig, axes = plt.subplots(1, 3, figsize=(6.1, 1.95))
    trend = np.cumsum(irf("alt_growth", "gz", "egz"))
    for ax, var in zip(axes, ("y", "c", "x")):
        ax.axhline(0, color="#9a9a9a", lw=0.6)
        line(ax, 1, trend[:32], color=COLORS[3], lw=1.1)
        line(ax, 0, (irf("alt_growth", var, "egz") + trend)[:32])
        ax.set_title(T(LABEL[var][0] + "，对原趋势的偏离（%）", LABEL[var][1] + ", % from old trend"))
        ax.set_xlabel(T("季度", "Quarters"))
    lines = axes[0].get_lines()
    finish(fig, "f29_growth", [lines[2], lines[1]], [T("变量的水平", "Level of the variable"), T("趋势水平 $Z_t$", "Trend level $Z_t$")], top=0.88)


INVOICED = [("生产者货币", "Producer currency", "alt_world__pcp"), ("进口国货币", "Local currency", "alt_world__lcp"), ("美元", "Dollar", "alt_world__dcp")]


def f30_world():
    pick = [(("美国自欧元区进口", "US imports from euro area"), "pct", "im_US_EA"), (("欧元区自美国进口", "Euro area imports from US"), "pct", "im_EA_US"), (("欧元区自中国进口", "Euro area imports from China"), "pct", "im_EA_CN"),
            (("美国产出", "US output"), "pct", "gdp_US"), (("欧元区产出", "Euro area output"), "pct", "gdp_EA"), (("欧元区通胀", "Euro area inflation"), "ann", "infl_EA")]
    grid("f30_world", [(n, u, lambda r, v=v, u=u: irf(r, v, "er_US", 1, u)) for n, u, v in pick], INVOICED, horizon=16)


def f31_trade():
    pick = [(("本国进口", "Home imports"), "pct", "im_H"), (("本国产出", "Home output"), "pct", "gdp_H"), (("本国消费", "Home consumption"), "pct", "c_H"), (("实际汇率", "Real exchange rate"), "pct", "rer"), (("本国净出口", "Home net exports"), "gdp", "tb_H"), (("外国产出", "Foreign output"), "pct", "gdp_F")]
    y = result("alt_trade")[1]["y_H"]
    get = lambda r, v, u: irf("alt_trade", v, r[0], r[1], "pp") / y if u == "gdp" else irf("alt_trade", v, r[0], r[1], u)
    runs = [("关税", "Tariff", ("et_H", 1)), ("冰山成本", "Iceberg cost", ("eic_H", 1)), ("分销成本", "Distribution cost", ("eds_H", 1)), ("外币债券偏好", "Preference for foreign bonds", ("epb", 1))]
    grid("f31_trade", [(n, u, lambda r, v=v, u=u: get(r, v, u)) for n, u, v in pick], runs)


def f32_cbam():
    pick = [(("本国排放", "Home emissions"), "pct", "em_H"), (("本国进口", "Home imports"), "pct", "im_H"), (("外国排放", "Foreign emissions"), "pct", "em_F")]
    runs = [("没有边境调节", "No border adjustment", "alt_cbam__none"), ("有边境调节", "With border adjustment", "alt_cbam")]
    grid("f32_cbam", [(n, u, lambda r, v=v: irf(r, v, "epc_H")) for n, u, v in pick], runs, horizon=32, height=1.75)


def f33_macropru():
    runs = [("没有审慎政策（第 6 章）", "No macroprudential policy (Chapter 6)", "ch06_banks"), ("逆周期费率", "Countercyclical levy", "alt_macropru")]
    versus("f33_macropru", ["y", "x", "c", "spread", "nw", "infl"], runs, "exi", -1, horizon=32)


def f34_carbon():
    tools = [("碳税（第 8 章）", "Carbon tax (Chapter 8)", "ch08_climate"), ("总量控制", "Cap", "alt_carbon__cap"), ("强度目标", "Intensity target", "alt_carbon__intensity")]
    fig, axes = plt.subplots(2, 3, figsize=(6.1, 3.4))
    for i, (shock, zh, en) in enumerate((("ea", "生产率上升", "Productivity"), ("ekc", "排放强度上升", "Emission intensity"))):
        for ax, var in zip(axes[i], ("em", "pc", "y")):
            ax.axhline(0, color="#9a9a9a", lw=0.6)
            for j, (_, _, name) in enumerate(tools):
                line(ax, j, irf(name, var, shock)[:32])
            ax.set_title(T(zh + "：" + LABEL[var][0] + "（%）", en + ": " + LABEL[var][1].lower() + " (%)"))
            ax.margins(y=0.08)
            if i:
                ax.set_xlabel(T("季度", "Quarters"))
    finish(fig, "f34_carbon", axes[0, 0].get_lines()[1:], [T(a, b) for a, b, _ in tools], top=0.93)


FIGURES = {k: v for k, v in list(globals().items()) if k[0] == "f" and k[1:3].isdigit()}


def draw(lang, names):
    setup(lang)
    for name in names:
        FIGURES[name]()


if __name__ == "__main__":
    wanted = [a for a in sys.argv[1:] if not a.startswith("-")] or list(FIGURES)
    with ProcessPoolExecutor(4) as pool:
        for job in [pool.submit(draw, lang, wanted[i::2]) for lang in ("zh", "en") for i in (0, 1)]:
            job.result()
    print(f"{len(wanted)} 张图，中英各一版 → {OUT}")
