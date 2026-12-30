"""复算书中的数值表、案例输入值和正文引用的主要数字，并与书上印出的数字逐个比较。

用法：python3 python/tables.py [章号或附录字母 ...]     例如 1 3 C
      加 --all 列出每一个数字，默认只列汇总与不符的项目
每一项写明书上的数字与现在算出的数字，差别超过印出的最后一位的一半即为不符。
"""

import re
import sys
from pathlib import Path

import numpy as np

import figures as f
import store

ROWS = []


def check(what, printed, value):
    """printed 是书上印出的数字，写成字符串以保留位数；可以是用空格隔开的一串。"""
    values = np.atleast_1d(np.asarray(value, float)).ravel()
    texts = printed.split()
    assert len(texts) == len(values), (what, texts, values)
    for text, number in zip(texts, values):
        digits = len(text.partition(".")[2])
        good = abs(float(text) - number) <= 0.5 * 10**-digits * (1 + 1e-6)
        ROWS.append((PLACE, what, text, number, good))


def I(name, var, shock, scale=1, unit="pct"):
    return f.irf(name, var, shock, scale, unit)


def K(name, *keys):
    found = [f.keep(name, key) for key in keys]
    return found[0] if len(found) == 1 else found


def growth(x, lags=2):
    """由脉冲响应算出增长率的自相关系数。"""
    d = np.diff(np.concatenate([[0], x]))
    return [float(d[k:] @ d[: len(d) - k] / (d @ d)) for k in range(1, lags + 1)]


def every(name, var):
    """对所有冲击的响应首尾相接，中间补零，供计算总的自相关。"""
    irfs, _ = f.result(name)
    return [np.asarray(getattr(irfs, k)).ravel() for k in irfs._fieldnames if re.fullmatch(var + r"_e\w+", k)]


def moments(name, order):
    """HP 滤波后的理论矩：产出的标准差（%），各变量的相对标准差与相关系数。"""
    v, steady = f.raw(name)["variance"], f.result(name)[1]
    size = {k: np.sqrt(v[i, i]) / steady[k] for i, k in enumerate(order) if steady[k]}
    return 100 * size["y"], {k: (s / size["y"], v[order.index(k), 0] / np.sqrt(v[order.index(k), order.index(k)] * v[0, 0])) for k, s in size.items()}


def ch1():
    log = lambda key: f.hp(np.log(f.series("us_macro", key).loc["1960":"2019"]).values)
    y = log("GDPC1")
    sd, model = moments("ch01_rbc", "y c x n w rr k a g rk".split())
    check("表 1.1 产出标准差：数据、模型", "1.43 1.01", [100 * y.std(), sd])
    for name, key, var, printed in (("消费", "PCECC96", "c", "0.81 0.39 0.87 0.93"), ("投资", "GPDIC1", "x", "4.51 3.43 0.90 0.97"),
                                    ("工时", "HOANBS", "n", "1.26 0.20 0.86 0.69"), ("实际工资", "COMPRNFB", "w", "0.67 0.87 0.17 0.99")):
        s = log(key)
        check(f"表 1.1 {name}：相对标准差与相关系数，数据、模型", printed, [s.std() / y.std(), model[var][0], np.corrcoef(s, y)[0, 1], model[var][1]])
    check("生产率冲击：产出、消费首季，消费峰值，投资首季", "0.77 0.28 0.34 2.6", [I("ch01_rbc", "y", "ea")[0], I("ch01_rbc", "c", "ea")[0], I("ch01_rbc", "c", "ea").max(), I("ch01_rbc", "x", "ea")[0]])
    irfs, _ = f.result("ch01_rbc")
    check("政府购买乘数", "0.29", irfs.y_eg[0] / irfs.g_eg[0])
    d = np.log(f.japan())
    for (a, b), printed in (((1983, 1991), "3.66 4.36 0.14 -0.83"), ((1991, 2000), "1.06 0.75 1.24 -0.93")):
        g = 100 * (d.loc[b] - d.loc[a]) / (b - a)
        check(f"表 1.4 日本 {a}—{b}：人均产出、生产率、资本产出比、人均工时", printed, [g.y, g.z, 0.36 / 0.64 * g.ky, g.n])
    step = 100 * d.diff().loc[1992:2000]
    check("ch01_japan 的输入：生产率增长", "-0.07 -0.44 0.12 1.69 2.55 0.51 -1.19 0.37 3.23", step.z)
    check("ch01_japan 的输入：人口增长", "0.40 0.28 0.15 0.00 -0.11 -0.19 -0.17 -0.28 -0.38", step["pop"])
    check("ch01_japan 的输入：每人工时，1991 年为 1", "0.979 0.952 0.947 0.948 0.950 0.936 0.926 0.918 0.922", np.exp(d.hours - d.hours[1991]).loc[1992:2000])
    check("ch01_japan 的输入：1983—1991 年生产率与人口年均增长", "4.36 0.91", [100 * (d.z[1991] - d.z[1983]) / 8, 100 * (d["pop"][1991] - d["pop"][1983]) / 8])
    level = 100 * np.exp(d.loc[2000] - d.loc[1991])
    check("日本 2000 年（1991 年为 100），数据：产出、资本产出比、工时降幅", "110.0 122 8.0", [level.y, level.ky, 100 - level.n])
    a, b = "ch01_japan__tfp", "ch01_japan__hours"
    check("同上，模型一：产出、资本产出比、工时降幅", "113.8 119 3.6", [K(a, "y")[-1], K(a, "ky")[-1], 100 - K(a, "n")[-1]])
    check("同上，模型二：产出、工时降幅", "106.1 11.7", [K(b, "y")[-1], 100 - K(b, "n")[-1]])


def ch2():
    g = np.diff(np.log(f.series("us_macro", "GDPC1").loc["1960":"2019"]))
    g = g - g.mean()
    check("美国产出增长的一、二阶自相关", "0.32 0.28", [(g[k:] @ g[: len(g) - k]) / (g @ g) for k in (1, 2)])
    check("第 1 章模型产出增长的一、二阶自相关", "-0.02 -0.02", growth(I("ch01_rbc", "y", "ea")))
    check("第 2 章模型产出增长的一阶自相关", "0.56", growth(I("ch02_frictions", "y", "ea"))[0])
    m = "ch02_frictions"
    check("生产率冲击：产出首季与峰值，投资峰值，工时首季", "0.36 0.71 1.75 -0.60", [I(m, "y", "ea")[0], I(m, "y", "ea").max(), I(m, "x", "ea").max(), I(m, "n", "ea")[0]])
    check("投资效率冲击：投资与产出的峰值", "1.2 0.23", [I(m, "x", "ei").max(), I(m, "y", "ei").max()])
    with_, without, scale = K("ch02_china", "with", "without", "scale")
    check("中国 2009：有投资扩张时的产出与消费", "-0.3 0.3", with_[:2])
    check("中国 2009：只有外需下滑时的产出与消费", "-2.5 0.8", without[:2])
    check("中国 2009：投资扩张支撑的产出、投资效率冲击", "2.2 13.5", [with_[0] - without[0], scale[0]])


def ch3():
    m = "ch03_nk"
    check("加息 1 个百分点：名义利率、通胀、实际利率首季", "0.76 -0.66 1.2", [I(m, v, "er", 1, "ann")[0] for v in ("rn", "infl", "rr")])
    check("同上：消费、投资、边际成本、产出、工资的谷底", "-0.12 -0.36 -0.67 -0.24 -0.78", [I(m, v, "er").min() for v in ("c", "x", "mc", "y", "w")])
    check("生产率冲击：工时首季，粘性价格与弹性价格", "-0.79 -0.60", [I(m, "n", "ea")[0], I("ch02_frictions", "n", "ea")[0]])
    dev, core = f.rule_deviations()
    check("ch03_fed 的输入：规则偏离，2021 年一季度起", "-0.81 -1.80 -1.49 -1.76 -1.89 -0.84 -0.15 0.43 0.16 0.11 0.50 0.27", dev)
    check("2022 年一季度核心通胀年率", "5.9", core.loc["2022-01-01"])
    a, b = "ch03_fed__prices", "ch03_fed__wages"
    check("政策偏离的贡献，粘性价格：2022 年一季度的通胀与产出", "2.8 1.6", [K(a, "pi")[4], K(a, "y")[4]])
    check("政策偏离的贡献，再加粘性工资：通胀与产出的峰值", "0.9 2.3", [K(b, "pi").max(), K(b, "y").max()])


def ch4():
    m = "ch04_wages"
    check("加息 1 个百分点：工资、边际成本谷底，通胀首季", "-0.03 -0.08 -0.16", [I(m, "w", "er").min(), I(m, "mc", "er").min(), I(m, "infl", "er", 1, "ann")[0]])
    check("同上：产出与投资的谷底", "-0.30 -0.74", [I(m, "y", "er").min(), I(m, "x", "er").min()])
    check("投资效率冲击：产出与投资的峰值", "0.25 1.5", [I(m, "y", "ei").max(), I(m, "x", "ei").max()])
    check("模型产出增长的一阶自相关（生产率冲击）", "0.85", growth(I(m, "y", "ea"))[0])
    u, w = f.series("euro_unemployment", "ES"), f.series("euro_wages", "ES")
    check("西班牙失业率：2009 年与 2013 年一季度", "16.7 26.3", [u["2009-01-01"], u["2013-01-01"]])
    check("西班牙名义工资：2011 年三季度比 2008 年一季度高", "8.4", 100 * (w["2011-07-01"] / w["2008-01-01"] - 1))
    y = f.series("euro_gdp", "ES")
    check("西班牙产出：2013 年比 2008 年初低", "9", 100 * (1 - y.loc["2013"].mean() / y["2008-01-01"]))
    for kind, printed in (("rule_sticky", "-0.85"), ("rule_flexible", "-0.74"), ("peg_sticky", "-1.71"), ("peg_flexible", "-3.25")):
        check(f"西班牙案例 {kind}：产出谷底", printed, K("ch04_spain__" + kind, "y").min())
    m = "ch04_spain__peg_flexible"
    check("利率固定且工资较灵活：两年累计通缩，首季实际利率", "-5.6 4.8", [K(m, "infl")[1:9].sum() / 4, K(m, "rr")[1]])


def ch5():
    m, size = "ch05_fiscal", f.fiscal_sizes()
    for name, s, printed in (("政府购买", "eg", "1.00 0.69 0.21"), ("增值税", "etc", "0.10 0.14 0.08"), ("劳动税", "etl", "0.05 0.11 0.17"), ("资本税", "etk", "0.57 0.62 0.42")):
        r = I(m, "y", s, size[s])
        check(f"表 5.1 {name}：首季、第一年平均、前五年平均", printed, [r[0], r[:4].mean(), r[:20].mean()])
    multiplier = lambda name: f.result(name)[0].y_eg[0] / (0.01 * f.result(name)[1]["g"])
    check("首季购买乘数，第 1 至 4 章", "0.29 0.90 1.07 1.02", [multiplier(n) for n in ("ch01_rbc", "ch02_frictions", "ch03_nk", "ch04_wages")])
    d = f.series("us_debt", "GFDEGDQ188S")
    check("美国联邦债务占产出：1981 年最低、2020 年二季度", "31 133", [d.loc["1981"].min(), d["2020-04-01"]])
    a, b, c = ("ch05_vat__" + k for k in ("permanent", "temporary", "announced"))
    check("永久减税：消费一年后与十年后，产出十年后", "0.4 0.6 0.5", [K(a, "c")[4], K(a, "c")[40], K(a, "y")[40]])
    check("永久减税：财政收入、十年后债务、第一年产出", "-1.2 5.9 0.3", [K(a, "rev")[1], K(a, "debt")[40], K(a, "y")[1:5].mean()])
    check("只减一年：第四季消费；提前宣布：生效前消费", "0.66 -0.2", [K(b, "c")[4], K(c, "c")[4]])


def ch6():
    m, old = "ch06_banks", "ch04_wages"
    check("加息：产出谷底，有无银行", "-0.49 -0.30", [I(m, "y", "er").min(), I(old, "y", "er").min()])
    check("加息：投资谷底及其倍数", "-1.93 2.6", [I(m, "x", "er").min(), I(m, "x", "er").min() / I(old, "x", "er").min()])
    check("加息：资本价格、净值、杠杆、利差", "-1.5 -5.7 4.3 0.67", [I(m, "q", "er").min(), I(m, "nw", "er").min(), I(m, "lev", "er").max(), I(m, "spread", "er", 1, "ann").max()])
    check("生产率冲击的产出峰值，有无银行", "0.55 0.57", [I(n, "y", "ea").max() for n in (m, old)])
    check("投资效率冲击：净值谷底，产出峰值，有无银行", "-1.8 0.17 0.25", [I(m, "nw", "ei").min(), I(m, "y", "ei").max(), I(old, "y", "ei").max()])
    check("稳态资本比第 4 章少（%）", "10", 100 * (1 - f.result(m)[1]["k"] / f.result(old)[1]["k"]))
    y, x, spread = f.series("us_macro", "GDPC1"), f.series("us_macro", "GPDIC1"), f.quarterly(f.series("us_credit", "BAA10YM"))
    base, crisis = "2007-10-01", slice("2007-10", "2010")
    monthly = f.series("us_credit", "BAA10YM")
    data = [100 * (y.loc[crisis].min() / y[base] - 1), 100 * (x.loc[crisis].min() / x[base] - 1), monthly.loc["2008"].max() - monthly.loc["2007-01":"2007-03"].mean()]
    no, qe = ([K("ch06_crisis__" + k, "y").min(), K("ch06_crisis__" + k, "x").min(), K("ch06_crisis__" + k, "spread").max()] for k in ("none", "qe"))
    for i, name in enumerate(("产出谷底", "投资谷底", "利差增幅")):
        check(f"表 6.3 {name}：数据、没有信贷政策、有信贷政策", ("-3.8 -3.5 -2.5", "-29.5 -19.8 -14.8", "4.4 8.2 3.0")[i], [data[i], no[i], qe[i]])
    s = f.result(m)[1]
    cb = K("ch06_crisis__qe", "cb").max()
    check("危机：净值首季、央行持有资本占比、折合年产出、通胀峰值", "-77 7.6 14 1.5", [K("ch06_crisis__none", "nw")[0], cb, cb * s["k"] / s["y"] / 4, K("ch06_crisis__none", "infl").max()])


def ch7():
    m, tax = "ch07_open", 0.01 / f.result("ch07_open")[0].tar_H_et_H[0]
    s = f.result(m)[1]
    irfs = f.result(m)[0]
    check("本国加息：产出、进口、外国产量与产出、通胀", "-0.36 0.56 0.13 0.02 -0.72", [I(m, "gdp_H", "er_H")[0], I(m, "im_H", "er_H").max(), I(m, "y_F", "er_H")[0], I(m, "gdp_F", "er_H")[0], I(m, "infl_H", "er_H", 1, "ann")[0]])
    check("本国加息：实际汇率；出口（即外国进口）", "-0.50 -0.98", [I(m, "rer", "er_H")[0], I(m, "im_F", "er_H").min()])
    check("关税提高 1 个百分点：进口、汇率、税前价格、产量、产出、出口、通胀", "-1.06 -0.31 -0.34 0.03 -0.08 -0.28 0.5", [I(m, "im_H", "et_H", tax)[0], I(m, "rer", "et_H", tax)[0], I(m, "pm_H", "et_H", tax)[0], I(m, "y_H", "et_H", tax)[0], I(m, "gdp_H", "et_H", tax)[0], I(m, "im_F", "et_H", tax)[0], I(m, "infl_H", "et_H", tax, "ann")[0]])
    check("关税提高 1 个百分点：贸易差额占产出", "0.12", 100 * tax * irfs.tb_H_et_H[0] / s["y_H"])
    d = f.series("trade", "IMPCH")
    check("美国自中国进口（十亿美元）：2018 与 2019 年，降幅", "539 449 17", [d.loc["2018"].sum() / 1e3, d.loc["2019"].sum() / 1e3, 100 * (1 - d.loc["2019"].sum() / d.loc["2018"].sum())])
    a, b = "ch07_tariff__both", "ch07_tariff__us_only"
    check("双方加税：两国进口、美国产出、消费、投资、汇率", "-18.6 -20 -0.6 -0.2 -1.1 -2.7", [K(a, "im_H").min(), K(a, "im_F").min(), K(a, "gdp_H").min(), K(a, "c_H").min(), K(a, "x_H").min(), K(a, "rer").min()])
    check("双方加税：美国进口品税前价格", "-3", K(a, "pm_H").min())
    check("只有美国加税：汇率、税前价格，中国消费首季与长期", "-10 -10 -0.35 -0.2", [K(b, "rer").min(), K(b, "pm_H").min(), K(b, "c_F")[1], K(b, "c_F")[-1]])


def ch8():
    m = "ch08_climate"
    s = f.result(m)[1]
    check("碳价上升 10%：减排率、排放、产出、消费、投资、通胀", "21.3 -1.6 -0.06 -0.02 -0.18 0.13", [100 * s["ab"] + I(m, "ab", "epc", 1, "pp")[0], I(m, "em", "epc").min(), I(m, "y", "epc").min(), I(m, "c", "epc").min(), I(m, "x", "epc").min(), I(m, "infl", "epc", 1, "ann")[0]])
    check("同上：40 季后的碳存量（万分之）", "-3", 100 * I(m, "m", "epc")[-1])
    total, intensity = (lambda k, y: f.series("carbon_total", k)[f"{y}-01-01"] / 1e3), f.series("carbon", "CHN")
    check("排放（十亿吨）：全球 2005、2024，中国 2005、2024", "30.0 39.6 6.2 13.1", [total("WLD", 2005), total("WLD", 2024), total("CHN", 2005), total("CHN", 2024)])
    check("中国排放强度（千克/国际元）：2005、2024", "1.38 0.71", [intensity["2005-01-01"], intensity["2024-01-01"]])
    for kind, name, printed in (("current", "60 元，两年", "-7.5 -0.38 -0.28 0.32"), ("gradual", "200 元，十年", "-17.2 -1.01 -0.91 0.96"), ("fast", "200 元，两年", "-17.2 -1.23 -0.89 0.96")):
        n = "ch08_ets__" + kind
        check(f"表 8.3 {name}：排放、产出最大降幅、二十年后产出、收入占比", printed, [K(n, "em")[-1], K(n, "y").min(), K(n, "y")[-1], K(n, "crev")[-1]])
    check("长期减排率（%）：60 元、200 元；投资最大降幅", "8 17 -3.4", [K("ch08_ets__current", "ab")[-1], K("ch08_ets__fast", "ab")[-1], K("ch08_ets__fast", "x").min()])


def ch9():
    m, rank = "ch09_tank", "ch09_tank__rank"
    check("加息：产出、消费、月光族消费首季", "-0.34 -0.43 -0.47", [I(m, v, "er")[0] for v in ("y", "c", "ch")])
    check("加息：投资谷底，两类家庭与代表性家庭", "-0.65 -0.72", [I(n, "x", "er").min() for n in (m, rank)])
    check("普遍发放：产出、消费；只给月光族：产出、消费", "0.39 0.65 1.27 2.13", [I(m, v, s)[0] for s in ("etr", "etrh") for v in ("y", "c")])
    check("生产率冲击：月光族与储蓄者消费首季", "-0.64 0.36", [I(m, v, "ea")[0] for v in ("ch", "cs")])
    income, saving = f.series("us_income", "DSPIC96"), f.series("us_income", "PSAVERT")
    check("2008 年 5 月：可支配收入月增幅，4 月与 5 月储蓄率", "4.9 2.4 6.8", [100 * (income["2008-05-01"] / income["2008-04-01"] - 1), saving["2008-04-01"], saving["2008-05-01"]])
    n = "ch09_rebate"
    check("2008 年退税：月光族消费、总消费、产出首季", "5.9 1.8 1.1", [K(n, v)[0] for v in ("ch", "c", "y")])
    check("2008 年退税：消费增量占退税（%），当季与一年", "39 34", [100 * K(n, "impact")[0], 100 * K(n, "share")[0]])


def ch10():
    for n, printed in (("ch09_tank", "-0.34 -0.43"), ("ch10_thank", "-0.38 -0.49"), ("ch10_thank__countercyclical", "-0.40 -0.52"), ("ch10_thank__procyclical", "-0.35 -0.46")):
        check(f"加息，{n}：产出与消费首季", printed, [I(n, v, "er")[0] for v in ("y", "c")])
    m = "ch10_thank"
    check("风险上升：储蓄者消费、产出、月光族消费、通胀首季，投资谷底", "-0.51 -0.44 -0.69 -0.52 -0.99", [I(m, "cs", "ev")[0], I(m, "y", "ev")[0], I(m, "ch", "ev")[0], I(m, "infl", "ev", 1, "ann")[0], I(m, "x", "ev").min()])
    n = "ch10_savings"
    check("中国 2022：第一年消费、产出、月光族消费，风险，通胀", "-3.1 -3.1 -4.8 5.7 -3.8", [K(n, "c")[:4].mean(), K(n, "y")[:4].mean(), K(n, "ch")[:4].mean(), 100 * K(n, "risk")[0], K(n, "infl").min()])
    check("降息与定向转移：消费首季，一年累计", "0.49 1.5 1.3 1.3", [K(n, "c_cut")[0], K(n, "c_tr")[0], K(n, "c_cut")[:4].sum(), K(n, "c_tr")[:4].sum()])


def ch11():
    h, m = f.households()["hank1"], "ch11_hank1"
    check("家庭：贴现因子、季度与一年的边际消费倾向、受约束比重（%）", "0.9696 0.23 0.37 17", [h["beta"], h["mpc"], h["yearly"], 100 * list(h["bound"].values())[0]])
    check("家庭：最富 10% 与最穷 50% 的财富份额（%）", "47 4", [100 * h["top"], 100 * h["bottom"]])
    check("边际消费倾向，第一、二、三与第十个十分位", "1 0.82 0.13 0.03", [h["groups"][i] for i in (0, 1, 2, 9)])
    d = [f.series("us_wealth", k).iloc[-1] for k in ("WFRBST01134", "WFRBSN09161", "WFRBSB50215")]
    check("美国最新：最富 10% 与最穷 50% 的净财富份额", "68 2.5", [d[0] + d[1], d[2]])
    check("加息：消费首季，本章与代表性家庭", "-0.44 -0.43", [I(m, "c", "er")[0], I("ch09_tank__rank", "c", "er")[0]])
    check("普遍发放：产出、消费首季，消费第一年平均", "0.21 0.37 0.12", [I(m, "y", "etr")[0], I(m, "c", "etr")[0], I(m, "c", "etr")[:4].mean()])
    n = "ch11_payments"
    check("现金发放：2020 年二季度消费、产出，2021 年一季度消费、产出", "2.0 1.2 3.7 1.9", [K(n, v)[t] for t in (0, 3) for v in ("c", "y")])
    check("现金发放：当季与一年累计花掉的比例", "0.22 0.28", [K(n, "impact")[0], K(n, "share")[3]])
    check("现金发放：2021 年一季度家庭资产、三年后；三年后的消费", "12 7 0.04", [K(n, "atot")[3], K(n, "atot")[15], K(n, "c")[15]])
    check("现金发放：2021 年一季度通胀、一年后", "1.1 0.4", [K(n, "infl")[3], K(n, "infl")[7]])


def ch12():
    h, m = f.households()["hank2"], "ch12_hank2"
    check("家庭：季度与一年的边际消费倾向，总财富基尼系数，最富 10% 份额", "0.15 0.22 0.50 32", [h["mpc"], h["yearly"], h["gini"], 100 * h["top"]])
    n = "ch12_mortgage"
    check("贫穷月光族、富裕月光族、其他：比重（%）", "1.6 54.6 43.8", 100 * K(n, "share"))
    check("同上：季度边际消费倾向", "1.00 0.21 0.04", K(n, "mpc"))
    for name, key, printed in (("代表性", "ch09_tank__rank", "-0.34 -0.43 0.00 0.00 0.70"), ("两类家庭", "ch09_tank", "-0.34 -0.43 0.39 0.65 0.99"), ("易处理", "ch10_thank", "-0.38 -0.49 0.00 0.00 0.56"),
                               ("一资产", "ch11_hank1", "-0.34 -0.44 0.21 0.37 0.85"), ("两资产", m, "-0.34 -0.45 0.04 0.20 0.74")):
        irfs, s = f.result(key)
        check(f"表 12.1 {name}：加息与普遍转移的产出、消费，购买乘数", printed, [*(I(key, v, k)[0] for k in ("er", "etr") for v in ("y", "c")), irfs.y_eg[0] / (0.01 * s["g"])])
    check("房贷降息，一次性发放：贫穷月光族当季与一年，富裕，其他", "0.36 0.78 0.15 0.25 0.04 0.14", [x for i in "123" for x in (K(n, "once" + i)[0], K(n, "once" + i)[:4].sum())])
    check("房贷降息，持续十年：首季花掉的比例（%）", "100 84 97", [100 * K(n, "flow" + i)[0] for i in "123"])


def appC():
    base = "ch04_wages"
    check("稳态产出损失：Calvo 与 Rotemberg，年通胀 4% 与 10%", "0.46 0.28 4.4 1.7", np.array(f.price_loss([4, 10])).T)
    n = "alt_largeshock__"
    check("大幅降息的通胀，Calvo 与 Rotemberg；大幅加息，两者", "1.2 1.3 -1.3 -1.2", [K(n + "calvo", "infl").max(), K(n + "rotemberg", "infl").max(), K(n + "calvo_up", "infl").min(), K(n + "rotemberg_up", "infl").min()])
    check("放松货币的通胀首季：第 4 章、Kimball、指数化及其峰值", "0.16 0.12 0.13 0.18", [I(base, "infl", "er", -1, "ann")[0], I("alt_kimball", "infl", "er", -1, "ann")[0], I("alt_indexation", "infl", "er", -1, "ann")[0], I("alt_indexation", "infl", "er", -1, "ann").max()])
    check("放松货币的产出峰值：第 4 章、Kimball", "0.30 0.32", [I(k, "y", "er", -1).max() for k in (base, "alt_kimball")])
    a, b = "alt_gap__level", "alt_gap"
    check("生产率冲击首季：自然产出，两种规则下的产出、缺口、通胀", "0.33 0.06 -0.27 -1.0 0.14 -0.19 -0.7", [I(b, "yf", "ea")[0], *(x for k in (a, b) for x in (I(k, "y", "ea")[0], I(k, "gap", "ea", 1, "pp")[0], I(k, "infl", "ea", 1, "ann")[0]))])
    check("偏好冲击的通胀首季，两种规则", "0.13 0.06", [I(k, "infl", "ez", 1, "ann")[0] for k in (a, b)])


def appD():
    base, down = "ch04_wages", lambda k, v, unit="pct": I(k, v, "er", -1, unit)
    check("放松货币，消费峰值：外部习惯、内部习惯；固定参照首季", "0.19 0.11 0.14", [down(base, "c").max(), down("alt_habits", "c").max(), down("alt_habits__fixed", "c")[0]])
    check("政府购买，产出首季：第 4 章、替代、互补", "0.20 0.14 0.27", [I(k, "y", "eg")[0] for k in (base, "alt_publicgood", "alt_publicgood__complement")])
    check("放松货币的投资：第 4 章首季与峰值，资本调整成本首季；后者的产出", "0.42 0.74 2.87 0.76", [down(base, "x")[0], down(base, "x").max(), down("alt_capital", "x")[0], down("alt_capital", "y")[0]])
    check("放松货币的利用率与通胀首季：第 4 章、折旧设定", "0.12 -0.22 0.16 0.23", [down(base, "u")[0], down("alt_utilisation", "u")[0], down(base, "infl", "ann")[0], down("alt_utilisation", "infl", "ann")[0]])
    check("中间投入品：通胀首季（只加中间品、再加固定成本），产出峰值", "0.11 0.09 0.34", [down("alt_materials__nofix", "infl", "ann")[0], down("alt_materials", "infl", "ann")[0], down("alt_materials", "y").max()])
    check("生产率冲击的产出峰值：中间投入品、第 4 章", "1.09 0.57", [I(k, "y", "ea").max() for k in ("alt_materials", base)])
    check("放松货币的产出峰值：交易费用模型", "0.31", down("alt_money__transactions", "y").max())
    check("货币扩张：通胀首季、产出峰值", "0.27 0.34", [down("alt_money__quantity", "infl", "ann")[0], down("alt_money__quantity", "y").max()])
    check("偏好冲击的产出峰值：利率规则、货币规则", "0.05 0.08", [I(k, "y", "ez").max() for k in ("alt_money", "alt_money__quantity")])


def appE():
    check("增长趋势：投资占产出（%），第 4 章与本节", "19.6 22.3", [100 * f.result(k)[1]["x"] / f.result(k)[1]["y"] for k in ("ch04_wages", "alt_growth")])
    check("增长趋势：放松货币的产出峰值；增速冲击的长期作用", "0.32 0.2", [I("alt_growth", "y", "er", -1).max(), I("alt_growth", "gz", "egz").sum()])
    pick = lambda k, v, unit="pct", shock="er_US": I("alt_world__" + k, v, shock, 1, unit)
    big = lambda x: x[np.argmax(np.abs(x))]
    check("美国加息，生产者货币：美国自欧元区进口、欧元区自美国进口", "0.61 -1.09", [big(pick("pcp", "im_US_EA")), big(pick("pcp", "im_EA_US"))])
    check("美国加息，美元定价：美国自欧元区进口、欧元区自美国与中国进口", "-0.31 -1.06 -0.95", [big(pick("dcp", v)) for v in ("im_US_EA", "im_EA_US", "im_EA_CN")])
    check("美国加息，欧元区通胀首季：生产者货币、进口国货币、美元", "0.17 0.01 0.45", [pick(k, "infl_EA", "ann")[0] for k in ("pcp", "lcp", "dcp")])
    m = "alt_trade"
    t = I(m, "im_H", "et_H")
    check("关税 10%：进口首季与谷底，产出首季；第 7 章的进口首季", "-3.0 -5.5 -1.5 -10.6", [t[0], t.min(), I(m, "gdp_H", "et_H")[0], 10 * I("ch07_open", "im_H", "et_H", 0.01 / f.result("ch07_open")[0].tar_H_et_H[0])[0]])
    check("消费首季：冰山成本、关税、分销成本；分销成本的产出", "-0.99 -0.66 -1.05 -0.50", [I(m, "c_H", "eic_H")[0], I(m, "c_H", "et_H")[0], I(m, "c_H", "eds_H")[0], I(m, "gdp_H", "eds_H")[0]])
    check("外币债券偏好：汇率、通胀、本国产出", "1.2 1.2 -0.28", [I(m, "rer", "epb")[0], I(m, "infl_H", "epb", 1, "ann")[0], big(I(m, "gdp_H", "epb"))])
    a, b = "alt_cbam__none", "alt_cbam"
    check("本国碳价 +10%：排放（两种情形）", "-1.6 -1.6", [I(k, "em_H", "epc_H").min() for k in (a, b)])
    check("进口与出口首季，无与有边境调节", "0.01 -0.11 -0.04 -0.08", [I(k, v, "epc_H")[0] for v in ("im_H", "im_F") for k in (a, b)])
    check("国内生产总值谷底，两者；两国都调节时的出口首季", "-0.04 -0.05 0.05", [I(a, "gdp_H", "epc_H").min(), I(b, "gdp_H", "epc_H").min(), I("alt_cbam__both", "im_F", "epc_H")[0]])


def appF():
    a, b = "ch06_banks", "alt_macropru"
    check("资本质量下降 5%：利差首季、投资与产出谷底，没有审慎政策", "8.2 -20 -3.5", [I(a, "spread", "exi", -1, "ann")[0], I(a, "x", "exi", -1).min(), I(a, "y", "exi", -1).min()])
    check("同上，有审慎政策", "6.4 -10 -2.0", [I(b, "spread", "exi", -1, "ann")[0], I(b, "x", "exi", -1).min(), I(b, "y", "exi", -1).min()])
    check("消费谷底：有、没有审慎政策", "-3.5 -3.1", [I(k, "c", "exi", -1).min() for k in (b, a)])
    tax, cap, aim = "ch08_climate", "alt_carbon__cap", "alt_carbon__intensity"
    check("生产率上升：碳税下排放、总量控制下碳价、产出峰值两者", "0.56 3.4 0.56 0.53", [I(tax, "em", "ea").max(), I(cap, "pc", "ea").max(), I(tax, "y", "ea").max(), I(cap, "y", "ea").max()])
    check("排放强度上升：碳税下排放，两种目标下碳价，减排率", "0.84 5.4 5.5 0.8", [I(tax, "em", "ekc").max(), I(cap, "pc", "ekc").max(), I(aim, "pc", "ekc").max(), I(cap, "ab", "ekc", 1, "pp").max()])


PARTS = {**{str(i): globals()[f"ch{i}"] for i in range(1, 13)}, **{x: globals()["app" + x] for x in "CDEF"}}


if __name__ == "__main__":
    wanted = [a.upper() for a in sys.argv[1:] if not a.startswith("-")] or list(PARTS)
    for PLACE in wanted:
        PARTS[PLACE]()
    for place in wanted:
        rows = [r for r in ROWS if r[0] == place]
        bad = [r for r in rows if not r[-1]]
        print(f"{'附录' if place.isalpha() else '第'} {place}{'' if place.isalpha() else ' 章'}：{len(rows)} 个数字，{len(rows) - len(bad)} 个相符", flush=True)
        for _, what, text, number, good in rows if "--all" in sys.argv else bad:
            print(f"    {'  ' if good else '✗ '}{what}  书上 {text}  算出 {number:.4f}")
    print(store.report())
    if not all(r[-1] for r in ROWS):
        sys.exit(f"共 {len(ROWS)} 个数字，{sum(not r[-1] for r in ROWS)} 个不符")
    print(f"共 {len(ROWS)} 个数字，全部相符")
