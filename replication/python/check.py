"""把书中各章 Dynare 结果与工坊求解器逐条比较。结果取自 results/，没有时取 reference/。

两边的方程分别写成，名称和辅助变量不同，因此能查出推导或录入错误。
要调用工坊（MacroForge）求解器的 Python 源码，本仓库不含；它所在的文件夹用环境变量 MACROFORGE 指明。
用法：python3 python/check.py [章号或文件名前缀 ...]
      python3 python/check.py --export   把各章与附录的设定写成可导入工坊的配置文件 workshop/*.json
"""

import json
import os
import re
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

os.environ["OPENBLAS_NUM_THREADS"] = "1"
HERE = Path(__file__).resolve().parents[1]
if not os.environ.get("MACROFORGE"):
    raise SystemExit("请先用环境变量 MACROFORGE 指明宏观模型工坊 Python 源码所在的文件夹")
sys.path.insert(0, str(Path(os.environ["MACROFORGE"]).resolve()))

import catalog
import climate
import economy
import solver
import store

NK = catalog.PRESETS["nk"]
REAL = dict(
    HABIT_FORMATION="EXTERNAL",
    ADJUSTMENT_COSTS_IN_CAPITAL_LOM="INVESTMENT",
    CAPITAL_UTILIZATION_RESOURCE_COSTS="QUADRATIC",
)
WAGE = dict(
    LABOR_MARKET_STRUCTURE="MONOPOLISTIC_COMPETITION",
    LABOR_MARKET_AGGREGATION="DIXIT_STIGLITZ",
    NOMINAL_WAGE_SETTING="CALVO",
)
CORE = dict(WAGE, ADJUSTMENT_COSTS_IN_CAPITAL_LOM="INVESTMENT")
VARS = dict(y="y", c="c", x="invest", n="hours", w="wage", k="capital")
NOMINAL = dict(VARS, infl="infl", rn="rate")
SHOCKS = dict(ea="e_tfp", eg="e_gov", ei="e_zeta", ez="e_pref")
MONEY = dict(SHOCKS, er="e_rate")
SHARE = dict(gshare=0.2)

# 章：（特征，参数，变量对应，冲击对应）。冲击对应的值可带符号。
CASES = {
    "ch01_rbc": (catalog.PRESETS["rbc"], SHARE, VARS, dict(ea="e_tfp", eg="e_gov")),
    "ch02_frictions": (dict(catalog.PRESETS["rbc"], **REAL), SHARE, dict(VARS, q="tobin", u="usecap"), SHOCKS),
    "ch03_nk": (dict(NK, **REAL), SHARE, dict(NOMINAL, q="tobin", u="usecap", mc="mc"), MONEY),
    "ch04_wages": (dict(NK, **REAL, **WAGE), SHARE, dict(NOMINAL, q="tobin", u="usecap", mc="mc", piw="risew"), MONEY),
    "ch05_fiscal": (
        dict(NK, **REAL, **WAGE, TAX_CONSUMPTION=True, TAX_LABOR=True, TAX_CAPITAL=True, GOVERNMENT_BONDS=True),
        dict(SHARE, tcbar=0.10, tlbar=0.15, tkbar=0.15, perstax=0.9, debtbar=2.4, coupondecay=0.95,
             fiscalfb=0.05 * 0.99 / (1 - 0.99 * 0.95), spendfb=0),
        dict(NOMINAL, q="tobin", tc="taxc", rev="revenue", t="lump", b="debt", qb="bondprice"),
        dict(MONEY, etc="e_taxc", etl="e_taxl", etk="e_taxk", et="e_fiscal"),
    ),
    "ch06_banks": (
        dict(NK, **REAL, **WAGE, BANKING_SECTOR="GERTLER_KARADI"),
        SHARE,
        dict(NOMINAL, q="tobin", nw="networth", lev="lever", spread="spread", rkr="bankret"),
        dict(MONEY, exi="e_capq", enw="e_networth"),
    ),
    "ch07_open": (
        dict(catalog.PRESETS["open1"], **CORE, TARIFFS=True, TRADE_COST_SHOCKS=True),
        SHARE,
        dict(y_H="y_h", gdp_H="gdp_h", c_H="c_h", x_H="invest_h", im_H="mqty2_h", infl_H="infl_h", rn_H="rate_h",
             tb_H="tb_h", ph_H="relp_h", bf="bpos2_h", c_F="c_f", infl_F="infl_f", im_F="mqty1_f"),
        dict(ea_H="e_tfp_h", eg_H="e_gov_h", er_H="e_rate_h", et_H="e_tar2_h"),
    ),
    "ch08_climate": (
        dict(NK, **REAL, **WAGE, CLIMATE=True, CLIMATE_POLICY="CARBON_TAX"),
        SHARE,
        dict(NOMINAL, yg="grossout", em="emit", m="carbon", dam="climdam", ab="abate", pc="cprice", crev="carbrev"),
        dict(MONEY, ekc="e_carbint", epc="e_ctax"),
    ),
    "ch11_hank1": (
        catalog.PRESETS["hank1"],
        dict(SHARE, hankwealth=2),
        dict(NOMINAL, ra="fundret", inc="netinc", v="hwealth", q="tobin"),
        dict(ea="e_tfp", ez="e_pref", er="e_rate"),  # 书中政府购买可由债务融资，与工坊的当期收税不可比
    ),
    "ch12_hank2": (
        catalog.PRESETS["hank2"],
        SHARE,
        dict(NOMINAL, ra="fundret", rb="liqret", inc="netinc", v="hwealth", liq="hliquid", cost="portfee", q="tobin"),
        dict(ea="e_tfp", ez="e_pref", er="e_rate"),  # 书中政府购买可由债务融资，与工坊的当期收税不可比
    ),
}
MED = dict(NK, **REAL, **WAGE)  # 第 4 章的设定，附录中的替换文件由它出发
MEDVARS = dict(NOMINAL, q="tobin", u="usecap", mc="mc", piw="risew")
OPEN = CASES["ch07_open"]
CALVO = dict(theta=0.75, beta=0.99, eps=6)
STICKY = 5 * 0.75 / (0.25 * (1 - 0.99 * 0.75))  # 与 Calvo 一阶等价的调价成本系数
NATIONS = ["US", "EA", "CN", "RW"]


def world(kind):
    features = dict(
        catalog.PRESETS["open1"], **CORE, COUNTRIES=NATIONS, CURRENCY_PARADIGMS=[kind], CLOSING_COUNTRY="US",
        INTERNATIONAL_BONDS=["US"], DOMINANT_CURRENCY="US" if kind == "DCP" else "",
    )
    pairs = {f"{v}_{n}": f"{o}_{n.lower()}" for n in NATIONS[:3]
             for v, o in dict(gdp="gdp", c="c", x="invest", infl="infl", rn="rate", tb="tb", ph="relp", piw="risew").items()}
    pairs |= {"s_EA": "fx_ea", "bf_EA": "bpos1_ea", "im_EA_CN": "mqty3_ea", "px_CN_EA": "xp2_cn", "im_US_EA": "mqty2_us", "px_US_EA": "xp2_us"}
    return features, dict(SHARE, openfrac=0.15), pairs, dict(ea_US="e_tfp_us", eg_US="e_gov_us", er_US="e_rate_us")


# 附录中的替换设定。名称即结果文件名，带后缀的是同一文件的不同方案
CASES |= {
    "alt_rotemberg": (
        dict(MED, NOMINAL_PRICE_SETTING="ROTEMBERG", NOMINAL_WAGE_SETTING="ROTEMBERG"),
        dict(SHARE, rotp=STICKY, rotw=STICKY * 7), MEDVARS, MONEY),
    "alt_kimball": (
        dict(MED, GOODS_MARKET_AGGREGATION="DOTSEY_KING", LABOR_MARKET_AGGREGATION="DOTSEY_KING"),
        dict(SHARE, elasticp=3, elasticw=3, dkp=-0.5, dkw=-0.5), MEDVARS, MONEY),
    "alt_indexation": (
        dict(MED, PARTIAL_INDEXATION_PRICES=True, PARTIAL_INDEXATION_WAGES=True), SHARE, MEDVARS, MONEY),
    "alt_gap__level": (
        dict(MED, NOMINAL_PRICE_SETTING="FLEX", NOMINAL_WAGE_SETTING="FLEX"), SHARE,
        dict(yf="y", cf="c", xf="invest", nf="hours", kf="capital", wf="wage", qf="tobin", uf="usecap"), SHOCKS),
    "alt_habits": (dict(MED, HABIT_FORMATION="INTERNAL"), SHARE, MEDVARS, MONEY),
    "alt_habits__fixed": (dict(MED, HABIT_FORMATION="STEADY_STATE"), SHARE, MEDVARS, MONEY),
    "alt_publicgood": (dict(MED, GOVERNMENT_SPENDING_IN_UTILITY="ADDITIVE"), dict(SHARE, gservice=0.3), MEDVARS, MONEY),
    "alt_capital": (dict(MED, ADJUSTMENT_COSTS_IN_CAPITAL_LOM="CAPITAL"), dict(SHARE, adjcost=10), MEDVARS, MONEY),
    "alt_utilisation": (
        dict(MED, CAPITAL_UTILIZATION_RESOURCE_COSTS="", CAPITAL_UTILIZATION_DEPRECIATION_COSTS="QUADRATIC"),
        SHARE, dict(MEDVARS, dep="wear"), MONEY),
    "alt_utilisation__half": (
        dict(MED, CAPITAL_UTILIZATION_RESOURCE_COSTS="EXPONENTIAL", CAPITAL_UTILIZATION_DEPRECIATION_COSTS="POWER"),
        SHARE, dict(MEDVARS, dep="wear", au="usefee"), MONEY),
    "alt_materials": (
        dict(MED, INTERMEDIATE_INPUTS_IN_PRODUCTION=True, FIXED_COSTS_IN_PRODUCTION=True),
        dict(SHARE, material=0.5, fixlevel=None), dict(MEDVARS, yg="grossout", mi="inputdom"), MONEY),
    "alt_materials__nofix": (
        dict(MED, INTERMEDIATE_INPUTS_IN_PRODUCTION=True), dict(SHARE, material=0.5),
        dict(MEDVARS, yg="grossout", mi="inputdom"), MONEY),
    "alt_materials__fixonly": (
        dict(MED, FIXED_COSTS_IN_PRODUCTION=True), dict(SHARE, fixlevel=None), MEDVARS, MONEY),
    "alt_money": (
        dict(MED, MONEY_IN_UTILITY=True), dict(SHARE, mbal=1, moneycurv=5), dict(MEDVARS, rm="realbal"), MONEY),
    "alt_money__quantity": (
        dict(MED, MONEY_IN_UTILITY=True, MONETARY_POLICY_RULE="MONEY_GROWTH_RATE"),
        dict(SHARE, mbal=1, moneycurv=5), dict(MEDVARS, rm="realbal", gm="mgrowth"), dict(SHOCKS, er="-e_mgrowth")),
    "alt_money__transactions": (
        dict(MED, CONSUMPTION_TRANSACTION_COSTS=True), dict(SHARE, txcash=0.0111, txidle=0.07524),
        dict(MEDVARS, rm="realbal", v="speed"), MONEY),
    "alt_money__transquantity": (
        dict(MED, CONSUMPTION_TRANSACTION_COSTS=True, MONETARY_POLICY_RULE="MONEY_GROWTH_RATE"),
        dict(SHARE, txcash=0.0111, txidle=0.07524), dict(MEDVARS, rm="realbal", v="speed"), dict(SHOCKS, er="-e_mgrowth")),
    "alt_growth": (
        dict(MED, GROWTH=True), dict(SHARE, trend=0.005, disc=0.998), dict(MEDVARS, gz="gammaq"), dict(MONEY, egz="e_growth")),
    "alt_world__pcp": world("PCP"),
    "alt_world__lcp": world("LCP"),
    "alt_world__dcp": world("DCP"),
    "alt_trade": (
        dict(OPEN[0], ICEBERG_TRADE_COSTS=True, DISTRIBUTION_COSTS=True, IMPORT_ADJUSTMENT_COSTS=True,
             CLOSING_CONDITION="CARRYING_COST", BONDS_IN_UTILITY=True),
        dict(SHARE, importcost=5), OPEN[2],
        dict(er_H="e_rate_h", et_H="e_tar2_h", eic_H="e_ice2_h", eds_H="e_dist2_h", epb="e_bpref2_h")),
    "alt_cbam__both": (
        dict(OPEN[0], CLIMATE=True, CLIMATE_POLICY="CARBON_TAX", CARBON_BORDER_ADJUSTMENT=True), SHARE,
        dict(OPEN[2], em_H="emit_h", em_F="emit_f", pc_H="cprice_h", cb_H="cbam2_h", m="carbon"),
        dict(epc_H="e_ctax_h", ea_H="e_tfp_h", er_H="e_rate_h")),
    "alt_cbam__none": (
        dict(OPEN[0], CLIMATE=True, CLIMATE_POLICY="CARBON_TAX"), SHARE,
        dict(OPEN[2], em_H="emit_h", em_F="emit_f", pc_H="cprice_h", m="carbon"),
        dict(epc_H="e_ctax_h", ea_H="e_tfp_h", er_H="e_rate_h")),
    "alt_macropru": (
        dict(CASES["ch06_banks"][0], FINANCIAL_POLICY=["MACROPRUDENTIAL"]), dict(SHARE, levyresp=0.02),
        dict(CASES["ch06_banks"][2], levy="caplevy"), CASES["ch06_banks"][3]),
    "alt_carbon__cap": (
        dict(CASES["ch08_climate"][0], CLIMATE_POLICY="CAP_AND_TRADE"), SHARE, CASES["ch08_climate"][2],
        dict(MONEY, ekc="e_carbint", epc="e_ecap")),
    "alt_carbon__intensity": (
        dict(CASES["ch08_climate"][0], CLIMATE_POLICY="INTENSITY_TARGET"), SHARE, CASES["ch08_climate"][2],
        dict(MONEY, ekc="e_carbint", epc="e_eint")),
}
CASES["alt_cbam"] = CASES["alt_cbam__both"]  # 工坊的边境调节两国对称，compare 中只留本国一侧
BASES = {"ch01": "rbc", "ch02": "rbc", "ch07": "open1", "ch11": "hank1", "ch12": "hank2"}
LOOSE = 2e-4  # 异质性家庭两边的网格和截断算法不同，总量响应的相对误差约为千分之二
# 中间品加固定成本时状态的量级相差很大，Dynare 默认的 QZ 分解损失约 8 位精度；
# 在 stoch_simul 中加 dr=cycle_reduction 后，两边相差 3e-15
ROUGH = {"alt_materials": 1e-7}
# 关掉新机制后应当回到的模型
NESTED = {"alt_macropru__none": "ch06_banks"}


def sizes(name):
    """书中代码写明的冲击标准差，包括它调用的文件。"""
    text = (HERE / "dynare" / "en" / f"{name.split('__')[0]}.mod").read_text("utf-8").replace("@{C[1]}", NATIONS[0])
    found = {}
    for inner in re.findall(r'@#include "(\w+)\.mod"', text):
        found |= sizes(inner)
    return found | {k: float(v) for k, v in re.findall(r"var (\w+); stderr ([0-9.]+);", text)}


def settings(name):
    """取一个设定。固定成本由书中代码按零利润反推，从结果文件读出。"""
    features, params, variables, shocks = CASES[name]
    if params.get("fixlevel", 0) is None:
        saved = result(name)
        params = dict(params, fixlevel=dict(zip(texts(saved["pnames"]), saved["params"].ravel()))["fix"].item())
    return features, params, variables, shocks


def result(name):
    return store.load(name)


def texts(cells):
    return [str(x[0]) for x in cells.ravel()]


def export():
    import app

    folder = HERE / "workshop"
    folder.mkdir(exist_ok=True)
    for name in CASES:
        if name == "alt_cbam":
            continue  # 工坊没有只由一国补征的选项
        features, params, _, shocks = settings(name)
        size = sizes(name)
        chapter = name.startswith("ch")
        short = name[:4] if chapter else name.replace("__", "_")
        body = dict(
            base=BASES.get(short, "open1" if features["COUNTRIES"] else "nk"),
            document=dict(title=f"从 RBC 到 HANK " + (f"第 {int(short[2:])} 章" if chapter else f"附录 {short}")),
            horizon=40,
            features=features,
            params=params,
            stds={theirs.strip("-"): size[mine] for mine, theirs in shocks.items()},
        )
        config, _ = app.settings(body)
        (folder / f"{short}.json").write_text(json.dumps(config, ensure_ascii=False, indent=1) + "\n", "utf-8")
    print(f"{len(list(folder.glob('*.json')))} 个配置文件 → {folder}")


def compare(name):
    features, params, variables, shocks = settings(name)
    book = result(name)
    irfs = book["irfs"][0, 0]
    unknown = set(variables) - set(texts(book["names"]))
    assert not unknown, f"{name} 没有变量 {unknown}"
    silent = {v for v in variables if not any(k.startswith(v + "_e") for k in irfs.dtype.names)}
    assert not silent, f"{name} 没有输出 {silent} 的响应"
    border = climate.border
    if name == "alt_cbam":
        climate.border = lambda b, source, idx: border(b, source, idx) if source == "F" else ""
    model = economy.build(features, params)
    climate.border = border
    result_ = solver.solve(model, 40)
    assert result_["ok"], result_["message"]
    worst, where, count = 0.0, "", 0
    size = sizes(name)
    for mine, theirs in shocks.items():
        sign, theirs = (-1 if theirs.startswith("-") else 1), theirs.strip("-")
        ratio = sign * size[mine] / model["stds"][theirs]
        assert any(k.endswith("_" + mine) for k in irfs.dtype.names), f"{name} 没有冲击 {mine}"
        for var, other in variables.items():
            key = f"{var}_{mine}"
            right = [v * model["scales"][other] * ratio for v in result_["irfs"][theirs][other]]
            # Dynare 不保存恒为零的响应
            left = irfs[key].ravel() if key in irfs.dtype.names else [0.0] * len(right)
            gap = max(abs(a - b) for a, b in zip(left, right))
            count += len(left)
            if gap > worst:
                worst, where = gap, key
    return name, count, worst, where


if __name__ == "__main__":
    if "--export" in sys.argv:
        export()
        raise SystemExit
    wanted = tuple(f"ch{a.zfill(2)}" if a.isdigit() else a for a in sys.argv[1:])
    names = [n for n in CASES if not wanted or n.startswith(wanted)]
    with ProcessPoolExecutor(6) as pool:
        bad = []
        for name, count, worst, where in pool.map(compare, names):
            good = worst < (LOOSE if "hank" in name else ROUGH.get(name, 1e-8))
            print(f"{name} {'通过' if good else '不一致'}，{count} 个响应，最大差 {worst:.1e}（{where}）", flush=True)
            bad += [] if good else [name]
    for name, base in NESTED.items():
        if wanted and not name.startswith(wanted):
            continue
        left, right = (result(n)["irfs"][0, 0] for n in (name, base))
        shared = [k for k in left.dtype.names if k in right.dtype.names]
        worst = max(abs(left[k] - right[k]).max() for k in shared)
        print(f"{name} 退回 {base}：{len(shared)} 组响应，最大差 {worst:.1e}", flush=True)
        bad += [] if worst < 1e-8 else [name]
    if bad:
        raise SystemExit("不一致：" + "、".join(bad))
