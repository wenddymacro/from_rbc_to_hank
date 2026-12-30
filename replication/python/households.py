"""用工坊求解器算出第 11、12 章的稳态分布、跨期边际消费倾向与消费分解，供作图。

要调用工坊（MacroForge）求解器的 Python 源码，本仓库不含；它所在的文件夹用环境变量 MACROFORGE 指明。
作图与核对只用算好的 reference/households.json，不必运行本程序。
用法：python3 python/households.py
"""

import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parents[1]
if not os.environ.get("MACROFORGE"):
    raise SystemExit("请先用环境变量 MACROFORGE 指明宏观模型工坊 Python 源码所在的文件夹")
sys.path.insert(0, str(Path(os.environ["MACROFORGE"]).resolve()))
CASES = {"hank1": {"gshare": 0.2, "hankwealth": 2}, "hank2": {"gshare": 0.2}}


def work(name):
    import catalog
    import economy
    import solver

    model = economy.build(catalog.PRESETS[name], CASES[name])
    solved = solver.solve(model, 40)
    report = model["_dynamics"].report(40)
    size = model["scales"]
    keep = {k: v for k, v in report.items() if k != "parts"}
    keep["parts"] = {s: {k: [x * size["c"] for x in v] for k, v in report["parts"][s].items()} for s in ("e_rate", "e_tfp")}
    keep["c"] = {s: [x * size["c"] for x in solved["irfs"][s]["c"]] for s in ("e_rate", "e_tfp")}
    keep["css"] = model["steady"]["c"] if "steady" in model else None
    return name, keep


if __name__ == "__main__":
    with ProcessPoolExecutor(2) as pool:
        out = dict(pool.map(work, CASES))
    (HERE / "reference" / "households.json").write_text(json.dumps(out))
    for name, x in out.items():
        print(name, {k: round(v, 4) if isinstance(v, float) else v for k, v in x.items() if k in ("beta", "mpc", "yearly", "gini", "top", "bottom", "bound")})
        print({k: round(100 * v[0], 3) for k, v in x["parts"]["e_rate"].items()}, round(100 * x["c"]["e_rate"][0], 3), x["css"])
