"""从公开接口读取书中事实图与案例所需的序列，各存成一个小 CSV。

来源：FRED（圣路易斯联储）、世界银行 WDI、Eurostat。运行：python3 data/fetch.py
"""

import csv
import io
import sys
import json
import subprocess
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
FRED = dict(
    us_macro="GDPC1 PCECC96 PCNDGC96 PCESVC96 GPDIC1 FPIC1 HOANBS COMPRNFB GDPPOT PCEPILFE FEDFUNDS CPIAUCSL",
    us_credit="BAA10YM WALCL NFCI",
    us_income="DSPIC96 PCEC96 PSAVERT",
    us_wealth="WFRBSB50215 WFRBST01134 WFRBSN09161 WFRBSN40188",
    us_debt="GFDEGDQ188S",
    us_wages="ECIWAG",
    trade="IMPCH DEXCHUS",
    japan="RGDPNAJPA666NRUG RKNANPJPA666NRUG EMPENGJPA148NRUG AVHWPEJPA065NRUG",
)
WORLD = dict(
    japan_pop=("JP", "SP.POP.1564.TO"),
    trade_open=("CN;US;WLD;ES", "NE.TRD.GNFS.ZS"),
    carbon=("CN;US;EU;WLD", "EN.GHG.CO2.RT.GDP.KD"),
    carbon_total=("CN;US;EU;WLD", "EN.GHG.CO2.MT.CE.AR5"),
    china_capital=("CN", "NE.GDI.TOTL.ZS"),
)
EURO = dict(
    unemployment="une_rt_q?s_adj=SA&age=Y15-74&sex=T&unit=PC_ACT",
    wages="lc_lci_r2_q?nace_r2=B-S&lcstruct=D11&unit=I20&s_adj=SCA",
    gdp="namq_10_gdp?na_item=B1GQ&unit=CLV15_MEUR&s_adj=SCA",
    prices="prc_hicp_midx?coicop=CP00&unit=I15",
)


def read(url):
    """用 curl 读取。FRED 对 Python 自带客户端长时间不响应。"""
    for wait in (1, 3, 6):
        done = subprocess.run(["curl", "-sSL", "--compressed", "-m", "40", url], capture_output=True, encoding="utf-8")
        if done.returncode == 0 and done.stdout and not done.stdout.startswith("<"):
            return done.stdout
        time.sleep(wait)
    raise RuntimeError(f"{url} 读取失败：{done.stderr or done.stdout[:80]}")


def save(name, rows):
    with open(HERE / f"{name}.csv", "w", newline="", encoding="utf-8") as file:
        csv.writer(file).writerows([("series", "date", "value"), *rows])
    return f"{name} {len(rows)} 行"


def fred(name):
    rows, keys = [], FRED[name].split()
    with ThreadPoolExecutor(3) as pool:
        texts = list(pool.map(lambda k: read(f"https://fred.stlouisfed.org/graph/fredgraph.csv?id={k}"), keys))
    for key, text in zip(keys, texts):
        table = csv.reader(io.StringIO(text))
        next(table)
        rows += [(key, date, value) for date, value in table if value not in ("", ".")]
    return save(name, rows)


def world(name):
    places, code = WORLD[name]
    data = json.loads(read(f"https://api.worldbank.org/v2/country/{places}/indicator/{code}?format=json&per_page=2000"))
    return save(name, [(x["countryiso3code"] or x["country"]["id"], x["date"], x["value"]) for x in reversed(data[1]) if x["value"] is not None])


def euro(name):
    base = "https://ec.europa.eu/eurostat/api/dissemination/statistics/1.0/data/"
    data = json.loads(read(f"{base}{EURO[name]}&geo=ES&geo=DE&geo=EL&format=JSON"))
    sizes, ids = data["size"], data["id"]
    label = {k: {i: c for c, i in data["dimension"][k]["category"]["index"].items()} for k in ids}
    rows = []
    for flat, value in data["value"].items():
        flat, place = int(flat), {}
        for key, size in zip(reversed(ids), reversed(sizes)):
            flat, place[key] = flat // size, label[key][flat % size]
        rows.append((place["geo"], place["time"], value))
    return save("euro_" + name, sorted(rows))


if __name__ == "__main__":
    with ThreadPoolExecutor(5) as pool:
        jobs = [pool.submit(f, n) for f, names in ((fred, FRED), (world, WORLD), (euro, EURO)) for n in names if not sys.argv[1:] or n in sys.argv[1:]]
        for job in jobs:
            try:
                print(job.result(), flush=True)
            except Exception as exc:
                print("失败", exc, flush=True)
