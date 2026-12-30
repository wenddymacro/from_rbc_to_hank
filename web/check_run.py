"""用 Node 运行网页求解器，逐项与 replication/reference 中 Dynare 的结果比较。

用法：python3 web/check_run.py [以这些字样开头的方案 ...]
比较口径与 replication/run_all.m 相同：脉冲响应除以自身峰值，协方差除以标准差之积，其余除以数组中最大的数。
"""

import csv
import json
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
from scipy.io import loadmat

HERE = Path(__file__).resolve().parent
BOOK = HERE.parent / "replication"
LIMIT = 1e-4


def pairs(new, old):
    """依次给出 (名称, 新值, 旧值, 尺度)。"""
    for key in ("irfs", "keep"):
        mine, book = new.get(key) or {}, old.get(key)
        book = book if isinstance(book, dict) else {}
        if set(mine) != set(book):
            raise ValueError(f"{key} 的内容不同：{sorted(set(mine) ^ set(book))[:6]}")
        for k, v in book.items():
            a = mine[k]
            a = np.reshape(a["data"], (a["rows"], a["columns"]), order="F") if isinstance(a, dict) else np.array(a, float)
            b, size = np.array(v, float), np.max(np.abs(v)) if np.size(v) else 0
            yield f"{key}.{k}", a.ravel(), b.ravel(), size if key == "irfs" and size > 1e-9 else max(size, 1)
    kept = [(str(n), v) for n, v in zip(np.atleast_1d(old["names"]), np.atleast_1d(old["steady"])) if not str(n).startswith(("AUX_", "SUM_"))]
    if not np.any(old["steady"]):     # Dynare 不保存异质性家庭模型的总量稳态
        kept = []
    steady, book = np.array([new["steady"].get(n) for n, _ in kept], float), np.array([v for _, v in kept], float)
    yield "steady", steady, book, max(1, np.max(np.abs(book), initial=0))
    book = np.array(old["params"], float).ravel()
    yield "params", np.array([new["params"][str(n)] for n in np.atleast_1d(old["pnames"])]), book, max(1, np.max(np.abs(book)))
    if "variance" in old and np.size(old["variance"]) and new.get("moments"):
        book, k = np.array(old["variance"], float), len(new["moments"]["names"])
        mine = np.array(new["moments"]["cov"]).reshape(k, k)
        if book.shape == mine.shape:
            sd = np.sqrt(np.abs(np.diag(book)))
            size = np.outer(sd, sd)
            size[size <= 1e-18] = 1
            yield "variance", (mine / size).ravel(), (book / size).ravel(), 1
            lag, still = np.array(new["moments"]["lag"]).reshape(k, k), np.diag(book) < 1e-20
            other = np.array(old["autocorr"], float)
            for m in (lag, other):
                m[still, :] = 0
                m[:, still] = 0
            yield "autocorr", lag.ravel(), other.ravel(), 1


def run(batch):
    done = subprocess.run(["node", str(HERE / "check_run.cjs")], input=json.dumps(batch), capture_output=True, text=True)
    if done.returncode:
        raise SystemExit(done.stderr)
    return [json.loads(line) for line in done.stdout.splitlines()]


def main():
    with open(BOOK / "variants.csv", encoding="utf-8", newline="") as file:
        jobs = [[v["name"], v["file"], v["options"]] for v in csv.DictReader(file)]
    jobs = [j for j in jobs if j[0].startswith(tuple(sys.argv[1:]) or "")]
    jobs.sort(key=lambda j: not j[0].startswith(("ch11", "ch12", "alt_world", "ch08_ets")))
    batches = [b for b in (jobs[i::4] for i in range(4)) if b]
    with ThreadPoolExecutor(4) as pool:
        results = [r for part in pool.map(run, batches) for r in part]
    saved = HERE / "checked.json"      # 网页上显示的“最大相对差”
    gaps = json.loads(saved.read_text("utf-8")) if saved.exists() else {}
    bad, overall = [], 0
    for r in sorted(results, key=lambda r: r["name"]):
        if "error" in r:
            bad.append(r["name"])
            print(f"{r['name']:32s} {r['ms']:6d} ms  失败：{r['error'][:400]}")
            continue
        try:
            items = [(float(np.max(np.abs(a - b)) / s) if np.size(b) else 0, k) for k, a, b, s in pairs(r, loadmat(BOOK / "reference" / f"{r['name']}.mat", simplify_cells=True))]
            gap, where = max(items, key=lambda x: np.inf if np.isnan(x[0]) else x[0])
        except ValueError as problem:
            gap, where = np.inf, str(problem)
        overall = max(overall, gap)
        gaps[r["name"]] = float(f"{gap:.1e}")
        if not gap < LIMIT:
            bad.append(r["name"])
        print(f"{r['name']:32s} {r['ms']:6d} ms  最大相对差 {gap:.1e}（{where}）{'' if gap < LIMIT else '  *** 不一致'}")
    saved.write_text(json.dumps(dict(sorted(gaps.items())), indent=0), "utf-8")
    print(f"{len(results)} 种方案，{len(bad)} 种有问题，最大相对差 {overall:.1e}")
    if bad:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
