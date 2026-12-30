"""读取模型结果。results/ 中有自己运行的结果就用它，否则用随书的 reference/。"""

from functools import lru_cache
from pathlib import Path

from scipy.io import loadmat

ROOT = Path(__file__).resolve().parents[1]
used = {"results": set(), "reference": set()}


@lru_cache(None)
def path(name):
    kind = "results" if (ROOT / "results" / name).is_file() else "reference"
    used[kind].add(name)
    return ROOT / kind / name


def load(name, **options):
    return loadmat(path(f"{name}.mat"), **options)


def report():
    """说明结果来自哪里。"""
    return f"读取自己运行的结果 {len(used['results'])} 个，随书结果 {len(used['reference'])} 个"
