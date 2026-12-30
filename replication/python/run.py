"""并行运行全书模型，或只把双语源代码拆成中文与英文两套。

用法：python3 python/run.py --dynare <含 matlab 子目录的 Dynare 目录>              用 Octave 运行全部方案
      python3 python/run.py --dynare <目录> ch04 alt_world                       只运行名称以这些字样开头的方案
      python3 python/run.py --dynare <目录> --program <MATLAB 目录>/bin/matlab   改用 MATLAB（须是已激活的版本）
      python3 python/run.py --split                                              只拆分代码，不运行

运行与比较都由 run_all.m 完成，这里只负责分成几批同时进行。只有一个 MATLAB 或 Octave 窗口时，直接运行 run_all 即可。
"""

import argparse
import csv
import re
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "dynare" / "src"
LANGS = ("zh", "en")
SHARED = {"alt_shocks"}  # 只供其他文件调用，不单独运行


def variants():
    with open(ROOT / "variants.csv", encoding="utf-8", newline="") as file:
        return list(csv.DictReader(file))


def localise(text, lang):
    """注释写作“中文 || English”，按语言取一边。% 与 // 两种注释都支持。"""
    pick = 1 if lang == "zh" else 2

    def swap(line):
        found = re.match(r"^(.*?)(//|%)\s*(.*?)\s*\|\|\s*(.*?)\s*$", line)
        return line if not found else f"{found[1]}{found[2]} {found[2 + pick]}"

    return "\n".join(swap(line) for line in text.split("\n"))


def split_sources():
    listed, found = {v["file"] for v in variants()} | SHARED, {p.stem for p in SOURCE.glob("*.mod")}
    if listed != found:
        raise SystemExit(f"variants.csv 与 dynare/src 不一致：{sorted(listed ^ found)}")
    for lang in LANGS:
        folder = ROOT / "dynare" / lang
        folder.mkdir(parents=True, exist_ok=True)
        for path in [*SOURCE.glob("*.mod"), *SOURCE.glob("*.m")]:
            (folder / path.name).write_text(localise(path.read_text("utf-8"), lang), "utf-8")


def launch(batch, program, dynare, lang):
    """在一个进程中运行一批方案。返回 run_all 打印的结果行；进程中途退出时附上最后的输出。"""
    matlab = "octave" not in Path(program).name.lower()
    names = ",".join(f"'{name}$'" for name in batch)
    folder = (Path(dynare).resolve() / "matlab").as_posix()
    # 先恢复默认路径，免得 MATLAB 的启动文件载入别的 Dynare 版本
    code = ("restoredefaultpath; maxNumCompThreads(3); " if matlab else "warning('off','all'); ") + (
        f"addpath('{folder}'); cd('{ROOT.as_posix()}'); bad = run_all({{{names}}},'{lang}'); exit(~isempty(bad));"
    )
    options = ["-nodisplay", "-nosplash", "-batch"] if matlab else ["--no-init-file", "--no-site-file", "--no-history", "--quiet", "--eval"]
    done = subprocess.run([program, *options, code], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, encoding="utf-8", errors="replace")
    lines = [line[3:] for line in done.stdout.split("\n") if line.startswith("@@ ")]
    whole = len(lines) == len(batch) + 1
    return lines[: len(batch)] if whole else lines + ["没有运行完：" + done.stdout[-1500:]], whole and done.returncode == 0


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("names", nargs="*", help="只运行名称以这些字样开头的方案")
    parser.add_argument("--dynare", help="含 matlab 子目录的 Dynare 7 目录")
    parser.add_argument("--program", default="octave", help="octave 或 matlab 程序的路径")
    parser.add_argument("--lang", choices=LANGS, default="en", help="运行哪种语言的代码")
    parser.add_argument("--jobs", type=int, default=4, help="同时运行几批")
    parser.add_argument("--split", action="store_true", help="只拆分代码")
    args = parser.parse_args()
    split_sources()
    if args.split:
        return
    if not args.dynare:
        parser.error("请用 --dynare 指定 Dynare 目录")
    names = [v["name"] for v in variants() if v["name"].startswith(tuple(args.names) or "")]
    if not names:
        parser.error("没有符合的方案")
    names.sort(key=lambda name: not name.startswith(("ch11", "ch12")))  # 慢的先分到不同的批
    batches = [batch for batch in (names[i :: args.jobs] for i in range(args.jobs)) if batch]
    (ROOT / "results").mkdir(exist_ok=True)    # 先建好，免得几个进程同时创建
    failed = False
    with ThreadPoolExecutor(args.jobs) as pool:
        for lines, good in pool.map(lambda batch: launch(batch, args.program, args.dynare, args.lang), batches):
            print("\n".join(lines), flush=True)
            failed |= not good
    if failed:
        sys.exit("有方案失败或与随书结果不一致")
    print(f"{len(names)} 种方案全部通过")


if __name__ == "__main__":
    main()
