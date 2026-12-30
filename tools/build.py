"""由 src/ 的双语源文件生成中英文两本书的 PDF。

用法：python3 tools/build.py [zh|en ...] [--only ch03] [--fast]
源文件以整行标记切换语言：%%zh、%%en、%%（两种语言共用）。
"""

import argparse
import re
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CODE = ROOT / "replication"
sys.path.insert(0, str(CODE / "python"))
import run  # noqa: E402

SRC, BUILD = ROOT / "src", ROOT / "build" / "tex"
NAMES = {"zh": "从RBC到HANK", "en": "From-RBC-to-HANK"}
TEXBIN = Path("/Library/TeX/texbin")
KEYWORDS = (
    "var varexo parameters model end steady_state_model steady check shocks stderr periods values initval endval stoch_simul "
    "perfect_foresight_setup perfect_foresight_solver heterogeneity_dimension heterogeneity heterogeneity_load_steady_state "
    "heterogeneity_solve heterogeneity_simulate verbatim model_replace function for if else elseif while break return"
).split()


def choose(text, lang):
    """按 %%zh / %%en / %% 标记取出一种语言。"""
    out, now = [], None
    for number, line in enumerate(text.split("\n"), 1):
        mark = line.strip()
        if mark in ("%%zh", "%%en", "%%"):
            now = mark[2:] or None
        elif mark.startswith("%%") and mark[2:4] in ("zh", "en"):
            raise SystemExit(f"第 {number} 行标记有误：{line}")
        elif now in (None, lang):
            out.append(line)
    text = "\n".join(out)
    if lang == "zh":  # 编号、引文与汉字之间留空
        text = re.sub(r"(\\(?:ref|eqref|textcite|parencite|cite)\{[^}]*\})(?=[\u4e00-\u9fff])", r"\1 ", text)
        text = re.sub(r"([\u4e00-\u9fff])(\\(?:ref|eqref|textcite|parencite|cite)\{)", r"\1 \2", text)
    return text


def escape(text):
    return text.replace("\\", "\x00").replace("{", "\\{").replace("}", "\\}").replace("\x00", "\\textbackslash{}")


def listing(text):
    """给 Dynare 与 MATLAB 代码加上简单的语法颜色。"""
    out = []
    for line in text.rstrip("\n").split("\n"):
        found = re.match(r"^((?:[^'%/]|'[^']*'|/(?!/))*?)((?://|%).*)$", line)
        code, note = (found[1], found[2]) if found else (line, "")
        parts = re.split(r"('[^']*'|@#\w+|@\{[^}]*\}|\b[A-Za-z_]\w*\b)", code)
        done = []
        for part in parts:
            safe = escape(part)
            if re.match(r"^'.*'$", part) and len(part) > 2:
                done.append(f"\\HS{{{safe}}}")
            elif part.startswith("@"):
                done.append(f"\\HM{{{safe}}}")
            elif part in KEYWORDS:
                done.append(f"\\HK{{{safe}}}")
            else:
                done.append(safe)
        out.append("".join(done) + (f"\\HC{{{escape(note)}}}" if note else ""))
    return "\n".join(out)


def prepare(lang, only):
    folder = BUILD / lang
    (folder / "code").mkdir(parents=True, exist_ok=True)
    for path in SRC.glob("*.tex"):
        (folder / path.name).write_text(choose(path.read_text("utf-8"), lang), "utf-8")
    (folder / "refs.bib").write_text(choose((SRC / "refs.bib").read_text("utf-8"), lang), "utf-8")
    for path in (CODE / "dynare" / lang).iterdir():
        if path.suffix in (".mod", ".m"):
            body = listing(path.read_text("utf-8"))
            (folder / "code" / f"{path.stem}.tex").write_text(
                "\\begin{Verbatim}[commandchars=\\\\\\{\\}]\n" + body + "\n\\end{Verbatim}\n", "utf-8"
            )
    main = (folder / "main.tex").read_text("utf-8")
    if only:
        main = main.replace("%ONLY%", "\\includeonly{" + ",".join(only) + "}")
    (folder / "main.tex").write_text(main, "utf-8")
    return folder


def compile_book(lang, only, fast):
    folder = prepare(lang, only)
    steps = [["xelatex", "-interaction=nonstopmode", "-halt-on-error", "main.tex"]]
    if not fast:
        steps += [["biber", "--quiet", "main"], steps[0], steps[0]]
    for step in steps:
        done = subprocess.run([str(TEXBIN / step[0]), *step[1:]], cwd=folder, capture_output=True, text=True, errors="replace")
        if done.returncode and step[0] == "xelatex":
            log = (folder / "main.log").read_text("utf-8", errors="replace")
            where = log.find("\n!")
            return lang, False, log[where : where + 1200]
        if done.returncode:
            return lang, False, done.stdout[-1500:]
    log = (folder / "main.log").read_text("utf-8", errors="replace")
    pages = re.search(r"Output written on main\.pdf \((\d+) pages", log.replace("\n", ""))
    wide = [float(x) for x in re.findall(r"Overfull \\hbox \(([\d.]+)pt too wide\)", log)]
    missing = sorted(set(re.findall(r"(?:Citation|Reference) [`']([^']+)'", log.replace("\n", ""))))
    glyphs = sorted(set(re.findall(r"Missing character: There is no (\S+)", log)))
    if not only:
        shutil.copy(folder / "main.pdf", ROOT / f"{NAMES[lang]}.pdf")
    return lang, True, f"{pages[1] if pages else '?'} 页；超宽超过 5pt 的行 {sum(x > 5 for x in wide)} 处；未定义引用 {missing}；缺字 {glyphs}"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("langs", nargs="*", default=[])
    parser.add_argument("--only", nargs="*", default=[])
    parser.add_argument("--fast", action="store_true", help="只编译一遍，用来查错")
    args = parser.parse_args()
    run.split_sources()
    langs = args.langs or ["zh", "en"]
    failed = False
    with ThreadPoolExecutor(2) as pool:
        for lang, good, note in pool.map(lambda x: compile_book(x, args.only, args.fast), langs):
            print(lang, "完成" if good else "失败", note)
            failed |= not good
    if failed:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
