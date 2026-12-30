"""把网页版与 LaTeX 排版结果比较：编号、文献与正文，防止转换时漏掉或改动内容。

先运行 python3 tools/build.py 得到 build/tex，再运行 python3 web/check_text.py。
"""
import html
import re
import sys
import unicodedata
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

from pypdf import PdfReader

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import make  # noqa: E402

TEX = HERE.parent / "build" / "tex"


def squeeze(text):
    return re.sub(r"[\s\-\u2010-\u2015\u00ad·•…'\"‘’“”]", "", unicodedata.normalize("NFKC", text))


def words(args):
    """PDF 中一段页码的文字。"""
    lang, part, of = args
    pages = PdfReader(TEX / lang / "main.pdf").pages
    n = len(pages)
    return "".join(squeeze(pages[i].extract_text()) for i in range(n * part // of, n * (part + 1) // of))


def numbers(lang, book):
    """标签编号、章节编号、文献条目。返回不符之处。"""
    folder, bad = TEX / lang, []
    aux = {}
    for p in folder.glob("*.aux"):
        for m in re.finditer(r"\\newlabel\{([^}]+)\}\{\{([^}]*)\}\{", p.read_text("utf-8")):
            if not m[1].startswith(("tocindent", "refsection", "LastPage")):
                aux[m[1]] = m[2]
    own = {k: v["number"] for k, v in book.labels.items()}
    bad += [("标签", k, own.get(k), aux.get(k)) for k in sorted({*own, *aux}) if own.get(k) != aux.get(k)]
    toc = re.findall(r"\\contentsline \{(\w+)\}\{(?:\\numberline \{([^}]*)\})?", (folder / "main.toc").read_text("utf-8"))
    theirs, ours = [n for k, n in toc if n and k == "section"], [n for p in book.pages for level, _, n, _ in p["toc"] if n and level == 2]
    if theirs != ours:
        bad.append(("章节编号", len(ours), len(theirs)))
    bbl = (folder / "main.bbl").read_text("utf-8")
    entries = {}
    for block in re.split(r"\\entry\{", bbl)[1:]:
        letter = re.search(r"\\field\{extradate\}\{(\d+)\}", block)
        entries[block[:block.index("}")]] = (re.findall(r"family=\{(.*?)\},\n", block.split("\\strng")[0]), chr(96 + int(letter[1])) if letter else "")
    clean = lambda name: re.sub(r"[{}]", "", make.tex.expand(re.sub(r"\\bibnamedelim[a-z]\s*", " ", name), lang))  # noqa: E731
    for key, (family, letter) in entries.items():
        e = book.bib.entries[key]
        if letter != e.get("letter", "") or [clean(x) for x in family] != [clean(x["family"]) for x in e["people"]]:
            bad.append(("文献", key, family, [x["family"] for x in e["people"]], letter, e.get("letter")))
    cited = {c for p in book.pages for c in p["cites"]}
    bad += [("引用", key) for key in sorted(set(entries) ^ cited)]
    print(f"[{lang}] 标签 {len(own)}，小节 {len(ours)}，文献 {len(entries)}")
    return bad


def written(lang):
    """源文件的文字。中文粗体（小标题）从 PDF 中抽不出来，改与源文件比较。"""
    text = "\n".join(make.pdf.choose(p.read_text("utf-8"), lang) for p in sorted(make.SRC.glob("*.tex")))
    return squeeze(re.sub(r"\\[A-Za-z]+\*?|\\(?=[_%&#$])|[{}~$]", "", text))


def prose(book, flat):
    """每一段不含公式的文字都应出现在 PDF 中；被换页、浮动体隔开的，两头都能找到即可。"""
    total, lost = 0, []
    for p in book.pages:
        body = book.finish(p["html"], p["slug"], {m: "\n" for m in book.maths})
        body = re.sub(r'<a class="here".*?</a>', "", body)
        body = re.sub(r"</?(p|li|td|th|tr|h\d|figcaption|dt|dd|div|figure|br|aside|table|b|strong)\b[^>]*>", "\n", body)
        for piece in re.split(r"[\n。；，,.;:：]", html.unescape(re.sub(r"<[^>]+>", "", body))):
            text = squeeze(piece)
            if len(text) < 8:
                continue
            total += 1
            if text not in flat and not any(text[:k] in flat and text[k:] in flat for k in range(3, len(text) - 2)):
                lost.append((p["slug"], piece.strip()))
    return total, lost


def main():
    codes, failed = make.Codes(), 0
    with ProcessPoolExecutor(6) as pool:
        texts = {lang: pool.map(words, [(lang, k, 3) for k in range(3)]) for lang in ("zh", "en")}
        for lang in ("zh", "en"):
            book = make.load(lang, codes)
            bad = numbers(lang, book)
            total, lost = prose(book, "".join(texts[lang]))
            source = written(lang)
            title = [x for x in lost if squeeze(re.sub(r"^\d+ ", "", x[1])) in source]
            lost = [x for x in lost if x not in title]
            print(f"  编号不符 {len(bad)}，正文 {total} 段：PDF 中找到 {total - len(lost) - len(title)}，改在源文件中找到 {len(title)}，都没有 {len(lost)}")
            for x in bad[:20] + lost[:60]:
                print("   ", *x)
            failed += len(bad) + len(lost)
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
