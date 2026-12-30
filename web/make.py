"""由 src/ 的双语源文件生成网页版。

用法：python3 web/make.py [--zip] [--figures]
结果在 site/，不需要服务器，双击 index.html 即可打开；整个文件夹也可以直接放到任何静态网站。
需要 Python 3.9 以上与 Node.js 18 以上。--figures 重画全部插图；没有插图时自动画。
"""

import csv
import html
import json
import re
import shutil
import subprocess
import sys
import zipfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
BOOK = HERE.parent
CODE, SRC, SITE = BOOK / "replication", BOOK / "src", BOOK / "site"
MATH = HERE / "static" / "math"
REPO = "https://github.com/wenddymacro/from_rbc_to_hank"
SSRN = "https://papers.ssrn.com/sol3/papers.cfm?abstract_id=7880598"  # 英文版
sys.path[:0] = [str(HERE), str(BOOK / "tools")]
import build as pdf  # noqa: E402
import tex  # noqa: E402

LANGS = ("zh", "en")
PDFS = {"zh": "从RBC到HANK.pdf", "en": "From-RBC-to-HANK.pdf"}
TITLE = {"zh": "从 RBC 到 HANK", "en": "From RBC to HANK"}
SUB = {"zh": "用搭积木的方法学习动态随机一般均衡模型", "en": "Building Dynamic Stochastic General Equilibrium Models Block by Block"}
# 塔上的短名称，自下而上
BLOCKS = {
    "zh": ["家庭与企业", "习惯、调整成本与利用率", "粘性价格", "粘性工资", "税收与政府债务", "银行", "第二个国家", "排放与碳价", "月光族（TANK）", "收入风险（THANK）", "财富分布（一资产）", "流动性（两资产）"],
    "en": ["Households and firms", "Habits, adjustment costs, utilisation", "Sticky prices", "Sticky wages", "Taxes and public debt", "Banks", "A second country", "A carbon price", "Hand-to-mouth (TANK)", "Income risk (THANK)", "Wealth distribution", "Two assets"],
}
# 每块在塔上的位置：列、行、宽、高（8×8 格）
PLACES = [(1, 8, 8, 1), (1, 7, 8, 1), (1, 6, 8, 1), (1, 5, 8, 1), (1, 1, 1, 4), (2, 1, 1, 4), (3, 1, 1, 4), (4, 1, 1, 4), (5, 4, 4, 1), (5, 3, 4, 1), (5, 2, 4, 1), (5, 1, 4, 1)]
ABOVE = {1: [], 2: [1], 3: [1, 2], 4: [1, 2, 3], **{n: [1, 2, 3, 4] for n in (5, 6, 7, 8, 9)}, 10: [1, 2, 3, 4, 9], 11: [1, 2, 3, 4, 9, 10], 12: [1, 2, 3, 4, 9, 10, 11]}
PART = {n: 1 if n < 3 else 2 if n < 5 else 3 if n < 9 else 4 for n in range(1, 13)}
MARK = '<svg viewBox="0 0 24 24" aria-hidden="true"><rect x="2" y="17" width="20" height="5" fill="var(--p1)"/><rect x="2" y="11" width="20" height="5" fill="var(--p2)"/><rect x="2" y="2" width="9.5" height="8" fill="var(--p3)"/><rect x="12.5" y="2" width="9.5" height="8" fill="var(--p4)"/></svg>'
ICONS = {
    "menu": '<svg viewBox="0 0 18 18"><path d="M2 4h14M2 9h14M2 14h14"/></svg>',
    "search": '<svg viewBox="0 0 18 18"><circle cx="7.5" cy="7.5" r="5"/><path d="M11.5 11.5 16 16"/></svg>',
    "theme": '<svg viewBox="0 0 18 18"><circle cx="9" cy="9" r="6.5"/><path d="M9 2.5v13A6.5 6.5 0 0 0 9 2.5" fill="currentColor"/></svg>',
}


def plain(text):
    return html.unescape(re.sub(r"<[^>]+>", "", text)).strip()


def bare(text):
    """去掉占位符与标签，供搜索与提要使用。"""
    text = re.sub(r"<(style|script|pre|table)\b.*?</\1>", " ", text, flags=re.S)
    text = re.sub(f"{tex.KEEP}\\d+{tex.KEEP}", "…", re.sub(f"{tex.LINK}[^{tex.LINK}]*{tex.LINK}", "", text))
    return re.sub(r"\s+", " ", html.unescape(re.sub(r"<[^>]+>", "", re.sub(r"</(p|li|h\d|dt|dd)>", " ", text)))).strip()


class Codes:
    """随书代码：文件、方案与所在章节。"""

    def __init__(self):
        self.known = {p.stem for p in (CODE / "dynare" / "en").iterdir()}
        self.files = {lang: {p.name: p.read_text("utf-8") for p in sorted((CODE / "dynare" / lang).iterdir())} for lang in LANGS}
        checked = json.loads((HERE / "checked.json").read_text("utf-8")) if (HERE / "checked.json").exists() else {}
        self.configs = {p.stem: p.read_text("utf-8") for p in sorted((CODE / "workshop").glob("*.json"))}
        self.variants = []
        with open(CODE / "variants.csv", encoding="utf-8", newline="") as file:
            for v in csv.DictReader(file):
                short = re.sub(r"__", "_", v["name"])
                config = short if short in self.configs else v["file"][:4] if v["name"] == v["file"] and v["file"][:4] in self.configs else None
                if config and v["file"].startswith("ch") and v["file"] not in MAIN:
                    config = None
                gap = checked.get(v["name"])
                self.variants.append({**{k: v[k] for k in ("name", "file", "options", "zh", "en")}, "config": config, "gap": f"{gap:.0e}".replace("e-0", "e-") if gap else ""})

    def __call__(self, file, lang):
        return f"<!--code:{file}-->"

    def of(self, file, lang):
        out = [{"name": v["name"], "file": v["file"], "options": v["options"], "title": v[lang], "gap": v["gap"], "config": v["config"]} for v in self.variants if f"{v['file']}.mod" == file]
        return out

    def panel(self, file, lang, painted, link=True):
        stem = file.rsplit(".", 1)[0]
        own = self.of(file, lang)
        config = next((v["config"] for v in own if v["config"]), None)
        return (f'<section class="code" id="code-{stem}" data-file="{file}" data-variants="{html.escape(json.dumps(own, ensure_ascii=False))}"'
                f'{f" data-config={config}" if config else ""}><header><a class="name" href="lab.html#{stem}">{file}</a></header>'
                f'<pre tabindex="0"><code>{painted}</code></pre></section>')


MAIN = {"ch01_rbc", "ch02_frictions", "ch03_nk", "ch04_wages", "ch05_fiscal", "ch06_banks", "ch07_open", "ch08_climate", "ch11_hank1", "ch12_hank2"}


def load(lang, codes):
    bib = tex.Bibliography(pdf.choose((SRC / "refs.bib").read_text("utf-8"), lang), lang)
    figure = lambda file, lang, alt: f'<img src="../assets/fig/{lang}/{file}.svg" alt="{html.escape(alt)}" loading="lazy"{SIZES.get((lang, file), "")}>'  # noqa: E731
    book = tex.Book(lang, bib, codes, figure)

    def read(name):
        text = pdf.choose((SRC / f"{name}.tex").read_text("utf-8"), lang)
        return re.sub(r"\\input\{(\w+)\}", lambda m: read(m[1]), text)

    front = read("front")
    book.feed(front[front.index("\\chapter{"):])
    main = pdf.choose((SRC / "main.tex").read_text("utf-8"), lang).split("\\mainmatter")[1].split("\\backmatter")[0]
    for m in re.finditer(r"\\(part|include|appendix)\b(?:\{(.*)\})?", main):
        if m[1] == "part":
            book.part = tex.expand(m[2], lang)
        elif m[1] == "appendix":
            book.appendix = True
        else:
            book.feed(read(m[2]))
    rows = re.findall(r"(?m)^(\d+) & (.*?) & (.*?) & (.*?)\\\\$", front)
    book.blocks = {int(n): [book.inline(x.strip()) for x in rest] for n, *rest in rows}
    if len(book.blocks) != 12 or len(book.pages) != 21:
        raise SystemExit(f"{lang}：应有 12 块积木与 21 页，得到 {len(book.blocks)} 与 {len(book.pages)}")
    return book


SIZES = {}


def figures(redo):
    """插图的 SVG。缩短坐标的小数，体积约减一半。"""
    source = CODE / "figures"
    names = sorted(set(re.findall(r"\\fig\{[^}]*\}\{(\w+)\}", "".join(p.read_text("utf-8") for p in SRC.glob("*.tex")))))
    if redo or any(not (source / lang / f"{n}.svg").exists() for lang in LANGS for n in names):
        subprocess.run([sys.executable, str(CODE / "python" / "figures.py"), "--svg"], check=True)
    for lang in LANGS:
        folder = SITE / "assets" / "fig" / lang
        folder.mkdir(parents=True)
        for n in names:
            text = (source / lang / f"{n}.svg").read_text("utf-8")
            text = re.sub(r"(?s)<metadata>.*?</metadata>|<!--.*?-->|<\?xml.*?\?>|<!DOCTYPE[^>]*>", "", text)
            text = re.sub(r"-?\d+\.\d{3,}", lambda m: f"{float(m[0]):.2f}".rstrip("0").rstrip(".") if abs(float(m[0])) >= 1 else m[0][:7], text)
            text = re.sub(r"\n\s*", "\n", text).strip()
            w, h = re.search(r'viewBox="0 0 ([\d.]+) ([\d.]+)"', text).groups()
            SIZES[lang, n] = f' width="{round(float(w) * 1.6)}" height="{round(float(h) * 1.6)}"'
            (folder / f"{n}.svg").write_text(text, "utf-8")


class Site:
    def __init__(self, lang, book, codes, painted, rendered):
        self.lang, self.book, self.codes, self.painted, self.rendered = lang, book, codes, painted, rendered
        self.t = lambda zh, en: zh if lang == "zh" else en
        self.out = SITE / lang

    def part(self, page):
        return PART[int(page["number"])] if page["kind"] == "ch" else 0

    def side(self, now=None):
        """左侧目录。当前章展开到节。"""
        out, group = ["<ol>"], object()
        for p in self.book.pages:
            head = p["part"] if p["kind"] == "ch" else self.t("附录", "Appendices") if p["kind"] == "app" else None
            if head != group:
                group = head
                if head:
                    out.append(f'<li class="group part{self.part(p)}">{head}</li>')
            on = now == p["slug"]
            sections = "".join(f'<li><a href="#{a}">{f"<span>{n}</span>" if n else ""}<span>{t}</span></a></li>' for level, a, n, t in p["toc"] if level == 2) if on else ""
            number = f'<span>{p["number"]}</span>' if p["number"] else ""
            out.append(f'<li class="part{self.part(p)}"><a href="{p["slug"]}.html"{" aria-current=page" if on else ""}>{number}<span>{p["title"]}</span></a>'
                       + (f'<ol class="sections">{sections}</ol>' if sections else "") + "</li>")
        out.append(f'<li class="group part0">{self.t("其他", "More")}</li>')
        for slug, name in (("lab", self.t("代码实验室", "Code laboratory")), ("refs", self.t("参考文献", "References"))):
            out.append(f'<li><a href="{slug}.html"{" aria-current=page" if now == slug else ""}><span>{name}</span></a></li>')
        return "".join(out) + "</ol>"

    def files(self):
        """代码实验室的文件列表。"""
        out, seen = ["<ol>", f'<li><a href="index.html"><span>{self.t("← 全书目录", "← Contents")}</span></a></li>'], set()
        for p in self.book.pages:
            mine = [f for f in dict.fromkeys(p["codes"]) if f not in seen]
            seen.update(mine)
            if mine:
                name = self.t(f"第 {p['number']} 章", f"Chapter {p['number']}") if p["kind"] == "ch" else self.t(f"附录 {p['number']}", f"Appendix {p['number']}")
                out.append(f'<li class="group part{self.part(p)}">{name}</li>')
                out += [f'<li class="part{self.part(p)}"><a data-file="{f}" href="#{f.rsplit(".", 1)[0]}"><span>{self.about[f]["title"]}</span></a></li>' for f in mine]
        missing = set(self.codes.files[self.lang]) - seen
        if missing:
            raise SystemExit(f"书中没有印出的代码：{sorted(missing)}")
        return "".join(out) + "</ol>"

    def shell(self, slug, title, body, *, kind="", part=0, side="", about=""):
        t, other = self.t, "en" if self.lang == "zh" else "zh"
        tag = {"zh": "zh-CN", "en": "en"}
        both = {"zh": ("中", "中文"), "en": ("EN", "English")}
        langs = "".join(f'<span aria-current="true" lang="{tag[x]}">{both[x][0]}</span>' if x == self.lang else
                        f'<a href="../{x}/{slug}.html" hreflang="{x}" lang="{tag[x]}" data-act="lang" title="{both[x][1]}">{both[x][0]}</a>' for x in LANGS)
        full = TITLE[self.lang] if slug == "index" else f"{plain(title)} · {TITLE[self.lang]}"
        scripts = '<script src="../assets/book.js" defer></script>' + ('<script src="../assets/lab.js" defer></script>' if "class=\"code\"" in body or "id=\"bench\"" in body or "class=\"snippet\"" in body else "")
        return f"""<!DOCTYPE html>
<html lang="{tag[self.lang]}">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>{html.escape(full)}</title>
<meta name="description" content="{html.escape(about or SUB[self.lang], quote=True)}">
<meta name="author" content="{t("许文立", "Wenli Xu")}">
<link rel="alternate" hreflang="{other}" href="../{other}/{slug}.html">
<link rel="stylesheet" href="../assets/math/katex.min.css">
<link rel="stylesheet" href="../assets/book.css">
<script>try{{const t=localStorage.getItem("book-theme");if(t)document.documentElement.dataset.theme=t}}catch{{}}</script>
{scripts}
</head>
<body class="{" ".join(x for x in (kind, f"part{part}") if x)}">
<a class="skip" href="#main">{t("跳到正文", "Skip to content")}</a>
<header class="bar">{f'<button type="button" class="menu" data-act="menu" aria-expanded="false" aria-label="{t("目录", "Contents")}">{ICONS["menu"]}</button>' if side else ""}
<a class="brand" href="index.html">{MARK}<span>{TITLE[self.lang]}</span></a>
<nav aria-label="{t("工具", "Tools")}"><a class="labword" href="lab.html">{t("代码实验室", "Code laboratory")}</a><button type="button" data-act="search" aria-label="{t("搜索", "Search")}">{ICONS["search"]}<span>{t("搜索", "Search")}</span></button><span class="langs" aria-label="{t("语言", "Language")}">{langs}</span><button type="button" data-act="theme">{ICONS["theme"]}</button></nav></header>
{f'<div class="shell"><nav class="side" aria-label="{t("目录", "Contents")}">{side}</nav>' if side else ""}
<main id="main">
{body}
</main>
{"</div>" if side else ""}
<dialog class="search" aria-label="{t("搜索全书", "Search the book")}"><form method="dialog"><input type="search" placeholder="{t("搜索全书：概念、作者、变量", "Search the book: concepts, authors, variables")}" aria-label="{t("搜索", "Search")}"><button class="close" value="close">{t("关闭", "Close")}</button></form><p class="found" role="status"></p><ol></ol></dialog>
</body>
</html>
"""

    def map(self, page):
        """章首的小塔：本章的块着色，它所依赖的块着浅色。"""
        n = int(page["number"]) if page["kind"] == "ch" else 0
        app = ord(page["number"]) - 64 if page["kind"] == "app" else 0
        cells = [(k, *PLACES[k - 1]) for k in range(1, 13)]
        rects = "".join(f'<rect{" class=on" if k == n else " class=under" if n and k in ABOVE[n] else ""} x="{(x - 1) * 10}" y="{(y - 1) * 10}" width="{w * 10 - 1.4}" height="{h * 10 - 1.4}"/>' for k, x, y, w, h in cells)
        rects += "".join(f'<rect{" class=on" if k == app else ""} x="{86 + (k - 1) % 2 * 10}" y="{70 - (k - 1) // 2 * 10}" width="8.6" height="8.6"/>' for k in range(1, 9))
        return f'<a class="map" href="index.html" aria-label="{self.t("回到积木塔", "Back to the tower of blocks")}"><svg viewBox="0 0 106 80" aria-hidden="true">{rects}</svg></a>'

    def content(self, page):
        body = self.book.finish(page["html"], page["slug"], self.rendered)
        return re.sub(r"<!--code:([^>]+)-->", lambda m: self.codes.panel(m[1], self.lang, self.painted[self.lang, m[1]]), body)

    def page(self, k):
        t, pages = self.t, self.book.pages
        p = pages[k]
        label = "" if p["kind"] == "front" else t(f"第 {p['number']} 章", f"Chapter {p['number']}") if p["kind"] == "ch" else t(f"附录 {p['number']}", f"Appendix {p['number']}")
        above = f'<p><b>{label}</b>{f"　{p["part"]}" if p["kind"] == "ch" and self.lang == "zh" else f" · {p["part"]}" if p["kind"] == "ch" else ""}</p>' if label else f"<p>{TITLE[self.lang]}</p>"
        body = [f'<article>\n<header class="opener" id="top"><div>{above}<h1>{p["title"]}</h1></div>{self.map(p)}</header>', self.content(p)]
        if p["cites"]:
            keys = [x for x in self.book.bib.order() if x in p["cites"]]
            rows = "".join(f'<li id="ref-{x}">{self.book.bib.entry(x)}</li>' for x in keys)
            body.append(f'<section class="refs" id="refs"><h2>{t("本章引用的文献", "References in this chapter") if p["kind"] != "front" else t("引用的文献", "References")}</h2><ol>{rows}</ol></section>')
        near = []
        for j, name, side in ((k - 1, t("上一章", "Previous"), "back"), (k + 1, t("下一章", "Next"), "to")):
            if 0 <= j < len(pages):
                q = pages[j]
                near.append(f'<a class="{side} part{self.part(q)}" href="{q["slug"]}.html"><span>{name}</span><b>{q["number"]} {q["title"]}</b></a>')
        body.append(f'<nav class="next" aria-label="{t("前后章节", "Previous and next")}">{"".join(near)}</nav>\n</article>')
        about = bare(re.sub(r'<p class="title">.*?</p>', "", p["html"]))[:150]
        self.write(p["slug"], self.shell(p["slug"], f"{label} {p['title']}".strip(), "\n".join(body), part=self.part(p), side=self.side(p["slug"]), about=about))

    def home(self):
        t, pages = self.t, {(p["kind"], p["number"]): p for p in self.book.pages}
        tower = []
        for n, ((x, y, w, h), name) in enumerate(zip(PLACES, BLOCKS[self.lang]), 1):
            tower.append(f'<a class="part{PART[n]}{" post" if h > 1 else ""}" style="grid-area:{y}/{x}/span {h}/span {w};--n:{n}" href="ch{n:02d}.html"><span>{n}</span><b>{name}</b></a>')
        groups, last = [], None
        for p in self.book.pages:
            if p["kind"] != "ch":
                continue
            if p["part"] != last:
                last = p["part"]
                groups.append([last, self.part(p), []])
            _, question, case = self.book.blocks[int(p["number"])]
            groups[-1][2].append(f'<li><a href="{p["slug"]}.html"><span class="no">{p["number"]}</span><b>{p["title"]}</b><small>{question}</small><small>{case}</small></a></li>')
        listed = "".join(f'<section class="parts part{c}"><h3>{name}</h3><ol>{"".join(rows)}</ol></section>' for name, c, rows in groups)
        apps = "".join(f'<li><a href="{p["slug"]}.html"><span class="no">{p["number"]}</span><b>{p["title"]}</b></a></li>' for p in self.book.pages if p["kind"] == "app")
        body = f"""<section class="hero"><div>
<h1>{TITLE[self.lang]}</h1>
<p class="sub">{SUB[self.lang].replace("学习", "<wbr>学习")}</p>
<p class="by"><b>{t("许文立", "Wenli Xu")}</b><br>{t("澳门城市大学金融学院", "Faculty of Finance, City University of Macau")}<br>wlxu@cityu.edu.mo<br>{t("2026 年 12 月", "December 2026")}</p>
<div class="go"><a href="preface.html">{t("从前言读起", "Start with the preface")}</a><a href="lab.html">{t("代码实验室", "Code laboratory")}</a><a href="../assets/{"book-zh" if self.lang == "zh" else "book-en"}.pdf">{t("PDF 版", "PDF edition")}</a>{t("", f'<a href="{SSRN}" rel="noopener">SSRN</a>')}<a href="{REPO}" rel="noopener">{t("代码与数据", "Code and data")}</a></div>
</div>
<nav class="tower" aria-label="{t("各章的积木", "The blocks, chapter by chapter")}">{"".join(tower)}
<p class="key">{t("从下往上读。第 1 至第 4 章是共同的塔基；第 5 至第 8 章各自独立，可以选读；第 9 至第 12 章一块压一块，应按顺序读。", "Read from the bottom up. Chapters 1 to 4 are the common base; Chapters 5 to 8 stand on their own and can be read selectively; Chapters 9 to 12 rest on one another and should be read in order.")}</p></nav></section>
<section class="band"><h2>{t("目录", "Contents")}</h2>{listed}
<section class="parts short part0"><h3>{t("附录", "Appendices")}</h3><ol>{apps}</ol></section></section>
<section class="band tips"><h2>{t("网页版怎样用", "Using the web edition")}</h2><ul>
<li>{t("右上角“中 / EN”切换语言，停在同一处。两种语言的公式、图表和小节编号相同。", "Switch language with the 中 / EN control at the top right; the page stays where you were. Equation, figure and section numbers are the same in both.")}</li>
<li>{t("公式编号、图表编号和文献都可以把指针停在上面预览。按 / 键搜索全书。", "Hover over an equation number, a figure number or a citation to preview it. Press / to search the whole book.")}</li>
<li>{t("每段 Dynare 代码都能在网页里直接运行。按“改参数”或“修改代码”之后再运行，新旧结果会画在同一张图里。计算在你的浏览器中完成，不需要安装 Dynare，也不上传任何内容。", "Every Dynare listing runs in the page. Change a parameter or edit the code and run it again, and the old and new results are drawn together. The calculation takes place in your browser: Dynare is not needed and nothing is uploaded.")}</li></ul></section>
<footer class="foot">{t("许文立，澳门城市大学金融学院", "Wenli Xu, Faculty of Finance, City University of Macau")}<br>{t("全书、代码与数据：", "Book, code and data: ")}<a href="{REPO}" rel="noopener">{REPO.removeprefix("https://")}</a><br>{t("英文版下载（SSRN）：", "English edition on SSRN: ")}<a href="{SSRN}" rel="noopener">{SSRN.removeprefix("https://")}</a></footer>"""
        self.write("index", self.shell("index", TITLE[self.lang], body, kind="home"))

    def refs(self):
        bib, cited = self.book.bib, {}
        for p in self.book.pages:
            for key in p["cites"]:
                cited.setdefault(key, []).append(f'<a href="{p["slug"]}.html#ref-{key}">{p["number"] or p["title"]}</a>')
        rows = "".join(f'<li id="ref-{key}">{bib.entry(key)} <small>{self.t("引用于", "Cited in")} {self.t("、", ", ").join(cited[key])}</small></li>' for key in bib.order() if key in cited)
        body = f'<article><header class="opener"><div><p>{TITLE[self.lang]}</p><h1>{self.t("参考文献", "References")}</h1></div></header><p>{self.t(f"共 {len(cited)} 条，按作者姓氏排列。", f"{len(cited)} items, ordered by author.")}</p><section class="refs"><ol>{rows}</ol></section></article>'
        self.write("refs", self.shell("refs", self.t("参考文献", "References"), body, side=self.side("refs")))

    def lab(self):
        t = self.t
        body = f"""<article><header class="opener"><div><h1>{t("代码实验室", "Code laboratory")}</h1></div></header>
<p>{t("目录中列出随书的全部 Dynare 与 MATLAB 文件。可以改代码、改参数、换方案，再按“运行”。改动只留在本页，刷新后恢复原样。", "The list holds every Dynare and MATLAB file in the book. Edit the code, change parameters or choose another variant, then press Run. Your changes stay in this page and are lost when you reload it.")}</p>
<div id="bench"></div>
<section><h2>{t("网页求解器能做什么", "What the web solver does")}</h2>
<p>{t(f"求解器直接读书中的 .mod 文件：展开宏命令，求稳态，做一阶近似，计算脉冲响应、理论矩和完全预期路径，并用序列空间方法求解异质性家庭模型。随书的 {len(self.codes.variants)} 种方案都已与 Dynare 7.1 的结果逐项核对。", f"The solver reads the book's .mod files directly. It expands macros, solves for the steady state, linearises the model, computes impulse responses, theoretical moments and perfect-foresight paths, and solves heterogeneous-household models in the sequence space. All {len(self.codes.variants)} variants in the book have been checked against Dynare 7.1.")}</p>
<p>{t('它不做二阶以上近似、随机模拟和贝叶斯估计，也不能执行 hank1_steady.m 与 hank2_steady.m 中的改动（这两个程序在网页里用等价的 JavaScript 代替）。需要这些时请从<a href="' + REPO + '" rel="noopener">公开仓库</a>下载文件，在 Dynare 中运行，见<a href="app-b.html">附录 B</a>。', 'It does not do higher-order approximation, stochastic simulation or Bayesian estimation, and edits to hank1_steady.m and hank2_steady.m have no effect, because the page uses JavaScript equivalents of those two programs. For any of these, download the files from the <a href="' + REPO + '" rel="noopener">public repository</a> and run them in Dynare; see <a href="app-b.html">Appendix B</a>.')}</p>
<p>{t('有“MacroForge 配置”按钮的模型，可以把配置文件导入<a href="https://www.infsum.com/zh/products/macroforge/workbench" rel="noopener">宏观模型工坊</a>，在图形界面中继续比较，见<a href="app-h.html">附录 H</a>。', 'Models with a "MacroForge configuration" button can be imported into <a href="https://www.infsum.com/zh/products/macroforge/workbench" rel="noopener">MacroForge</a> and explored there with a graphical interface; see <a href="app-h.html">Appendix H</a>.')}</p></section></article>"""
        self.write("lab", self.shell("lab", t("代码实验室", "Code laboratory"), body, kind="lab", side=self.files()))

    def write(self, slug, text):
        (self.out / f"{slug}.html").write_text(text, "utf-8")

    def describe(self):
        """每个代码文件的标题与所在章节。"""
        self.about = {}
        for p in self.book.pages:
            name = self.t(f"第 {p['number']} 章", f"Chapter {p['number']}") if p["kind"] == "ch" else self.t(f"附录 {p['number']}", f"Appendix {p['number']}")
            for f in p["codes"]:
                lines = self.codes.files[self.lang][f].split("\n")[:12]
                heads = [re.sub(r"^\s*(//|%)\s*", "", x) for x in lines if re.match(r"^\s*(//|%)", x) and "====" not in x]
                title = re.sub(r"^(第 \d+ 章|附录 [A-H](?:\.\d+)?|Chapter \d+|Appendix [A-H](?:\.\d+)?|Appendices|附录共用)[\s,:：.]*", "", heads[1])
                title = re.sub(r"^案例\s+", "案例：", re.sub(r"^[Cc]ase(?: study)?[\s:.]+", "Case study: ", title))
                own = self.codes.of(f, self.lang)
                self.about.setdefault(f, {"title": title if title else (own[0]["title"] if own else f), "page": p["slug"], "anchor": f"#code-{f.rsplit('.', 1)[0]}", "where": f"{name} {plain(p['title'])}", "part": self.part(p)})

    def data(self):
        """按需载入的数据：代码、搜索、跨页预览。"""
        pack = lambda name, value: (SITE / "assets" / f"{name}-{self.lang}.js").write_text(f"window.BOOK_{name.upper()}={json.dumps(value, ensure_ascii=False, separators=(',', ':'))};", "utf-8")  # noqa: E731
        pack("code", {"files": self.codes.files[self.lang], "variants": [v for f in self.codes.files[self.lang] for v in self.codes.of(f, self.lang)], "configs": self.codes.configs, "about": self.about})
        rows, peek = [], {}
        for p in self.book.pages:
            where = self.t(f"第 {p['number']} 章 ", f"Chapter {p['number']} · ") if p["kind"] == "ch" else self.t(f"附录 {p['number']} ", f"Appendix {p['number']} · ") if p["kind"] == "app" else ""
            where += plain(p["title"])
            source = re.sub(f"{tex.LINK}(\\w+)\\|([^{tex.LINK}]*){tex.LINK}", lambda m: self.book.labels[m[2]]["number"], p["html"])
            pieces = re.split(r'(?=<h[23] id=")', source)
            for piece in pieces:
                head = re.match(r'<h[23] id="([^"]+)">(.*?)<a class="here".*?</h[23]>', piece, re.S)
                text = bare(piece[head.end():] if head else piece)
                rows.append([p["slug"], head[1] if head else "", where, bare(head[2]) if head else plain(p["title"]), text])
        for page in self.book.pages:
            for key in re.findall(f"{tex.LINK}\\w+\\|([^{tex.LINK}]*){tex.LINK}", page["html"]):
                to = self.book.labels[key]
                name = f"{to['page']}#{'' if to['anchor'] == 'top' else to['anchor']}"
                if to["page"] == page["slug"] or name in peek:
                    continue
                target = next(p for p in self.book.pages if p["slug"] == to["page"])
                peek[name] = self.book.finish(self.cut(target, to), target["slug"], self.rendered).replace(' href="#', f' href="{target["slug"]}.html#')
        pack("search", rows)
        pack("peek", peek)

    def cut(self, page, to):
        """被引用处的一小段，供悬停预览。"""
        source = page["html"]
        if to["anchor"] == "top":
            number = self.t(f"第 {page['number']} 章", f"Chapter {page['number']}") if page["kind"] == "ch" else self.t(f"附录 {page['number']}", f"Appendix {page['number']}")
            first = re.search(r"(?s)<p>.*?</p>", source)
            return f'<p class="peekhead">{number} {page["title"]}</p>{first[0]}'
        at = re.search(rf'<(\w+)[^>]*id="{re.escape(to["anchor"])}"', source)
        if at[1] in ("h2", "h3"):
            end = source.index(f"</{at[1]}>", at.start())
            first = re.search(r"(?s)<p>.*?</p>", source[end:])
            return f'<p class="peekhead">{re.sub(r"<a class=.here.*", "", source[source.index(">", at.start()) + 1:end])}</p>{first[0] if first else ""}'
        start = source.rindex('<div class="eq"', 0, at.start() + 1) if at[1] == "i" else at.start()
        tag = "div" if at[1] == "i" else at[1]
        return source[start:source.index(f"</{tag}>", start) + len(tag) + 3]

    def build(self):
        self.out.mkdir(parents=True)
        self.describe()
        for k in range(len(self.book.pages)):
            self.page(k)
        self.home()
        self.refs()
        self.lab()
        self.data()


def check():
    """站内链接、锚点、图片与重复 id。"""
    ids, bad = {}, []
    pages = {p.relative_to(SITE).as_posix(): p.read_text("utf-8") for p in SITE.rglob("*.html")}
    for name, text in pages.items():
        found = re.findall(r'\sid="?([^">\s]+)', text)
        ids[name] = set(found)
        bad += [f"{name}：重复的 id {x}" for x in {x for x in found if found.count(x) > 1}]
        if left := re.findall(r"[\x00-\x08]|\\(?:ref|cite|textbf|begin)\b", re.sub(r"(?s)<annotation.*?</annotation>", "", text)):
            bad.append(f"{name}：残留的标记 {left[:3]}")
    for name, text in pages.items():
        for link in set(re.findall(r'(?:href|src)="([^"]+)"', text)):
            if re.match(r"(https?:|mailto:)", link):
                continue
            path, _, anchor = html.unescape(link).partition("#")
            to = (SITE / name).parent.joinpath(path).resolve().relative_to(SITE.resolve()).as_posix() if path else name
            if not (SITE / to).exists():
                bad.append(f"{name} → {link}：没有这个文件")
            elif anchor and not to.endswith("lab.html") and anchor not in ids[to]:
                bad.append(f"{name} → {link}：没有这个锚点")
    if bad:
        raise SystemExit("\n".join(bad[:40]) + f"\n共 {len(bad)} 处")
    return len(pages)


def main():
    if SITE.exists():
        shutil.rmtree(SITE)
    assets = SITE / "assets"
    (assets / "math").mkdir(parents=True)
    figures("--figures" in sys.argv)
    codes = Codes()
    books = {lang: load(lang, codes) for lang in LANGS}
    maths = sorted({m for b in books.values() for m in b.maths})
    listing = [(lang, name) for lang in LANGS for name in codes.files[lang]]
    done = subprocess.run(["node", str(HERE / "render.cjs"), str(MATH / "katex.min.js")], input=json.dumps({"maths": maths, "codes": [codes.files[a][b] for a, b in listing]}), capture_output=True, text=True)
    if done.returncode:
        raise SystemExit(done.stderr)
    made = json.loads(done.stdout)
    rendered, painted = dict(zip(maths, made["maths"])), dict(zip(listing, made["codes"]))
    for lang in LANGS:
        Site(lang, books[lang], codes, painted, rendered).build()
        shutil.copy(BOOK / PDFS[lang], assets / f"book-{lang}.pdf")
    for name in ("book.css", "book.js", "lab.js"):
        shutil.copy(HERE / "static" / name, assets / name)
    shutil.copytree(HERE / "static" / "fonts", assets / "fonts")
    shutil.copy(MATH / "katex.min.css", assets / "math")
    shutil.copy(MATH / "LICENSE", assets / "math")
    shutil.copytree(MATH / "fonts", assets / "math" / "fonts")
    engine = "\n".join((HERE / "static" / f"{n}.js").read_text("utf-8") for n in ("dynare", "matlab", "hank"))
    (assets / "engine.js").write_text(f"// 网页求解器\nwindow.DynEngine = function (self) {{\n{engine}\n}};\n", "utf-8")
    (SITE / "index.html").write_text(ROOT_PAGE, "utf-8")
    (SITE / ".nojekyll").write_text("", "utf-8")
    pages = check()
    size = sum(p.stat().st_size for p in SITE.rglob("*") if p.is_file()) / 1e6
    print(f"{pages} 页，{len(maths)} 个公式，{sum(1 for p in SITE.rglob('*') if p.is_file())} 个文件，{size:.1f} MB → {SITE}")
    if "--zip" in sys.argv:
        with zipfile.ZipFile(BOOK / "网页版.zip", "w", zipfile.ZIP_DEFLATED) as pack:
            for p in sorted(SITE.rglob("*")):
                if p.is_file():
                    pack.write(p, Path("From-RBC-to-HANK") / p.relative_to(SITE))
        print(f"→ {BOOK / '网页版.zip'}")


ROOT_PAGE = """<!DOCTYPE html>
<html lang="zh-CN">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>从 RBC 到 HANK · From RBC to HANK</title>
<meta name="description" content="用搭积木的方法学习动态随机一般均衡模型。Building Dynamic Stochastic General Equilibrium Models Block by Block.">
<style>body{font:1.25rem/1.6 system-ui,sans-serif;margin:18vh auto;max-width:26rem;padding:0 1.2rem;color:#18212c;background:#fff}a{display:block;padding:1rem 0;border-top:3px solid #0f4a96;margin-top:1.2rem;color:inherit;text-decoration:none}</style>
<script>
(function () { var l = null; try { l = localStorage.getItem("book-lang"); } catch (e) {} if (!l) l = /^zh/i.test(navigator.language || "zh") ? "zh" : "en"; location.replace(l + "/index.html"); })();
</script>
</head>
<body><h1>从 RBC 到 HANK<br>From RBC to HANK</h1><a href="zh/index.html" lang="zh-CN">中文版</a><a href="en/index.html" lang="en">English edition</a></body>
</html>
"""

if __name__ == "__main__":
    main()
