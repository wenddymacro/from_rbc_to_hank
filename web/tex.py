"""把书的 LaTeX 源文件转成 HTML。只支持书中用到的命令，遇到不认识的命令立即报错。

编号规则与 PDF 相同：公式、图、表按章编号，附录用字母。公式先留下占位符，由 math.cjs 统一渲染。
"""

import html
import re

KEEP = "\x01"  # 公式占位符
LINK = "\x02"  # 引用占位符
CODE = "\x03"  # 原样文本占位符
BLOCKS = {"equation", "equation*", "align", "multline", "table", "center", "block", "insight", "exercises", "description",
          "enumerate", "itemize", "tabular", "tabularx", "longtable", "eqtable", "minipage"}
SILENT = {"small", "footnotesize", "normalsize", "centering", "raggedright", "smallskip", "medskip", "par", "endhead", "noindent"}
SIGNS = {"%": "%", "&": "&amp;", "#": "#", "_": "_", "{": "{", "}": "}", "$": "$", " ": " ", ",": "\u2009", "dots": "…",
         "quad": "\u2003", "textbackslash": "\\", "textunderscore": "_"}


class TexError(ValueError):
    pass


def group(s, i):
    """取出 s[i:] 开头的 {…}，返回内容与其后的位置。"""
    while i < len(s) and s[i] in " \n":
        i += 1
    if i >= len(s) or s[i] != "{":
        raise TexError(f"缺少参数：{s[max(0, i - 40):i + 40]!r}")
    depth, j = 0, i
    while j < len(s):
        if s[j] == "\\":
            j += 2
            continue
        depth += (s[j] == "{") - (s[j] == "}")
        if not depth:
            return s[i + 1 : j], j + 1
        j += 1
    raise TexError(f"括号不配对：{s[i:i + 60]!r}")


def option(s, i):
    """可选参数 […]。"""
    if i < len(s) and s[i] == "[":
        depth, j = 0, i
        while j < len(s):
            depth += (s[j] == "[") - (s[j] == "]")
            if not depth:
                return s[i + 1 : j], j + 1
            j += 1
    return None, i


def expand(s, lang):
    """先展开 \\zhen，这样后面不必再区分语言。"""
    while True:
        i = s.find("\\zhen{")
        if i < 0:
            return s
        a, j = group(s, i + 5)
        b, j = group(s, j)
        s = s[:i] + (a if lang == "zh" else b) + s[j:]


def split(s, mark):
    """在括号与公式之外按 mark 切开。"""
    parts, depth, start, i, math = [], 0, 0, 0, False
    while i < len(s):
        if not depth and not math and s.startswith(mark, i):
            parts.append(s[start:i])
            i += len(mark)
            start = i
            continue
        if s[i] == "\\":
            i += 2
            continue
        if s[i] == "$":
            math = not math
        depth += (s[i] == "{") - (s[i] == "}")
        i += 1
    return [*parts, s[start:]]


def plain(text):
    return re.sub(r"\s+", " ", re.sub(r"<[^>]+>", "", text)).strip()


class Book:
    """一种语言的全书。pages 依次是前言、各章与附录。"""

    def __init__(self, lang, bib, codes, figures):
        self.lang, self.bib, self.codes, self.figures = lang, bib, codes, figures
        self.pages, self.labels, self.maths, self.raw = [], {}, [], []
        self.part, self.appendix, self.page = None, False, None

    def t(self, zh, en):
        return zh if self.lang == "zh" else en

    # ---- 章节 ----
    def feed(self, source):
        """处理一个源文件（可含几章）。"""
        self.raw_count = len(self.raw)

        def hide(found):
            self.raw.append(found[1].strip("\n"))
            return f"\n\n{CODE}{len(self.raw) - 1}{CODE}\n\n"

        s = re.sub(r"\\begin\{Verbatim\}\n(.*?)\\end\{Verbatim\}", hide, source, flags=re.S)
        s = re.sub(r"(?<!\\)%.*", "", s)
        s = expand(s, self.lang)
        pieces = re.split(r"(?=\\chapter\{)", s)
        for piece in pieces:
            if piece.startswith("\\chapter{"):
                title, i = group(piece, 8)
                self.open_page(title)
                self.page["html"] = self.flow(piece[i:])
            elif piece.strip():
                raise TexError(f"章外有内容：{piece[:80]!r}")

    def open_page(self, title):
        chapters = [p for p in self.pages if p["kind"] == ("app" if self.appendix else "ch")]
        if not self.pages:
            kind, number, slug = "front", "", "preface"
        elif self.appendix:
            number = chr(65 + len(chapters))
            kind, slug = "app", f"app-{number.lower()}"
        else:
            number = str(len(chapters) + 1)
            kind, slug = "ch", f"ch{len(chapters) + 1:02d}"
        self.page = {"kind": kind, "number": number, "slug": slug, "title": self.inline(title), "part": self.part, "toc": [],
                     "cites": [], "codes": [], "count": dict.fromkeys(("sec", "sub", "eq", "fig", "tab", "ex"), 0)}
        self.last = (number, "top", "chapter")
        self.pages.append(self.page)

    def label(self, name):
        if name in self.labels:
            raise TexError(f"重复的标签 {name}")
        number, anchor, kind = self.last
        self.labels[name] = {"number": number, "page": self.page["slug"], "anchor": anchor, "kind": kind}

    def next(self, kind):
        self.page["count"][kind] += 1
        return self.page["count"][kind]

    def number(self, *parts):
        return ".".join([self.page["number"], *map(str, parts)]).lstrip(".")

    def heading(self, title, level, starred=False, key=None):
        count = self.page["count"]
        if level == 2:
            count["sub"] = 0
        if starred:
            number, anchor = "", key or f"s{self.page['number'].lower() or 0}-{key or 'x' + str(len(self.page['toc']) + 1)}"
        else:
            self.next("sec" if level == 2 else "sub")
            parts = [count["sec"]] if level == 2 else [count["sec"], count["sub"]]
            number = self.number(*parts)
            anchor = "s" + "-".join([self.page["number"].lower(), *map(str, parts)]).lstrip("-")
        self.last = (number, anchor, "section")
        text = self.inline(title)
        self.page["toc"].append((level, anchor, number, text))
        num = f'<span class="num">{number}</span> ' if number else ""
        return f'<h{level} id="{anchor}">{num}{text}<a class="here" href="#{anchor}" aria-label="{self.t("本节链接", "Link to this section")}">#</a></h{level}>'

    # ---- 块 ----
    def flow(self, s):
        out, text, i = [], [], 0

        def flush():
            body = self.inline("".join(text)).strip()
            text.clear()
            if body:
                out.append(f"<p>{body}</p>")

        while i < len(s):
            c = s[i]
            if c == "$":
                j = s.index("$", i + 1)
                text.append(s[i : j + 1])
                i = j + 1
            elif c == CODE:
                flush()
                j = s.index(CODE, i + 1)
                out.append(self.listing(self.raw[int(s[i + 1 : j])]))
                i = j + 1
            elif c == "\n" and re.match(r"\n[ \t]*\n", s[i:]):
                flush()
                i += 1
            elif c == "\\":
                name = re.match(r"\\([A-Za-z]+\*?|.)", s[i:], re.S)[1]
                j = i + 1 + len(name)
                if name == "begin":
                    env, k = group(s, j)
                    if env in BLOCKS:
                        flush()
                        close = self.closing(s, k, env)
                        out.append(self.environment(env, s[k:close]))
                        i = close + len(f"\\end{{{env}}}")
                        continue
                    raise TexError(f"不认识的环境 {env}")
                if name in ("section", "subsection", "section*", "codesection"):
                    flush()
                    title, i = group(s, j)
                    out.append(self.heading(title, 3 if name == "subsection" else 2, name.endswith("*")))
                elif name == "label":
                    key, i = group(s, j)
                    self.label(key)
                elif name == "further":
                    flush()
                    out.append(self.heading(self.t("进一步阅读", "Further Reading"), 2, True, "further"))
                    i = j
                elif name == "theme":
                    flush()
                    title, i = group(s, j)
                    text.append(f"\\themed{{{title}}} ")
                elif name == "fig":
                    flush()
                    _, k = group(s, j)
                    file, k = group(s, k)
                    caption, i = group(s, k)
                    out.append(self.figure(file, caption))
                elif name == "codefile":
                    flush()
                    file, i = group(s, j)
                    self.page["codes"].append(file)
                    out.append(self.codes(file, self.lang))
                elif name in ("figsource", "eqnote"):
                    flush()
                    note, i = group(s, j)
                    out.append(f'<p class="source">{self.inline(note)}</p>')
                elif name in ("tableofcontents",):
                    i = j
                elif name == "renewcommand":
                    _, k = group(s, j)
                    _, i = group(s, k)
                else:
                    text.append(s[i:j])
                    i = j
            else:
                text.append(c)
                i += 1
        flush()
        return "\n".join(out)

    @staticmethod
    def closing(s, i, env):
        depth = 1
        for found in re.finditer(rf"\\(begin|end)\{{{re.escape(env)}\}}", s[i:]):
            depth += 1 if found[1] == "begin" else -1
            if not depth:
                return i + found.start()
        raise TexError(f"环境 {env} 没有结束")

    def environment(self, env, s):
        if env in ("equation", "equation*", "align", "multline"):
            return self.display(env, s)
        if env in ("enumerate", "itemize", "exercises"):
            opt, i = option(s, 0)
            if opt:
                raise TexError(f"列表选项 {opt}")
            items = [self.item(x) for x in re.split(r"\\item\b", s[i:])[1:]]
            if env == "exercises":
                head = self.heading(self.t("习题", "Exercises"), 2, True, "exercises")
                rows = "".join(f'<li id="ex{self.number(n).lower().replace(".", "-")}"><span class="n">{self.number(n)}</span><div>{x}</div></li>' for n, x in enumerate(items, 1))
                return f'{head}\n<ol class="exercises">{rows}</ol>'
            tag = "ol" if env == "enumerate" else "ul"
            return f"<{tag}>" + "".join(f"<li>{x}</li>" for x in items) + f"</{tag}>"
        if env == "description":
            out = []
            for piece in re.split(r"\\item(?=\[)", s)[1:]:
                name, i = option(piece, 0)
                out.append(f"<dt>{self.inline(name)}</dt><dd>{self.item(piece[i:])}</dd>")
            return f'<dl>{"".join(out)}</dl>'
        if env in ("block", "insight"):
            opt, i = option(s, 0)
            if opt:
                raise TexError(f"提示框选项 {opt}")
            title = self.t("本章的积木", "The block in this chapter") if env == "block" else self.t("直觉", "Intuition")
            return f'<aside class="{env}"><p class="title">{title}</p>{self.flow(s[i:])}</aside>'
        if env == "center":
            return self.flow(s)
        if env == "minipage":
            _, i = group(s, 0)
            return f'<p class="source">{self.inline(s[i:])}</p>'
        if env == "table":
            _, i = option(s, 0)
            return self.floating(s[i:])
        if env == "eqtable":
            return self.equations(s)
        if env == "tabularx":
            _, i = group(s, 0)
            return self.tabular(s[i:])
        return self.tabular(s)

    def item(self, s):
        body = self.flow(s)
        return body[3:-4] if body.count("<p>") == 1 and body.startswith("<p>") and body.endswith("</p>") else body

    def floating(self, s):
        """表格：先取标题与编号，其余按正文处理。"""
        i = s.index("\\caption")
        caption, j = group(s, i + 8)
        n = self.next("tab")
        number = self.number(n)
        anchor = "tab" + number.lower().replace(".", "-")
        self.last = (number, anchor, "table")
        body = self.flow(s[:i] + s[j:])
        return (f'<figure class="table" id="{anchor}"><figcaption><b>{self.t("表", "Table")} {number}</b> {self.inline(caption)}</figcaption>'
                f"{body}</figure>")

    def equations(self, s):
        """完整模型的方程表：逐行编号，组名独占一行。"""
        caption, i = group(s, 0)
        name, i = group(s, i)
        rows, n = [], 0
        for raw in split(s[i:], "\\\\"):
            raw = raw.strip().removeprefix("*").strip()    # \\* 是不许分页的换行
            while raw.startswith(("\\eqgroup", "\\eqfrom")):
                title, j = group(raw, raw.index("{"))
                if raw.startswith("\\eqfrom"):
                    n = int(title) - 1
                else:
                    rows.append(f"\\multicolumn{{3}}{{l}}{{{title}}}")
                raw = raw[j:].strip()
            if raw:
                n += 1
                rows.append(f"{n} {raw}")
        body = "\\\\".join(rows)
        return self.floating(f"\\caption{{{caption}}}\\label{{{name}}}\\begin{{tabular}}{{rll}}{body}\\end{{tabular}}").replace('"table"', '"table eqs"', 1)

    def figure(self, file, caption):
        n = self.next("fig")
        number = self.number(n)
        anchor = "fig" + number.lower().replace(".", "-")
        self.last = (number, anchor, "figure")
        self.label(f"fig:{file}")
        text = self.inline(caption)
        return (f'<figure class="plot" id="{anchor}">{self.figures(file, self.lang, plain(text))}'
                f'<figcaption><b>{self.t("图", "Figure")} {number}</b> {text}</figcaption></figure>')

    def listing(self, s):
        return f'<div class="snippet"><pre><code>{html.escape(s, quote=False)}</code></pre></div>'

    # ---- 公式 ----
    def math(self, s, display=False):
        self.maths.append((s.strip(), display))
        return f"{KEEP}{len(self.maths) - 1}{KEEP}"

    def display(self, env, s):
        if env == "equation*":
            return f'<div class="eq">{self.math(s, True)}</div>'
        rows, ids = [s] if env in ("equation", "multline") else split(s, "\\\\"), []
        for k, row in enumerate(rows):
            number = self.number(self.next("eq"))
            anchor = "eq" + number.lower().replace(".", "-")
            self.last = (number, anchor, "equation")
            for name in re.findall(r"\\label\{([^}]*)\}", row):
                self.label(name)
            rows[k] = re.sub(r"\\label\{[^}]*\}", "", row).strip() + f"\\tag{{{number}}}"
            ids.append(anchor)
        if env == "multline":
            body = rows[0].replace("\\\\", "\\\\&\\quad ")
            body, tag = body.rsplit("\\tag", 1)
            tex = f"\\begin{{aligned}}&{body}\\end{{aligned}}\\tag{tag}"
        elif env == "align":
            tex = "\\begin{align}" + "\\\\".join(rows) + "\\end{align}"
        else:
            tex = rows[0]
        extra = "".join(f'<i id="{x}"></i>' for x in ids[1:])
        return f'<div class="eq" id="{ids[0]}">{extra}{self.math(tex, True)}</div>'

    # ---- 表格 ----
    def tabular(self, s):
        _, i = option(s, 0)
        spec, i = group(s, i)
        columns = self.columns(spec)
        body = s[i:].replace("\\endhead", "")
        rows, head, mark = [], 0, False
        for raw in split(body, "\\\\"):
            raw = raw.strip()
            while True:
                found = re.match(r"\\(toprule|midrule|bottomrule|cmidrule)(\([^)]*\))?(\{[^}]*\})?\s*", raw)
                if not found:
                    break
                if found[1] == "midrule":
                    head = head or len(rows)
                    mark = len(rows) > head
                raw = raw[found.end() :]
            if not raw:
                continue
            cells, k = [], 0
            for cell in split(raw, "&"):
                cell, span, align = cell.strip(), 1, None
                if cell.startswith("\\multicolumn"):
                    n, j = group(cell, 12)
                    kind, j = group(cell, j)
                    inside, j = group(cell, j)
                    if cell[j:].strip():
                        inside += cell[j:]
                    cell, span, align = inside, int(n), self.columns(kind)[0]
                align = align or (columns[k] if k < len(columns) else "l")
                cells.append((self.inline(cell).strip(), span, align))
                k += span
            rows.append((cells, mark))
            mark = False
        if head and len(rows[0][0]) == 1 and rows[0][0][0][1] == len(columns):     # 以小标题开头的表没有表头，横线只作分隔
            rows[head] = (rows[head][0], True)
            head = 0
        out = ["<table>"]
        for n, (cells, ruled) in enumerate(rows):
            tag = "th" if n < head else "td"
            if n == 0:
                out.append("<thead>" if head else "<tbody>")
            elif n == head:
                out.append("</thead><tbody>")
            whole = len(cells) == 1 and cells[0][1] == len(columns)
            kind = ' class="' + " ".join(x for x in ("rule" if ruled else "", "group" if whole else "") if x) + '"' if ruled or whole else ""
            row = "".join(
                f"<{tag}{f' colspan={span}' if span > 1 else ''}{f' class={align}' if align != 'l' else ''}>{text}</{tag}>" for text, span, align in cells
            )
            out.append(f"<tr{kind}>{row}</tr>")
        return f'<div class="scroll">{"".join(out)}</tbody></table></div>'

    @staticmethod
    def columns(spec):
        out, i = [], 0
        while i < len(spec):
            c = spec[i]
            if c in "@>":
                _, i = group(spec, i + 1)
                continue
            if c == "p":
                _, i = group(spec, i + 1)
                out.append("l")
                continue
            if c in "lrcX":
                out.append("l" if c == "X" else c)
            elif not c.isspace():
                raise TexError(f"表格列格式 {spec}")
            i += 1
        return out

    # ---- 行内 ----
    def inline(self, s):
        out, i = [], 0
        while i < len(s):
            c = s[i]
            if c == "$":
                j = s.index("$", i + 1)
                out.append(self.math(s[i + 1 : j]))
                i = j + 1
            elif c == "\\":
                name = re.match(r"\\([A-Za-z]+\*?|.)", s[i:], re.S)[1]
                j = i + 1 + len(name)
                if name[0].isalpha():
                    while j < len(s) and s[j] == " ":
                        j += 1
                if name in SIGNS:
                    out.append(SIGNS[name])
                    i = i + 1 + len(name) if not name[0].isalpha() else j
                elif name in SILENT:
                    i = j
                elif name == "\\":
                    out.append("<br>")
                    i = j
                elif name in ("ref", "eqref"):
                    key, i = group(s, j)
                    out.append(f"{LINK}{name}|{key}{LINK}")
                elif name in ("textcite", "parencite", "parencite*", "cite"):
                    keys, i = group(s, j)
                    out.append(self.cite(name, [k.strip() for k in keys.split(",")]))
                elif name == "file":
                    text, i = group(s, j)
                    out.append(self.filename(self.inline(text)))
                elif name in ("href", "url"):
                    to, i = group(s, j)
                    text, i = group(s, i) if name == "href" else (None, i)
                    shown = html.escape(to) if text is None else self.inline(text)
                    out.append(f'<a class="{name}" href="{html.escape(to)}" rel="noopener">{shown}</a>')
                elif name in ("textbf", "keyterm"):
                    text, i = group(s, j)
                    out.append(f"<b>{self.inline(text)}</b>")
                elif name in ("emph", "textit"):
                    text, i = group(s, j)
                    out.append(f"<em>{self.inline(text)}</em>")
                elif name == "themed":
                    text, i = group(s, j)
                    out.append(f'<b class="theme">{self.inline(text)}</b>')
                elif name == "shortstack":
                    text, i = group(s, j)
                    out.append(self.inline(text))
                elif name == "new":
                    out.append(f'<sup class="new" title="{self.t("本章新加或改动", "new or changed in this chapter")}">∗</sup>')
                    i = i + 4
                else:
                    raise TexError(f"不认识的命令 \\{name}：{s[max(0, i - 30):i + 60]!r}")
            elif c in "{}":
                i += 1
            elif c == "~":
                out.append("\u00a0")
                i += 1
            elif s.startswith("``", i) or s.startswith("''", i):
                out.append("“" if c == "`" else "”")
                i += 2
            elif c in "`'":
                out.append("‘" if c == "`" else "’")
                i += 1
            elif s.startswith("--", i):
                long = s.startswith("---", i)
                out.append("—" if long else "–")
                i += 3 if long else 2
            else:
                out.append(html.escape(c, quote=False))
                i += 1
        return "".join(out)

    def filename(self, text):
        stem = re.sub(r"\.(mod|m)$", "", text)
        if stem in self.codes.known:
            return f'<a class="file" href="lab.html#{stem}"><code>{text}</code></a>'
        return f"<code>{text}</code>"

    def cite(self, kind, keys):
        for key in keys:
            if key not in self.bib.entries:
                raise TexError(f"没有文献 {key}")
            if key not in self.page["cites"]:
                self.page["cites"].append(key)

        def link(key, text):
            return f'<a class="cite" href="#ref-{key}">{html.escape(text, quote=False)}</a>'

        if kind == "textcite":
            return self.t("、", ", ").join(link(k, f"{self.bib.names(k)} ({self.bib.year(k)})") for k in keys)
        if kind == "parencite*":
            return "(" + "; ".join(link(k, self.bib.year(k)) for k in keys) + ")"
        text = "; ".join(link(k, f"{self.bib.names(k)} {self.bib.year(k)}") for k in keys)
        return f"({text})" if kind == "parencite" else text

    # ---- 引用编号 ----
    def finish(self, text, slug, rendered):
        def link(found):
            kind, key = found[1].split("|")
            if key not in self.labels:
                raise TexError(f"没有标签 {key}")
            to = self.labels[key]
            where = "" if to["page"] == slug else f"{to['page']}.html"
            anchor = "" if to["anchor"] == "top" and where else f"#{to['anchor']}"
            number = f"({to['number']})" if kind == "eqref" else to["number"]
            return f'<a class="ref {to["kind"]}" href="{where}{anchor}">{number}</a>'

        text = re.sub(f"{LINK}([^{LINK}]*){LINK}", link, text)
        return re.sub(f"{KEEP}(\\d+){KEEP}", lambda m: rendered[self.maths[int(m[1])]], text)


def outside(pattern, text):
    """在大括号之外按 pattern 切分。"""
    out, start, depth, i = [], 0, 0, 0
    while i < len(text):
        depth += {"{": 1, "}": -1}.get(text[i], 0)
        found = re.compile(pattern).match(text, i) if not depth else None
        if found:
            out.append(text[start:i])
            start = i = found.end()
        else:
            i += 1
    return [*out, text[start:]]


class Bibliography:
    """refs.bib，按作者-年份引用，与书中 biblatex 的 authoryear 样式一致。"""

    def __init__(self, text, lang):
        self.lang, self.entries = lang, {}
        text = re.sub(r"(?m)^%.*$", "", text)
        for found in re.finditer(r"@(\w+)\{([^,]+),", text):
            fields, i = {"type": found[1]}, found.end()
            while True:
                field = re.match(r"[\s,]*(\w+)\s*=\s*", text[i:])
                if not field:
                    break
                value, i = group(text, i + field.end())
                value = expand(value, lang)
                fields[field[1]] = value
            fields["people"] = [self.person(x) for x in outside(r"\s+and\s+", fields["author"])]
            self.entries[found[2].strip()] = fields
        same = {}
        for key in self.order():
            same.setdefault((self.names(key), self.entries[key]["year"]), []).append(key)
        for keys in same.values():
            if len(keys) > 1:
                for n, key in enumerate(keys):
                    self.entries[key]["letter"] = chr(97 + n)

    @staticmethod
    def person(text):
        parts = [x.strip() for x in outside(",", text)]
        if len(parts) == 1:
            words = outside(r"\s+", parts[0])
            family, given, tail = words[-1], " ".join(words[:-1]), ""
        elif len(parts) == 2:
            family, given, tail = parts[0], parts[1], ""
        else:
            family, tail, given = parts[:3]
        family, given, tail = (re.sub(r"[{}]", "", x) if x.startswith("{") else x for x in (family, given, tail))
        lead = None if text.lstrip().startswith("{") else re.match(r"^((?:[a-zà-ÿ']+\s+)+)(?=\S)", family)
        return {"family": family[lead.end() :] if lead else family, "lead": lead[1].strip() if lead else "", "given": given, "tail": tail}

    def order(self):
        import unicodedata

        def base(x):
            return "".join(c for c in unicodedata.normalize("NFD", x) if not unicodedata.combining(c)).lower()

        def key(k):
            e = self.entries[k]
            return ([base(f"{p['family']} {p['given']}") for p in e["people"]], e["year"], base(self.clean(e["title"])))

        return sorted(self.entries, key=key)

    @staticmethod
    def clean(text):
        text = re.sub(r"\\([&%_$#])", r"\1", text).replace("--", "–").replace("~", " ").replace("''", "”").replace("``", "“").replace("'", "’")
        if "\\" in text:
            raise TexError(f"文献中有不认识的命令：{text}")
        return re.sub(r"[{}]", "", text)

    def names(self, key):
        people = [p["family"] for p in self.entries[key]["people"]]
        text = people[0] if len(people) == 1 else f"{people[0]} and {people[1]}" if len(people) == 2 else f"{people[0]} et al."
        return self.clean(text)

    def year(self, key):
        return self.entries[key]["year"] + self.entries[key].get("letter", "")

    def entry(self, key):
        """参考文献表中的一条。"""
        e = self.entries[key]

        def text(x):
            return html.escape(self.clean(x), quote=False)

        def person(p, first):
            given = " ".join(x for x in (p["given"], p.get("lead", "")) if x)
            tail = f", {p['tail']}" if p["tail"] else ""
            return ", ".join(x for x in (p["family"], given) if x) + tail if first else f"{' '.join(x for x in (p['given'], p.get('lead', ''), p['family']) if x)}{tail}"

        people = [person(p, n == 0) for n, p in enumerate(e["people"])]
        if len(people) > 6:
            who = f"{people[0]} et al."
        elif len(people) > 1:
            who = ", ".join(people[:-1]) + f" and {people[-1]}"
        else:
            who = people[0]
        title = text(e["title"])
        out = [f"{text(who)} ({self.year(key)}). " + (f"<em>{title}</em>" if e["type"] in ("book", "manual") else f"“{title}”")]
        where = e.get("journal") or e.get("booktitle")
        if where:
            volume = text(e.get("volume", "")) + (f"({text(e['number'])})" if e.get("number") else "")
            out.append(", ".join(x for x in (f"<em>{text(where)}</em>" + (f" {volume}" if volume else ""), text(e.get("pages", ""))) if x))
        else:
            out.append(", ".join(text(x) for x in (e.get("type") if e["type"] == "techreport" else "", e.get("number", ""), e.get("institution", ""),
                                                     e.get("organization", ""), e.get("publisher", ""), e.get("location", "")) if x and x != "techreport"))
        if e.get("note"):
            out.append(text(e["note"]))
        line = ". ".join(x for x in out if x) + "."
        link = f"https://doi.org/{e['doi']}" if e.get("doi") else e.get("url")
        if link:
            shown = f"doi:{e['doi']}" if e.get("doi") else re.sub(r"^https?://(www\.)?([^/]+).*", r"\2", link)
            line += f' <a href="{html.escape(link)}" rel="noopener">{html.escape(shown)}</a>'
        return line
