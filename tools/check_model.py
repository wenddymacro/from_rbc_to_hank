"""核对各章“完整模型”一节的方程表与 Dynare 代码。

用法：python3 tools/check_model.py
逐行比较 12 章的表与 model 块：个数、次序、名称、“本章新加或改动”的记号、代码注释中的编号，
并把两边的方程代入同一组随机数，看是否为同一个方程。
"""

import math
import random
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
FILES = ("ch01_rbc ch02_frictions ch03_nk ch04_wages ch05_fiscal ch06_banks ch07_open ch08_climate ch09_tank "
         "ch10_thank ch11_hank1 ch12_hank2").split()

# 书中的记号与代码变量名。带时间下标的是变量，不带的是参数或稳态值
VARIABLES = {
    r"\lambda": "lam", r"\lambda^H": "lamh", r"\lambda^u": "lamu", "c": "c", "c^S": "cs", "c^H": "ch", "x": "x", "n": "n", "k": "k",
    "w": "w", "y": "y", "g": "g", "a": "a", "z": "z", r"\zeta": "zeta", "q": "q", "u": "u", "r^k": "rk", "R^r": "rr", "R": "rn",
    r"\pi": "infl", r"\pi^w": "piw", r"\pi^d": "pinf", "mc": "mc", r"\Delta": "dp", r"\Delta^w": "dw", "p^*": "pstar", "w^*": "wstar",
    r"\tilde{p}": "pstar", r"\tilde{w}": "wstar", "f_1": "f1", "f_2": "f2", "h_1": "h1", "h_2": "h2", "n^d": "nd",
    r"\tau^c": "tc", r"\tau^l": "tl", r"\tau^k": "tk", "t": "t", "rev": "rev", "b": "b", "q^b": "qb",
    r"\xi": "xi", "R^k": "rkr", "R^d": "rd", "n^b": "nw", r"\ell": "lev", r"\nu": "nub", r"\eta": "etab", "sp": "spread", r"\varsigma": "cb",
    "y^g": "yg", "mc^n": "mcn", r"\mu": "ab", "ac": "abc", "em": "em", "m": "m", "D": "dam", r"\iota": "kc", "p^c": "pc", "crev": "crev",
    "d": "d", "tr": "tr", "tr^H": "trh", "h": "hr", "v": "v", "Z": "inc", "r^a": "ra", "r^b": "rb", "A": "atot", "B": "liq", r"\Phi": "cost",
}
PARAMETERS = {
    r"\beta": "beta", r"\sigma": "sigma", r"\varphi": "phi", r"\chi": "chi", r"\alpha": "alpha", r"\delta": "delta", r"\rho_a": "rhoa",
    r"\rho_g": "rhog", "g": "gss", "y": "yss", "R": "rnss", "h": "h", r"\kappa": "kappa", r"\psi": "psi", "a_1": "a1", r"\rho_{\zeta}": "rhoi",
    r"\rho_z": "rhoz", r"\varepsilon": "eps", r"\theta": "theta", r"\rho_R": "rhor", r"\phi_\pi": "phipi", r"\phi_y": "phiy",
    r"\varepsilon_w": "epsw", r"\theta_w": "thetaw", r"\rho_\tau": "rhot", r"\tau^c": "tcss", r"\tau^l": "tlss", r"\tau^k": "tkss",
    r"\omega": "omega", r"\phi_b": "phib", "t": "tss", "b": "bss", "q^b": "qbss", r"\gamma": "surv", r"\vartheta": "vt", r"\omega_b": "ent",
    r"\nu_{cb}": "nucb", "sp": "spss", r"\rho_\xi": "rhoxi", r"\tau_{cb}": "costcb", r"\theta_1": "thab1", r"\theta_2": "thab2",
    r"\delta_m": "dm", r"\xi_m": "xim", r"\rho_\iota": "rhokc", r"\rho_c": "rhopc", "p^c": "pcss", r"\Lambda": "lh", "T^H": "th",
    r"\rho_{tr}": "rhotr", "s": "sbar", r"\zeta_h": "cyc", r"\rho_v": "rhov", r"\xi_b": "xib", r"\beta_h": "betah", r"\chi_1": "chi1",
    r"\chi_0": "piv", r"\eta": "eta", r"\phi_e": "costb", r"\rho_{\mathit{tar}}": "rhotar",
}
SHOCKS = {
    r"\varepsilon_{a,t}": "ea", r"\varepsilon_{g,t}": "eg", r"\varepsilon_{\zeta,t}": "ei", r"\varepsilon_{z,t}": "ez", r"\varepsilon_{r,t}": "er",
    r"\varepsilon^c_t": "etc", r"\varepsilon^l_t": "etl", r"\varepsilon^k_t": "etk", r"\varepsilon^t_t": "et", r"\varepsilon^\xi_t": "exi",
    r"\varepsilon^n_t": "enw", r"\varepsilon^\iota_t": "ekc", r"\varepsilon^{tr}_t": "etr", r"\varepsilon^{trh}_t": "etrh", r"\varepsilon^v_t": "ev",
}
SPECIAL = {   # 同一个记号在个别章中另有所指
    7: ({"p": "ph_H", "p^*": "ph_F", "p^m": "pm_H", "d": "dom_H", "m": "im_H", "m^*": "im_F", "gdp": "gdp_H", "tb": "tb_H", r"\tau": "tar_H",
         "e": "rer", "b": "bf", "R^*": "rn_F", r"\pi^*": "infl_F"}, {r"\omega": "om"}, {r"\varepsilon^\tau_t": "et"}),
    8: ({}, {}, {r"\varepsilon^c_t": "epc"}),
    11: ({}, {r"\varsigma": "share"}, {}),
    12: ({}, {r"\varsigma": "share"}, {}),
}
PERSONS = {"c": "ci", "a": "ai", "b": "bi", "e": "ei", r"\mu": "mui", "V^a": "Va", "V^b": "Vb", r"\Phi": "feei"}   # 下标为 it 的变量
SHIFT = {"t": 0, "t+1": 1, "t-1": -1, "it": 0, "i,t+1": 1, "i,t-1": -1}


class Formula:
    """把方程表中的一段公式算成数。只认识这些表用到的写法。"""

    def __init__(self, text, chapter, value):
        self.s = text.replace("\\,", "").replace("\\left", "").replace("\\right", "").replace("\\E_t", "").replace("\\ ", "")
        self.s = re.sub(r"(\\[A-Za-z]+) (?=[A-Za-z])", r"\1~", self.s).replace(" ", "")    # ~ 隔开命令与后面的字母
        self.i, self.value = 0, value
        extra = SPECIAL.get(chapter, ({}, {}, {}))
        self.names = {}
        for base, code in {**VARIABLES, **extra[0]}.items():
            for shift in ("t", "t+1", "t-1"):
                sub = shift if len(shift) == 1 else f"{{{shift}}}"
                symbol = f"{base[:-1]}{{{base[-1]},{shift}}}" if re.fullmatch(r"[fh]_\d", base) else f"{base}_{sub}"
                self.names[symbol] = (code, SHIFT[shift])
        for base, code in PERSONS.items():
            for shift in ("it", "i,t+1", "i,t-1"):
                self.names[f"{base}_{{{shift}}}"] = (code, SHIFT[shift])
        self.names |= {k: (v, 0) for k, v in {**PARAMETERS, **extra[1], **SHOCKS, **extra[2]}.items()}
        self.names |= {f"a(u_{sub})": ("au", shift) for sub, shift in (("t", 0), ("{t+1}", 1))}
        self.order = sorted(self.names, key=len, reverse=True)

    def group(self):
        """{…} 或单个记号。"""
        if self.s[self.i] == "{":
            self.i += 1
            out = self.sum()
            self.take("}")
            return out
        return self.atom()

    def take(self, mark):
        if not self.s.startswith(mark, self.i):
            raise ValueError(f"应为 {mark}：{self.s[self.i:self.i + 30]}")
        self.i += len(mark)

    def sum(self):
        out = 0.0
        sign = 1
        while True:
            if self.s.startswith("-", self.i):
                sign, self.i = -sign, self.i + 1
            out += sign * self.product()
            if self.i < len(self.s) and self.s[self.i] in "+-":
                sign = 1 if self.s[self.i] == "+" else -1
                self.i += 1
            else:
                return out

    def product(self):
        out = self.power()
        while self.i < len(self.s) and self.s[self.i] not in "+-)]}":
            if self.s[self.i] == "/":
                self.i += 1
                out /= self.power()
            else:
                out *= self.power()
        return out

    def power(self):
        out = self.atom()
        if self.i < len(self.s) and self.s[self.i] == "^":
            self.i += 1
            out **= self.group()
        return out

    def stretch(self, shift):
        now, before = self.value("x", shift), self.value("x", shift - 1)
        return now / before

    def atom(self):
        while self.s[self.i] == "~":
            self.i += 1
        s, i = self.s, self.i
        for mark, close in (("(", ")"), ("[", "]")):
            if s[i] == mark:
                self.i += 1
                out = self.sum()
                self.take(close)
                return out
        if s.startswith(r"\frac", i):
            self.i += 5
            top = self.group()
            return top / self.group()
        if s.startswith(r"\log", i):
            self.i += 4
            return math.log(self.atom())
        if s.startswith("e^{", i):
            self.i += 2
            return math.exp(self.group())
        if s.startswith(r"\Phi_{1,it}", i):
            self.i += 11
            old = self.value("ra", 0) * self.value("ai", -1)
            return self.value("chi1", 0) * (self.value("ai", 0) - old) / (old + self.value("piv", 0))
        found = re.compile(r"S('?)_(?:t|\{t\+1\})").match(s, i)
        if found:
            self.i = found.end()
            g = self.stretch(1 if "+" in found[0] else 0) - 1
            return self.value("kappa", 0) * (g if found[1] else g * g / 2)
        found = re.compile(r"\d+").match(s, i)
        if found:
            self.i = found.end()
            return float(found[0])
        for name in self.order:
            if s.startswith(name, i) and not (re.search(r"\\[A-Za-z]+$", name) and s[i + len(name) : i + len(name) + 1].isalpha()):
                self.i += len(name)
                return self.value(*self.names[name])
        raise ValueError(f"不认识的记号：{s[i:i + 30]}")

    def run(self):
        out = self.sum()
        if self.i != len(self.s):
            raise ValueError(f"没有读完：{self.s[self.i:self.i + 30]}")
        return out


def draw(chapter):
    """随机取值；同一变量、同一时期总得到同一个数。"""
    seen = {}

    def value(name, shift):
        if name in ("dh", "erow"):    # 代码为习题保留的两项，基准为零
            return 0.0
        if chapter == 7 and name == "omega":
            name = "om"
        return seen.setdefault((name, shift), random.uniform(0.3, 0.9))

    return value


def code_value(text, value, country):
    """代码中的表达式：x(+1) 表示下一期。"""
    def swap(m):
        name, shift = m[1], int(m[2] or 0)
        if name in ("exp", "log"):
            return "math." + name
        return f"value({name!r},{shift})"

    text = re.sub(r"\b([A-Za-z_]\w*)(?:\(([+-]1)\))?", swap, text).replace("^", "**")
    return eval(text, {"math": math, "value": value})  # noqa: S307  只读本书自己的代码


def same(book, code):
    """两个方程相同：左右两边之差相等，或两边之比相等（同除以一个量，或移项）。"""
    (a, b), (c, d) = book, code
    near = lambda x, y: abs(x - y) < 1e-9 * max(1, abs(x), abs(y))  # noqa: E731
    return near(a - b, c - d) or near(a / b, c / d) or near(a / b, d / c)


def book_rows(chapter):
    """各表的行：[(中文名, 英文名, 是否标记, 公式)]。"""
    text = (ROOT / "src" / f"ch{chapter:02d}.tex").read_text("utf-8").replace(r"\\*", r"\\")    # \\* 是不许分页的换行
    if (r"\eqfrom{65}" in text) != (chapter == 7):
        raise SystemExit(f"第 {chapter} 章的编号起点有误")
    tables = []
    for body in re.findall(r"\\begin\{eqtable\}(.*?)\\end\{eqtable\}", text, re.S):
        tables.append([(m[1], m[2], bool(m[3]), m[4]) for m in re.finditer(r"^ & \\zhen\{(.*?)\}\{(.*?)\}(\\new)? & \$(.*)\$\\\\$", body, re.M)])
        assert len(tables[-1]) == body.count("\\\\\n"), f"第 {chapter} 章有读不懂的行"
    return tables


def code_rows(name):
    """model 块中的方程：[(名称, 是否标记, 注释中的编号, 中文名, 方程)]。第 7 章取 H 国一遍。"""
    text = (ROOT / "replication" / "dynare" / "src" / f"{name}.mod").read_text("utf-8")
    body = re.search(r"^model;\n(.*?)^end;", text, re.S | re.M)[1]
    body = body.replace("@{rate}", "rer").replace("@{co}", "H").replace("@{fo}", "F")
    out = []
    for m in re.finditer(r"\[name='([^']*)'\]\s*// \((\d+)\) ([^\n]*?) \|\| ([^\n]*)\n(.*?);", re.sub(r"^\s*(?:@#.*|// ----.*)\n", "", body, flags=re.M), re.S):
        star = "(*)" in m[1] or "(*)" in m[3]
        out.append((re.sub(r"( of H| in H)?( \(\*\))?$", "", m[1]), star, int(m[2]), m[3].replace(" (*)", ""), re.sub(r"\s+", "", m[5])))
    left = len(re.findall(r";", re.sub(r"//.*", "", body)))
    return out, left


def household_rows(name):
    text = (ROOT / "replication" / "dynare" / "src" / f"{name}.mod").read_text("utf-8")
    body = re.search(r"^model\(heterogeneity=households\);.*?\n(.*?)^end;", text, re.S | re.M)[1]
    notes = [int(n) for n in re.findall(r"// \((\d+)\)", body)]
    star = [bool(m[1]) for m in re.finditer(r"// \(\d+\) (\(\*\) )?", body)]
    lines = [re.sub(r"\s+", "", x) for x in re.sub(r"//.*", "", body).split(";") if x.strip()]
    return notes, star, lines


def main():
    random.seed(7)
    bad, total = [], 0
    for chapter, name in enumerate(FILES, 1):
        tables = book_rows(chapter)
        if chapter >= 11:
            house = tables.pop(0)
            notes, star, lines = household_rows(name)
            if notes != list(range(1, len(house) + 1)) or len(lines) != len(house):
                bad.append((chapter, "每户的方程个数或编号", notes, len(house)))
            if chapter == 12 and star != [r[2] for r in house]:
                bad.append((chapter, "每户的方程记号", star))
            for row, line in zip(house, lines):
                tex, code = row[3].split(r"\ \perp\ "), line.split("_|_")
                tex[0], code[0] = tex[0].replace(r"\ge0", "=0"), code[0]
                if len(tex) != len(code) or (len(tex) > 1 and (tex[1].split("_")[0] + "i") != code[1].split(">=")[0]):
                    bad.append((chapter, row[0], "互补条件", tex, code))
                compare(chapter, row[0], tex[0], code[0], bad)
                total += 1
        rows, (codes, count) = tables[0], code_rows(name)
        if len(tables) != 1 or not len(rows) == len(codes) == count:
            bad.append((chapter, "方程个数", len(rows), len(codes), count))
        for n, (row, code) in enumerate(zip(rows, codes), 1):
            zh, en, new, tex = row
            number = n if chapter != 7 or n <= 32 else n + 32
            if code[2] != number:
                bad.append((chapter, zh, "编号", number, code[2]))
            if en.lower() != code[0].lower() or zh != code[3]:
                bad.append((chapter, "名称", zh, en, code[0], code[3]))
            if new != code[1]:
                bad.append((chapter, zh, "新加或改动的记号", new, code[1]))
            compare(chapter, zh, tex, code[4], bad)
        total += len(rows)
        marked = sum(r[2] for r in rows)
        print(f"第 {chapter:2d} 章：{len(rows)} 个方程，{marked} 个新加或改动" + (f"；每户 {len(house)} 个" if chapter >= 11 else ""))
    for item in bad:
        print("不符", *item)
    print(f"共 {total} 个方程，不符 {len(bad)} 处")
    if bad:
        sys.exit(1)


def compare(chapter, name, tex, code, bad):
    if r"\int" in tex:    # 加总：只比较左边与被加总的变量
        left, inside = re.match(r"(.*)=\\int(.*?)\\,\\dd i$", tex).groups()
        value = draw(chapter)
        code_left, summed = re.match(r"(\w+)=SUM\((\w+)\)$", code).groups()
        if (Formula(left, chapter, value).run(), Formula(inside.strip(), chapter, value).run()) != (value(code_left, 0), value(summed, 0)):
            bad.append((chapter, name, "加总", tex, code))
        return
    for _ in range(5):
        value = draw(chapter)
        # 第 7 章：不带国别的变量属于 H，参数两国共用
        shared = {"rer", "bf"} | set(PARAMETERS.values()) | {"om"}
        get = value if chapter != 7 else lambda v, s: value(v if v in shared or v.endswith(("_H", "_F")) else v + "_H", s)
        try:
            book = [Formula(x, chapter, get).run() for x in tex.split("=")]
            ours = [code_value(x, get, "H") for x in code.split("=")]
        except (ValueError, IndexError) as error:
            bad.append((chapter, name, "读不懂", tex, error))
            return
        if not same(book, ours):
            bad.append((chapter, name, "方程不同", tex, code))
            return


if __name__ == "__main__":
    main()
