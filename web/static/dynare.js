// 在网页中运行书里的 .mod 文件。只实现书中用到的 Dynare 语句，解法与 Dynare 相同：
// 一阶近似（循环约化）、理论矩、完全预期路径（牛顿法）。verbatim 中的 MATLAB 语句由文件后半的小解释器执行。
// 异质性家庭模型在 hank.js 中。浏览器、Web Worker 与 Node 都能使用。
(function (root) {
"use strict";

class ModError extends Error {}
const fail = (zh, en) => { throw new ModError(Dyn.lang === "zh" ? zh : en); };
const Dyn = { lang: "zh", ModError, extra: {} };

// ---------------- 线性代数：按行存放的 Float64Array ----------------
const LA = {
  eye(n) { const a = new Float64Array(n * n); for (let i = 0; i < n; i++) a[i * n + i] = 1; return a; },
  mul(a, b, n, m, p) {            // (n×m)(m×p)
    const c = new Float64Array(n * p);
    for (let i = 0; i < n; i++) for (let k = 0; k < m; k++) {
      const x = a[i * m + k];
      if (x === 0) continue;
      const kp = k * p, ip = i * p;
      for (let j = 0; j < p; j++) c[ip + j] += x * b[kp + j];
    }
    return c;
  },
  transpose(a, n, m) { const c = new Float64Array(n * m); for (let i = 0; i < n; i++) for (let j = 0; j < m; j++) c[j * n + i] = a[i * m + j]; return c; },
  lu(a, n) {                      // 就地分解，返回行交换；奇异时返回 null
    const p = new Int32Array(n);
    for (let k = 0; k < n; k++) {
      let best = k, top = Math.abs(a[k * n + k]);
      for (let i = k + 1; i < n; i++) { const x = Math.abs(a[i * n + k]); if (x > top) { top = x; best = i; } }
      p[k] = best;
      if (!(top > 1e-300) || !isFinite(top)) return null;
      if (best !== k) for (let j = 0; j < n; j++) { const t = a[k * n + j]; a[k * n + j] = a[best * n + j]; a[best * n + j] = t; }
      const d = 1 / a[k * n + k];
      for (let i = k + 1; i < n; i++) {
        const f = a[i * n + k] * d;
        a[i * n + k] = f;
        if (f !== 0) for (let j = k + 1; j < n; j++) a[i * n + j] -= f * a[k * n + j];
      }
    }
    return p;
  },
  back(lu, p, b, n, m) {          // 解 A X = B，B 为 n×m，就地改写
    for (let k = 0; k < n; k++) if (p[k] !== k) for (let j = 0; j < m; j++) { const t = b[k * m + j]; b[k * m + j] = b[p[k] * m + j]; b[p[k] * m + j] = t; }
    for (let i = 1; i < n; i++) for (let k = 0; k < i; k++) { const f = lu[i * n + k]; if (f !== 0) for (let j = 0; j < m; j++) b[i * m + j] -= f * b[k * m + j]; }
    for (let i = n - 1; i >= 0; i--) {
      for (let k = i + 1; k < n; k++) { const f = lu[i * n + k]; if (f !== 0) for (let j = 0; j < m; j++) b[i * m + j] -= f * b[k * m + j]; }
      const d = 1 / lu[i * n + i];
      for (let j = 0; j < m; j++) b[i * m + j] *= d;
    }
    return b;
  },
  solve(a, b, n, m) { const c = a.slice(), p = LA.lu(c, n); return p && LA.back(c, p, b.slice(), n, m); },
  norm(a) { let m = 0; for (let i = 0; i < a.length; i++) { const x = Math.abs(a[i]); if (!(x <= m)) m = x; } return m; },
  eig(source, n) {                // 实矩阵的特征根：化为 Hessenberg 形，再用双重位移 QR
    const a = Array.from({ length: n }, (_, i) => Array.from(source.subarray(i * n, i * n + n)));
    for (let m = 1; m < n - 1; m++) {
      let x = 0, i = m;
      for (let j = m; j < n; j++) if (Math.abs(a[j][m - 1]) > Math.abs(x)) { x = a[j][m - 1]; i = j; }
      if (i !== m) { [a[i], a[m]] = [a[m], a[i]]; for (let j = 0; j < n; j++) { const t = a[j][i]; a[j][i] = a[j][m]; a[j][m] = t; } }
      if (x) for (i = m + 1; i < n; i++) {
        let y = a[i][m - 1];
        if (y) { y /= x; a[i][m - 1] = 0; for (let j = m; j < n; j++) a[i][j] -= y * a[m][j]; for (let j = 0; j < n; j++) a[j][m] += y * a[j][i]; }
      }
    }
    const re = new Float64Array(n), im = new Float64Array(n);
    let nn = n - 1, t = 0, size = 0;
    for (let i = 0; i < n; i++) for (let j = Math.max(i - 1, 0); j < n; j++) size += Math.abs(a[i][j]);
    let p = 0, q = 0, r = 0;
    while (nn >= 0) {
      let its = 0, l;
      do {
        for (l = nn; l >= 1; l--) {
          let s = Math.abs(a[l - 1][l - 1]) + Math.abs(a[l][l]);
          if (s === 0) s = size;
          if (Math.abs(a[l][l - 1]) <= 1e-16 * s) { a[l][l - 1] = 0; break; }
        }
        if (l < 0) l = 0;
        let x = a[nn][nn];
        if (l === nn) { re[nn] = x + t; im[nn--] = 0; }
        else {
          let y = a[nn - 1][nn - 1], w = a[nn][nn - 1] * a[nn - 1][nn];
          if (l === nn - 1) {
            p = 0.5 * (y - x); q = p * p + w;
            let z = Math.sqrt(Math.abs(q));
            x += t;
            if (q >= 0) { z = p + (p >= 0 ? z : -z); re[nn - 1] = re[nn] = x + z; if (z) re[nn] = x - w / z; im[nn - 1] = im[nn] = 0; }
            else { re[nn - 1] = re[nn] = x + p; im[nn - 1] = z; im[nn] = -z; }
            nn -= 2;
          } else {
            if (its === 60) fail("特征根计算没有收敛", "Eigenvalue iteration did not converge");
            if (its === 10 || its === 20 || its === 40) {
              t += x;
              for (let i = 0; i <= nn; i++) a[i][i] -= x;
              const s = Math.abs(a[nn][nn - 1]) + Math.abs(a[nn - 1][nn - 2]);
              y = x = 0.75 * s; w = -0.4375 * s * s;
            }
            ++its;
            let m;
            for (m = nn - 2; m >= l; m--) {
              const z = a[m][m], rr = x - z, ss = y - z;
              p = (rr * ss - w) / a[m + 1][m] + a[m][m + 1]; q = a[m + 1][m + 1] - z - rr - ss; r = a[m + 2][m + 1];
              const s = Math.abs(p) + Math.abs(q) + Math.abs(r);
              p /= s; q /= s; r /= s;
              if (m === l) break;
              const u = Math.abs(a[m][m - 1]) * (Math.abs(q) + Math.abs(r));
              const v = Math.abs(p) * (Math.abs(a[m - 1][m - 1]) + Math.abs(z) + Math.abs(a[m + 1][m + 1]));
              if (u <= 1e-16 * v) break;
            }
            for (let i = m + 2; i <= nn; i++) { a[i][i - 2] = 0; if (i !== m + 2) a[i][i - 3] = 0; }
            for (let k = m; k <= nn - 1; k++) {
              if (k !== m) {
                p = a[k][k - 1]; q = a[k + 1][k - 1]; r = k !== nn - 1 ? a[k + 2][k - 1] : 0;
                if ((x = Math.abs(p) + Math.abs(q) + Math.abs(r)) !== 0) { p /= x; q /= x; r /= x; }
              }
              const root = Math.sqrt(p * p + q * q + r * r), s = p >= 0 ? root : -root;
              if (s !== 0) {
                if (k === m) { if (l !== m) a[k][k - 1] = -a[k][k - 1]; } else a[k][k - 1] = -s * x;
                p += s; x = p / s; y = q / s; const z = r / s; q /= p; r /= p;
                for (let j = k; j <= nn; j++) {
                  p = a[k][j] + q * a[k + 1][j];
                  if (k !== nn - 1) { p += r * a[k + 2][j]; a[k + 2][j] -= p * z; }
                  a[k + 1][j] -= p * y; a[k][j] -= p * x;
                }
                const stop = nn < k + 3 ? nn : k + 3;
                for (let i = l; i <= stop; i++) {
                  p = x * a[i][k] + y * a[i][k + 1];
                  if (k !== nn - 1) { p += z * a[i][k + 2]; a[i][k + 2] -= p * r; }
                  a[i][k + 1] -= p * q; a[i][k] -= p;
                }
              }
            }
          }
        }
      } while (nn >= 0 && l < nn - 1);
    }
    return Array.from(re, (x, i) => Math.hypot(x, im[i])).sort((x, y) => y - x);
  },
};

// ---------------- 宏处理 ----------------
function stripComments(text) {     // 去掉 //、% 与 /* */ 注释，保留换行以便报告行号
  let out = "", i = 0, quote = false;
  while (i < text.length) {
    const c = text[i];
    if (quote) { out += c; if (c === "'" || c === "\n") quote = false; i++; continue; }
    if (text.startsWith("/*", i)) { const j = text.indexOf("*/", i + 2), end = j < 0 ? text.length : j + 2; out += text.slice(i, end).replace(/[^\n]/g, ""); i = end; continue; }
    if (text.startsWith("//", i) || c === "%") { while (i < text.length && text[i] !== "\n") i++; continue; }
    if (c === "'" && !/[\w)\]}'.]/.test(out.slice(-1))) quote = true;
    out += c; i++;
  }
  return out;
}

function macroValue(source, env, where) {     // 宏表达式：数、字符串、数组、比较与算术
  const tokens = source.match(/"[^"]*"|\d+\.?\d*(?:[eE][+-]?\d+)?|\.\d+|[A-Za-z_]\w*|==|!=|<=|>=|&&|\|\||[-+*/^()[\],<>!]/g) || [];
  let k = 0;
  const bad = () => fail(`${where}：宏表达式有误：${source}`, `${where}: invalid macro expression: ${source}`);
  const levels = [["||"], ["&&"], ["==", "!=", "<", ">", "<=", ">="], ["+", "-"], ["*", "/"]];
  const act = {
    "||": (a, b) => a || b, "&&": (a, b) => a && b, "==": (a, b) => a === b, "!=": (a, b) => a !== b, "<": (a, b) => a < b, ">": (a, b) => a > b,
    "<=": (a, b) => a <= b, ">=": (a, b) => a >= b, "+": (a, b) => (Array.isArray(a) ? a.concat(b) : a + b), "-": (a, b) => a - b, "*": (a, b) => a * b, "/": (a, b) => a / b,
  };
  const level = (n) => {
    if (n === levels.length) return unary();
    let a = level(n + 1);
    while (levels[n].includes(tokens[k])) { const op = tokens[k++]; a = act[op](a, level(n + 1)); }
    return a;
  };
  const unary = () => { if (tokens[k] === "-") { k++; return -unary(); } if (tokens[k] === "!") { k++; return !unary(); } let a = atom(); while (tokens[k] === "[") { k++; a = a[level(0) - 1]; if (tokens[k++] !== "]" || a === undefined) bad(); } return a; };
  const atom = () => {
    const t = tokens[k++];
    if (t === undefined) bad();
    if (t[0] === '"') return t.slice(1, -1);
    if (/^[\d.]/.test(t)) return Number(t);
    if (t === "(") { const a = level(0); if (tokens[k++] !== ")") bad(); return a; }
    if (t === "[") { const a = []; while (tokens[k] !== "]") { if (k >= tokens.length) bad(); a.push(level(0)); if (tokens[k] === ",") k++; } k++; return a; }
    if (tokens[k] === "(" && (t === "length" || t === "defined")) { k++; const name = tokens[k]; const a = t === "defined" ? (k++, name in env) : level(0).length; if (tokens[k++] !== ")") bad(); return a; }
    if (t === "true" || t === "false") return t === "true";
    if (!(t in env)) fail(`${where}：没有定义宏变量 ${t}`, `${where}: undefined macro variable ${t}`);
    return env[t];
  };
  const value = level(0);
  if (k !== tokens.length) bad();
  return value;
}

function expandMacros(files, name, defines) {
  const env = { ...defines }, out = [];
  const show = (v) => (typeof v === "number" ? String(v) : v === true ? "1" : v === false ? "0" : v);
  function run(file, depth) {
    if (!(file in files)) fail(`缺少文件 ${file}`, `File not found: ${file}`);
    if (depth > 20) fail("文件互相包含", "Circular @#include");
    const lines = stripComments(files[file]).split("\n");
    const matching = (i, open, close) => { let d = 0; for (let j = i; j < lines.length; j++) { if (open.test(lines[j])) d++; else if (close.test(lines[j]) && --d === 0) return j; } fail(`${file} 第 ${i + 1} 行的宏命令没有结束`, `${file}, line ${i + 1}: unterminated macro block`); };
    const block = (a, b) => {
      for (let i = a; i < b; i++) {
        const line = lines[i], where = Dyn.lang === "zh" ? `${file} 第 ${i + 1} 行` : `${file}, line ${i + 1}`;
        const found = line.match(/^\s*@#\s*(\w+)\s*(.*?)\s*$/);
        if (!found) { out.push({ text: line.replace(/@\{([^}]*)\}/g, (_, e) => show(macroValue(e, env, where))), file, line: i + 1 }); continue; }
        const [, word, rest] = found;
        if (word === "include") run(rest.replace(/^"|"$/g, ""), depth + 1);
        else if (word === "define") { const d = rest.match(/^(\w+)\s*(?:=\s*(.*))?$/); if (!d) fail(`${where}：宏定义有误`, `${where}: invalid @#define`); env[d[1]] = d[2] === undefined ? 1 : macroValue(d[2], env, where); }
        else if (word === "if" || word === "ifdef" || word === "ifndef") {
          const end = matching(i, /^\s*@#\s*(if|ifdef|ifndef)\b/, /^\s*@#\s*endif\b/), cuts = [[i, word, rest]];
          for (let j = i + 1, d = 0; j < end; j++) {
            if (/^\s*@#\s*(if|ifdef|ifndef)\b/.test(lines[j])) d++;
            else if (/^\s*@#\s*endif\b/.test(lines[j])) d--;
            else { const m = !d && lines[j].match(/^\s*@#\s*(elseif|else)\b\s*(.*?)\s*$/); if (m) cuts.push([j, m[1], m[2]]); }
          }
          for (let c = 0; c < cuts.length; c++) {
            const [at, kind, test] = cuts[c];
            const yes = kind === "else" || (kind === "ifdef" ? test in env : kind === "ifndef" ? !(test in env) : !!macroValue(test, env, where));
            if (yes) { block(at + 1, c + 1 < cuts.length ? cuts[c + 1][0] : end); break; }
          }
          i = end;
        } else if (word === "for") {
          const m = rest.match(/^(\w+)\s+in\s+(.*)$/), end = matching(i, /^\s*@#\s*for\b/, /^\s*@#\s*endfor\b/);
          if (!m) fail(`${where}：循环有误`, `${where}: invalid @#for`);
          for (const v of macroValue(m[2], env, where)) { env[m[1]] = v; block(i + 1, end); }
          i = end;
        } else fail(`${where}：不支持宏命令 @#${word}`, `${where}: unsupported macro directive @#${word}`);
      }
    };
    block(0, lines.length);
  }
  run(name, 0);
  return out;
}

// ---------------- 模型表达式 ----------------
const FUNCTIONS = {
  exp: [Math.exp, (x, y) => y], log: [Math.log, (x) => 1 / x], ln: [Math.log, (x) => 1 / x], sqrt: [Math.sqrt, (x, y) => 0.5 / y],
  abs: [Math.abs, (x) => Math.sign(x)], log10: [Math.log10, (x) => 1 / (x * Math.LN10)], sin: [Math.sin, Math.cos], cos: [Math.cos, (x) => -Math.sin(x)],
  tanh: [Math.tanh, (x, y) => 1 - y * y],
};

function parseExpression(source, where) {     // 语法树：["num",v] ["sym",名,期] ["call",函数,x] ["+",a,b] …
  const tokens = [], rule = /\s*(?:((?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?)|(?!_\|_)([A-Za-z_]\w*)|(_\|_|>=|<=|[-+*/^()=,<>]))/y;
  const bad = (what) => fail(`${where}：看不懂“${what}”，表达式为 ${source.trim()}`, `${where}: cannot read "${what}" in ${source.trim()}`);
  while (rule.lastIndex < source.trimEnd().length) {
    const at = rule.lastIndex, m = rule.exec(source);
    if (!m) bad(source.slice(at).trim().slice(0, 12));
    tokens.push(m[1] !== undefined ? ["num", Number(m[1])] : m[2] !== undefined ? ["id", m[2]] : [m[3]]);
  }
  let k = 0;
  const is = (t) => k < tokens.length && tokens[k][0] === t;
  const need = (t) => { if (!is(t)) bad(k < tokens.length ? tokens[k][1] ?? tokens[k][0] : t); k++; };
  const sum = () => { let a = term(); while (is("+") || is("-")) { const op = tokens[k++][0]; a = [op, a, term()]; } return a; };
  const term = () => { let a = sign(); while (is("*") || is("/")) { const op = tokens[k++][0]; a = [op, a, sign()]; } return a; };
  const sign = () => { if (is("-")) { k++; return ["neg", sign()]; } if (is("+")) { k++; return sign(); } return power(); };
  const power = () => { let a = atom(); while (is("^")) { k++; let s = false; while (is("-") || is("+")) { if (tokens[k++][0] === "-") s = !s; } const b = atom(); a = ["^", a, s ? ["neg", b] : b]; } return a; };
  const atom = () => {
    if (k >= tokens.length) bad("…");
    const [kind, value] = tokens[k++];
    if (kind === "num") return ["num", value];
    if (kind === "(") { const a = sum(); need(")"); return a; }
    if (kind !== "id") bad(kind);
    if (!is("(")) return ["sym", value, 0];
    k++;
    if (value in FUNCTIONS || value === "SUM" || /^steady_state$/i.test(value)) { const a = sum(); need(")"); return ["call", value, a]; }
    if (value === "max" || value === "min") { const a = sum(); need(","); const b = sum(); need(")"); return [value, a, b]; }
    let s = 1;
    if (is("-") || is("+")) s = tokens[k++][0] === "-" ? -1 : 1;
    if (!is("num")) bad(value + "(");
    const lead = s * tokens[k++][1];
    need(")");
    return ["sym", value, lead];
  };
  const left = sum();
  let result = { left };
  if (is("=")) { k++; result.right = sum(); }
  if (is("_|_")) { k++; const name = tokens[k++], op = tokens[k++], bound = sum(); if (name?.[0] !== "id" || op?.[0] !== ">=") bad("_|_"); result.bound = [name[1], bound]; }
  if (k !== tokens.length) bad(tokens[k][1] ?? tokens[k][0]);
  return result;
}

// x^p 对 x 的导数。x 为零而 p 是非负整数时单独处理，与 Dynare 的 getPowerDeriv 相同
const powerSlope = (x, p) => (Math.abs(x) < 1e-12 && p >= 0 && p < 1 && Number.isInteger(p) ? 0 : p * Math.pow(x, p - 1));

// 一个方程的计算带：先向前求值，再反向求对各自变量的导数
class Tape {
  constructor(tree, slot) {
    this.op = []; this.a = []; this.b = []; this.leaf = []; this.fn = [];
    this.root = this.add(tree, slot);
    this.value = new Float64Array(this.op.length);
    this.slope = new Float64Array(this.op.length);
    const active = this.op.map((o, i) => o === 1 && this.leaf[i] < slot.active);
    for (let i = 0; i < active.length; i++) if (this.op[i] > 1) active[i] = active[this.a[i]] || (this.b[i] >= 0 && active[this.b[i]]);
    this.active = active;
  }
  push(op, a = -1, b = -1, leaf = 0, fn = null) { this.op.push(op); this.a.push(a); this.b.push(b); this.leaf.push(leaf); this.fn.push(fn); return this.op.length - 1; }
  add(t, slot) {
    if (t[0] === "num") return this.push(0, -1, -1, t[1]);
    if (t[0] === "sym") return this.push(1, -1, -1, slot(t[1], t[2]));
    if (t[0] === "neg") return this.push(7, this.add(t[1], slot));
    if (t[0] === "call") {
      if (/^steady_state$/i.test(t[1])) { if (t[2][0] !== "sym") fail("steady_state() 中只能写一个变量", "steady_state() takes a single variable"); return this.push(1, -1, -1, slot(t[2][1], "ss")); }
      if (t[1] === "SUM") { if (t[2][0] !== "sym") fail("SUM() 中只能写一个变量", "SUM() takes a single variable"); return this.push(1, -1, -1, slot(t[2][1], "sum")); }
      return this.push(8, this.add(t[2], slot), -1, 0, FUNCTIONS[t[1]]);
    }
    const code = { "+": 2, "-": 3, "*": 4, "/": 5, "^": 6, max: 9, min: 10 }[t[0]];
    const a = this.add(t[1], slot), b = this.add(t[2], slot);
    return this.push(code, a, b);
  }
  run(z) {
    const { op, a, b, leaf, value: v, fn } = this;
    for (let i = 0; i < op.length; i++) {
      switch (op[i]) {
        case 0: v[i] = leaf[i]; break;
        case 1: v[i] = z[leaf[i]]; break;
        case 2: v[i] = v[a[i]] + v[b[i]]; break;
        case 3: v[i] = v[a[i]] - v[b[i]]; break;
        case 4: v[i] = v[a[i]] * v[b[i]]; break;
        case 5: v[i] = v[a[i]] / v[b[i]]; break;
        case 6: v[i] = Math.pow(v[a[i]], v[b[i]]); break;
        case 7: v[i] = -v[a[i]]; break;
        case 8: v[i] = fn[i][0](v[a[i]]); break;
        case 9: v[i] = Math.max(v[a[i]], v[b[i]]); break;
        case 10: v[i] = Math.min(v[a[i]], v[b[i]]); break;
      }
    }
    return v[this.root];
  }
  grad(each) {                    // run 之后调用；each(自变量位置, 导数)
    const { op, a, b, leaf, value: v, slope: s, active, fn } = this;
    s.fill(0); s[this.root] = 1;
    for (let i = op.length - 1; i >= 0; i--) {
      if (!active[i] || s[i] === 0) continue;
      const g = s[i], x = a[i], y = b[i];
      switch (op[i]) {
        case 1: each(leaf[i], g); break;
        case 2: s[x] += g; s[y] += g; break;
        case 3: s[x] += g; s[y] -= g; break;
        case 4: s[x] += g * v[y]; s[y] += g * v[x]; break;
        case 5: s[x] += g / v[y]; s[y] -= g * v[i] / v[y]; break;
        case 6: if (active[x]) s[x] += g * powerSlope(v[x], v[y]); if (active[y]) s[y] += g * v[i] * Math.log(v[x]); break;
        case 7: s[x] -= g; break;
        case 8: s[x] += g * fn[i][1](v[x], v[i]); break;
        case 9: if (v[x] >= v[y]) s[x] += g; else s[y] += g; break;
        case 10: if (v[x] <= v[y]) s[x] += g; else s[y] += g; break;
      }
    }
  }
}

// ---------------- 读入 .mod：先收集声明与方程，再按次序执行语句 ----------------
function cutTop(text, mark) {      // 在括号与引号之外切开
  const out = []; let depth = 0, start = 0, quote = false;
  for (let i = 0; i < text.length; i++) {
    const c = text[i];
    if (quote) { if (c === "'") quote = false; continue; }
    if (c === "'" && !/[\w)\]}'.]/.test(text[i - 1] || " ")) quote = true;
    else if ("([{".includes(c)) depth++;
    else if (")]}".includes(c)) depth--;
    else if (!depth && c === mark) { out.push(text.slice(start, i)); start = i + 1; }
  }
  out.push(text.slice(start));
  return out;
}

function optionsOf(text) {
  const out = {};
  for (const part of cutTop(text || "", ",")) { const m = part.match(/^\s*(\w+)\s*(?:=\s*([\s\S]*?))?\s*$/); if (m) out[m[1]] = m[2] === undefined ? true : m[2]; }
  return out;
}

class Model {
  constructor(files, name, defines) {
    const lines = expandMacros(files, name, defines);
    this.text = lines.map((l) => l.text).join("\n");
    this.lines = lines;
    this.endo = []; this.exo = []; this.params = []; this.hetEndo = []; this.hetExo = [];
    this.equations = []; this.hetEquations = []; this.locals = {}; this.steps = []; this.steadyLines = [];
    this.read();
  }
  where(at) { const l = this.lines[this.text.slice(0, at).split("\n").length - 1]; return Dyn.lang === "zh" ? `${l.file} 第 ${l.line} 行` : `${l.file}, line ${l.line}`; }
  read() {
    const text = this.text;
    let i = 0;
    const skip = () => { while (i < text.length && /[\s;]/.test(text[i])) i++; };
    const upto = () => {           // 到语句末尾的分号
      let depth = 0, quote = false, j = i;
      for (; j < text.length; j++) {
        const c = text[j];
        if (quote) { if (c === "'" || c === "\n") quote = false; continue; }
        if (c === "'" && !/[\w)\]}'.]/.test(text[j - 1] || " ")) quote = true;
        else if ("([{".includes(c)) depth++;
        else if (")]}".includes(c)) depth--;
        else if (c === ";" && depth <= 0) break;
      }
      const piece = text.slice(i, j), at = i;
      if (j >= text.length && piece.trim()) fail(`${this.where(at)}：语句没有以分号结束`, `${this.where(at)}: statement is not terminated by a semicolon`);
      i = j + 1;
      return [piece, at];
    };
    const body = (at) => {         // 到 end;
      const m = /(^|[\s;])end\s*;/g;
      m.lastIndex = i - 1;
      let found;
      while ((found = m.exec(text))) { if (!/^\s*verbatim/.test(text.slice(at)) || balanced(text.slice(i, found.index))) break; }
      if (!found) fail(`${this.where(at)}：这一段没有 end;`, `${this.where(at)}: missing end;`);
      const start = i;
      i = found.index + found[0].length;
      return [text.slice(start, found.index + found[1].length), start];
    };
    const balanced = (s) => {
      const t = s.replace(/'[^'\n]*'/g, "''").replace(/\([^()]*\)/g, "()").replace(/\([^()]*\)/g, "()");
      return (t.match(/(^|[\s;,])(for|if|while|switch|function)\b/g) || []).length === (t.match(/(^|[\s;,])end\b/g) || []).length;
    };
    const names = (s) => s.replace(/\$[^$]*\$/g, " ").replace(/\([^)]*\)/g, " ").split(/[\s,]+/).filter(Boolean);
    while (skip(), i < text.length) {
      const at = i, word = (text.slice(i).match(/^[A-Za-z_]\w*/) || [""])[0];
      const head = () => { const [s] = upto(); const m = s.match(/^\w+\s*(?:\(([\s\S]*)\))?\s*([\s\S]*)$/); return [optionsOf(m?.[1]), m?.[2] || "", m?.[1] || ""]; };
      if (["var", "varexo", "parameters", "varexo_det"].includes(word)) {
        let [s] = upto();
        s = s.slice(word.length);
        const het = s.match(/^\s*\(\s*heterogeneity\s*=\s*\w+\s*\)/);
        if (het) s = s.slice(het[0].length);
        const list = het ? (word === "var" ? this.hetEndo : this.hetExo) : word === "var" ? this.endo : word === "parameters" ? this.params : this.exo;
        for (const n of names(s)) {
          if (!/^[A-Za-z_]\w*$/.test(n)) fail(`${this.where(at)}：变量名 ${n} 有误`, `${this.where(at)}: invalid name ${n}`);
          if ([...this.endo, ...this.exo, ...this.params, ...this.hetEndo, ...this.hetExo].includes(n)) fail(`${this.where(at)}：${n} 声明了两次`, `${this.where(at)}: ${n} is declared twice`);
          list.push(n);
        }
      } else if (word === "model") {
        const [o] = head(), [s, from] = body(at);
        this.addEquations(s, from, o.heterogeneity ? this.hetEquations : this.equations);
      } else if (word === "model_replace") {
        const [, , raw] = head(), [s, from] = body(at);
        const drop = cutTop(raw, ",").map((x) => x.trim().replace(/^'|'$/g, ""));
        for (const d of drop) { const k = this.equations.findIndex((e) => e.name === d); if (k < 0) fail(`${this.where(at)}：没有名为“${d}”的方程`, `${this.where(at)}: no equation named "${d}"`); this.equations.splice(k, 1); }
        this.addEquations(s, from, this.equations);
      } else if (word === "steady_state_model") {
        head();
        const [s, from] = body(at);
        let pos = from;
        for (const line of cutTop(s, ";")) {
          if (line.trim()) {
            const m = line.match(/^\s*([A-Za-z_]\w*)\s*=\s*([\s\S]*)$/), w = this.where(pos + line.search(/\S/));
            if (!m) fail(`${w}：稳态语句应写成 变量 = 表达式`, `${w}: expected name = expression`);
            this.steadyLines.push({ name: m[1], tree: parseExpression(m[2], w).left, where: w });
          }
          pos += line.length + 1;
        }
      } else if (["shocks", "initval", "endval", "verbatim"].includes(word)) {
        const [o] = head(), [s, from] = body(at);
        this.steps.push({ kind: word, options: o, text: s, at: from });
      } else if (["steady", "check", "stoch_simul", "perfect_foresight_setup", "perfect_foresight_solver", "heterogeneity_load_steady_state",
        "heterogeneity_solve", "heterogeneity_simulate", "resid", "model_info", "model_diagnostics"].includes(word)) {
        const [o, list] = head();
        this.steps.push({ kind: word, options: o, list: names(list), at });
      } else if (word === "heterogeneity_dimension") upto();
      else if (["estimation", "varobs", "estimated_params", "ramsey_model", "discretionary_policy", "osr", "simul", "bvar_density", "histval", "extended_path"].includes(word))
        fail(`${this.where(at)}：网页版不支持 ${word}，请用 Dynare 运行`, `${this.where(at)}: ${word} is not available in the web version; please use Dynare`);
      else { const [s] = upto(); this.steps.push({ kind: "verbatim", text: s + ";", at, sets: true }); }
    }
    if (this.equations.length !== this.endo.length)
      fail(`内生变量 ${this.endo.length} 个，方程 ${this.equations.length} 个，两者应当相等`, `There are ${this.endo.length} endogenous variables and ${this.equations.length} equations; the numbers must agree`);
  }
  addEquations(s, from, list) {
    let pos = from;
    for (const piece of cutTop(s, ";")) {
      if (piece.trim()) {
        const w = this.where(pos + piece.search(/\S/));
        const tag = piece.match(/^\s*\[([^\]]*)\]/), name = tag?.[1].match(/name\s*=\s*'([^']*)'/)?.[1];
        const code = tag ? piece.slice(tag[0].length) : piece, local = code.match(/^\s*#\s*(\w+)\s*=([\s\S]*)$/);
        if (local) this.locals[local[1]] = parseExpression(local[2], w).left;
        else {
          const e = parseExpression(code, w);
          list.push({ name: name || `${list.length + 1}`, where: w, tree: e.right ? ["-", e.left, e.right] : e.left, bound: e.bound, code: code.trim().replace(/\s+/g, " ") });
        }
      }
      pos += piece.length + 1;
    }
  }
  unfold(t) {                      // 代入以 # 定义的局部变量
    if (t[0] === "sym") { const d = this.locals[t[1]]; return d ? this.unfold(t[2] ? shift(d, t[2]) : d) : t; }
    return t.map((x) => (Array.isArray(x) ? this.unfold(x) : x));
  }
}
const shift = (t, k) => (t[0] === "sym" ? ["sym", t[1], t[2] + k] : t.map((x) => (Array.isArray(x) ? shift(x, k) : x)));

// ---------------- 运行 ----------------
// 只有少数列非零，所以先缩小矩阵再求特征根的模；其余特征根为零
function modulus(a, n) {
  const at = [];
  for (let j = 0; j < n; j++) for (let i = 0; i < n; i++) if (a[i * n + j] !== 0) { at.push(j); break; }
  const k = at.length, b = new Float64Array(k * k);
  at.forEach((i, r) => at.forEach((j, c) => { b[r * k + c] = a[i * n + j]; }));
  return k ? LA.eig(b, k) : [0];
}

class Session {
  constructor(files, name, defines = {}, note = () => {}) {
    this.model = new Model(files, name, defines);
    this.note = note;
    const m = this.model, n = m.endo.length, q = m.exo.length;
    this.n = n; this.q = q;
    this.param = new Float64Array(m.params.length).fill(NaN);
    this.steady = new Float64Array(n);
    this.exoSteady = new Float64Array(q);
    this.variance = new Float64Array(q);
    this.paths = [];                // 完全预期中的外生变量路径
    this.override = {}; this.free = {};    // 网页上改过的参数；文件中直接赋值的参数
    this.irfs = {}; this.result = { irfs: this.irfs, steady: {}, params: {}, log: [], kind: null };
    this.sums = [];                 // SUM(…) 中的个体变量
    // 自变量的排列：滞后、当期、超前的内生变量；滞后、当期、超前的外生变量；个体变量之和；参数；稳态值
    const endo = new Map(m.endo.map((v, i) => [v, i])), exo = new Map(m.exo.map((v, i) => [v, i])), par = new Map(m.params.map((v, i) => [v, i]));
    for (const e of m.equations) JSON.stringify(m.unfold(e.tree), (_, t) => { if (Array.isArray(t) && t[0] === "call" && t[1] === "SUM" && !this.sums.includes(t[2][1])) this.sums.push(t[2][1]); return t; });
    const k = this.sums.length;
    this.at = { exo: 3 * n, sum: 3 * n + 3 * q, par: 3 * n + 3 * q + k, ss: 3 * n + 3 * q + k + par.size, size: 4 * n + 3 * q + k + par.size };
    this.tapes = m.equations.map((e) => {
      const slot = (v, lead) => {
        if (lead === "sum") return this.at.sum + this.sums.indexOf(v);
        if (lead === "ss") { if (!endo.has(v)) fail(`${e.where}：steady_state(${v}) 不是内生变量`, `${e.where}: ${v} is not endogenous`); return this.at.ss + endo.get(v); }
        if (Math.abs(lead) > 1) fail(`${e.where}：网页版只支持一期的超前与滞后，${v}(${lead}) 请用辅助变量改写`, `${e.where}: only one lead or lag is supported; rewrite ${v}(${lead}) with an auxiliary variable`);
        if (endo.has(v)) return (lead + 1) * n + endo.get(v);
        if (exo.has(v)) return this.at.exo + (lead + 1) * q + exo.get(v);
        if (par.has(v)) return this.at.par + par.get(v);
        fail(`${e.where}：没有声明 ${v}`, `${e.where}: ${v} is not declared`);
      };
      slot.active = this.at.par;
      return new Tape(m.unfold(e.tree), slot);
    });
    this.index = { endo, exo, par };
    this.matlab = new Dyn.Matlab(this);
  }
  fill(z) { z.set(this.param, this.at.par); z.set(this.steady, this.at.ss); return z; }

  run() {
    const { model: m, note } = this;
    for (const step of m.steps) {
      const where = m.where(step.at + Math.max(0, m.text.slice(step.at).search(/\S/)));
      if (step.kind === "verbatim") { this.matlab.sets = step.sets; this.matlab.run(step.text, where); }
      else if (step.kind === "shocks") this.shocks(step, where);
      else if (step.kind === "initval" || step.kind === "endval") this.values(step);
      else if (step.kind === "steady") { this.solveSteady(); }
      else if (step.kind === "check") { this.decision(); }
      else if (step.kind === "stoch_simul") { if (!this.solved()) this.solveSteady(); note("linear"); this.stochastic(step, where); }
      else if (step.kind === "perfect_foresight_setup") this.periods = Number(step.options.periods);
      else if (step.kind === "perfect_foresight_solver") { note("path"); this.foresight(); }
      else if (step.kind.startsWith("heterogeneity")) { if (!Dyn.heterogeneity) fail("没有载入 hank.js", "hank.js is not loaded"); Dyn.heterogeneity(this, step, where); }
    }
    return this.collect();
  }
  collect() {
    const { model: m, result: r } = this;
    m.endo.forEach((v, i) => { r.steady[v] = this.steady[i]; });
    m.params.forEach((v, i) => { r.params[v] = this.param[i]; });
    r.names = m.endo; r.exo = m.exo; r.pnames = m.params;
    const fixed = new Set(m.steadyLines.map((l) => l.name));
    r.free = Object.fromEntries(Object.entries(this.free).filter(([v]) => !fixed.has(v)));    // 可以在网页上直接改的参数
    const keep = this.matlab.space.get("keep");
    if (keep) r.keep = Dyn.plainStruct(keep);
    return r;
  }
  solved() { return this.done === true; }

  // ---- 稳态 ----
  values(step) {
    if (step.kind === "endval") { if (!this.done) this.solveSteady(); this.first = { endo: this.steady.slice(), exo: this.exoSteady.slice() }; }
    for (const line of cutTop(step.text, ";")) {
      const m = line.match(/^\s*(\w+)\s*=\s*([\s\S]*)$/);
      if (!m) { if (line.trim()) fail(`看不懂 ${line.trim()}`, `Cannot read ${line.trim()}`); continue; }
      const v = Number(this.matlab.value(m[2]));
      if (this.index.exo.has(m[1])) this.exoSteady[this.index.exo.get(m[1])] = v;
      else if (this.index.endo.has(m[1])) this.steady[this.index.endo.get(m[1])] = v;
      else fail(`没有声明 ${m[1]}`, `${m[1]} is not declared`);
    }
    this.done = false;
  }
  solveSteady() {
    const { model: m, n, q } = this, { endo, exo, par } = this.index;
    this.note("steady");
    if (m.steadyLines.length) {
      const local = new Map(), get = (v, w) => {
        if (local.has(v)) return local.get(v);
        if (endo.has(v)) return this.steady[endo.get(v)];
        if (par.has(v)) return this.param[par.get(v)];
        if (exo.has(v)) return this.exoSteady[exo.get(v)];
        fail(`${w}：没有定义 ${v}`, `${w}: ${v} is not defined`);
      };
      const value = (t, w) => {
        if (t[0] === "num") return t[1];
        if (t[0] === "sym") return get(t[1], w);
        if (t[0] === "neg") return -value(t[1], w);
        if (t[0] === "call") return FUNCTIONS[t[1]][0](value(t[2], w));
        const a = value(t[1], w), b = value(t[2], w);
        return t[0] === "+" ? a + b : t[0] === "-" ? a - b : t[0] === "*" ? a * b : t[0] === "/" ? a / b : t[0] === "^" ? Math.pow(a, b) : Math[t[0]](a, b);
      };
      for (const { name, tree, where } of m.steadyLines) {
        const x = value(tree, where);
        if (!Number.isFinite(x)) fail(`${where}：稳态中 ${name} 不是有限的数，请检查参数`, `${where}: ${name} is not a finite number in steady state; check the parameters`);
        if (endo.has(name)) this.steady[endo.get(name)] = x;
        else if (par.has(name)) { this.param[par.get(name)] = x; }
        else local.set(name, x);
      }
    }
    const missing = m.params.filter((_, i) => !Number.isFinite(this.param[i]));
    if (missing.length) fail(`参数没有赋值：${missing.join("、")}`, `Parameters without a value: ${missing.join(", ")}`);
    const z = new Float64Array(this.at.size);
    const load = (x) => { this.fill(z); for (let l = 0; l < 3; l++) { z.set(x, l * n); z.set(this.exoSteady, this.at.exo + l * q); z.set(x, this.at.ss); } };
    const residual = (x) => { load(x); return Float64Array.from(this.tapes, (t) => t.run(z)); };
    let x = this.steady.slice(), r = residual(x);
    if (!(LA.norm(r) < 1e-9)) {
      const worst = Array.from(r, (v, i) => [Math.abs(v), i]).filter((v) => !(v[0] < 1e-6)).sort((a, b) => b[0] - a[0]).slice(0, 4);
      if (m.steadyLines.length && worst.length) {
        const list = worst.map(([v, i]) => `${m.equations[i].name}（${v.toExponential(1)}）`).join("、");
        fail(`steady_state_model 给出的稳态不满足这些方程：${list}`, `The steady state from steady_state_model violates: ${worst.map(([v, i]) => `${m.equations[i].name} (${v.toExponential(1)})`).join(", ")}`);
      }
      for (let it = 0; it < 60 && !(LA.norm(r) < 1e-12); it++) {
        const j = new Float64Array(n * n);
        load(x);
        this.tapes.forEach((t, i) => { t.run(z); t.grad((s, g) => { if (s < 3 * n) j[i * n + (s % n)] += g; }); });
        const step = LA.solve(j, r, n, 1);
        if (!step) break;
        let size = 1, next, better;
        do { next = x.map((v, i) => v - size * step[i]); better = residual(next); size /= 2; } while (!(LA.norm(better) < LA.norm(r)) && size > 1e-8);
        if (size <= 1e-8) break;
        x = next; r = better;
      }
      if (!(LA.norm(r) < 1e-7)) fail("没有找到稳态，请在 initval 中给出更好的初值", "No steady state found; provide better starting values in initval");
    }
    this.steady = x;
    this.done = true;
  }

  // ---- 一阶近似 ----
  jacobian() {
    const { n, q } = this, k = this.sums.length, z = this.fill(new Float64Array(this.at.size));
    for (let l = 0; l < 3; l++) { z.set(this.steady, l * n); z.set(this.exoSteady, this.at.exo + l * q); }
    if (this.sumSteady) z.set(this.sumSteady, this.at.sum);
    const J = { lag: new Float64Array(n * n), now: new Float64Array(n * n), lead: new Float64Array(n * n), exo: new Float64Array(n * q), sum: new Float64Array(n * k) };
    this.tapes.forEach((t, i) => {
      t.run(z);
      t.grad((s, g) => {
        if (s < n) J.lag[i * n + s] += g; else if (s < 2 * n) J.now[i * n + s - n] += g; else if (s < 3 * n) J.lead[i * n + s - 2 * n] += g;
        else if (s >= this.at.sum) J.sum[i * k + s - this.at.sum] += g;
        else { const e = s - this.at.exo; if (e < q || e >= 2 * q) fail(`${this.model.equations[i].where}：随机模拟中外生变量不能带超前或滞后`, `${this.model.equations[i].where}: exogenous variables cannot have leads or lags in stoch_simul`); J.exo[i * q + e - q] += g; }
      });
    });
    return J;
  }
  decision(J = this.jacobian(), n = this.n) {    // x_t = G x_{t-1} + H e_t；M = lead·G + now 的分解供后面使用
    const { q } = this;
    let a0 = J.lag, a1 = J.now, a2 = J.lead, hat = J.now, ok = false;
    for (let it = 0; it < 100; it++) {
      const lu = a1.slice(), p = LA.lu(lu, n);
      if (!p) break;
      const u = LA.back(lu, p, a0.slice(), n, n), v = LA.back(lu, p, a2.slice(), n, n);
      const down = LA.mul(a2, u, n, n, n), up = LA.mul(a0, v, n, n, n);
      hat = hat.map((x, i) => x - down[i]);
      a1 = a1.map((x, i) => x - down[i] - up[i]);
      a0 = LA.mul(a0, u, n, n, n).map((x) => -x);
      a2 = LA.mul(a2, v, n, n, n).map((x) => -x);
      const size = Math.max(LA.norm(a0), LA.norm(a2));
      if (!Number.isFinite(size)) break;
      if (Math.min(LA.norm(a0), LA.norm(a2)) < 1e-14 || LA.norm(down) + LA.norm(up) < 1e-14) { ok = true; break; }
    }
    const no = () => fail("Blanchard–Kahn 条件不满足：不能确定唯一的稳定解。请检查政策参数与变量的时序", "Blanchard-Kahn conditions are not satisfied: there is no unique stable solution. Check the policy parameters and the timing of variables");
    const G = ok && LA.solve(hat, J.lag, n, n)?.map((x) => -x);
    if (!G) no();
    const M = LA.mul(J.lead, G, n, n, n).map((x, i) => x + J.now[i]), p = LA.lu(M, n);
    if (!p) no();
    const F = LA.back(M, p, J.lead.slice(), n, n).map((x) => -x), H = LA.back(M, p, J.exo.slice(), n, q).map((x) => -x);
    const roots = modulus(G, n), other = modulus(F, n);
    if (roots[0] > 1 + 1e-6) fail(`Blanchard–Kahn 条件不满足：不稳定的特征根太多（最大的状态根为 ${roots[0].toFixed(4)}），没有稳定解`, `Blanchard-Kahn conditions are not satisfied: too many unstable roots (largest state root ${roots[0].toFixed(4)}), so there is no stable solution`);
    if (other[0] > 1 + 1e-9) fail(`Blanchard–Kahn 条件不满足：不稳定的特征根太少（应大于 1 的根只有 ${(1 / other[0]).toFixed(4)}），均衡不唯一。常见原因是利率对通胀反应不足`, `Blanchard-Kahn conditions are not satisfied: too few unstable roots (one that should exceed 1 is ${(1 / other[0]).toFixed(4)}), so the equilibrium is not unique. A common cause is a weak response of the policy rate to inflation`);
    this.result.roots = { stable: roots.filter((x) => x > 1e-9), unstable: other.filter((x) => x > 1e-9).map((x) => 1 / x).sort((x, y) => x - y) };
    return { G, H, M, p, F };
  }
  stochastic(step, where) {
    const { n, q, model: m } = this, o = step.options;
    if (Number(o.order ?? 2) !== 1) fail(`${where}：网页版只做一阶近似，请写 order=1；高阶近似请用 Dynare`, `${where}: the web version solves to first order only; write order=1, or use Dynare for higher orders`);
    const list = step.list.length ? step.list : m.endo;
    const pick = list.map((v) => { if (!this.index.endo.has(v)) fail(`${where}：${v} 不是内生变量`, `${where}: ${v} is not endogenous`); return this.index.endo.get(v); });
    const { G, H } = this.decision(), T = Number(o.irf ?? 40);
    const only = o.irf_shocks ? o.irf_shocks.replace(/[()]/g, " ").split(/[\s,]+/).filter(Boolean) : null;
    m.exo.forEach((e, j) => {
      if (!(this.variance[j] > 0) || (only && !only.includes(e))) return;
      const size = Math.sqrt(this.variance[j]);
      let x = Float64Array.from({ length: n }, (_, i) => H[i * q + j] * size);
      const rows = pick.map(() => new Float64Array(T));
      for (let t = 0; t < T; t++) { pick.forEach((i, r) => { rows[r][t] = x[i]; }); x = LA.mul(G, x, n, n, 1); }
      list.forEach((v, r) => { this.irfs[`${v}_${e}`] = Array.from(rows[r]); });
    });
    Object.assign(this.result, { kind: "irf", listed: list, horizon: T, shocks: m.exo.filter((e, j) => this.variance[j] > 0 && (!only || only.includes(e))) });
    this.moments(G, H, pick, list, Number(o.hp_filter || 0));
  }
  moments(G, H, pick, list, smooth) {
    const { n, q } = this, k = pick.length, states = [];
    for (let j = 0; j < n; j++) for (let i = 0; i < n; i++) if (G[i * n + j] !== 0) { states.push(j); break; }
    const s = states.length, all = [...states, ...pick];
    const A = new Float64Array(all.length * s), B = new Float64Array(all.length * q);
    all.forEach((i, r) => { states.forEach((j, c) => { A[r * s + c] = G[i * n + j]; }); for (let j = 0; j < q; j++) B[r * q + j] = H[i * q + j] * Math.sqrt(this.variance[j]); });
    const cov = new Float64Array(k * k), lag = new Float64Array(k * k);
    if (smooth) {                  // HP 滤波后的矩：对谱密度在 512 个频率上求和，与 Dynare 相同
      const grid = 512;
      for (let f = 1; f <= grid / 2; f++) {
        const w = (2 * Math.PI * f) / grid, c = Math.cos(w), d = Math.sin(w), h = 4 * smooth * (1 - c) ** 2, gain = (h / (1 + h)) ** 2, weight = (f === grid / 2 ? 1 : 2) * gain / grid;
        const m = 2 * s, K = new Float64Array(m * m), R = new Float64Array(m * q);    // (I − A e^{-iw}) x = B，拆成实部与虚部
        for (let i = 0; i < s; i++) {
          for (let j = 0; j < s; j++) { const a = A[i * s + j]; K[i * m + j] = (i === j) - a * c; K[i * m + s + j] = -a * d; K[(s + i) * m + j] = a * d; K[(s + i) * m + s + j] = (i === j) - a * c; }
          for (let j = 0; j < q; j++) R[i * q + j] = B[i * q + j];
        }
        const x = LA.solve(K, R, m, q), re = new Float64Array(k * q), im = new Float64Array(k * q);
        for (let r = 0; r < k; r++) for (let j = 0; j < q; j++) {
          let a = B[(s + r) * q + j], b = 0;
          for (let i = 0; i < s; i++) { const g = A[(s + r) * s + i], u = x[i * q + j], v = x[(s + i) * q + j]; a += g * (u * c + v * d); b += g * (v * c - u * d); }
          re[r * q + j] = a; im[r * q + j] = b;
        }
        for (let r = 0; r < k; r++) for (let t = 0; t < k; t++) for (let j = 0; j < q; j++) {
          const a = re[r * q + j] * re[t * q + j] + im[r * q + j] * im[t * q + j], b = im[r * q + j] * re[t * q + j] - re[r * q + j] * im[t * q + j];
          cov[r * k + t] += weight * a; lag[r * k + t] += weight * (a * c - b * d);
        }
      }
    } else {
      let P = A.slice(0, s * s), V = LA.mul(B.slice(0, s * q), LA.transpose(B.slice(0, s * q), s, q), s, q, s);
      for (let it = 0; it < 60; it++) { const D = LA.mul(LA.mul(P, V, s, s, s), LA.transpose(P, s, s), s, s, s); V = V.map((x, i) => x + D[i]); P = LA.mul(P, P, s, s, s); if (LA.norm(D) <= 1e-17 * LA.norm(V)) break; }
      const a = A.slice(s * s), b = B.slice(s * q), c = LA.mul(LA.mul(a, V, k, s, s), LA.transpose(a, k, s), k, s, k), d = LA.mul(b, LA.transpose(b, k, q), k, q, k);
      for (let i = 0; i < k * k; i++) cov[i] = c[i] + d[i];
      // 与上一期状态的协方差：cov(x_t, s_{t-1}) = A V，再乘以 y_{t-1} 对 s_{t-1}、当期冲击的关系
      const sy = LA.mul(LA.mul(A.slice(0, s * s), V, s, s, s), LA.transpose(a, k, s), s, s, k), se = LA.mul(B.slice(0, s * q), LA.transpose(b, k, q), s, q, k);
      const cross = LA.mul(a, sy.map((x, i) => x + se[i]), k, s, k);
      lag.set(cross);
    }
    const sd = Array.from({ length: k }, (_, i) => Math.sqrt(cov[i * k + i]));
    this.result.moments = { names: list, cov: Array.from(cov), sd, lag: Array.from(lag, (x, i) => { const v = sd[(i / k) | 0] * sd[i % k]; return v > 0 ? x / v : 0; }), hp: smooth };
  }

  // ---- 冲击与完全预期 ----
  shocks(step, where) {
    if (step.options.overwrite) { this.variance.fill(0); this.paths = []; }
    let name = null, periods = null;
    for (const raw of cutTop(step.text, ";")) {
      const line = raw.trim();
      if (!line) continue;
      const m = line.match(/^(\w+)\s*([\s\S]*)$/), rest = m[2].trim(), j = this.index.exo.get(name);
      if (m[1] === "var") {
        const v = rest.match(/^(\w+)\s*(?:=\s*([\s\S]+))?$/);
        if (!v || !this.index.exo.has(v[1])) fail(`${where}：${rest} 不是外生变量`, `${where}: ${rest} is not an exogenous variable`);
        name = v[1];
        if (v[2]) this.variance[this.index.exo.get(name)] = Number(this.matlab.value(v[2]));
      } else if (m[1] === "stderr") this.variance[j] = Number(this.matlab.value(rest)) ** 2;
      else if (m[1] === "periods") periods = rest.split(/[\s,]+/).map((p) => p.split(":").map(Number));
      else if (m[1] === "values") {
        const values = [];
        for (let i = 0; i < rest.length;) {
          if (/[\s,]/.test(rest[i])) { i++; continue; }
          let k = i, d = 0;
          while (k < rest.length && (d || !/[\s,]/.test(rest[k]))) { d += (rest[k] === "(") - (rest[k] === ")"); k++; }
          values.push(Dyn.listOf(this.matlab.value(rest.slice(i, k))));
          i = k;
        }
        if (values.length !== periods.length) fail(`${where}：${name} 的 periods 与 values 个数不同`, `${where}: periods and values of ${name} have different lengths`);
        periods.forEach(([a, b = a], r) => {
          const v = values[r];
          if (v.length !== 1 && v.length !== b - a + 1) fail(`${where}：${name} 的数值个数与期数不符`, `${where}: wrong number of values for ${name}`);
          for (let t = a; t <= b; t++) this.paths.push([j, t, v[v.length === 1 ? 0 : t - a]]);
        });
      } else fail(`${where}：shocks 中看不懂 ${line}`, `${where}: cannot read ${line} in shocks`);
    }
  }
  foresight() {
    const { n, q } = this, T = this.periods;
    if (!(T > 0 && T <= 2000)) fail("perfect_foresight_setup 的期数应在 1 与 2000 之间", "The number of periods must lie between 1 and 2000");
    if (!this.done) this.solveSteady();
    const start = this.first?.endo || this.steady, exo = new Float64Array((T + 2) * q);
    for (let t = 0; t <= T + 1; t++) exo.set(t === 0 && this.first ? this.first.exo : this.exoSteady, t * q);
    const base = exo.slice();
    for (const [j, t, v] of this.paths) if (t <= T) exo[t * q + j] = v;
    const y = new Float64Array((T + 2) * n);
    for (let t = 0; t <= T + 1; t++) y.set(t ? this.steady : start, t * n);
    let path = newton(this, y, exo, T);
    if (!path) {                   // 直接求解失败时逐步加大冲击
      let guess = y, done = 0, size = 0.25;
      while (done < 1) {
        const to = Math.min(1, done + size), now = base.map((b, i) => b + to * (exo[i] - b)), next = newton(this, guess, now, T);
        if (next) { guess = next; done = to; size = Math.min(size * 1.5, 0.5); } else if ((size /= 2) < 1e-3) fail("完全预期路径没有收敛，请减小冲击", "The perfect-foresight solver did not converge; try a smaller shock");
      }
      path = guess;
    }
    this.path = { data: path, columns: T + 2, exo };
    Object.assign(this.result, { kind: "path", periods: T, path: Object.fromEntries(this.model.endo.map((v, i) => [v, Array.from({ length: T + 2 }, (_, t) => path[t * n + i])])),
      exoPath: Object.fromEntries(this.model.exo.map((v, i) => [v, Array.from({ length: T + 2 }, (_, t) => exo[t * q + i])])) });
  }
}

function newton(s, guess, exo, T) { // 块三对角方程组：逐期消元，再回代
  const { n, q, at } = s, y = guess.slice(), z = s.fill(new Float64Array(at.size)), r = new Float64Array(T * n);
  const residual = (y) => {
    let worst = 0;
    for (let t = 1; t <= T; t++) {
      z.set(y.subarray((t - 1) * n, (t + 2) * n), 0); z.set(exo.subarray((t - 1) * q, (t + 2) * q), at.exo);
      for (let i = 0; i < n; i++) { const v = s.tapes[i].run(z); r[(t - 1) * n + i] = v; if (!(Math.abs(v) <= worst)) worst = Math.abs(v); }
    }
    return worst;
  };
  let size = residual(y);
  for (let it = 0; it < 50; it++) {
    if (size < 1e-11) return y;
    if (!Number.isFinite(size)) return null;
    const C = new Array(T), d = new Array(T);
    for (let t = 1; t <= T; t++) {
      z.set(y.subarray((t - 1) * n, (t + 2) * n), 0); z.set(exo.subarray((t - 1) * q, (t + 2) * q), at.exo);
      const L = new Float64Array(n * n), D = new Float64Array(n * n), U = new Float64Array(n * n), b = new Float64Array(n);
      for (let i = 0; i < n; i++) {
        b[i] = -s.tapes[i].run(z);
        s.tapes[i].grad((k, g) => { if (k < n) L[i * n + k] += g; else if (k < 2 * n) D[i * n + k - n] += g; else if (k < 3 * n) U[i * n + k - 2 * n] += g; });
      }
      if (t > 1) {
        const c = C[t - 2], e = d[t - 2];
        for (let i = 0; i < n; i++) for (let k = 0; k < n; k++) { const f = L[i * n + k]; if (f !== 0) { b[i] -= f * e[k]; for (let j = 0; j < n; j++) D[i * n + j] -= f * c[k * n + j]; } }
      }
      const p = LA.lu(D, n);
      if (!p) return null;
      C[t - 1] = LA.back(D, p, U, n, n); d[t - 1] = LA.back(D, p, b, n, 1);
    }
    for (let t = T - 1; t >= 1; t--) { const c = C[t - 1], x = d[t - 1], next = d[t]; for (let i = 0; i < n; i++) for (let k = 0; k < n; k++) x[i] -= c[i * n + k] * next[k]; }
    let step = 1, trial, value;
    do {
      trial = y.slice();
      for (let t = 1; t <= T; t++) for (let i = 0; i < n; i++) trial[t * n + i] += step * d[t - 1][i];
      value = residual(trial); step /= 2;
    } while (!(value < size) && step > 1e-4 && size > 1e-9);
    if (!(value < size)) return size < 1e-8 ? y : null;
    y.set(trial); size = value;
  }
  return size < 1e-8 ? y : null;
}

Object.assign(Dyn, { LA, Model, Session, Tape, parseExpression, expandMacros, fail, cutTop });
// override：在网页上改过的参数，代替文件中的赋值
Dyn.run = (files, name, defines, note, override) => { const s = new Session(files, name, defines, note); s.override = override || {}; return s.run(); };
Dyn.defines = (options) => Object.fromEntries((options || "").split(/\s+/).filter(Boolean).map((o) => { const m = o.match(/^-D(\w+)(?:=(.*))?$/); if (!m) fail(`看不懂选项 ${o}`, `Cannot read option ${o}`); return [m[1], m[2] === undefined ? 1 : Number(m[2])]; }));
root.Dyn = Dyn;
if (typeof module !== "undefined") module.exports = Dyn;
})(typeof self !== "undefined" ? self : globalThis);
