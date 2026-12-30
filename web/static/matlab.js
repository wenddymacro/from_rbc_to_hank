// 一个很小的 MATLAB 解释器，用来执行 .mod 文件中的参数赋值与 verbatim 语句。
// 支持矩阵、字符串、元胞、结构、匿名函数、for/if/while，以及书中用到的函数。
(function (Dyn) {
"use strict";
const { fail, LA } = Dyn;

class Mat {                       // 按列存放；bool 标记逻辑数组
  constructor(r, c, d, bool = false) { this.r = r; this.c = c; this.d = d || new Array(r * c).fill(0); this.bool = bool; }
}
class Cell { constructor(r, c, d) { this.r = r; this.c = c; this.d = d || new Array(r * c).fill(null); } }
class Struct { constructor(o = {}) { this.o = o; } get(k) { return this.o[k]; } }
class Fun { constructor(call) { this.call = call; } }

const isNum = (x) => typeof x === "number" || typeof x === "boolean";
const mat = (x) => (x instanceof Mat ? x : isNum(x) ? new Mat(1, 1, [Number(x)], typeof x === "boolean") : typeof x === "string" ? new Mat(1, x.length, Array.from(x, (c) => c.charCodeAt(0))) : fail("这里需要数值", "A number is expected here"));
const slim = (m) => (m.r === 1 && m.c === 1 ? (m.bool ? !!m.d[0] : m.d[0]) : m);
const row = (list) => slim(new Mat(1, list.length, Array.from(list)));
const column = (list) => slim(new Mat(list.length, 1, Array.from(list)));
const list = (x) => (x instanceof Cell ? x.d : x instanceof Mat ? Array.from(x.d) : [x]);
const truth = (x) => { const d = mat(x).d; return d.length > 0 && d.every((v) => v !== 0); };
const map = (x, f) => { const m = mat(x); return slim(new Mat(m.r, m.c, Array.from(m.d, (v) => f(Number(v))))); };

function each(a, b, f, bool = false) {
  if (isNum(a) && isNum(b)) { const v = f(Number(a), Number(b)); return bool ? !!v : v; }
  const x = mat(a), y = mat(b), r = x.r === 1 ? y.r : x.r, c = x.c === 1 ? y.c : x.c;
  if ((x.r !== 1 && x.r !== r) || (y.r !== 1 && y.r !== r) || (x.c !== 1 && x.c !== c) || (y.c !== 1 && y.c !== c)) fail(`维数不合：${x.r}×${x.c} 与 ${y.r}×${y.c}`, `Sizes do not match: ${x.r}×${x.c} and ${y.r}×${y.c}`);
  const out = new Mat(r, c, new Array(r * c), bool);
  for (let j = 0; j < c; j++) for (let i = 0; i < r; i++) out.d[j * r + i] = Number(f(x.d[(x.c === 1 ? 0 : j) * x.r + (x.r === 1 ? 0 : i)], y.d[(y.c === 1 ? 0 : j) * y.r + (y.r === 1 ? 0 : i)]));
  return slim(out);
}
const transpose = (x) => { if (isNum(x) || typeof x === "string") return x; const out = x instanceof Cell ? new Cell(x.c, x.r) : new Mat(x.c, x.r, null, x.bool); for (let j = 0; j < x.c; j++) for (let i = 0; i < x.r; i++) out.d[i * x.c + j] = x.d[j * x.r + i]; return out; };
function times(a, b) {
  const x = mat(a), y = mat(b);
  if (x.r * x.c === 1 || y.r * y.c === 1) return each(a, b, (p, q) => p * q);
  if (x.c !== y.r) fail(`矩阵相乘的维数不合：${x.r}×${x.c} 与 ${y.r}×${y.c}`, `Inner dimensions must agree: ${x.r}×${x.c} and ${y.r}×${y.c}`);
  const out = new Mat(x.r, y.c);
  for (let j = 0; j < y.c; j++) for (let k = 0; k < x.c; k++) { const v = y.d[j * y.r + k]; for (let i = 0; i < x.r; i++) out.d[j * x.r + i] += x.d[k * x.r + i] * v; }
  return slim(out);
}
function leftDivide(a, b) {
  const x = mat(a), y = mat(b);
  if (x.r * x.c === 1) return each(b, a, (p, q) => p / q);
  if (x.r !== x.c || x.r !== y.r) fail("左除需要方阵", "Left division needs a square matrix");
  const s = LA.solve(Float64Array.from(transpose(x).d), Float64Array.from(mat(transpose(y)).d), x.r, y.c);
  if (!s) fail("矩阵奇异", "The matrix is singular");
  return transpose(new Mat(y.c, x.r, Array.from(s)));
}

const OPS = {
  "+": (a, b) => each(a, b, (p, q) => p + q), "-": (a, b) => each(a, b, (p, q) => p - q), ".*": (a, b) => each(a, b, (p, q) => p * q), "./": (a, b) => each(a, b, (p, q) => p / q),
  ".^": (a, b) => each(a, b, Math.pow), "*": times, "\\": leftDivide,
  "/": (a, b) => (isNum(b) || mat(b).d.length === 1 ? each(a, b, (p, q) => p / q) : transpose(leftDivide(transpose(mat(b)), transpose(mat(a))))),
  "^": (a, b) => (isNum(a) && isNum(b) ? Math.pow(Number(a), Number(b)) : fail("矩阵的幂请用 .^", "Use .^ for elementwise powers")),
  "==": (a, b) => each(a, b, (p, q) => p === q, true), "~=": (a, b) => each(a, b, (p, q) => p !== q, true), "<": (a, b) => each(a, b, (p, q) => p < q, true), ">": (a, b) => each(a, b, (p, q) => p > q, true),
  "<=": (a, b) => each(a, b, (p, q) => p <= q, true), ">=": (a, b) => each(a, b, (p, q) => p >= q, true), "&": (a, b) => each(a, b, (p, q) => !!p && !!q, true), "|": (a, b) => each(a, b, (p, q) => !!p || !!q, true),
};

const along = (f) => (x, dim) => {     // 按列（行向量则按行）归并
  const m = mat(x), byRow = dim === 2 || (dim === undefined && m.r === 1);
  return byRow ? column(Array.from({ length: m.r }, (_, i) => f(Array.from({ length: m.c }, (_, j) => m.d[j * m.r + i])))) : row(Array.from({ length: m.c }, (_, j) => f(m.d.slice(j * m.r, (j + 1) * m.r))));
};
const total = (v) => v.reduce((a, b) => a + Number(b), 0);
const extreme = (pick) => (a, b, dim) => (b === undefined || (b instanceof Mat && !b.d.length) ? along((v) => v.reduce((p, q) => pick(p, q)))(a, dim) : each(a, b, pick));
const shape = (args) => { const v = args.length === 1 && !isNum(args[0]) ? list(args[0]) : args.map(Number); return v.length === 1 ? [v[0], v[0]] : v; };
const text = (x) => (typeof x === "string" ? x : isNum(x) ? String(+Number(x).toPrecision(5)) : x instanceof Mat ? `[${Array.from(x.d.slice(0, 12), (v) => +Number(v).toPrecision(5)).join(" ")}${x.d.length > 12 ? " …" : ""}]` : "…");
function format(pattern, ...args) {
  const values = args.flatMap((a) => (typeof a === "string" ? [a] : list(a)));
  let out = "", k = 0;
  do {
    out += pattern.replace(/\\n/g, "\n").replace(/\\t/g, "\t").replace(/%(%|[-+0 #]*(\d*)(?:\.(\d+))?([dfgeis]))/g, (all, kind, width, digits, type) => {
      if (kind === "%") return "%";
      const v = values[k++];
      if (v === undefined) return "";
      const s = type === "s" ? String(v) : type === "d" || type === "i" ? String(v) : type === "e" ? Number(v).toExponential(digits ? +digits : 6) : type === "f" ? Number(v).toFixed(digits ? +digits : 6) : String(+Number(v).toPrecision(digits ? +digits : 5));
      return s.padStart(+width || 0);
    });
  } while (k > 0 && k < values.length);
  return out;
}
const BUILTIN = {
  exp: (x) => map(x, Math.exp), log: (x) => map(x, Math.log), log10: (x) => map(x, Math.log10), sqrt: (x) => map(x, Math.sqrt), abs: (x) => map(x, Math.abs), floor: (x) => map(x, Math.floor), ceil: (x) => map(x, Math.ceil),
  round: (x) => map(x, (v) => Math.sign(v) * Math.round(Math.abs(v))), sign: (x) => map(x, Math.sign), sin: (x) => map(x, Math.sin), cos: (x) => map(x, Math.cos), tanh: (x) => map(x, Math.tanh),
  mod: (a, b) => each(a, b, (p, q) => p - Math.floor(p / q) * q), sum: along(total), prod: along((v) => v.reduce((a, b) => a * b, 1)), mean: along((v) => total(v) / v.length),
  std: along((v) => { const m = total(v) / v.length; return Math.sqrt(total(v.map((x) => (x - m) ** 2)) / (v.length - 1)); }), any: along((v) => v.some((x) => x !== 0)), all: along((v) => v.every((x) => x !== 0)),
  max: extreme(Math.max), min: extreme(Math.min),
  cumsum: (x) => { const m = mat(x), out = new Mat(m.r, m.c, m.d.map(Number)); if (m.r === 1) for (let j = 1; j < m.c; j++) out.d[j] += out.d[j - 1]; else for (let j = 0; j < m.c; j++) for (let i = 1; i < m.r; i++) out.d[j * m.r + i] += out.d[j * m.r + i - 1]; return slim(out); },
  numel: (x) => (x instanceof Cell || x instanceof Mat ? x.d.length : typeof x === "string" ? x.length : 1), length: (x) => (x instanceof Cell || x instanceof Mat ? (x.d.length ? Math.max(x.r, x.c) : 0) : typeof x === "string" ? x.length : 1),
  size: (x, k) => { const s = x instanceof Cell || x instanceof Mat ? [x.r, x.c] : typeof x === "string" ? [1, x.length] : [1, 1]; return k ? s[k - 1] ?? 1 : row(s); },
  isempty: (x) => (x instanceof Cell || x instanceof Mat ? x.d.length === 0 : x === ""), zeros: (...a) => { const [r, c] = a.length ? shape(a) : [1, 1]; return slim(new Mat(r, c)); }, ones: (...a) => { const [r, c] = a.length ? shape(a) : [1, 1]; return slim(new Mat(r, c, new Array(r * c).fill(1))); },
  eye: (n) => { const m = new Mat(n, n); for (let i = 0; i < n; i++) m.d[i * n + i] = 1; return slim(m); }, linspace: (a, b, n = 100) => row(Array.from({ length: n }, (_, i) => a + ((b - a) * i) / (n - 1))),
  repmat: (x, r, c = r) => { const m = mat(x), out = new Mat(m.r * r, m.c * c); for (let j = 0; j < out.c; j++) for (let i = 0; i < out.r; i++) out.d[j * out.r + i] = m.d[(j % m.c) * m.r + (i % m.r)]; return slim(out); },
  reshape: (x, r, c) => { const m = mat(x), k = m.d.length; const empty = (v) => v instanceof Mat && !v.d.length; if (empty(r)) r = k / c; if (empty(c)) c = k / r; if (r * c !== k) fail("reshape 的元素个数不符", "reshape: the number of elements must not change"); return slim(new Mat(r, c, m.d)); },
  find: (x) => { const m = mat(x), at = []; m.d.forEach((v, i) => { if (v) at.push(i + 1); }); return m.r === 1 ? row(at) : column(at); }, isfield: (s, k) => s instanceof Struct && k in s.o, isstruct: (s) => s instanceof Struct, isnan: (x) => map(x, (v) => Number(v !== v)),
  fieldnames: (s) => { const k = Object.keys(s.o); return new Cell(k.length, 1, k); }, struct: (...a) => { const s = new Struct(); for (let i = 0; i < a.length; i += 2) s.o[a[i]] = a[i + 1]; return s; }, cell: (r, c = r) => new Cell(r, c), cellstr: (x) => (x instanceof Cell ? x : new Cell(1, 1, [x])),
  num2cell: (x) => { const m = mat(x); return new Cell(m.r, m.c, m.d.map(Number)); }, cell2struct: (c, names) => new Struct(Object.fromEntries(list(names).map((n, i) => [n, c.d[i]]))),
  strcmp: (a, b) => { const [x, y] = a instanceof Cell ? [a, b] : [b, a]; return x instanceof Cell ? slim(new Mat(x.r, x.c, x.d.map((v) => Number(v === y)), true)) : x === y; }, num2str: (x) => text(x), sprintf: (p, ...a) => format(p, ...a), numbers: null,
  func2str: () => "@", isa: () => false, double: (x) => (typeof x === "string" ? slim(mat(x)) : Number.isFinite(x) ? Number(x) : x), true: () => true, false: () => false, pi: () => Math.PI, Inf: () => Infinity, inf: () => Infinity, NaN: () => NaN, nan: () => NaN, eps: () => 2 ** -52,
  fliplr: (x) => { const m = mat(x), out = new Mat(m.r, m.c); for (let j = 0; j < m.c; j++) for (let i = 0; i < m.r; i++) out.d[j * m.r + i] = m.d[(m.c - 1 - j) * m.r + i]; return slim(out); },
};
delete BUILTIN.numbers;

// ---- 词法与语法 ----
const KEY = new Set(["for", "if", "elseif", "else", "end", "while", "break", "continue", "return", "function"]);
function tokenize(source) {
  const out = []; let i = 0; const stack = [];
  const ended = () => { const t = out[out.length - 1]; return t && (t.k === "num" || t.k === "id" || t.k === "str" || (t.k === "key" && t.v === "end" && stack.length) || (t.k === "op" && [")", "]", "}", "'", ".'"].includes(t.v))); };
  while (i < source.length) {
    const c = source[i];
    if (c === " " || c === "\t" || c === "\r") { i++; continue; }
    const gap = i > 0 && /[ \t]/.test(source[i - 1]);
    if (source.startsWith("...", i)) { while (i < source.length && source[i] !== "\n") i++; i++; continue; }
    if (c === "%") { while (i < source.length && source[i] !== "\n") i++; continue; }
    if (c === "\n") { out.push({ k: "op", v: stack[stack.length - 1] === "(" ? " " : "\n", gap, i }); if (stack[stack.length - 1] === "(") out.pop(); i++; continue; }
    const m = /^(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?/.exec(source.slice(i, i + 40));
    if (m && !(m[0].endsWith(".") && /[*/^']/.test(source[i + m[0].length] || ""))) { out.push({ k: "num", v: Number(m[0]), gap, i }); i += m[0].length; continue; }
    if (m) { const s = m[0].slice(0, -1); out.push({ k: "num", v: Number(s), gap, i }); i += s.length; continue; }
    const w = /^[A-Za-z_]\w*/.exec(source.slice(i));
    if (w) { const field = out[out.length - 1]?.v === "." ; out.push({ k: KEY.has(w[0]) && !field ? "key" : "id", v: w[0], gap, i }); i += w[0].length; continue; }
    if (c === "'" && !(ended() && !(gap && (stack[stack.length - 1] === "[" || stack[stack.length - 1] === "{")))) {
      let j = i + 1, s = "";
      while (j < source.length && (source[j] !== "'" || source[j + 1] === "'")) { if (source[j] === "'") j++; s += source[j++]; }
      out.push({ k: "str", v: s, gap, i }); i = j + 1; continue;
    }
    if (c === '"') { const j = source.indexOf('"', i + 1); out.push({ k: "str", v: source.slice(i + 1, j), gap, i }); i = j + 1; continue; }
    const op = [".*", "./", ".^", ".'", "==", "~=", "!=", "<=", ">=", "&&", "||"].find((o) => source.startsWith(o, i)) || c;
    if ("([{".includes(op)) stack.push(op); else if (")]}".includes(op)) stack.pop();
    out.push({ k: "op", v: op === "!=" ? "~=" : op, gap, i }); i += op.length;
  }
  return out;
}

function parse(source, where) {
  const T = tokenize(source); let k = 0;
  const bad = (t) => fail(`${where}：MATLAB 语句看不懂“${t ? t.v : "…"}”：${source.slice(t ? t.i : 0).split("\n")[0].slice(0, 60)}`, `${where}: cannot read the MATLAB statement near "${t ? t.v : "…"}": ${source.slice(t ? t.i : 0).split("\n")[0].slice(0, 60)}`);
  const is = (v, kind = "op") => T[k] && T[k].k === kind && T[k].v === v;
  const need = (v, kind) => { if (!is(v, kind)) bad(T[k]); return T[k++]; };
  const levels = [["||"], ["&&"], ["|"], ["&"], ["==", "~=", "<", ">", "<=", ">="], [":"], ["+", "-"], ["*", "/", ".*", "./", "\\"]];
  const expr = (n = 0, inside = false) => {
    if (n === levels.length) return unary(inside);
    let a = expr(n + 1, inside);
    if (levels[n][0] === ":") {
      if (!is(":")) return a;
      const parts = [a];
      while (is(":")) { k++; parts.push(expr(n + 1, inside)); }
      return parts.length === 2 ? ["range", parts[0], ["num", 1], parts[1]] : ["range", ...parts];
    }
    while (T[k] && T[k].k === "op" && levels[n].includes(T[k].v)) {
      if (inside && (T[k].v === "+" || T[k].v === "-") && T[k].gap && T[k + 1] && !T[k + 1].gap) break;    // [a -b] 是两个元素
      const op = T[k++].v; a = ["bin", op, a, expr(n + 1, inside)];
    }
    return a;
  };
  const unary = (inside) => { if (is("-")) { k++; return ["neg", unary(inside)]; } if (is("+")) { k++; return unary(inside); } if (is("~") || is("!")) { k++; return ["not", unary(inside)]; } return power(inside); };
  const power = (inside) => { let a = post(inside); while (is("^") || is(".^")) { const op = T[k++].v; let s = false; while (is("-")) { k++; s = !s; } let b = post(inside); a = ["bin", op, a, s ? ["neg", b] : b]; } return a; };
  const args = (close) => { const out = []; while (!is(close)) { if (is(":") && T[k + 1]?.k === "op" && [",", close].includes(T[k + 1].v)) { k++; out.push(["all"]); } else out.push(expr()); if (is(",")) k++; else if (!is(close)) bad(T[k]); } k++; return out; };
  const post = (inside) => {
    let a = atom();
    for (;;) {
      const gap = inside && T[k]?.gap;
      if (is("(") && !gap) { k++; a = ["index", a, args(")")]; }
      else if (is("{") && !gap) { k++; a = ["brace", a, args("}")]; }
      else if (is(".") && !gap) { k++; if (is("(")) { k++; const name = expr(); need(")"); a = ["field", a, name]; } else if (T[k]?.k === "id") a = ["field", a, ["str", T[k++].v]]; else bad(T[k]); }
      else if ((is("'") || is(".'")) && !gap) { k++; a = ["quote", a]; }
      else return a;
    }
  };
  const atom = () => {
    const t = T[k++];
    if (!t) bad(t);
    if (t.k === "num") return ["num", t.v];
    if (t.k === "str") return ["str", t.v];
    if (t.k === "id") return ["name", t.v];
    if (t.k === "key" && t.v === "end") return ["end"];
    if (t.v === "(") { const a = expr(); need(")"); return ["paren", a]; }
    if (t.v === "@") {
      if (!is("(")) return ["name", T[k++].v];
      k++; const names = []; while (!is(")")) { names.push(T[k++].v); if (is(",")) k++; } k++;
      return ["lambda", names, expr()];
    }
    if (t.v === "[" || t.v === "{") {
      const close = t.v === "[" ? "]" : "}", rows = [[]];
      while (!is(close)) {
        if (!T[k]) bad(t);
        if (is(";") || is("\n")) { k++; if (rows[rows.length - 1].length) rows.push([]); }
        else if (is(",")) k++;
        else rows[rows.length - 1].push(expr(0, true));
      }
      k++;
      if (!rows[rows.length - 1].length) rows.pop();
      return [t.v === "[" ? "matrix" : "cell", rows];
    }
    return bad(t);
  };
  const separator = () => { while (is(";") || is(",") || is("\n")) k++; };
  const block = (...stops) => { const out = []; for (separator(); T[k] && !(T[k].k === "key" && stops.includes(T[k].v)); separator()) out.push(statement()); if (stops.length && !T[k]) bad(T[k]); return out; };
  const statement = () => {
    const t = T[k];
    if (t.k === "key") {
      k++;
      if (t.v === "for") { const open = is("("); if (open) k++; const name = T[k++].v; need("="); const over = expr(); if (open) need(")"); const body = block("end"); k++; return ["for", name, over, body]; }
      if (t.v === "while") { const test = expr(), body = block("end"); k++; return ["while", test, body]; }
      if (t.v === "if") { const arms = []; let test = expr(); for (;;) { const body = block("elseif", "else", "end"); arms.push([test, body]); const next = T[k++].v; if (next === "end") return ["if", arms]; test = next === "else" ? ["num", 1] : expr(); } }
      if (t.v === "break" || t.v === "continue") return [t.v];
      bad(t);
    }
    if (is("[")) {               // 多个返回值
      let j = k, d = 0;
      do { if (T[j].k === "op") { if ("[({".includes(T[j].v)) d++; if ("])}".includes(T[j].v)) d--; } j++; } while (d && T[j]);
      if (T[j]?.k === "op" && T[j].v === "=") {
        k++; const targets = [];
        while (!is("]")) { if (is(",")) k++; else if (is("~")) { k++; targets.push(null); } else targets.push(post(true)); }
        k += 2; return ["multi", targets, expr()];
      }
    }
    const a = expr();
    if (is("=")) { k++; return ["set", a, expr()]; }
    return ["do", a];
  };
  const program = block();
  if (k < T.length) bad(T[k]);
  return program;
}

// ---- 求值 ----
class Matlab {
  constructor(session) {
    this.space = new Map(); this.session = session; this.known = { ...BUILTIN, ...Dyn.extra };
    const s = session, m = s?.model;
    this.known.set_param_value = (name, v) => { delete s.free[name]; s.param[s.index.par.get(name)] = Number(v); this.space.set(name, v); };
    this.known.get_param_by_name = (name) => s.param[s.index.par.get(name)];
    this.known.disp = (x) => { s.result.log.push(text(x)); }; this.known.fprintf = (p, ...a) => { s.result.log.push(...format(String(p), ...a).trimEnd().split("\n")); };
    if (s) {
      this.space.set("M_", { live: { params: () => column(s.param), param_names: () => new Cell(m.params.length, 1, m.params), endo_names: () => new Cell(m.endo.length, 1, m.endo), exo_names: () => new Cell(m.exo.length, 1, m.exo), endo_nbr: () => m.endo.length, exo_nbr: () => m.exo.length } });
      this.space.set("oo_", { live: {
        steady_state: () => column(s.steady), irfs: () => new Struct(Object.fromEntries(Object.entries(s.irfs).map(([k, v]) => [k, row(v)]))),
        endo_simul: () => { if (!s.path) fail("还没有求解完全预期路径", "The perfect-foresight path has not been computed yet"); return new Mat(m.endo.length, s.path.columns, Array.from(s.path.data)); },
        exo_simul: () => transpose(new Mat(m.exo.length, s.path.columns, Array.from(s.path.exo))),
      } });
    }
  }
  value(source) { const [p] = parse(source, source.trim()); if (p?.[0] !== "do") fail(`这里需要一个表达式：${source}`, `An expression is expected: ${source}`); return this.eval(p[1]); }
  run(source, where) {
    try { this.block(parse(source, where)); }
    catch (e) { if (e instanceof RangeError || e instanceof TypeError) fail(`${where}：MATLAB 语句执行失败（${e.message}）`, `${where}: the MATLAB statements failed (${e.message})`); throw e; }
  }
  block(list) { for (const s of list) { const r = this.step(s); if (r) return r; } }
  step(s) {
    if (s[0] === "do") {
      if (s[1][0] === "name" && !this.space.has(s[1][1]) && !(s[1][1] in this.known) && !this.session?.index.par.has(s[1][1])) fail(`网页版不认识 ${s[1][1]}`, `${s[1][1]} is not available in the web version`);
      this.eval(s[1], 0);
    } else if (s[0] === "set") this.assign(s[1], this.eval(s[2]));
    else if (s[0] === "multi") { const v = this.eval(s[2], s[1].length); const many = Array.isArray(v) ? v : [v]; s[1].forEach((t, i) => { if (t) this.assign(t, many[i]); }); }
    else if (s[0] === "for") {
      const over = this.eval(s[2]), m = over instanceof Cell ? over : mat(over);
      for (let j = 0; j < (m.d.length ? m.c : 0); j++) {
        this.space.set(s[1], m instanceof Cell ? new Cell(m.r, 1, m.d.slice(j * m.r, (j + 1) * m.r)) : slim(new Mat(m.r, 1, m.d.slice(j * m.r, (j + 1) * m.r))));
        if (this.block(s[3]) === "break") break;
      }
    } else if (s[0] === "while") { let n = 0; while (truth(this.eval(s[1]))) { if (++n > 1e6) fail("循环次数太多", "Too many iterations"); if (this.block(s[2]) === "break") break; } }
    else if (s[0] === "if") { for (const [test, body] of s[1]) if (truth(this.eval(test))) return this.block(body); }
    else return s[0];
  }
  lookup(name) {
    if (this.space.has(name)) return this.space.get(name);
    const s = this.session;
    if (s?.index.par.has(name) && Number.isFinite(s.param[s.index.par.get(name)])) return s.param[s.index.par.get(name)];
    return undefined;
  }
  eval(t, want = 1) {
    switch (t[0]) {
      case "num": case "str": return t[1];
      case "paren": return this.eval(t[1]);
      case "name": {
        const v = this.lookup(t[1]);
        if (v !== undefined) return v;
        if (t[1] in this.known) { const f = this.known[t[1]]; return want === "fun" ? new Fun(f) : this.first(f(), want); }
        return fail(`没有定义 ${t[1]}`, `${t[1]} is undefined`);
      }
      case "bin": {
        if (t[1] === "&&") return truth(this.eval(t[2])) && truth(this.eval(t[3]));
        if (t[1] === "||") return truth(this.eval(t[2])) || truth(this.eval(t[3]));
        return OPS[t[1]](this.eval(t[2]), this.eval(t[3]));
      }
      case "neg": return map(this.eval(t[1]), (v) => -v);
      case "not": { const m = mat(this.eval(t[1])); return slim(new Mat(m.r, m.c, m.d.map((v) => Number(!v)), true)); }
      case "quote": return transpose(this.eval(t[1]));
      case "range": { const [a, d, b] = [t[1], t[2], t[3]].map((x) => Number(this.eval(x))), n = Math.max(0, Math.floor((b - a) / d + 1e-10) + 1); return n === 1 ? a : new Mat(1, n, Array.from({ length: n }, (_, i) => a + i * d)); }
      case "end": return fail("end 只能用在下标中", "end is only valid inside an index");
      case "lambda": {
        const seen = new Map(this.space), self = this;
        return new Fun((...a) => { const saved = self.space; self.space = new Map(seen); for (const g of ["M_", "oo_"]) if (saved.has(g)) self.space.set(g, saved.get(g)); t[1].forEach((n, i) => self.space.set(n, a[i])); try { return self.eval(t[2]); } finally { self.space = saved; } });
      }
      case "matrix": return this.matrix(t[1]);
      case "cell": {
        const rows = t[1].map((r) => r.map((x) => this.eval(x))), c = Math.max(0, ...rows.map((r) => r.length)), out = new Cell(rows.length, c);
        rows.forEach((r, i) => r.forEach((v, j) => { out.d[j * rows.length + i] = v; }));
        return out;
      }
      case "field": {
        const s = this.eval(t[1]), name = this.eval(t[2]);
        const v = s?.live ? s.live[name]?.() : s instanceof Struct ? s.o[name] : undefined;
        return v === undefined ? fail(`结构中没有 ${name}`, `Reference to non-existent field ${name}`) : v;
      }
      case "brace": { const c = this.eval(t[1]); if (!(c instanceof Cell)) fail("花括号下标只能用于元胞", "Brace indexing needs a cell array"); const at = this.where(c, t[2]); return c.d[at.list[0]]; }
      case "index": {
        if (t[1][0] === "name" && this.lookup(t[1][1]) === undefined) {
          const f = this.known[t[1][1]];
          if (!f) fail(`网页版没有函数 ${t[1][1]}`, `${t[1][1]} is not available in the web version`);
          return this.first(f(...t[2].map((x) => (x[0] === "name" && !this.lookup(x[1]) && x[1] in this.known && this.known[x[1]].length ? this.eval(x, "fun") : this.eval(x)))), want);
        }
        const v = this.eval(t[1]);
        if (v instanceof Fun) return this.first(v.call(...t[2].map((x) => this.eval(x))), want);
        const m = v instanceof Cell ? v : mat(v), at = this.where(m, t[2]);
        const d = at.list.map((i) => { if (!(i >= 0 && i < m.d.length)) fail("下标超出范围", "Index exceeds the array bounds"); return m.d[i]; });
        if (m instanceof Cell) return new Cell(at.r, at.c, d);
        if (typeof v === "string") return String.fromCharCode(...d);
        return slim(new Mat(at.r, at.c, d, m.bool));
      }
      default: return fail("不支持的语句", "Unsupported statement");
    }
  }
  first(v, want) { return Array.isArray(v) && !(want > 1) ? v[0] : v; }
  matrix(rows) {
    const done = rows.map((r) => {
      const parts = r.map((x) => this.eval(x));
      if (parts.some((p) => typeof p === "string")) return parts.map((p) => (typeof p === "string" ? p : String.fromCharCode(...mat(p).d))).join("");
      const m = parts.map(mat).filter((p) => p.d.length), h = m.length ? m[0].r : 0;
      if (m.some((p) => p.r !== h)) fail("方括号中各部分的行数不同", "Dimensions of the parts in [ ] are not consistent");
      return new Mat(h, m.reduce((a, p) => a + p.c, 0), m.flatMap((p) => p.d.map(Number)));
    });
    if (done.length === 1) return typeof done[0] === "string" ? done[0] : slim(done[0]);
    if (!done.length) return new Mat(0, 0, []);
    const c = done[0].c, h = done.reduce((a, m) => a + m.r, 0), out = new Mat(h, c);
    if (done.some((m) => m.c !== c)) fail("方括号中各行的列数不同", "Rows in [ ] must have the same length");
    let top = 0;
    for (const m of done) { for (let j = 0; j < c; j++) for (let i = 0; i < m.r; i++) out.d[j * h + top + i] = m.d[j * m.r + i]; top += m.r; }
    return slim(out);
  }
  where(m, args) {                // 下标 → 线性位置
    const one = (t, size) => {
      if (t[0] === "all") return Array.from({ length: size }, (_, i) => i);
      const fill = (x) => (Array.isArray(x) ? (x[0] === "end" ? ["num", size] : ["index", "brace"].includes(x[0]) ? x : x.map(fill)) : x);
      const v = this.eval(fill(t)), a = mat(v);
      return a.bool ? a.d.flatMap((x, i) => (x ? [i] : [])) : a.d.map((x) => { if (!(x >= 1) || x !== Math.floor(x)) fail("下标必须是正整数", "Indices must be positive integers"); return x - 1; });
    };
    if (args.length === 1) {
      const at = one(args[0], m.d.length);
      return args[0][0] === "all" || (m.c === 1 && m.r !== 1) ? { r: at.length, c: 1, list: at } : { r: 1, c: at.length, list: at };
    }
    const i = one(args[0], m.r), j = one(args[1], m.c);
    return { r: i.length, c: j.length, list: j.flatMap((c) => i.map((r) => c * m.r + r)), rows: i, cols: j };
  }
  assign(t, v) {
    if (v === undefined) fail("右边没有值", "The right-hand side has no value");
    if (t[0] === "name") {
      const own = this.sets && this.session?.index.par.has(t[1]) && isNum(v);
      if (own) { if (Object.hasOwn(this.session.override, t[1])) v = Number(this.session.override[t[1]]); this.session.free[t[1]] = Number(v); }
      this.space.set(t[1], v);    // 写在 verbatim 之外的赋值同时改变模型参数
      const s = this.session;
      if (this.sets && s?.index.par.has(t[1]) && isNum(v)) { s.param[s.index.par.get(t[1])] = Number(v); s.done = false; }
      return;
    }
    const base = () => { try { return this.eval(t[1]); } catch (e) { if (e instanceof Dyn.ModError) return undefined; throw e; } };
    if (t[0] === "field") {
      let s = base();
      if (!(s instanceof Struct)) { if (s?.live) fail("不能改写 oo_ 与 M_", "oo_ and M_ are read-only here"); s = new Struct(); }
      s.o[this.eval(t[2])] = v;
      return this.assign(t[1], s);
    }
    if (t[0] === "index" || t[0] === "brace") {
      const old = base(), cell = t[0] === "brace" || old instanceof Cell, src = old === undefined ? (cell ? new Cell(0, 0, []) : new Mat(0, 0, [])) : cell ? old : mat(old), at = this.where(src, t[2]);
      let { r, c } = src;
      if (at.rows) { r = Math.max(r, ...at.rows.map((x) => x + 1)); c = Math.max(c, ...at.cols.map((x) => x + 1)); }
      else { const top = Math.max(0, ...at.list.map((x) => x + 1)); if (top > r * c) { if (c === 1 && r > 1) r = top; else { r = 1; c = top; } } }
      const out = cell ? new Cell(r, c) : new Mat(r, c);
      for (let j = 0; j < src.c; j++) for (let i = 0; i < src.r; i++) out.d[j * r + i] = src.d[j * src.r + i];
      const put = t[0] === "brace" ? [v] : cell ? v.d : mat(v).d, places = at.rows ? at.cols.flatMap((x) => at.rows.map((y) => x * r + y)) : at.list;
      if (put.length !== 1 && put.length !== places.length) fail("赋值两边的元素个数不同", "The two sides of the assignment differ in size");
      places.forEach((p, i) => { out.d[p] = put.length === 1 ? put[0] : put[i]; });
      return this.assign(t[1], cell ? out : slim(out));
    }
    fail("等号左边不能赋值", "Cannot assign to the left-hand side");
  }
}

Dyn.Matlab = Matlab;
Dyn.Values = { Mat, Cell, Struct, Fun, mat, slim, row, column };
Dyn.listOf = (x) => Array.from(mat(x).d, Number);
Dyn.plainStruct = (s) => Object.fromEntries(Object.entries(s.o).filter(([, v]) => isNum(v) || v instanceof Mat).map(([k, v]) => [k, isNum(v) ? Number(v) : v.r > 1 && v.c > 1 ? { rows: v.r, columns: v.c, data: v.d.map(Number) } : v.d.map(Number)]));
if (typeof module !== "undefined") module.exports = Dyn;
})(typeof self !== "undefined" ? self.Dyn : globalThis.Dyn);
