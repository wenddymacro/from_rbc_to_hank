// 异质性家庭模型的网页求解：hank1_steady.m、hank2_steady.m 的 JavaScript 版本，以及 Dynare 7 的 heterogeneity_* 命令。
// 动态解法与 Dynare 相同：在每个网格点上线性化家庭方程，用“假消息”算法求家庭部门的雅可比矩阵（Auclert 等，2021），再与总量方程合并。
// 数组按（效率，流动资产，非流动资产）排列，最后一维变化最快。
(function (Dyn) {
"use strict";
const { fail, LA } = Dyn, { Mat, Struct, Fun, row } = Dyn.Values;

// ---------------- 两个稳态程序共用的部分 ----------------
function rouwenhorst(rho, sd, n) {
  const p = (1 + rho) / 2;
  let P = [[1]];
  for (let m = 2; m <= n; m++) {
    const Q = Array.from({ length: m }, () => new Array(m).fill(0));
    for (let i = 0; i < m - 1; i++) for (let j = 0; j < m - 1; j++) { Q[i][j] += p * P[i][j]; Q[i][j + 1] += (1 - p) * P[i][j]; Q[i + 1][j] += (1 - p) * P[i][j]; Q[i + 1][j + 1] += p * P[i][j]; }
    for (let i = 1; i < m - 1; i++) for (let j = 0; j < m; j++) Q[i][j] /= 2;
    P = Q;
  }
  const share = [1];
  for (let j = 1; j < n; j++) share.push((share[j - 1] * (n - j)) / j);
  const all = 2 ** (n - 1), e = Float64Array.from({ length: n }, (_, i) => Math.exp((-1 + (2 * i) / (n - 1)) * sd * Math.sqrt(n - 1)));
  const mean = e.reduce((a, x, i) => a + (x * share[i]) / all, 0);
  return { e: e.map((x) => x / mean), P: Float64Array.from(P.flat()) };
}
const dense = (top, n) => Float64Array.from({ length: n }, (_, i) => 0.25 * Math.pow((top + 0.25) / 0.25, i / (n - 1)) - 0.25);   // 靠近零处较密
const powers = (s) => (s === 2 ? { mu: (c) => 1 / (c * c), inv: (v) => 1 / Math.sqrt(v) } : { mu: (c) => Math.pow(c, -s), inv: (v) => Math.pow(v, -1 / s) });
function overChain(P, x, ne) {     // 对下一期效率取期望
  const k = x.length / ne, out = new Float64Array(x.length);
  for (let i = 0; i < ne; i++) for (let j = 0; j < ne; j++) { const p = P[i * ne + j], a = i * k, b = j * k; if (p) for (let m = 0; m < k; m++) out[a + m] += p * x[b + m]; }
  return out;
}
function locate(x, grid) {         // 所在区间与右端点的权重
  const n = grid.length, at = new Int32Array(x.length), w = new Float64Array(x.length);
  for (let k = 0; k < x.length; k++) {
    let lo = 0, hi = n - 1;
    while (hi - lo > 1) { const m = (lo + hi) >> 1; if (x[k] >= grid[m]) lo = m; else hi = m; }
    at[k] = lo; w[k] = (x[k] - grid[lo]) / (grid[lo + 1] - grid[lo]);
  }
  return { at, w };
}
class Lottery {                    // 直方图法：资产选择按权重分到相邻节点
  constructor(ne, grids, choices) {
    this.ne = ne; this.k = grids.reduce((a, g) => a * g.length, 1); this.n = ne * this.k; this.dims = grids.length;
    this.places = grids.map((g, d) => locate(choices[d], g));
    this.strides = grids.map((_, d) => grids.slice(d + 1).reduce((a, g) => a * g.length, 1));
    this.gaps = grids.map((g, d) => Float64Array.from(this.places[d].at, (i) => 1 / (g[i + 1] - g[i])));
    const c = (this.corners = 1 << this.dims), N = this.n;
    this.to = new Int32Array(N * c); this.weight = new Float64Array(N * c); this.slope = Array.from({ length: this.dims }, () => new Float64Array(N * c));
    for (let e = 0, g = 0; e < ne; e++) for (let m = 0; m < this.k; m++, g++) for (let q = 0; q < c; q++) {
      let to = e * this.k, w = 1;
      const part = [], change = [];
      for (let d = 0; d < this.dims; d++) { const up = (q >> d) & 1, p = this.places[d]; to += (p.at[g] + up) * this.strides[d]; part.push(up ? p.w[g] : 1 - p.w[g]); change.push(up ? this.gaps[d][g] : -this.gaps[d][g]); w *= part[d]; }
      this.to[g * c + q] = to; this.weight[g * c + q] = w;
      for (let d = 0; d < this.dims; d++) this.slope[d][g * c + q] = part.reduce((a, x, k) => a * (k === d ? change[k] : x), 1);
    }
  }
  push(D) { const { to, weight, corners: c, n } = this, out = new Float64Array(n); for (let g = 0, k = 0; g < n; g++) { const d = D[g]; for (let q = 0; q < c; q++, k++) out[to[k]] += d * weight[k]; } return out; }
  pull(x) { const { to, weight, corners: c, n } = this, out = new Float64Array(n); for (let g = 0, k = 0; g < n; g++) { let s = 0; for (let q = 0; q < c; q++, k++) s += x[to[k]] * weight[k]; out[g] = s; } return out; }
}
const turned = (P, ne) => LA.transpose(P, ne, ne);
function stationary(lottery, P, start) {
  const back = turned(P, lottery.ne);
  let D = start;
  for (let it = 0; it < 200000; it++) {
    const next = overChain(back, lottery.push(D), lottery.ne);
    let gap = 0;
    if (it % 20 === 0) for (let i = 0; i < next.length; i++) gap = Math.max(gap, Math.abs(next[i] - D[i]));
    D = next;
    if (it % 20 === 0 && gap < 1e-16) break;
  }
  const sum = D.reduce((a, b) => a + b, 0);
  return D.map((x) => x / sum);
}
const dot = (a, b) => { let s = 0; for (let i = 0; i < a.length; i++) s += a[i] * b[i]; return s; };
function secant(first, assets) {   // 对 log(1-贴现因子×回报) 用割线法，使资产总量的对数差为零
  let [a, b] = first, fa = NaN;
  for (let it = 1; it <= 40; it++) {
    const fb = assets(b, it);
    if (!Number.isFinite(fb)) break;
    if (Math.abs(fb) < 1e-9 && it > 3) return;
    const step = it === 1 ? 0.6 * fb : (-fb * (b - a)) / (fb - fa);
    [a, b, fa] = [b, b + Math.max(Math.min(step, 0.5), -0.5), fb];
  }
  fail("家庭贴现因子没有收敛，请检查收入风险与资产目标", "The household discount factor did not converge; check income risk and the wealth target");
}
function aggregates(p) {
  const R = 1 / p.beta, mc = (p.eps - 1) / p.eps, n = p.nss, rk = R - 1 + p.delta, k = n * Math.pow((p.alpha * mc) / rk, 1 / (1 - p.alpha)), y = Math.pow(k, p.alpha) * Math.pow(n, 1 - p.alpha);
  const x = p.delta * k, g = p.gy * y, w = ((1 - p.alpha) * mc * y) / n, d = y - w * n - x, W = p.wy * y, share = (W * (R - 1)) / d;
  return { R, mc, n, rk, k, y, x, g, c: y - x - g, w, d, W, share, Z: w * n - g + (1 - share) * d };
}
function common(p, s, lamu) {      // 两个模型相同的总量稳态与反推的参数
  const { R, mc, n, rk, k, y, x, g, w, d, W, share, Z } = s, chi = (((p.epsw - 1) / p.epsw) * lamu * w) / Math.pow(n, p.phi);
  return {
    par: { share, betah: s.betah, rnss: R, yss: y, gss: g, tss: g, chi },
    agg: { y, x, n, nd: n, k, w, rk, rr: R, rn: R, a: 0, g, z: 0, q: 1, mc, infl: 1, pstar: 1, dp: 1, f1: y / (1 - p.theta / R), f2: (mc * y) / (1 - p.theta / R), piw: 1, wstar: 1, dw: 1,
      h1: (lamu * w * n) / (1 - p.beta * p.thetaw), h2: (chi * Math.pow(n, 1 + p.phi)) / (1 - p.beta * p.thetaw), lamu, d, v: W, ra: R, inc: Z, b: 0, t: g, tr: 0 },
  };
}
const kept = new Map();            // 稳态用到的参数没有变时不重复计算，只改货币政策等参数时就快得多
const needed = ["alpha", "beta", "chi0", "chi1", "delta", "eps", "epsw", "gy", "nss", "phi", "rhoe", "sde", "sigma", "theta", "thetaw", "wy", "xib"];
const remember = (name, given, make) => { const key = name + JSON.stringify(needed.map((v) => given.o[v] ?? null)); if (!kept.has(key)) { if (kept.size > 4) kept.clear(); kept.set(key, make(Object.fromEntries(Object.entries(given.o).map(([k, v]) => [k, Number(v)])))); } return kept.get(key); };

// ---------------- 一资产模型 ----------------
function oneAsset(p) {
  const s = aggregates(p), { R, Z, W } = s, ne = 7, na = 200, { e, P } = rouwenhorst(p.rhoe, p.sde, ne), N = ne * na, f = powers(p.sigma);
  const a = dense(Math.max(150, (40 * W) / Z), na).map((x) => Z * x), cash = new Float64Array(N);
  let V = new Float64Array(N), ends, ai = new Float64Array(N), ci = new Float64Array(N), D = new Float64Array(N).fill(1 / N), lottery;
  for (let i = 0; i < ne; i++) for (let j = 0; j < na; j++) { cash[i * na + j] = R * a[j] + Z * e[i]; V[i * na + j] = R * f.mu(0.1 * R * a[j] + 0.5 * Z * e[i]); }
  const save = (ends, extra, out) => {   // 由期末资产对应的手头现金反求储蓄；手头现金递增，指针只需前移
    for (let i = 0; i < ne; i++) {
      const at = i * na, last = ends[at + na - 1];
      for (let j = 0, k = 0; j < na; j++) {
        const x = Math.min(cash[at + j] + extra, last);
        if (x <= ends[at]) { out[at + j] = 0; continue; }
        while (k < na - 2 && ends[at + k + 1] < x) k++;
        out[at + j] = a[k] + ((a[k + 1] - a[k]) * (x - ends[at + k])) / (ends[at + k + 1] - ends[at + k]);
      }
    }
    return out;
  };
  secant([Math.log(0.012), Math.log(0.011)], (x, round) => {
    s.betah = (1 - Math.exp(x)) / R;
    const tol = round < 4 ? 1e-8 : 1e-11;
    for (let it = 1, before = NaN; it <= 20000; it++) {
      ends = overChain(P, V, ne);
      for (let i = 0; i < ne; i++) for (let j = 0; j < na; j++) ends[i * na + j] = f.inv(s.betah * ends[i * na + j]) + a[j];
      save(ends, 0, ai);
      const step = new Float64Array(N); let gap = 0;
      for (let g = 0; g < N; g++) { ci[g] = cash[g] - ai[g]; step[g] = Math.log((R * f.mu(ci[g])) / V[g]); gap = Math.max(gap, Math.abs(step[g])); }
      let jump = 0;
      if (it % 25 === 0 && gap > 10 * tol) { jump = Math.min(gap / before, 0.995); jump /= 1 - jump; }
      for (let g = 0; g < N; g++) V[g] *= Math.exp(step[g] * (1 + jump));
      before = gap;
      if (gap < tol) break;
      if (!Number.isFinite(gap)) return NaN;
    }
    lottery = new Lottery(ne, [a], [ai]); D = stationary(lottery, P, D);
    return Math.log(dot(D, ai) / W);
  });
  const mui = ci.map((c, g) => e[(g / na) | 0] * f.mu(c)), lamu = dot(D, mui), dm = 1e-6 * Z, more = save(ends, dm, new Float64Array(N)), mpc = ci.map((c, g) => (cash[g] + dm - more[g] - c) / dm);
  const { par, agg } = common(p, s, lamu);
  Object.assign(agg, { c: s.c, atot: W });
  const bound = ai.reduce((x, v, g) => x + (v <= 1e-12 ? D[g] : 0), 0);
  return { par, agg, note: `beta_h = ${s.betah.toFixed(6)}, A/Y = ${(W / s.y).toFixed(2)}, MPC = ${dot(D, mpc).toFixed(3)}, constrained = ${(100 * bound).toFixed(1)}%`,
    house: { e, P, states: ["ai"], grids: [a], values: { ci, ai, Va: V, mui }, D, lottery, mpc, unit: s.y } };
}

// ---------------- 两资产模型 ----------------
function twoAsset(p) {
  const s = aggregates(p), { R, Z, W } = s, Rb = R - p.xib, ne = 3, nb = 40, na = 50, { e, P } = rouwenhorst(p.rhoe, p.sde, ne), N = ne * nb * na, f = powers(p.sigma), { chi1, chi0 } = p;
  const gb = dense(Math.max(50, (4 * W) / Z), nb), ga = dense(Math.max(400, (120 * W) / Z), na), gm = dense(1, 40).reverse();
  const room = ga.map((x) => R * x + chi0), marg = new Float64Array(na * na), zeros = new Float64Array(gm.length), ones = new Float64Array(nb).fill(1);
  for (let j = 0; j < na; j++) for (let k = 0; k < na; k++) marg[j * na + k] = (chi1 * (ga[j] - R * ga[k])) / room[k];     // 调整 a 的边际成本：下期 a 为行，本期 a 为列
  const V = { a: new Float64Array(N), b: new Float64Array(N) };
  for (let g = 0; g < N; g++) { const A = ga[g % na], B = gb[((g / na) | 0) % nb]; V.a[g] = 1 / (0.6 + 1.1 * B + A); V.b[g] = 1 / (0.5 + B + 1.2 * A); }

  // 由“边际价值之比 = 1 + 边际调整成本”求下期 a，再求消费与本期 b
  const invert = (ratio, Wb, scale, next, gift, nn) => {
    const a1 = new Float64Array(ne * nn * na), b0 = new Float64Array(ne * nn * na);
    for (let i = 0; i < ne; i++) for (let j = 0; j < nn; j++) {
      const at = (i * nn + j) * na;
      for (let k = 0, m = 0; k < na; k++) {
        while (m < na - 2 && ratio[at + m + 1] - 1 - marg[(m + 1) * na + k] > 0) m++;
        const lo = ratio[at + m] - 1 - marg[m * na + k], hi = ratio[at + m + 1] - 1 - marg[(m + 1) * na + k], w = Math.min(Math.max(lo / (lo - hi), 0), 1);
        const x = (1 - w) * ga[m] + w * ga[m + 1], z = (x - R * ga[k]) / room[k];
        a1[at + k] = x;
        b0[at + k] = (f.inv(scale[j] * ((1 - w) * Wb[at + m] + w * Wb[at + m + 1])) + x + (chi1 / 2) * z * z * room[k] + next[j] - e[i] - R * ga[k] - gift) / Rb;
      }
    }
    return [a1, b0];
  };
  const step = (V, betah, gift) => {     // 向后一步：返回新的边际价值与各项选择
    const Wa = overChain(P, V.a, ne).map((x) => betah * x), Wb = overChain(P, V.b, ne).map((x) => betah * x), nm = gm.length;
    const [a1, b1] = invert(Wa.map((x, g) => x / Wb[g]), Wb, ones, gb, gift, nb);
    const rm = new Float64Array(ne * nm * na), wm = new Float64Array(ne * nm * na), scale = gm.map((m) => 1 + m);
    for (let i = 0; i < ne; i++) for (let j = 0; j < nm; j++) for (let k = 0; k < na; k++) { const g = i * nb * na + k, h = (i * nm + j) * na + k; rm[h] = Wa[g] / Wb[g] / scale[j]; wm[h] = Wb[g]; }
    const [a0, b0] = invert(rm, wm, scale, zeros, gift, nm);
    const out = { c: new Float64Array(N), a: new Float64Array(N), b: new Float64Array(N), fee: new Float64Array(N), Va: new Float64Array(N), Vb: new Float64Array(N) };
    for (let i = 0; i < ne; i++) for (let k = 0; k < na; k++) for (let j = 0, m = 0, h = 0; j < nb; j++) {
      const g = (i * nb + j) * na + k, x = gb[j], A = ga[k];
      const place = (b, q, n) => { while (q < n - 2 && b[(i * n + q + 1) * na + k] <= x + 1e-15) q++; return q; };
      const at = (v, n, q, w) => (1 - w) * v[(i * n + q) * na + k] + w * v[(i * n + q + 1) * na + k];
      const weight = (b, n, q) => { const l = b[(i * n + q) * na + k]; return Math.min(Math.max((x - l) / (b[(i * n + q + 1) * na + k] - l), 0), 1); };
      m = place(b1, m, nb);
      const w = weight(b1, nb, m);
      let bi = (1 - w) * gb[m] + w * gb[m + 1], ai = at(a1, nb, m, w);
      if (bi <= 0) { h = place(b0, h, nm); bi = 0; ai = at(a0, nm, h, weight(b0, nm, h)); }
      const z = (ai - R * A) / room[k], fee = (chi1 / 2) * z * z * room[k], c = e[i] + Rb * x + R * A + gift - bi - ai - fee, u = f.mu(c);
      out.c[g] = c; out.a[g] = ai; out.b[g] = bi; out.fee[g] = fee; out.Va[g] = (R + R * chi1 * (z + (z * z) / 2)) * u; out.Vb[g] = Rb * u;
    }
    return out;
  };
  let now, D = new Float64Array(N), lottery;
  for (let i = 0; i < ne; i++) D[i * nb * na] = 1 / ne;
  secant([Math.log(0.015), Math.log(0.0145)], (x, round) => {
    s.betah = (1 - Math.exp(x)) / R;
    const tol = round < 4 ? 1e-7 : 1e-10;
    for (let it = 1, before = NaN; it <= 20000; it++) {
      now = step(V, s.betah, 0);
      let gap = 0, jump = 0;
      for (let g = 0; g < N; g++) gap = Math.max(gap, Math.abs(Math.log(now.Va[g] / V.a[g])), Math.abs(Math.log(now.Vb[g] / V.b[g])));
      if (it % 40 === 0 && gap > 10 * tol) { jump = Math.min(gap / before, 0.98); jump /= 1 - jump; }
      if (jump) for (let g = 0; g < N; g++) { V.a[g] *= Math.pow(now.Va[g] / V.a[g], 1 + jump); V.b[g] *= Math.pow(now.Vb[g] / V.b[g], 1 + jump); }
      else { V.a.set(now.Va); V.b.set(now.Vb); }
      before = gap;
      if (gap < tol) break;
      if (!Number.isFinite(gap)) return NaN;
    }
    lottery = new Lottery(ne, [gb, ga], [now.b, now.a]); D = stationary(lottery, P, D);
    return Math.log((dot(D, now.a) + dot(D, now.b)) / (W / Z));
  });
  const dm = 1e-6, after = step(V, s.betah, dm), mpc = now.c.map((c, g) => (after.c[g] - c) / dm);
  const kind = now.b.map((b, g) => (b > 1e-9 ? 2 : ga[g % na] > 0.01 ? 1 : 0)), share = [0, 0, 0], spend = [0, 0, 0];
  for (let g = 0; g < N; g++) { share[kind[g]] += D[g]; spend[kind[g]] += D[g] * mpc[g]; }
  const mean = spend.map((x, i) => x / share[i]), liq = Z * dot(D, now.b), cost = Z * dot(D, now.fee), C = Z * dot(D, now.c), ci = now.c.map((c) => Z * c), u = ci.map(f.mu), mui = u.map((x, g) => x * e[(g / (nb * na)) | 0]), lamu = dot(D, mui);
  const { par, agg } = common(p, s, lamu), scaled = (x) => x.map((v) => Z * v);
  par.piv = chi0 * Z;
  Object.assign(agg, { c: C, rb: Rb, liq, cost, atot: W - liq });
  const respond = (flow) => {      // 各类家庭对预先公布的一串额外收入的消费反应
    const T = flow.length, plan = new Array(T), back = turned(P, ne);
    let W2 = V;
    for (let t = T - 1; t >= 0; t--) { plan[t] = step(W2, s.betah, Math.max(flow[t], 1e-12)); W2 = { a: plan[t].Va, b: plan[t].Vb }; }
    const moves = plan.map((q) => new Lottery(ne, [gb, ga], [q.b, q.a])), out = [];
    for (let j = 0; j < 3; j++) {
      let H = D.map((x, g) => (kind[g] === j ? x / share[j] : 0)), G = H;
      out.push(plan.map((q, t) => { const v = dot(G, q.c) - dot(H, now.c); G = overChain(back, moves[t].push(G), ne); H = overChain(back, lottery.push(H), ne); return v; }));
    }
    return out;
  };
  const line = (x) => `poor HtM ${x[0].toFixed(3)}, wealthy HtM ${x[1].toFixed(3)}, others ${x[2].toFixed(3)}`;
  return { par, agg, share, mpc: mean, respond, Z,
    note: `beta_h = ${s.betah.toFixed(6)}, B/Y = ${(liq / s.y).toFixed(3)}, A/Y = ${((W - liq) / s.y).toFixed(2)}, MPC = ${dot(D, mpc).toFixed(3)}\nshare  ${line(share)}\nMPC    ${line(mean)}`,
    house: { e, P, states: ["bi", "ai"], grids: [scaled(gb), scaled(ga)], D, lottery: new Lottery(ne, [scaled(gb), scaled(ga)], [scaled(now.b), scaled(now.a)]), mpc, unit: s.y,
      values: { ci, ai: scaled(now.a), bi: scaled(now.b), feei: scaled(now.fee), Va: ci.map((_, g) => (now.Va[g] / f.mu(now.c[g])) * u[g]), Vb: u.map((x) => Rb * x), mui } } };
}

const packed = (r) => { const ss = new Struct({ agg: new Struct(r.agg) }); ss.house = r.house; ss.note = r.note; return ss; };
Dyn.extra.hank1_steady = (given) => { const r = remember("1", given, oneAsset); return [packed(r), new Struct(r.par)]; };
Dyn.extra.hank2_steady = (given) => {
  const r = remember("2", given, twoAsset);
  const more = new Struct({ Z: r.Z, share: row(r.share), mpc: row(r.mpc), respond: new Fun((flow) => { const m = r.respond(flow.d.map(Number)), T = m[0].length, out = new Mat(3, T); m.forEach((x, i) => x.forEach((v, t) => { out.d[t * 3 + i] = v; })); return out; }) });
  return [packed(r), new Struct(r.par), more];
};

// ---------------- heterogeneity_* 命令 ----------------
Dyn.heterogeneity = (s, step, where) => {
  if (step.kind === "heterogeneity_load_steady_state") return load(s, step, where);
  if (!s.house) fail(`${where}：请先用 heterogeneity_load_steady_state 载入稳态`, `${where}: load a steady state with heterogeneity_load_steady_state first`);
  if (step.kind === "heterogeneity_solve") { s.note("household"); s.het = solve(s, Number(step.options.truncation_horizon || 300)); return undefined; }
  if (step.kind === "heterogeneity_simulate") return simulate(s, step, where);
  return fail(`${where}：网页版不支持 ${step.kind}`, `${where}: ${step.kind} is not available in the web version`);
};

function load(s, step, where) {
  const ss = s.matlab.lookup(step.options.variable), m = s.model;
  if (!ss?.house) fail(`${where}：没有找到稳态 ${step.options.variable}`, `${where}: steady state ${step.options.variable} not found`);
  if (ss.note) s.result.log.push(...ss.note.split("\n"));
  m.endo.forEach((v, i) => { if (!(v in ss.o.agg.o)) fail(`${where}：稳态中没有 ${v}`, `${where}: ${v} is missing from the steady state`); s.steady[i] = ss.o.agg.o[v]; });
  s.house = ss.house;
  s.sumSteady = Float64Array.from(s.sums, (v) => dot(ss.house.D, ss.house.values[v]));
  const z = s.fill(new Float64Array(s.at.size)), n = s.n;
  for (let l = 0; l < 3; l++) z.set(s.steady, l * n);
  z.set(s.sumSteady, s.at.sum);
  const gap = s.tapes.map((t, i) => [Math.abs(t.run(z)), m.equations[i].name]).sort((a, b) => b[0] - a[0]);
  const limit = Number(step.options.tolf || 1e-6);
  if (!(gap[0][0] <= limit)) fail(`${where}：总量方程的稳态残差过大：${gap.filter((g) => !(g[0] <= limit)).slice(0, 4).map((g) => `${g[1]}（${g[0].toExponential(1)}）`).join("、")}`, `${where}: residuals of the aggregate equations are too large: ${gap.filter((g) => !(g[0] <= limit)).slice(0, 4).map((g) => `${g[1]} (${g[0].toExponential(1)})`).join(", ")}`);
  s.done = true;
  const h = s.house, grid = h.grids[h.grids.length - 1], k = grid.length, wealth = new Float64Array(k), mpc = new Float64Array(k);
  h.D.forEach((d, g) => { wealth[g % k] += d; mpc[g % k] += d * h.mpc[g]; });
  s.result.households = { grid: Array.from(grid, (x) => x / h.unit), mass: Array.from(wealth), mpc: Array.from(mpc, (x, i) => (wealth[i] > 1e-12 ? x / wealth[i] : null)) };
}

function solve(s, T) {
  const m = s.model, h = s.house, own_par = JSON.stringify(m.hetEquations.map((e) => [e.tree, e.bound])), par0 = m.params.filter((v) => new RegExp(`\\b${v}\\b`).test(own_par)).map((v) => s.param[s.index.par.get(v)]), key = JSON.stringify([T, own_par, par0, s.sums]);
  if (h.solved?.key === key) return h.solved;
  const { D, P, lottery } = h, ne = h.e.length, N = D.length, K = N / ne, own = m.hetEndo, nh = own.length, { endo, exo, par } = s.index;
  if (m.hetEquations.length !== nh) fail(`家庭方程 ${m.hetEquations.length} 个，个体变量 ${nh} 个，两者应当相等`, `There are ${m.hetEquations.length} household equations and ${nh} household variables; the numbers must agree`);
  // 自变量：当期、滞后、超前的个体变量，个体效率，总量，参数
  const inputs = [], base = 3 * nh + 1, slotOf = (e) => {
    const slot = (v, lead) => {
      const i = own.indexOf(v);
      if (i >= 0) return (lead === 0 ? 0 : lead < 0 ? nh : 2 * nh) + i;
      if (m.hetExo.includes(v)) return 3 * nh;
      if (par.has(v)) return base + 100 + par.get(v);
      if (!endo.has(v) && !exo.has(v)) fail(`${e.where}：没有声明 ${v}`, `${e.where}: ${v} is not declared`);
      if (lead !== 0) fail(`${e.where}：网页版的家庭方程只能含当期的总量变量`, `${e.where}: only current aggregate variables are supported in household equations`);
      let k = inputs.indexOf(v);
      if (k < 0) k = inputs.push(v) - 1;
      return base + k;
    };
    slot.active = base + 100;
    return slot;
  };
  const tapes = m.hetEquations.map((e) => new Dyn.Tape(m.unfold(e.tree), slotOf(e))), nu = inputs.length;
  const z = new Float64Array(base + 100 + s.param.length);
  z.set(s.param, base + 100);
  inputs.forEach((v, k) => { z[base + k] = endo.has(v) ? s.steady[endo.get(v)] : 0; });
  const states = h.states.map((v) => own.indexOf(v)), values = own.map((v) => h.values[v]);
  if (values.some((v) => !v)) fail(`稳态程序没有给出 ${own.filter((v) => !h.values[v]).join("、")}`, `The steady-state program does not provide ${own.filter((v) => !h.values[v]).join(", ")}`);
  const bounds = m.hetEquations.map((e) => (e.bound ? own.indexOf(e.bound[0]) : -1));
  // 下期个体变量的期望，及其对期末资产的导数
  const slopes = values.map((v) => { const x = overChain(P, v, ne); return { mean: lottery.pull(x), by: lottery.slope.map((w) => { const out = new Float64Array(N); for (let g = 0, k = 0; g < N; g++) { let a = 0; for (let q = 0; q < lottery.corners; q++, k++) a += x[lottery.to[k]] * w[k]; out[g] = a; } return out; }) }; });
  const used = new Set();
  const F0 = new Float64Array(nh * nh), F1 = new Float64Array(nh * nh), FU = new Float64Array(nh * nu), leads = [];
  const ahead = [], direct = [];   // 每个节点：对下期期望的反应、对本期总量的反应
  const strides = lottery.strides;
  for (let pass = 0; pass < 2; pass++) for (let g = 0; g < N; g++) {
    if (pass === 0 && g) break;    // 第一遍只找出哪些变量带超前项
    const e = (g / K) | 0;
    own.forEach((_, i) => { z[i] = values[i][g]; z[nh + i] = 0; z[2 * nh + i] = slopes[i].mean[g]; });
    states.forEach((i, d) => { z[nh + i] = h.grids[d][((g % K) / strides[d] | 0) % h.grids[d].length]; });
    z[3 * nh] = h.e[e];
    F0.fill(0); F1.fill(0); FU.fill(0);
    tapes.forEach((t, r) => {
      const v = t.run(z), b = bounds[r];
      t.grad((k, x) => { if (k < nh) F0[r * nh + k] += x; else if (k >= 2 * nh && k < 3 * nh) { F1[r * nh + k - 2 * nh] += x; used.add(k - 2 * nh); } else if (k >= base) FU[r * nu + k - base] += x; });
      if (b >= 0 && pass && z[b] < v) { for (let k = 0; k < nh; k++) { F0[r * nh + k] = k === b ? 1 : 0; F1[r * nh + k] = 0; } for (let k = 0; k < nu; k++) FU[r * nu + k] = 0; }   // 约束起作用
    });
    if (!pass) { leads.push(...used); continue; }
    for (let r = 0; r < nh; r++) for (const l of leads) { const x = F1[r * nh + l]; if (x) states.forEach((i, d) => { F0[r * nh + i] += x * slopes[l].by[d][g]; }); }
    const right = new Float64Array(nh * (leads.length + nu)), w = leads.length + nu;
    for (let r = 0; r < nh; r++) { leads.forEach((l, k) => { right[r * w + k] = -F1[r * nh + l]; }); for (let k = 0; k < nu; k++) right[r * w + leads.length + k] = -FU[r * nu + k]; }
    const x = LA.solve(F0, right, nh, w);
    if (!x) fail("某个网格点上的家庭方程无法求解，请检查家庭方程", "The household equations cannot be solved at one of the grid points; check them");
    ahead.push(x);
  }
  const nl = leads.length, w = nl + nu, outs = s.sums.map((v) => own.indexOf(v)), no = outs.length;
  // 向后迭代：第 j 步是 j 期之后的总量变动对当期选择的作用
  let lead = Array.from({ length: nl * nu }, () => new Float64Array(N));
  const instant = Array.from({ length: no * nu }, () => new Float64Array(T)), news = [];
  for (let j = 0; j < T; j++) {
    const expect = j ? lead.map((x) => lottery.pull(overChain(P, x, ne))) : null, next = lead.map(() => new Float64Array(N)), moved = Array.from({ length: nu }, () => new Float64Array(N));
    for (let u = 0; u < nu; u++) {
      const act = (i, g) => { const x = ahead[g]; if (!j) return x[i * w + nl + u]; let v = 0; for (let l = 0; l < nl; l++) v += x[i * w + l] * expect[l * nu + u][g]; return v; };
      for (let l = 0; l < nl; l++) { const to = next[l * nu + u], i = leads[l]; for (let g = 0; g < N; g++) to[g] = act(i, g); }
      for (let o = 0; o < no; o++) { let v = 0; const i = outs[o]; for (let g = 0; g < N; g++) v += D[g] * act(i, g); instant[o * nu + u][j] = v; }
      const to = moved[u], c = lottery.corners;
      states.forEach((i, d) => { const sl = lottery.slope[d]; for (let g = 0; g < N; g++) { const v = D[g] * act(i, g); if (v) for (let q = 0; q < c; q++) to[lottery.to[g * c + q]] += v * sl[g * c + q]; } });
    }
    lead = next; news.push(moved);
  }
  // 期望策略：t 期之后的平均选择。这些向量近似张成一个低维空间，先求正交基，可省去大部分内积
  const basis = [], coef = [];
  for (let o = 0; o < no; o++) {
    let x = overChain(P, values[outs[o]], ne), size = 0;
    const rows = [];
    for (let t = 0; t < T - 1; t++) {
      if (t) x = overChain(P, lottery.pull(x), ne);
      let mean = 0; for (let g = 0; g < N; g++) mean += x[g]; mean /= N;
      const r = new Float64Array(N); for (let g = 0; g < N; g++) r[g] = x[g] - mean;
      x = r.slice();
      if (!t) size = Math.sqrt(dot(r, r)) || 1;
      const c = new Float64Array(basis.length + 1);
      let b = 0;
      for (; b + 4 <= basis.length; b += 4) {      // 四个一组投影，省去重复读写内存
        const p = basis[b], q = basis[b + 1], u = basis[b + 2], w = basis[b + 3];
        let c0 = 0, c1 = 0, c2 = 0, c3 = 0;
        for (let g = 0; g < N; g++) { const v = r[g]; c0 += p[g] * v; c1 += q[g] * v; c2 += u[g] * v; c3 += w[g] * v; }
        for (let g = 0; g < N; g++) r[g] -= c0 * p[g] + c1 * q[g] + c2 * u[g] + c3 * w[g];
        c[b] = c0; c[b + 1] = c1; c[b + 2] = c2; c[b + 3] = c3;
      }
      for (; b < basis.length; b++) { const q = basis[b], v = dot(q, r); c[b] = v; for (let g = 0; g < N; g++) r[g] -= v * q[g]; }
      const rest = Math.sqrt(dot(r, r));
      if (rest > 1e-9 * size) { c[basis.length] = rest; basis.push(r.map((v) => v / rest)); }
      rows.push(c);
    }
    coef.push(rows);
  }
  const J = [];                    // J[o][u] 为 T×T：第 t 期的总量对第 j 期总量变动的反应
  const inner = news.map((moved) => moved.map((x) => {
    const out = new Float64Array(basis.length); let b = 0;
    for (; b + 4 <= basis.length; b += 4) {
      const p = basis[b], q = basis[b + 1], u = basis[b + 2], w = basis[b + 3];
      let c0 = 0, c1 = 0, c2 = 0, c3 = 0;
      for (let g = 0; g < N; g++) { const v = x[g]; if (v !== 0) { c0 += p[g] * v; c1 += q[g] * v; c2 += u[g] * v; c3 += w[g] * v; } }
      out[b] = c0; out[b + 1] = c1; out[b + 2] = c2; out[b + 3] = c3;
    }
    for (; b < basis.length; b++) out[b] = dot(basis[b], x);
    return out;
  }));
  for (let o = 0; o < no; o++) for (let u = 0; u < nu; u++) {
    const A = new Float64Array(T * T);
    A.set(instant[o * nu + u], 0);
    for (let t = 1; t < T; t++) { const c = coef[o][t - 1]; for (let j = 0; j < T; j++) { const y = inner[j][u]; let v = 0; for (let b = 0; b < c.length && b < y.length; b++) v += c[b] * y[b]; A[t * T + j] = v + (j ? A[(t - 1) * T + j - 1] : 0); } }
    J.push(A);
  }
  return (h.solved = { key, T, J, inputs, no, nu, rank: basis.length });
}

// 若把家庭总和当作外生路径，剩下的总量方程没有唯一解。因此先用一个简单的前瞻方程代替家庭部门：
//   O_t = κ·O_{t+1} + A·U_t + B·U_{t+1}
// A、B 取自家庭部门的雅可比矩阵。代替后的模型用一阶解法求解，家庭部门与它的差额 rest 再精确补上，因此 κ 的取值不影响结果。
function proxy(s) {
  const { T, J, inputs, no, nu } = s.het, { n, q } = s, jac = s.jacobian(), N = n + no, mid = 40, row = inputs.map((v) => s.index.endo.get(v) ?? -1);
  let problem;
  for (const kappa of [0.95, 0.9, 0.98, 0.8, 0.6, 0]) {
    const big = { lag: new Float64Array(N * N), now: new Float64Array(N * N), lead: new Float64Array(N * N), exo: new Float64Array(N * q) }, rest = [];
    for (let i = 0; i < n; i++) {
      for (const k of ["lag", "now", "lead"]) big[k].set(jac[k].subarray(i * n, (i + 1) * n), i * N);
      big.now.set(jac.sum.subarray(i * no, (i + 1) * no), i * N + n); big.exo.set(jac.exo.subarray(i * q, (i + 1) * q), i * q);
    }
    for (let o = 0; o < no; o++) {
      const r = n + o;
      big.now[r * N + r] = 1; big.lead[r * N + r] = -kappa;
      for (let u = 0; u < nu; u++) {
        const X = J[o * nu + u], at = (t, j) => X[t * T + j], a = row[u] < 0 ? 0 : at(mid, mid) - kappa * at(mid + 1, mid), b = row[u] < 0 ? 0 : at(mid, mid + 1) - kappa * at(mid + 1, mid + 1), left = X.slice();
        if (row[u] >= 0) { big.now[r * N + row[u]] -= a; big.lead[r * N + row[u]] -= b; }
        for (let t = 0; t < T; t++) for (let j = t, w = a; j < T; j++) { left[t * T + j] -= w; w = j === t ? kappa * w + b : kappa * w; }
        rest.push(left);
      }
    }
    try {
      const { G, H, M, p, F } = s.decision(big, N), add = new Float64Array(N * no);
      add.set(jac.sum);
      return { G, H, F, n: N, rest, S: LA.back(M, p, add, N, no).map((x) => -x) };
    } catch (e) { problem = problem || e; }
  }
  throw problem;
}

function simulate(s, step, where) {
  const { T, inputs, no, nu } = s.het, { q, model: m } = s, H0 = Number(step.options.irf || 40), list = step.list.length ? step.list : m.endo;
  const pick = list.map((v) => { if (!s.index.endo.has(v)) fail(`${where}：${v} 不是内生变量`, `${where}: ${v} is not endogenous`); return s.index.endo.get(v); });
  s.note("linear");
  const { G, H, S, F, n, rest } = proxy(s), row = inputs.map((v) => s.index.endo.get(v) ?? -1);
  // 总量对第 j 期家庭总和变动的反应 X[t][j] = X[t-1][j-1] + G^t F^j S
  const fwd = Array.from({ length: no }, (_, o) => { let x = Float64Array.from({ length: n }, (_, i) => S[i * no + o]); const out = [x]; for (let j = 1; j < T; j++) { x = LA.mul(F, x, n, n, 1); out.push(x); } return out; });
  const free = [], A = [];         // 会对个体变量之和作出反应的总量
  for (let u = 0; u < nu; u++) {
    if (row[u] < 0) continue;
    let g = new Float64Array(n); g[row[u]] = 1;
    const back = [g]; for (let t = 1; t < T; t++) { g = LA.mul(g, G, 1, n, n); back.push(g); }
    const parts = fwd.map((f) => { const X = new Float64Array(T * T); for (let t = 0; t < T; t++) for (let j = 0; j < T; j++) X[t * T + j] = dot(back[t], f[j]) + (t && j ? X[(t - 1) * T + j - 1] : 0); return X; });
    if (parts.some((X) => LA.norm(X) > 1e-13)) { free.push(u); A.push(parts); }
  }
  const k = free.length, size = k * T, B = LA.eye(size), use = Array.from({ length: no }, (_, o) => o).filter((o) => A.some((r) => LA.norm(r[o]) > 1e-13));
  for (let a = 0; a < k; a++) for (let b = 0; b < k; b++) for (const o of use) { const C = LA.mul(A[a][o], rest[o * nu + free[b]], T, T, T); for (let t = 0; t < T; t++) for (let j = 0; j < T; j++) B[(a * T + t) * size + b * T + j] -= C[t * T + j]; }
  const lu = B, piv = LA.lu(lu, size);
  if (!piv) fail("家庭部门与总量方程合并后无法求解", "The combined system of households and aggregates cannot be solved");
  m.exo.forEach((name, e) => {
    if (!(s.variance[e] > 0)) return;
    const scale = Math.sqrt(s.variance[e]);
    let x = Float64Array.from({ length: n }, (_, i) => H[i * q + e] * scale);
    const own = []; for (let t = 0; t < T; t++) { own.push(x); x = LA.mul(G, x, n, n, 1); }        // 冲击的直接作用，个体变量之和不变
    const U = inputs.map((v, u) => (row[u] >= 0 ? Float64Array.from(own, (y) => y[row[u]]) : Float64Array.from({ length: T }, (_, t) => (v === name && !t ? scale : 0))));
    const sums = () => Array.from({ length: no }, (_, o) => { const out = new Float64Array(T); for (let u = 0; u < nu; u++) { const y = LA.mul(rest[o * nu + u], U[u], T, T, 1); for (let t = 0; t < T; t++) out[t] += y[t]; } return out; });
    const first = sums(), right = new Float64Array(size);
    for (let a = 0; a < k; a++) for (const o of use) { const y = LA.mul(A[a][o], first[o], T, T, 1); for (let t = 0; t < T; t++) right[a * T + t] += y[t]; }
    const extra = LA.back(lu, piv, right, size, 1);
    for (let a = 0; a < k; a++) for (let t = 0; t < T; t++) U[free[a]][t] += extra[a * T + t];
    if (U.some((x) => { const top = LA.norm(x); return top > 0 && LA.norm(x.slice(-20)) > 0.3 * top; })) fail("Blanchard–Kahn 条件不满足：响应在远期没有回到稳态。常见原因是利率对通胀反应不足，或财政规则不能稳定债务", "Blanchard-Kahn conditions are not satisfied: the responses do not return to the steady state. A common cause is a weak response of the policy rate to inflation, or a fiscal rule that does not stabilise debt");
    const O = sums(), push = new Array(T);
    let v = new Float64Array(n);
    for (let t = T - 1; t >= 0; t--) { v = LA.mul(F, v, n, n, 1); for (let i = 0; i < n; i++) for (let o = 0; o < no; o++) v[i] += S[i * no + o] * O[o][t]; push[t] = v; }
    let y = new Float64Array(n); const rows = pick.map(() => []);
    for (let t = 0; t < H0; t++) { const g = LA.mul(G, y, n, n, 1); y = Float64Array.from(g, (a, i) => a + push[t][i] + (t ? 0 : H[i * q + e] * scale)); pick.forEach((i, r) => rows[r].push(y[i])); }
    list.forEach((name2, r) => { s.irfs[`${name2}_${name}`] = rows[r]; });
  });
  Object.assign(s.result, { kind: "irf", listed: list, horizon: H0, shocks: m.exo.filter((_, e) => s.variance[e] > 0) });
}
if (typeof module !== "undefined") module.exports = Dyn;
})(typeof self !== "undefined" ? self.Dyn : globalThis.Dyn);
