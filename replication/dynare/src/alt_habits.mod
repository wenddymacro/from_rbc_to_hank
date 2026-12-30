// ============================================================================
// 《从 RBC 到 HANK：用搭积木的方法学习动态随机一般均衡模型》随书代码 || Code for "From RBC to HANK: Building DSGE Models Block by Block"
// 附录 D 内部习惯与固定参照 || Appendix D. Internal habits and a fixed reference level
// 说明：习惯的参照改为自己上期的消费，或固定的稳态消费 || Description: the reference for habits becomes own past consumption or a fixed steady-state level
// 运行：dynare alt_habits || Run: dynare alt_habits
// 选项：-DFIXED=1，参照固定的稳态消费 || Option: -DFIXED=1, the reference is steady-state consumption
// 需要同一文件夹中的 ch04_wages.mod 与 alt_shocks.mod || Needs in the same folder: ch04_wages.mod and alt_shocks.mod
// 结果：脉冲响应在 oo_.irfs，稳态在 oo_.steady_state || Results: impulse responses in oo_.irfs, steady state in oo_.steady_state
// 作者：许文立，澳门城市大学金融学院，wlxu@cityu.edu.mo || Author: Wenli Xu, Faculty of Finance, City University of Macau, wlxu@cityu.edu.mo
// 版本：2026 年 12 月，在 Dynare 7.1 下用 MATLAB R2021a 与 GNU Octave 11 运行通过 || Version: December 2026, run with Dynare 7.1 under MATLAB R2021a and GNU Octave 11
// ============================================================================
@#define CASE = 1
@#ifndef FIXED
@#define FIXED = 0        // 0：参照自己上期的消费；1：参照固定的稳态消费 || 0: own past consumption; 1: fixed steady-state consumption
@#endif
@#if FIXED
parameters css;
@#endif
@#include "ch04_wages.mod"

model_replace('marginal utility');
  [name='marginal utility']
@#if FIXED
  lam = exp(z)*(c-h*css)^(-sigma);
@#else
  lam = exp(z)*(c-h*c(-1))^(-sigma)-beta*h*exp(z(+1))*(c(+1)-h*c)^(-sigma);
@#endif
end;

steady_state_model;       // 边际效用变了，依赖它的量须重算 || marginal utility changes, so everything that depends on it is recomputed
@#if FIXED
  css  = c;
@#else
  lam  = (1-beta*h)*((1-h)*c)^(-sigma);
@#endif
  chi  = (epsw-1)/epsw*lam*w/n^phi;
  f1   = lam*y/(1-beta*theta);
  f2   = mc*f1;
  h1   = lam*w*n/(1-beta*thetaw);
  h2   = chi*n^(1+phi)/(1-beta*thetaw);
end;

@#include "alt_shocks.mod"
