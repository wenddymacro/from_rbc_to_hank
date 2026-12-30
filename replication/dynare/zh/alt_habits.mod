// ============================================================================
// 《从 RBC 到 HANK：用搭积木的方法学习动态随机一般均衡模型》随书代码
// 附录 D 内部习惯与固定参照
// 说明：习惯的参照改为自己上期的消费，或固定的稳态消费
// 运行：dynare alt_habits
// 选项：-DFIXED=1，参照固定的稳态消费
// 需要同一文件夹中的 ch04_wages.mod 与 alt_shocks.mod
// 结果：脉冲响应在 oo_.irfs，稳态在 oo_.steady_state
// 作者：许文立，澳门城市大学金融学院，wlxu@cityu.edu.mo
// 版本：2026 年 12 月，在 Dynare 7.1 下用 MATLAB R2021a 与 GNU Octave 11 运行通过
// ============================================================================
@#define CASE = 1
@#ifndef FIXED
@#define FIXED = 0        // 0：参照自己上期的消费；1：参照固定的稳态消费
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

steady_state_model;       // 边际效用变了，依赖它的量须重算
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
