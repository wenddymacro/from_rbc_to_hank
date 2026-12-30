// ============================================================================
// 《从 RBC 到 HANK：用搭积木的方法学习动态随机一般均衡模型》随书代码 || Code for "From RBC to HANK: Building DSGE Models Block by Block"
// 附录 D 公共服务进入效用 || Appendix D. Public services in utility
// 说明：政府购买与私人消费可以替代，也可以互补 || Description: government purchases may substitute for or complement private consumption
// 运行：dynare alt_publicgood || Run: dynare alt_publicgood
// 选项：-DTHG=-0.3，负值表示互补 || Option: -DTHG=-0.3, a negative value means complements
// 需要同一文件夹中的 ch04_wages.mod 与 alt_shocks.mod || Needs in the same folder: ch04_wages.mod and alt_shocks.mod
// 结果：脉冲响应在 oo_.irfs，稳态在 oo_.steady_state || Results: impulse responses in oo_.irfs, steady state in oo_.steady_state
// 作者：许文立，澳门城市大学金融学院，wlxu@cityu.edu.mo || Author: Wenli Xu, Faculty of Finance, City University of Macau, wlxu@cityu.edu.mo
// 版本：2026 年 12 月，在 Dynare 7.1 下用 MATLAB R2021a 与 GNU Octave 11 运行通过 || Version: December 2026, run with Dynare 7.1 under MATLAB R2021a and GNU Octave 11
// ============================================================================
@#define CASE = 1
@#ifndef THG
@#define THG = 0.3
@#endif
parameters thg;
thg = @{THG};             // 一单位公共服务折合的私人消费，正为替代，负为互补 || private consumption equivalent of public services; positive: substitutes, negative: complements

@#include "ch04_wages.mod"

model_replace('marginal utility');
  [name='marginal utility']
  lam = exp(z)*(c+thg*g-h*(c(-1)+thg*g(-1)))^(-sigma);
end;

steady_state_model;
  lam  = ((1-h)*(c+thg*g))^(-sigma);
  chi  = (epsw-1)/epsw*lam*w/n^phi;
  f1   = lam*y/(1-beta*theta);
  f2   = mc*f1;
  h1   = lam*w*n/(1-beta*thetaw);
  h2   = chi*n^(1+phi)/(1-beta*thetaw);
end;

@#include "alt_shocks.mod"
