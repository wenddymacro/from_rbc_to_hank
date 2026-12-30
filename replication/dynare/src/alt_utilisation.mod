// ============================================================================
// 《从 RBC 到 HANK：用搭积木的方法学习动态随机一般均衡模型》随书代码 || Code for "From RBC to HANK: Building DSGE Models Block by Block"
// 附录 D 利用率通过折旧起作用 || Appendix D. Utilisation that works through depreciation
// 说明：机器用得越多，磨损越快；可与第 4 章的资源成本按比例混合 || Description: running machines harder wears them out faster; can be mixed with the resource cost of Chapter 4
// 运行：dynare alt_utilisation || Run: dynare alt_utilisation
// 选项：-DWDEP=0.5，边际成本中折旧所占的比重 || Option: -DWDEP=0.5, share of depreciation in the marginal cost
// 需要同一文件夹中的 ch04_wages.mod 与 alt_shocks.mod || Needs in the same folder: ch04_wages.mod and alt_shocks.mod
// 结果：脉冲响应在 oo_.irfs，稳态在 oo_.steady_state || Results: impulse responses in oo_.irfs, steady state in oo_.steady_state
// 作者：许文立，澳门城市大学金融学院，wlxu@cityu.edu.mo || Author: Wenli Xu, Faculty of Finance, City University of Macau, wlxu@cityu.edu.mo
// 版本：2026 年 12 月，在 Dynare 7.1 下用 MATLAB R2021a 与 GNU Octave 11 运行通过 || Version: December 2026, run with Dynare 7.1 under MATLAB R2021a and GNU Octave 11
// ============================================================================
@#define CASE = 1
@#ifndef WDEP
@#define WDEP = 1
@#endif
parameters wdep;
wdep = @{WDEP};           // 边际成本中折旧所占的比重，取 0 即回到第 4 章 || share of depreciation in the marginal cost; 0 gives back Chapter 4

@#include "ch04_wages.mod"
var dep;                  // 折旧率 || depreciation rate

model_replace('utilisation');
  [name='utilisation']
  rk = (1-wdep+wdep*q)*a1*(1+psi/(1-psi)*(u-1));
end;
model_replace('utilisation cost');
  [name='utilisation cost']
  au = (1-wdep)*a1*((u-1)+psi/(1-psi)*(u-1)^2/2);
  [name='depreciation rate']
  dep = delta+wdep*a1*((u-1)+psi/(1-psi)*(u-1)^2/2);
end;
model_replace('value of capital');
  [name='value of capital']
  q = beta*lam(+1)/lam*(rk(+1)*u(+1)-au(+1)+(1-dep(+1))*q(+1));
end;
model_replace('capital accumulation');
  [name='capital accumulation']
  k = (1-dep)*k(-1)+exp(zeta)*x*(1-kappa/2*(x/x(-1)-1)^2);
end;

steady_state_model;
  dep = delta;
end;

@#include "alt_shocks.mod"
