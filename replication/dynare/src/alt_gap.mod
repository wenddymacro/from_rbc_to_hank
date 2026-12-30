// ============================================================================
// 《从 RBC 到 HANK：用搭积木的方法学习动态随机一般均衡模型》随书代码 || Code for "From RBC to HANK: Building DSGE Models Block by Block"
// 附录 C 灵活价格对照与产出缺口 || Appendix C. The flexible-price counterpart and the output gap
// 说明：并行求解价格与工资都灵活的经济，用它定义自然产出、自然利率与产出缺口 || Description: solves the economy with flexible prices and wages alongside, which defines natural output, the natural rate and the output gap
// 运行：dynare alt_gap || Run: dynare alt_gap
// 选项：-DGAPRULE=0，利率仍对产出偏离稳态的幅度反应 || Option: -DGAPRULE=0, the rate still responds to output relative to steady state
// 需要同一文件夹中的 ch04_wages.mod 与 alt_shocks.mod || Needs in the same folder: ch04_wages.mod and alt_shocks.mod
// 结果：脉冲响应在 oo_.irfs，稳态在 oo_.steady_state || Results: impulse responses in oo_.irfs, steady state in oo_.steady_state
// 作者：许文立，澳门城市大学金融学院，wlxu@cityu.edu.mo || Author: Wenli Xu, Faculty of Finance, City University of Macau, wlxu@cityu.edu.mo
// 版本：2026 年 12 月，在 Dynare 7.1 下用 MATLAB R2021a 与 GNU Octave 11 运行通过 || Version: December 2026, run with Dynare 7.1 under MATLAB R2021a and GNU Octave 11
// ============================================================================
@#define CASE = 1
@#ifndef GAPRULE
@#define GAPRULE = 1      // 1：利率对产出缺口反应；0：对产出偏离稳态的幅度反应 || 1: the rate responds to the output gap; 0: to output relative to steady state
@#endif
@#include "ch04_wages.mod"
var yf cf xf nf kf wf rkf lamf qf uf auf rrf gap;   // 价格与工资都灵活时的经济，以及产出缺口 || the economy with flexible prices and wages, and the output gap

model;
  [name='natural marginal utility']
  lamf = exp(z)*(cf-h*cf(-1))^(-sigma);
  [name='natural hours']
  epsw/(epsw-1)*chi*exp(z)*nf^phi = lamf*wf;
  [name='natural investment demand']
  1 = qf*exp(zeta)*(1-kappa/2*(xf/xf(-1)-1)^2-kappa*(xf/xf(-1)-1)*xf/xf(-1))
      +beta*lamf(+1)/lamf*qf(+1)*exp(zeta(+1))*kappa*(xf(+1)/xf-1)*(xf(+1)/xf)^2;
  [name='natural value of capital']
  qf = beta*lamf(+1)/lamf*(rkf(+1)*uf(+1)-auf(+1)+(1-delta)*qf(+1));
  [name='natural utilisation']
  rkf = a1*(1+psi/(1-psi)*(uf-1));
  [name='natural utilisation cost']
  auf = a1*((uf-1)+psi/(1-psi)*(uf-1)^2/2);
  [name='natural real rate']
  1 = beta*lamf(+1)/lamf*rrf;
  [name='natural output']
  yf = exp(a)*(uf*kf(-1))^alpha*nf^(1-alpha);
  [name='natural labour demand, marginal cost at its flexible-price level']
  wf = (1-alpha)*(eps-1)/eps*yf/nf;
  [name='natural capital demand']
  rkf = alpha*(eps-1)/eps*yf/(uf*kf(-1));
  [name='natural capital accumulation']
  kf = (1-delta)*kf(-1)+exp(zeta)*xf*(1-kappa/2*(xf/xf(-1)-1)^2);
  [name='natural resource constraint']
  yf = cf+xf+g+auf*kf(-1);
  [name='output gap']
  gap = log(y/yf);
end;
@#if GAPRULE
model_replace('monetary policy rule');
  [name='monetary policy rule']
  rn/rnss = (rn(-1)/rnss)^rhor*(infl^phipi*(y/yf)^phiy)^(1-rhor)*exp(er);
end;
@#endif

steady_state_model;
  yf = y; cf = c; xf = x; nf = n; kf = k; wf = w; rkf = rk; lamf = lam; qf = 1; uf = 1; auf = 0; rrf = rr; gap = 0;
end;

@#include "alt_shocks.mod"
