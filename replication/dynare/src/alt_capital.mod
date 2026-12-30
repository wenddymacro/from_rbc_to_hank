// ============================================================================
// 《从 RBC 到 HANK：用搭积木的方法学习动态随机一般均衡模型》随书代码 || Code for "From RBC to HANK: Building DSGE Models Block by Block"
// 附录 D 资本调整成本 || Appendix D. Capital adjustment costs
// 说明：调整成本取决于投资与资本之比，而不是投资的增速 || Description: the cost depends on investment relative to capital instead of investment growth
// 运行：dynare alt_capital || Run: dynare alt_capital
// 需要同一文件夹中的 ch04_wages.mod 与 alt_shocks.mod || Needs in the same folder: ch04_wages.mod and alt_shocks.mod
// 结果：脉冲响应在 oo_.irfs，稳态在 oo_.steady_state || Results: impulse responses in oo_.irfs, steady state in oo_.steady_state
// 作者：许文立，澳门城市大学金融学院，wlxu@cityu.edu.mo || Author: Wenli Xu, Faculty of Finance, City University of Macau, wlxu@cityu.edu.mo
// 版本：2026 年 12 月，在 Dynare 7.1 下用 MATLAB R2021a 与 GNU Octave 11 运行通过 || Version: December 2026, run with Dynare 7.1 under MATLAB R2021a and GNU Octave 11
// ============================================================================
@#define CASE = 1
parameters phik;
phik = 10;                // 调整成本系数，资本价格对投资率的弹性为 phik*delta = 0.25 || cost coefficient; the elasticity of the price of capital to the investment rate is phik*delta = 0.25

@#include "ch04_wages.mod"

model_replace('investment demand');
  [name='investment demand']
  1 = q*exp(zeta)*(1-phik*(x/k(-1)-delta));
end;
model_replace('value of capital');
  [name='value of capital']
  q = beta*lam(+1)/lam*(rk(+1)*u(+1)-au(+1)+(1-delta)*q(+1)
      +q(+1)*exp(zeta(+1))*phik*(x(+1)/k*(x(+1)/k-delta)-(x(+1)/k-delta)^2/2));
end;
model_replace('capital accumulation');
  [name='capital accumulation']
  k = (1-delta)*k(-1)+exp(zeta)*(x-phik/2*(x/k(-1)-delta)^2*k(-1));
end;

@#include "alt_shocks.mod"
