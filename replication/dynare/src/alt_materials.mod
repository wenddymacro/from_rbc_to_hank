// ============================================================================
// 《从 RBC 到 HANK：用搭积木的方法学习动态随机一般均衡模型》随书代码 || Code for "From RBC to HANK: Building DSGE Models Block by Block"
// 附录 D 中间投入品与固定成本 || Appendix D. Intermediate inputs and fixed costs
// 说明：企业互相购买产品作投入，并支付固定成本 || Description: firms buy each other's products as inputs and pay a fixed cost
// 运行：dynare alt_materials || Run: dynare alt_materials
// 选项：-DMAT=0，去掉中间投入品 || Option: -DMAT=0, no intermediate inputs
// 选项：-DFIX=0，去掉固定成本 || Option: -DFIX=0, no fixed cost
// 需要同一文件夹中的 ch04_wages.mod 与 alt_shocks.mod || Needs in the same folder: ch04_wages.mod and alt_shocks.mod
// 结果：脉冲响应在 oo_.irfs，稳态在 oo_.steady_state || Results: impulse responses in oo_.irfs, steady state in oo_.steady_state
// 作者：许文立，澳门城市大学金融学院，wlxu@cityu.edu.mo || Author: Wenli Xu, Faculty of Finance, City University of Macau, wlxu@cityu.edu.mo
// 版本：2026 年 12 月，在 Dynare 7.1 下用 MATLAB R2021a 与 GNU Octave 11 运行通过 || Version: December 2026, run with Dynare 7.1 under MATLAB R2021a and GNU Octave 11
// ============================================================================
@#define CASE = 1
@#ifndef MAT
@#define MAT = 0.5
@#endif
@#ifndef FIX
@#define FIX = 1          // 1：固定成本使稳态利润为零；0：没有固定成本 || 1: a fixed cost that makes steady-state profits zero; 0: none
@#endif
parameters mat fix;
mat = @{MAT};             // 中间品的产出弹性 || output elasticity of intermediate inputs

@#include "ch04_wages.mod"
var yg mi;                // 毛产出 中间投入；y 是增加值 || gross output, intermediate inputs; y is value added

model_replace('production function (*)');
  [name='gross output']
  yg = exp(a)*mi^mat*((u*k(-1))^alpha*nd^(1-alpha))^(1-mat);
  [name='market for goods: value added plus materials']
  (y+mi)*dp = yg-fix;
  [name='demand for intermediate inputs']
  mi = mat*mc*yg;
end;
model_replace('labour demand (*)');
  [name='labour demand']
  w = (1-mat)*(1-alpha)*mc*yg/nd;
end;
model_replace('capital demand');
  [name='capital demand']
  rk = (1-mat)*alpha*mc*yg/(u*k(-1));
end;
model_replace('present value of revenue');     // 每种商品既卖给最终用户，也卖给其他企业 || every good is sold to final users and to other firms
  [name='present value of revenue']
  f1 = lam*(y+mi)+beta*theta*infl(+1)^(eps-1)*f1(+1);
end;
model_replace('present value of cost');
  [name='present value of cost']
  f2 = lam*mc*(y+mi)+beta*theta*infl(+1)^eps*f2(+1);
end;

steady_state_model;
  yg   = n*((mat*mc)^mat*((1-mat)*alpha*mc/rk)^((1-mat)*alpha))^(1/((1-alpha)*(1-mat)));
  mi   = mat*mc*yg;
  k    = (1-mat)*alpha*mc*yg/rk;
  fix  = @{FIX}*(1-mc)*yg;
  yss  = yg-mi-fix;
  y    = yss;
  x    = delta*k;
  gss  = gy*y;
  g    = gss;
  c    = y-x-g;
  w    = (1-mat)*(1-alpha)*mc*yg/n;
  lam  = ((1-h)*c)^(-sigma);
  chi  = (epsw-1)/epsw*lam*w/n^phi;
  f1   = lam*(y+mi)/(1-beta*theta);
  f2   = mc*f1;
  h1   = lam*w*n/(1-beta*thetaw);
  h2   = chi*n^(1+phi)/(1-beta*thetaw);
end;

@#include "alt_shocks.mod"
