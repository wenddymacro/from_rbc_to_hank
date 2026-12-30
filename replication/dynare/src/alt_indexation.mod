// ============================================================================
// 《从 RBC 到 HANK：用搭积木的方法学习动态随机一般均衡模型》随书代码 || Code for "From RBC to HANK: Building DSGE Models Block by Block"
// 附录 C 部分指数化 || Appendix C. Partial indexation
// 说明：不能重新定价的企业与家庭按上期通胀的一部分调整 || Description: firms and households that cannot reset adjust by part of last period's inflation
// 运行：dynare alt_indexation || Run: dynare alt_indexation
// 需要同一文件夹中的 ch04_wages.mod 与 alt_shocks.mod || Needs in the same folder: ch04_wages.mod and alt_shocks.mod
// 结果：脉冲响应在 oo_.irfs，稳态在 oo_.steady_state || Results: impulse responses in oo_.irfs, steady state in oo_.steady_state
// 作者：许文立，澳门城市大学金融学院，wlxu@cityu.edu.mo || Author: Wenli Xu, Faculty of Finance, City University of Macau, wlxu@cityu.edu.mo
// 版本：2026 年 12 月，在 Dynare 7.1 下用 MATLAB R2021a 与 GNU Octave 11 运行通过 || Version: December 2026, run with Dynare 7.1 under MATLAB R2021a and GNU Octave 11
// ============================================================================
@#define CASE = 1
parameters iotap iotaw;
iotap = 0.5;              // 价格随上期通胀自动调整的比例 || share of last period's inflation passed on automatically by prices
iotaw = 0.5;              // 工资的相应比例 || the same for wages

@#include "ch04_wages.mod"

model_replace('present value of revenue');
  [name='present value of revenue']
  f1 = lam*y+beta*theta*(infl(+1)/infl^iotap)^(eps-1)*f1(+1);
end;
model_replace('present value of cost');
  [name='present value of cost']
  f2 = lam*mc*y+beta*theta*(infl(+1)/infl^iotap)^eps*f2(+1);
end;
model_replace('price index');
  [name='price index']
  1 = theta*(infl/infl(-1)^iotap)^(eps-1)+(1-theta)*pstar^(1-eps);
end;
model_replace('price dispersion');
  [name='price dispersion']
  dp = (1-theta)*pstar^(-eps)+theta*(infl/infl(-1)^iotap)^eps*dp(-1);
end;
model_replace('present value of labour income (*)');
  [name='present value of labour income']
  h1 = lam*w*nd+beta*thetaw*(piw(+1)/infl^iotaw)^(epsw-1)*h1(+1);
end;
model_replace('present value of labour disutility (*)');
  [name='present value of labour disutility']
  h2 = chi*exp(z)*nd^(1+phi)+beta*thetaw*(piw(+1)/infl^iotaw)^(epsw*(1+phi))*h2(+1);
end;
model_replace('wage index (*)');
  [name='wage index']
  1 = thetaw*(piw/infl(-1)^iotaw)^(epsw-1)+(1-thetaw)*wstar^(1-epsw);
end;
model_replace('wage dispersion (*)');
  [name='wage dispersion']
  dw = (1-thetaw)*wstar^(-epsw)+thetaw*(piw/infl(-1)^iotaw)^epsw*dw(-1);
end;

@#include "alt_shocks.mod"
