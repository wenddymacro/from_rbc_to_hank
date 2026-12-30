// ============================================================================
// 《从 RBC 到 HANK：用搭积木的方法学习动态随机一般均衡模型》随书代码 || Code for "From RBC to HANK: Building DSGE Models Block by Block"
// 附录 C Kimball 聚合（Dotsey–King 形式） || Appendix C. Kimball aggregation (Dotsey-King form)
// 说明：相对价格越高，需求弹性越大，企业更不愿偏离同行；商品与劳动都用这种聚合 || Description: the elasticity of demand rises with the relative price, so firms are reluctant to move away from others; used for goods and labour
// 运行：dynare alt_kimball || Run: dynare alt_kimball
// 需要同一文件夹中的 ch04_wages.mod 与 alt_shocks.mod || Needs in the same folder: ch04_wages.mod and alt_shocks.mod
// 结果：脉冲响应在 oo_.irfs，稳态在 oo_.steady_state || Results: impulse responses in oo_.irfs, steady state in oo_.steady_state
// 作者：许文立，澳门城市大学金融学院，wlxu@cityu.edu.mo || Author: Wenli Xu, Faculty of Finance, City University of Macau, wlxu@cityu.edu.mo
// 版本：2026 年 12 月，在 Dynare 7.1 下用 MATLAB R2021a 与 GNU Octave 11 运行通过 || Version: December 2026, run with Dynare 7.1 under MATLAB R2021a and GNU Octave 11
// ============================================================================
@#define CASE = 1
parameters nup nuw epsk epswk;
nup   = -0.5;             // 商品需求的曲率，取 0 即回到第 4 章 || curvature of goods demand; 0 gives back Chapter 4
nuw   = -0.5;             // 劳动需求的曲率 || curvature of labour demand
epsk  = 6*(1+nup);        // 使稳态的需求弹性仍为 6 || keeps the steady-state elasticity of demand at 6
epswk = 6*(1+nuw);

@#include "ch04_wages.mod"
var f3 vp m1p m2p         // 需求平移的现值 价格指数修正 平均相对价格 离散矩 || value of the demand shift, index correction, mean relative price, dispersion moment
    h3 h2b vw m1w m2w;    // 工资方面的相应变量 || the same for wages

// ---- 商品价格 || goods prices
model_replace('present value of revenue');
  [name='present value of revenue']
  f1 = lam*y*vp^epsk+beta*theta*infl(+1)^(epsk-1)*f1(+1);
  [name='present value of the demand shift']
  f3 = lam*y+beta*theta/infl(+1)*f3(+1);
end;
model_replace('present value of cost');
  [name='present value of cost']
  f2 = lam*mc*y*vp^epsk+beta*theta*infl(+1)^epsk*f2(+1);
end;
model_replace('optimal reset price');
  [name='optimal reset price']
  (epsk-1)*pstar*f1 = epsk*f2+nup*pstar^(1+epsk)*f3;
end;
model_replace('price index');
  [name='price index']
  vp^(1-epsk) = (1-theta)*pstar^(1-epsk)+theta*infl^(epsk-1)*vp(-1)^(1-epsk);
  [name='mean relative price']
  m1p = (1-theta)*pstar+theta*m1p(-1)/infl;
  [name='index correction']
  vp = 1+nup-nup*m1p;
end;
model_replace('price dispersion');
  [name='dispersion moment']
  m2p = (1-theta)*pstar^(-epsk)+theta*infl^epsk*m2p(-1);
  [name='price dispersion']
  dp = (vp^epsk*m2p+nup)/(1+nup);
end;

// ---- 工资，设 phi = 1 || wages, for phi = 1
model_replace('present value of labour income (*)');
  [name='present value of labour income']
  h1 = lam*w*nd*vw^epswk+beta*thetaw*piw(+1)^(epswk-1)*h1(+1);
  [name='present value of the labour demand shift']
  h3 = lam*w*nd+beta*thetaw/piw(+1)*h3(+1);
end;
model_replace('present value of labour disutility (*)');
  [name='present value of labour disutility']
  h2 = chi*exp(z)*nd^2*vw^(2*epswk)+beta*thetaw*piw(+1)^(2*epswk)*h2(+1);
  [name='present value of labour disutility, second part']
  h2b = chi*exp(z)*nd^2*vw^epswk+beta*thetaw*piw(+1)^epswk*h2b(+1);
end;
model_replace('optimal reset wage (*)');
  [name='optimal reset wage']
  (epswk-1)*wstar*h1 = epswk*(wstar^(-epswk)*h2+nuw*h2b)/(1+nuw)+nuw*wstar^(1+epswk)*h3;
end;
model_replace('wage index (*)');
  [name='wage index']
  vw^(1-epswk) = (1-thetaw)*wstar^(1-epswk)+thetaw*piw^(epswk-1)*vw(-1)^(1-epswk);
  [name='mean relative wage']
  m1w = (1-thetaw)*wstar+thetaw*m1w(-1)/piw;
  [name='wage index correction']
  vw = 1+nuw-nuw*m1w;
end;
model_replace('wage dispersion (*)');
  [name='wage dispersion moment']
  m2w = (1-thetaw)*wstar^(-epswk)+thetaw*piw^epswk*m2w(-1);
  [name='wage dispersion']
  dw = (vw^epswk*m2w+nuw)/(1+nuw);
end;

steady_state_model;       // 只需补上新变量，其余与第 4 章相同 || only the new variables are needed; the rest is as in Chapter 4
  vp = 1; m1p = 1; m2p = 1; vw = 1; m1w = 1; m2w = 1;
  f3 = f1; h3 = h1; h2b = h2;
end;

@#include "alt_shocks.mod"
