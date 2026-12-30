// ============================================================================
// 《从 RBC 到 HANK：用搭积木的方法学习动态随机一般均衡模型》随书代码 || Code for "From RBC to HANK: Building DSGE Models Block by Block"
// 第 7 章 开放经济：两国模型与关税 || Chapter 7. The open economy: two countries and tariffs
// 说明：两个结构对称的国家，商品贸易、一种国际债券与关税；用宏语言写一遍、展开两遍 || Description: two symmetric countries with trade in goods, one international bond and tariffs; the macro language writes the block once and expands it twice
// 运行：dynare ch07_open || Run: dynare ch07_open
// 结果：脉冲响应在 oo_.irfs，稳态在 oo_.steady_state || Results: impulse responses in oo_.irfs, steady state in oo_.steady_state
// 作者：许文立，澳门城市大学金融学院，wlxu@cityu.edu.mo || Author: Wenli Xu, Faculty of Finance, City University of Macau, wlxu@cityu.edu.mo
// 版本：2026 年 12 月，在 Dynare 7.1 下用 MATLAB R2021a 与 GNU Octave 11 运行通过 || Version: December 2026, run with Dynare 7.1 under MATLAB R2021a and GNU Octave 11
// ============================================================================

// 骨架：第 4 章去掉消费习惯、可变利用率、投资效率与偏好冲击；与骨架不同之处标有 (*) || Skeleton: Chapter 4 without habits, variable utilisation, investment-efficiency and preference shocks; what differs is marked (*)
@#define countries = ["H", "F"]

@#for co in countries
var y_@{co} c_@{co} x_@{co} n_@{co} k_@{co} w_@{co} rk_@{co} lam_@{co} q_@{co}
    mc_@{co} infl_@{co} rn_@{co} a_@{co} g_@{co}
    pinf_@{co} pstar_@{co} dp_@{co} f1_@{co} f2_@{co}
    nd_@{co} piw_@{co} wstar_@{co} dw_@{co} h1_@{co} h2_@{co}
    ph_@{co} dom_@{co} im_@{co} pm_@{co} tar_@{co} gdp_@{co} tb_@{co};   // 国产品价格 内销 进口 到岸价 关税 GDP 净出口 || price of home goods, domestic sales, imports, border price, tariff, GDP, net exports
varexo ea_@{co} eg_@{co} er_@{co} et_@{co};
@#endfor
var rer bf;         // 实际汇率（F 篮子以 H 篮子计价）与 H 持有的 F 债券 || real exchange rate (price of the F basket in H baskets) and H holdings of the F bond

parameters beta sigma phi chi alpha delta rhoa rhog nss gy gss kappa
           eps theta rhor phipi phiy rnss yss epsw thetaw
           om eta rhotar costb;
beta = 0.99; sigma = 2; phi = 1; alpha = 0.33; delta = 0.025;
rhoa = 0.95; rhog = 0.90; nss = 0.3; gy = 0.2; kappa = 4;
eps = 6; theta = 0.75; rhor = 0.8; phipi = 1.7; phiy = 0.125;
epsw = 6; thetaw = 0.75;
om     = 0.15;      // 进口占私人支出的比重 || import share in private spending
eta    = 1.5;       // 国产品与进口品的替代弹性 || elasticity between home goods and imports
rhotar = 0.90;      // 关税持久性 || persistence of tariffs
costb  = 0.001;     // 持有外国债券的成本 || cost of holding foreign bonds

// 方程的编号与书中“完整模型”一节的表相同 || Equation numbers as in the tables of the section "The Complete Model"
// F 国各方程的编号依次加 32 || add 32 for the equations of F
model;
@#for co in countries
  @#if co == "H"
    @#define fo = "F"
    @#define rate = "rer"
  @#else
    @#define fo = "H"
    @#define rate = "(1/rer)"
  @#endif
  // ---- 家庭与工资 || households and wages
  [name='marginal utility of @{co}']   // (1) 边际效用 || (1)
  lam_@{co} = c_@{co}^(-sigma);
  [name='nominal bond Euler equation of @{co}']   // (2) 名义债券的欧拉方程 || (2)
  1 = beta*lam_@{co}(+1)/lam_@{co}*rn_@{co}/infl_@{co}(+1);
  [name='wage inflation of @{co}']   // (3) 工资涨幅 || (3)
  piw_@{co} = infl_@{co}*w_@{co}/w_@{co}(-1);
  [name='present value of labour income of @{co}']   // (4) 劳动收入的现值 || (4)
  h1_@{co} = lam_@{co}*w_@{co}*nd_@{co}+beta*thetaw*piw_@{co}(+1)^(epsw-1)*h1_@{co}(+1);
  [name='present value of labour disutility of @{co}']   // (5) 劳动负效用的现值 || (5)
  h2_@{co} = chi*nd_@{co}^(1+phi)+beta*thetaw*piw_@{co}(+1)^(epsw*(1+phi))*h2_@{co}(+1);
  [name='optimal reset wage of @{co}']   // (6) 最优重设工资 || (6)
  wstar_@{co}^(1+epsw*phi) = epsw/(epsw-1)*h2_@{co}/h1_@{co};
  [name='wage index of @{co}']   // (7) 工资指数 || (7)
  1 = thetaw*piw_@{co}^(epsw-1)+(1-thetaw)*wstar_@{co}^(1-epsw);
  [name='wage dispersion of @{co}']   // (8) 工资离散度 || (8)
  dw_@{co} = (1-thetaw)*wstar_@{co}^(-epsw)+thetaw*piw_@{co}^epsw*dw_@{co}(-1);
  [name='hours and effective labour of @{co}']   // (9) 总工时与有效劳动 || (9)
  n_@{co} = dw_@{co}*nd_@{co};
  // ---- 资本与投资 || capital and investment
  [name='investment demand of @{co}']   // (10) 投资需求 || (10)
  1 = q_@{co}*(1-kappa/2*(x_@{co}/x_@{co}(-1)-1)^2-kappa*(x_@{co}/x_@{co}(-1)-1)*x_@{co}/x_@{co}(-1))
      +beta*lam_@{co}(+1)/lam_@{co}*q_@{co}(+1)*kappa*(x_@{co}(+1)/x_@{co}-1)*(x_@{co}(+1)/x_@{co})^2;
  [name='value of capital of @{co}']   // (11) 资本价值 || (11)
  q_@{co} = beta*lam_@{co}(+1)/lam_@{co}*(rk_@{co}(+1)+(1-delta)*q_@{co}(+1));
  [name='capital accumulation of @{co}']   // (12) 资本积累 || (12)
  k_@{co} = (1-delta)*k_@{co}(-1)+x_@{co}*(1-kappa/2*(x_@{co}/x_@{co}(-1)-1)^2);
  // ---- 生产与定价，mc 以国产品计价 || production and pricing, mc in units of home goods
  [name='production function of @{co}']   // (13) 生产函数 || (13)
  y_@{co}*dp_@{co} = exp(a_@{co})*k_@{co}(-1)^alpha*nd_@{co}^(1-alpha);
  [name='labour demand of @{co}']   // (14) 劳动需求 (*) || (14) (*)
  w_@{co} = (1-alpha)*mc_@{co}*ph_@{co}*y_@{co}*dp_@{co}/nd_@{co};
  [name='capital demand of @{co}']   // (15) 资本需求 (*) || (15) (*)
  rk_@{co} = alpha*mc_@{co}*ph_@{co}*y_@{co}*dp_@{co}/k_@{co}(-1);
  [name='present value of revenue of @{co}']   // (16) 收入的现值 (*) || (16) (*)
  f1_@{co} = lam_@{co}*ph_@{co}*y_@{co}+beta*theta*pinf_@{co}(+1)^(eps-1)*f1_@{co}(+1);
  [name='present value of cost of @{co}']   // (17) 成本的现值 (*) || (17) (*)
  f2_@{co} = lam_@{co}*ph_@{co}*mc_@{co}*y_@{co}+beta*theta*pinf_@{co}(+1)^eps*f2_@{co}(+1);
  [name='optimal reset price of @{co}']   // (18) 最优重定价格 || (18)
  pstar_@{co} = eps/(eps-1)*f2_@{co}/f1_@{co};
  [name='home goods price index of @{co}']   // (19) 国产品价格指数 (*) || (19) (*)
  1 = theta*pinf_@{co}^(eps-1)+(1-theta)*pstar_@{co}^(1-eps);
  [name='price dispersion of @{co}']   // (20) 价格离散度 (*) || (20) (*)
  dp_@{co} = (1-theta)*pstar_@{co}^(-eps)+theta*pinf_@{co}^eps*dp_@{co}(-1);
  // ---- 贸易 || trade
  [name='home goods inflation of @{co}']   // (21) 国产品通胀 (*) || (21) (*)
  pinf_@{co} = infl_@{co}*ph_@{co}/ph_@{co}(-1);
  [name='border price of @{co}']   // (22) 进口品到岸价 (*) || (22) (*)
  pm_@{co} = @{rate}*ph_@{fo};
  [name='price index of @{co}']   // (23) 消费者价格指数 (*) || (23) (*)
  1 = (1-om)*ph_@{co}^(1-eta)+om*(tar_@{co}*pm_@{co})^(1-eta);
  [name='home goods in @{co}']   // (24) 国产品需求 (*) || (24) (*)
  dom_@{co} = (1-om)*ph_@{co}^(-eta)*(c_@{co}+x_@{co});
  [name='imports of @{co}']   // (25) 进口品需求 (*) || (25) (*)
  im_@{co} = om*(tar_@{co}*pm_@{co})^(-eta)*(c_@{co}+x_@{co});
  [name='goods market of @{co}']   // (26) 商品市场出清 (*) || (26) (*)
  y_@{co} = dom_@{co}+g_@{co}+im_@{fo};
  [name='GDP of @{co}']   // (27) 国内生产总值 (*) || (27) (*)
  gdp_@{co} = ph_@{co}*y_@{co};
  [name='trade balance of @{co}']   // (28) 净出口 (*) || (28) (*)
  tb_@{co} = ph_@{co}*im_@{fo}-pm_@{co}*im_@{co};
  // ---- 政策与外生过程 || policy and exogenous processes
  [name='monetary policy rule of @{co}']   // (29) 货币政策规则 (*) || (29) (*)
  rn_@{co}/rnss = (rn_@{co}(-1)/rnss)^rhor*(infl_@{co}^phipi*(gdp_@{co}/yss)^phiy)^(1-rhor)*exp(er_@{co});
  [name='productivity of @{co}']   // (30) 生产率 || (30)
  a_@{co} = rhoa*a_@{co}(-1)+ea_@{co};
  [name='government purchases of @{co}']   // (31) 政府购买 || (31)
  log(g_@{co}/gss) = rhog*log(g_@{co}(-1)/gss)+eg_@{co};
  [name='tariff of @{co}']   // (32) 关税 (*) || (32) (*)
  log(tar_@{co}) = rhotar*log(tar_@{co}(-1))+et_@{co};
@#endfor
  [name='uncovered interest parity with a holding cost']   // (65) 利率平价（含持有成本） (*) || (65) (*)
  1 = beta*lam_H(+1)/lam_H*rn_F*rer(+1)/rer/infl_F(+1)*exp(-costb*bf);
  [name='balance of payments of H']   // (66) 国际收支 (*) || (66) (*)
  rer*bf = rer*rn_F(-1)*bf(-1)/infl_F+tb_H;
end;

steady_state_model;
  rnss = 1/beta;
  yss  = nss*(alpha*(eps-1)/eps/(1/beta-1+delta))^(alpha/(1-alpha));
  gss  = gy*yss;
  rer = 1; bf = 0;
@#for co in countries
  a_@{co} = 0; q_@{co} = 1; infl_@{co} = 1; pinf_@{co} = 1; pstar_@{co} = 1; dp_@{co} = 1;
  piw_@{co} = 1; wstar_@{co} = 1; dw_@{co} = 1; ph_@{co} = 1; pm_@{co} = 1; tar_@{co} = 1; tb_@{co} = 0;
  mc_@{co} = (eps-1)/eps;
  rn_@{co} = rnss;
  rk_@{co} = 1/beta-1+delta;
  n_@{co} = nss; nd_@{co} = nss;
  y_@{co} = yss; gdp_@{co} = yss; g_@{co} = gss;
  k_@{co} = alpha*mc_@{co}*yss/rk_@{co};
  x_@{co} = delta*k_@{co};
  c_@{co} = yss-x_@{co}-gss;
  dom_@{co} = (1-om)*(c_@{co}+x_@{co});
  im_@{co} = om*(c_@{co}+x_@{co});
  w_@{co} = (1-alpha)*mc_@{co}*yss/nss;
  lam_@{co} = c_@{co}^(-sigma);
  chi = (epsw-1)/epsw*lam_@{co}*w_@{co}/nss^phi;
  f1_@{co} = lam_@{co}*yss/(1-beta*theta);
  f2_@{co} = mc_@{co}*f1_@{co};
  h1_@{co} = lam_@{co}*w_@{co}*nss/(1-beta*thetaw);
  h2_@{co} = chi*nss^(1+phi)/(1-beta*thetaw);
@#endfor
end;

steady;
check;

@#ifndef CASE
shocks;
  var ea_H; stderr 0.007;
  var eg_H; stderr 0.01;
  var er_H; stderr 0.0025;
  var et_H; stderr 0.10;
end;

stoch_simul(order=1, irf=40, irf_shocks=(ea_H, eg_H, er_H, et_H))
  y_H gdp_H c_H x_H im_H infl_H rn_H tb_H ph_H pm_H tar_H rer bf y_F gdp_F c_F im_F infl_F rn_F;
@#endif
