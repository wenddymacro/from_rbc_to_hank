// ============================================================================
// 《从 RBC 到 HANK：用搭积木的方法学习动态随机一般均衡模型》随书代码 || Code for "From RBC to HANK: Building DSGE Models Block by Block"
// 附录 E 多国模型与出口计价货币 || Appendix E. A multi-country model and the currency of export prices
// 说明：增减经济体只需改下面的名单；第一个是基准国，全球债券以它的货币计价 || Description: to add or drop economies change the list below; the first is the reference country, whose currency denominates the world bond
// 运行：dynare alt_world || Run: dynare alt_world
// 选项：-DINVOICE=1、2 或 3，以出口国、进口国或基准国货币定价 || Option: -DINVOICE=1, 2 or 3, prices in the currency of the exporter, the importer or the reference country
// 结果：脉冲响应在 oo_.irfs，稳态在 oo_.steady_state || Results: impulse responses in oo_.irfs, steady state in oo_.steady_state
// 作者：许文立，澳门城市大学金融学院，wlxu@cityu.edu.mo || Author: Wenli Xu, Faculty of Finance, City University of Macau, wlxu@cityu.edu.mo
// 版本：2026 年 12 月，在 Dynare 7.1 下用 MATLAB R2021a 与 GNU Octave 11 运行通过 || Version: December 2026, run with Dynare 7.1 under MATLAB R2021a and GNU Octave 11
// ============================================================================
@#define C = ["US", "EA", "CN", "RW"]
@#define N = length(C)
@#ifndef INVOICE
@#define INVOICE = 3      // 出口定价的货币，1：出口国（PCP）；2：进口国（LCP）；3：基准国（DCP） || currency of export prices, 1: exporter (PCP); 2: importer (LCP); 3: reference country (DCP)
@#endif

@#for i in C
var y_@{i} gdp_@{i} c_@{i} x_@{i} n_@{i} k_@{i} w_@{i} rk_@{i} lam_@{i} q_@{i} mc_@{i} infl_@{i} rn_@{i} a_@{i} g_@{i}
    nd_@{i} piw_@{i} wstar_@{i} dw_@{i} h1_@{i} h2_@{i}
    ph_@{i} pinf_@{i} pstar_@{i} dp_@{i} f1_@{i} f2_@{i} dom_@{i} hs_@{i}   // 国产品价格及其合约 国产品的私人与全部内销 || price of home goods and its contracts, private and total domestic sales
    s_@{i} tb_@{i} bf_@{i};        // 一篮子消费品的国际价值 净出口 基准国债券头寸 || international value of the consumption basket, net exports, position in the reference bond
varexo ea_@{i} eg_@{i} er_@{i};
  @#for j in C
    @#if i != j
var im_@{i}_@{j}                   // i 国自 j 国的进口量 || imports of country i from country j
    px_@{i}_@{j} pix_@{i}_@{j}     // i 国销往 j 国的出口价（以 i 国消费品计）及其以计价货币表示的涨幅 || export price from i to j in units of i's basket, and its growth in the invoicing currency
    xr_@{i}_@{j} dx_@{i}_@{j} e1_@{i}_@{j} e2_@{i}_@{j};   // 重设价格 离散度 两个现值 || reset price, dispersion, two present values
    @#endif
  @#endfor
@#endfor

parameters beta sigma phi chi alpha delta rhoa rhog nss gy gss kappa
           eps theta rhor phipi phiy rnss yss epsw thetaw eta costb;
beta = 0.99; sigma = 2; phi = 1; alpha = 0.33; delta = 0.025;
rhoa = 0.95; rhog = 0.90; nss = 0.3; gy = 0.2; kappa = 4;
eps = 6; theta = 0.75; rhor = 0.8; phipi = 1.7; phiy = 0.125;
epsw = 6; thetaw = 0.75; eta = 1.5; costb = 0.001;
@#for i in C
parameters omh_@{i};               // 国产品的比重 || share of home goods
omh_@{i} = 1;
  @#for j in C
    @#if i != j
parameters om_@{i}_@{j};           // 自 j 国进口的比重；每行、每列之和须相等 || share of imports from j; all rows and columns must have the same sum
om_@{i}_@{j} = 0.15/(@{N}-1);
omh_@{i} = omh_@{i}-om_@{i}_@{j};
    @#endif
  @#endfor
@#endfor

model;
@#for i in C
  // ---- 家庭、工资与资本，同第 7 章 || households, wages and capital as in Chapter 7
  lam_@{i} = c_@{i}^(-sigma);
  1 = beta*lam_@{i}(+1)/lam_@{i}*rn_@{i}/infl_@{i}(+1);
  piw_@{i} = infl_@{i}*w_@{i}/w_@{i}(-1);
  h1_@{i} = lam_@{i}*w_@{i}*nd_@{i}+beta*thetaw*piw_@{i}(+1)^(epsw-1)*h1_@{i}(+1);
  h2_@{i} = chi*nd_@{i}^(1+phi)+beta*thetaw*piw_@{i}(+1)^(epsw*(1+phi))*h2_@{i}(+1);
  wstar_@{i}^(1+epsw*phi) = epsw/(epsw-1)*h2_@{i}/h1_@{i};
  1 = thetaw*piw_@{i}^(epsw-1)+(1-thetaw)*wstar_@{i}^(1-epsw);
  dw_@{i} = (1-thetaw)*wstar_@{i}^(-epsw)+thetaw*piw_@{i}^epsw*dw_@{i}(-1);
  n_@{i} = dw_@{i}*nd_@{i};
  1 = q_@{i}*(1-kappa/2*(x_@{i}/x_@{i}(-1)-1)^2-kappa*(x_@{i}/x_@{i}(-1)-1)*x_@{i}/x_@{i}(-1))
      +beta*lam_@{i}(+1)/lam_@{i}*q_@{i}(+1)*kappa*(x_@{i}(+1)/x_@{i}-1)*(x_@{i}(+1)/x_@{i})^2;
  q_@{i} = beta*lam_@{i}(+1)/lam_@{i}*(rk_@{i}(+1)+(1-delta)*q_@{i}(+1));
  k_@{i} = (1-delta)*k_@{i}(-1)+x_@{i}*(1-kappa/2*(x_@{i}/x_@{i}(-1)-1)^2);
  // ---- 生产：y 是含价格离散损失的产量 || production: y includes what price dispersion wastes
  y_@{i} = exp(a_@{i})*k_@{i}(-1)^alpha*nd_@{i}^(1-alpha);
  w_@{i} = (1-alpha)*mc_@{i}*ph_@{i}*y_@{i}/nd_@{i};
  rk_@{i} = alpha*mc_@{i}*ph_@{i}*y_@{i}/k_@{i}(-1);
  y_@{i} = dp_@{i}*hs_@{i}
  @#for j in C
    @#if i != j
           +dx_@{i}_@{j}*im_@{j}_@{i}
    @#endif
  @#endfor
           ;
  // ---- 内销价格 || domestic prices
  hs_@{i} = dom_@{i}+g_@{i};
  pinf_@{i} = infl_@{i}*ph_@{i}/ph_@{i}(-1);
  f1_@{i} = lam_@{i}*ph_@{i}*hs_@{i}+beta*theta*pinf_@{i}(+1)^(eps-1)*f1_@{i}(+1);
  f2_@{i} = lam_@{i}*ph_@{i}*mc_@{i}*hs_@{i}+beta*theta*pinf_@{i}(+1)^eps*f2_@{i}(+1);
  pstar_@{i} = eps/(eps-1)*f2_@{i}/f1_@{i};
  1 = theta*pinf_@{i}^(eps-1)+(1-theta)*pstar_@{i}^(1-eps);
  dp_@{i} = (1-theta)*pstar_@{i}^(-eps)+theta*pinf_@{i}^eps*dp_@{i}(-1);
  // ---- 出口价格：对每个目的地各有一份合约 || export prices: a separate contract for every destination
  @#for j in C
    @#if i != j
      @#if INVOICE == 1
        @#define v = i
      @#elseif INVOICE == 2
        @#define v = j
      @#else
        @#define v = C[1]
      @#endif
  pix_@{i}_@{j} = px_@{i}_@{j}/px_@{i}_@{j}(-1)*(s_@{i}/s_@{v})/(s_@{i}(-1)/s_@{v}(-1))*infl_@{v};
  e1_@{i}_@{j} = lam_@{i}*px_@{i}_@{j}*im_@{j}_@{i}+beta*theta*pix_@{i}_@{j}(+1)^(eps-1)*e1_@{i}_@{j}(+1);
  e2_@{i}_@{j} = lam_@{i}*ph_@{i}*mc_@{i}*im_@{j}_@{i}+beta*theta*pix_@{i}_@{j}(+1)^eps*e2_@{i}_@{j}(+1);
  xr_@{i}_@{j} = eps/(eps-1)*e2_@{i}_@{j}/e1_@{i}_@{j};
  1 = theta*pix_@{i}_@{j}^(eps-1)+(1-theta)*xr_@{i}_@{j}^(1-eps);
  dx_@{i}_@{j} = (1-theta)*xr_@{i}_@{j}^(-eps)+theta*pix_@{i}_@{j}^eps*dx_@{i}_@{j}(-1);
  // ---- i 国对 j 国货物的需求 || country i's demand for goods from j
  im_@{i}_@{j} = om_@{i}_@{j}*(px_@{j}_@{i}*s_@{j}/s_@{i})^(-eta)*(c_@{i}+x_@{i});
    @#endif
  @#endfor
  dom_@{i} = omh_@{i}*ph_@{i}^(-eta)*(c_@{i}+x_@{i});
  c_@{i}+x_@{i} = ph_@{i}*dom_@{i}
  @#for j in C
    @#if i != j
                  +px_@{j}_@{i}*s_@{j}/s_@{i}*im_@{i}_@{j}
    @#endif
  @#endfor
                  ;
  tb_@{i} = 0
  @#for j in C
    @#if i != j
            +px_@{i}_@{j}*im_@{j}_@{i}-px_@{j}_@{i}*s_@{j}/s_@{i}*im_@{i}_@{j}
    @#endif
  @#endfor
            ;
  gdp_@{i} = c_@{i}+x_@{i}+ph_@{i}*g_@{i}+tb_@{i};
  // ---- 资产与汇率 || assets and exchange rates
  @#if i == C[1]
  s_@{i} = 1;
  0 = 0
    @#for j in C
      +bf_@{j}
    @#endfor
      ;
  @#else
  1 = beta*lam_@{i}(+1)/lam_@{i}*rn_@{C[1]}/infl_@{C[1]}(+1)*s_@{i}/s_@{i}(+1)*exp(-costb*bf_@{i});
  bf_@{i} = rn_@{C[1]}(-1)*bf_@{i}(-1)/infl_@{C[1]}+s_@{i}*tb_@{i};
  @#endif
  // ---- 政策与外生过程 || policy and exogenous processes
  rn_@{i}/rnss = (rn_@{i}(-1)/rnss)^rhor*(infl_@{i}^phipi*(gdp_@{i}/yss)^phiy)^(1-rhor)*exp(er_@{i});
  a_@{i} = rhoa*a_@{i}(-1)+ea_@{i};
  log(g_@{i}/gss) = rhog*log(g_@{i}(-1)/gss)+eg_@{i};
@#endfor
end;

steady_state_model;
  rnss = 1/beta;
  yss  = nss*(alpha*(eps-1)/eps/(1/beta-1+delta))^(alpha/(1-alpha));
  gss  = gy*yss;
@#for i in C
  a_@{i} = 0; q_@{i} = 1; infl_@{i} = 1; pinf_@{i} = 1; pstar_@{i} = 1; dp_@{i} = 1;
  piw_@{i} = 1; wstar_@{i} = 1; dw_@{i} = 1; ph_@{i} = 1; s_@{i} = 1; tb_@{i} = 0; bf_@{i} = 0;
  mc_@{i} = (eps-1)/eps;
  rn_@{i} = rnss;
  rk_@{i} = 1/beta-1+delta;
  n_@{i} = nss; nd_@{i} = nss;
  y_@{i} = yss; gdp_@{i} = yss; g_@{i} = gss;
  k_@{i} = alpha*mc_@{i}*yss/rk_@{i};
  x_@{i} = delta*k_@{i};
  c_@{i} = yss-x_@{i}-gss;
  dom_@{i} = omh_@{i}*(c_@{i}+x_@{i});
  hs_@{i} = dom_@{i}+gss;
  w_@{i} = (1-alpha)*mc_@{i}*yss/nss;
  lam_@{i} = c_@{i}^(-sigma);
  chi = (epsw-1)/epsw*lam_@{i}*w_@{i}/nss^phi;
  f1_@{i} = lam_@{i}*hs_@{i}/(1-beta*theta);
  f2_@{i} = mc_@{i}*f1_@{i};
  h1_@{i} = lam_@{i}*w_@{i}*nss/(1-beta*thetaw);
  h2_@{i} = chi*nss^(1+phi)/(1-beta*thetaw);
  @#for j in C
    @#if i != j
  px_@{i}_@{j} = 1; pix_@{i}_@{j} = 1; xr_@{i}_@{j} = 1; dx_@{i}_@{j} = 1;
  im_@{i}_@{j} = om_@{i}_@{j}*(c_@{i}+x_@{i});
  e1_@{i}_@{j} = lam_@{i}*om_@{j}_@{i}*(c_@{i}+x_@{i})/(1-beta*theta);
  e2_@{i}_@{j} = mc_@{i}*e1_@{i}_@{j};
    @#endif
  @#endfor
@#endfor
end;

steady;
check;

shocks;
  var ea_@{C[1]}; stderr 0.007;
  var eg_@{C[1]}; stderr 0.01;
  var er_@{C[1]}; stderr 0.0025;
end;

stoch_simul(order=1, irf=40, noprint, nograph, irf_shocks=(ea_@{C[1]}, eg_@{C[1]}, er_@{C[1]}));
