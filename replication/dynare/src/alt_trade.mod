// ============================================================================
// 《从 RBC 到 HANK：用搭积木的方法学习动态随机一般均衡模型》随书代码 || Code for "From RBC to HANK: Building DSGE Models Block by Block"
// 附录 E 其他贸易成本、进口调整成本与汇率冲击 || Appendix E. Other trade costs, import adjustment costs and exchange-rate shocks
// 说明：冰山成本、分销成本、二次持债成本与对外币债券的偏好 || Description: iceberg and distribution costs, a quadratic cost of holding debt and a preference for foreign bonds
// 运行：dynare alt_trade || Run: dynare alt_trade
// 需要同一文件夹中的 ch07_open.mod || Needs in the same folder: ch07_open.mod
// 结果：脉冲响应在 oo_.irfs，稳态在 oo_.steady_state || Results: impulse responses in oo_.irfs, steady state in oo_.steady_state
// 作者：许文立，澳门城市大学金融学院，wlxu@cityu.edu.mo || Author: Wenli Xu, Faculty of Finance, City University of Macau, wlxu@cityu.edu.mo
// 版本：2026 年 12 月，在 Dynare 7.1 下用 MATLAB R2021a 与 GNU Octave 11 运行通过 || Version: December 2026, run with Dynare 7.1 under MATLAB R2021a and GNU Octave 11
// ============================================================================
@#define CASE = 1
parameters phim rhopb;
phim  = 5;                // 进口相对国产品的调整成本 || cost of adjusting imports relative to home goods
rhopb = 0.90;             // 外币债券偏好的持久性 || persistence of the preference for foreign bonds

@#include "ch07_open.mod"

@#for co in countries
var ice_@{co} dist_@{co}      // 冰山成本 分销成本（均为总因子） || iceberg cost, distribution cost (gross factors)
    pd_@{co}                  // 进口品的最终采购价 || purchaser price of imports
    mr_@{co} mp_@{co} md_@{co};   // 进口相对用量的变化 有效进口的边际产出 边际调整损失 || change in relative imports, marginal product of effective imports, marginal adjustment loss
varexo eic_@{co} eds_@{co};
@#endfor
var pb;                       // 对外币债券的偏好 || preference for foreign bonds
varexo epb;

model;
@#for co in countries
  log(ice_@{co}) = rhotar*log(ice_@{co}(-1))+eic_@{co};
  log(dist_@{co}) = rhotar*log(dist_@{co}(-1))+eds_@{co};
  pd_@{co} = tar_@{co}*pm_@{co}+(dist_@{co}-1)*ph_@{co};
  mr_@{co} = im_@{co}/dom_@{co}/(im_@{co}(-1)/dom_@{co}(-1));
  mp_@{co} = (om*(c_@{co}+x_@{co})/(im_@{co}*(1-phim/2*(mr_@{co}-1)^2)))^(1/eta);
  md_@{co} = mp_@{co}*phim*(mr_@{co}-1)*mr_@{co}*im_@{co};
@#endfor
  pb = rhopb*pb(-1)+epb;
end;

@#for co in countries
  @#if co == "H"
    @#define fo = "F"
    @#define rate = "rer"
  @#else
    @#define fo = "H"
    @#define rate = "(1/rer)"
  @#endif
model_replace('border price of @{co}');
  pm_@{co} = @{rate}*ph_@{fo}*ice_@{co};               // 进口商要为途中的损耗付款 || importers pay for what melts on the way
end;
model_replace('imports of @{co}');
  pd_@{co} = mp_@{co}*(1-phim/2*(mr_@{co}-1)^2)
             -(md_@{co}-beta*lam_@{co}(+1)/lam_@{co}*md_@{co}(+1))/im_@{co};
end;
model_replace('home goods in @{co}');
  ph_@{co} = ((1-om)*(c_@{co}+x_@{co})/dom_@{co})^(1/eta)
             +(md_@{co}-beta*lam_@{co}(+1)/lam_@{co}*md_@{co}(+1))/dom_@{co};
end;
model_replace('price index of @{co}');
  c_@{co}+x_@{co} = ph_@{co}*dom_@{co}+pd_@{co}*im_@{co};
end;
model_replace('goods market of @{co}');
  y_@{co} = dom_@{co}+g_@{co}+(dist_@{co}-1)*im_@{co}+ice_@{fo}*im_@{fo};
end;
model_replace('trade balance of @{co}');
  tb_@{co} = ph_@{co}*ice_@{fo}*im_@{fo}-pm_@{co}*im_@{co};
end;
@#endfor
model_replace('uncovered interest parity with a holding cost');
  1+costb*rer*bf = beta*lam_H(+1)/lam_H*rn_F*rer(+1)/rer/infl_F(+1)+pb;     // 二次持债成本 || quadratic holding cost
end;

steady_state_model;
@#for co in countries
  ice_@{co} = 1; dist_@{co} = 1; pd_@{co} = 1; mr_@{co} = 1; mp_@{co} = 1; md_@{co} = 0;
@#endfor
  pb = 0;
end;

shocks;
  var er_H; stderr 0.0025;
  var et_H; stderr 0.10;
  var eic_H; stderr 0.10;
  var eds_H; stderr 0.10;
  var epb; stderr 0.0025;
end;
stoch_simul(order=1, irf=40, noprint, nograph, irf_shocks=(er_H, et_H, eic_H, eds_H, epb));
