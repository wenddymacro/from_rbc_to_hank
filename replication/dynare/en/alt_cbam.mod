// ============================================================================
// Code for "From RBC to HANK: Building DSGE Models Block by Block"
// Appendix E. Carbon prices in two countries and a border adjustment
// Description: each country sets its own carbon price, and the home country may charge the difference on imports
// Run: dynare alt_cbam
// Options: -DCBAM=0, no border adjustment; -DCBAM=2, both countries charge or refund the difference
// Needs in the same folder: ch07_open.mod
// Results: impulse responses in oo_.irfs, steady state in oo_.steady_state
// Author: Wenli Xu, Faculty of Finance, City University of Macau, wlxu@cityu.edu.mo
// Version: December 2026, run with Dynare 7.1 under MATLAB R2021a and GNU Octave 11
// ============================================================================
@#define CASE = 1
@#ifndef CBAM
@#define CBAM = 1         // 0: none; 1: the home country charges imports; 2: both do, and refund a negative difference
@#endif
parameters thab1 thab2 dm damss xim rhopc abss pcss;
thab1 = 0.074; thab2 = 2.6; dm = 0.0021; damss = 0.005; rhopc = 0.90; abss = 0.20;    // as in Chapter 8

@#include "ch07_open.mod"

@#for co in countries
var yg_@{co} ab_@{co} abc_@{co} mcn_@{co} em_@{co} pc_@{co} cb_@{co};   // gross output, abatement, its cost, net marginal cost, emissions, carbon price, border adjustment
varexo epc_@{co};
@#endfor
var m dam;                // world carbon stock, climate damage

model;
@#for co in countries
  yg_@{co} = exp(a_@{co})*dam*k_@{co}(-1)^alpha*nd_@{co}^(1-alpha);
  abc_@{co} = thab1*ab_@{co}^thab2;
  pc_@{co} = ph_@{co}*thab1*thab2*ab_@{co}^(thab2-1);
  mcn_@{co} = mc_@{co}-abc_@{co}-pc_@{co}*(1-ab_@{co})/ph_@{co};
  em_@{co} = (1-ab_@{co})*yg_@{co};
  log(pc_@{co}/pcss) = rhopc*log(pc_@{co}(-1)/pcss)+epc_@{co};
@#endfor
@#if CBAM > 0
  cb_H = (pc_H-rer*pc_F)*(1-ab_F);
@#else
  cb_H = 0;
@#endif
@#if CBAM == 2
  cb_F = (pc_F-pc_H/rer)*(1-ab_H);
@#else
  cb_F = 0;
@#endif
  m = (1-dm)*m(-1)+(em_H+em_F)/2;
  dam = exp(-xim*m);
end;

@#for co in countries
model_replace('production function of @{co}');
  y_@{co}*dp_@{co} = (1-abc_@{co})*yg_@{co};
end;
model_replace('labour demand of @{co}');
  w_@{co} = (1-alpha)*mcn_@{co}*ph_@{co}*yg_@{co}/nd_@{co};
end;
model_replace('capital demand of @{co}');
  rk_@{co} = alpha*mcn_@{co}*ph_@{co}*yg_@{co}/k_@{co}(-1);
end;
model_replace('price index of @{co}');
  1 = (1-om)*ph_@{co}^(1-eta)+om*(tar_@{co}*pm_@{co}+cb_@{co})^(1-eta);
end;
model_replace('imports of @{co}');
  im_@{co} = om*(tar_@{co}*pm_@{co}+cb_@{co})^(-eta)*(c_@{co}+x_@{co});
end;
@#endfor

steady_state_model;
  dam  = 1-damss;
  pcss = thab1*thab2*abss^(thab2-1);
  mcn_H = (eps-1)/eps-thab1*abss^thab2-pcss*(1-abss);
  yg_H = dam*nss*(alpha*mcn_H*dam/(1/beta-1+delta))^(alpha/(1-alpha));
  yss  = (1-thab1*abss^thab2)*yg_H;
  gss  = gy*yss;
  m    = (1-abss)*yg_H/dm;
  xim  = -log(dam)/m;
@#for co in countries
  ab_@{co} = abss; abc_@{co} = thab1*abss^thab2; pc_@{co} = pcss; cb_@{co} = 0;
  mcn_@{co} = mcn_H; yg_@{co} = yg_H; em_@{co} = (1-abss)*yg_H;
  y_@{co} = yss; gdp_@{co} = yss; g_@{co} = gss;
  k_@{co} = alpha*mcn_@{co}*yg_@{co}/rk_@{co};
  x_@{co} = delta*k_@{co};
  c_@{co} = yss-x_@{co}-gss;
  dom_@{co} = (1-om)*(c_@{co}+x_@{co});
  im_@{co} = om*(c_@{co}+x_@{co});
  w_@{co} = (1-alpha)*mcn_@{co}*yg_@{co}/nss;
  lam_@{co} = c_@{co}^(-sigma);
  chi = (epsw-1)/epsw*lam_@{co}*w_@{co}/nss^phi;
  f1_@{co} = lam_@{co}*yss/(1-beta*theta);
  f2_@{co} = mc_@{co}*f1_@{co};
  h1_@{co} = lam_@{co}*w_@{co}*nss/(1-beta*thetaw);
  h2_@{co} = chi*nss^(1+phi)/(1-beta*thetaw);
@#endfor
end;

shocks;
  var epc_H; stderr 0.10;
  var ea_H; stderr 0.007;
  var er_H; stderr 0.0025;
end;
stoch_simul(order=1, irf=40, noprint, nograph, irf_shocks=(epc_H, ea_H, er_H));
