// ============================================================================
// Code for "From RBC to HANK: Building DSGE Models Block by Block"
// Appendix E. Other trade costs, import adjustment costs and exchange-rate shocks
// Description: iceberg and distribution costs, a quadratic cost of holding debt and a preference for foreign bonds
// Run: dynare alt_trade
// Needs in the same folder: ch07_open.mod
// Results: impulse responses in oo_.irfs, steady state in oo_.steady_state
// Author: Wenli Xu, Faculty of Finance, City University of Macau, wlxu@cityu.edu.mo
// Version: December 2026, run with Dynare 7.1 under MATLAB R2021a and GNU Octave 11
// ============================================================================
@#define CASE = 1
parameters phim rhopb;
phim  = 5;                // cost of adjusting imports relative to home goods
rhopb = 0.90;             // persistence of the preference for foreign bonds

@#include "ch07_open.mod"

@#for co in countries
var ice_@{co} dist_@{co}      // iceberg cost, distribution cost (gross factors)
    pd_@{co}                  // purchaser price of imports
    mr_@{co} mp_@{co} md_@{co};   // change in relative imports, marginal product of effective imports, marginal adjustment loss
varexo eic_@{co} eds_@{co};
@#endfor
var pb;                       // preference for foreign bonds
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
  pm_@{co} = @{rate}*ph_@{fo}*ice_@{co};               // importers pay for what melts on the way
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
  1+costb*rer*bf = beta*lam_H(+1)/lam_H*rn_F*rer(+1)/rer/infl_F(+1)+pb;     // quadratic holding cost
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
