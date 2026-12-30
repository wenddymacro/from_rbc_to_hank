// ============================================================================
// Code for "From RBC to HANK: Building DSGE Models Block by Block"
// Appendix F. A countercyclical macroprudential levy
// Description: a levy on bank assets that rises with the ratio of credit to output and becomes a subsidy when credit contracts
// Run: dynare alt_macropru
// Option: -DKMP=0, switches the policy off and returns to Chapter 6
// Needs in the same folder: ch06_banks.mod and alt_shocks.mod
// Results: impulse responses in oo_.irfs, steady state in oo_.steady_state
// Author: Wenli Xu, Faculty of Finance, City University of Macau, wlxu@cityu.edu.mo
// Version: December 2026, run with Dynare 7.1 under MATLAB R2021a and GNU Octave 11
// ============================================================================
@#define CASE = 1
@#ifndef KMP
@#define KMP = 0.02
@#endif
parameters kmp kyss;
kmp = @{KMP};             // response of the levy to the ratio of credit to output

@#include "ch06_banks.mod"
var levy;                 // levy on bank assets; negative means a subsidy

model;
  [name='macroprudential rule']
  levy = kmp*log(q*k/y/kyss);
end;
model_replace('marginal value of bank assets (*)');
  [name='marginal value of bank assets']
  nub = beta*lam(+1)/lam*(1-surv+surv*vt*lev(+1))*(rkr(+1)-(1+levy)*rd(+1));
end;
model_replace('bank net worth (*)');
  [name='bank net worth']
  nw = surv*((rkr-(1+levy(-1))*rd)*lev(-1)+rd)*nw(-1)*exp(enw)+ent*q*k(-1);
end;

steady_state_model;
  levy = 0; kyss = k/y;
end;

shocks;
  var exi; stderr 0.05;
  var enw; stderr 0.01;
end;
@#include "alt_shocks.mod"
