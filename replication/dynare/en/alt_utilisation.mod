// ============================================================================
// Code for "From RBC to HANK: Building DSGE Models Block by Block"
// Appendix D. Utilisation that works through depreciation
// Description: running machines harder wears them out faster; can be mixed with the resource cost of Chapter 4
// Run: dynare alt_utilisation
// Option: -DWDEP=0.5, share of depreciation in the marginal cost
// Needs in the same folder: ch04_wages.mod and alt_shocks.mod
// Results: impulse responses in oo_.irfs, steady state in oo_.steady_state
// Author: Wenli Xu, Faculty of Finance, City University of Macau, wlxu@cityu.edu.mo
// Version: December 2026, run with Dynare 7.1 under MATLAB R2021a and GNU Octave 11
// ============================================================================
@#define CASE = 1
@#ifndef WDEP
@#define WDEP = 1
@#endif
parameters wdep;
wdep = @{WDEP};           // share of depreciation in the marginal cost; 0 gives back Chapter 4

@#include "ch04_wages.mod"
var dep;                  // depreciation rate

model_replace('utilisation');
  [name='utilisation']
  rk = (1-wdep+wdep*q)*a1*(1+psi/(1-psi)*(u-1));
end;
model_replace('utilisation cost');
  [name='utilisation cost']
  au = (1-wdep)*a1*((u-1)+psi/(1-psi)*(u-1)^2/2);
  [name='depreciation rate']
  dep = delta+wdep*a1*((u-1)+psi/(1-psi)*(u-1)^2/2);
end;
model_replace('value of capital');
  [name='value of capital']
  q = beta*lam(+1)/lam*(rk(+1)*u(+1)-au(+1)+(1-dep(+1))*q(+1));
end;
model_replace('capital accumulation');
  [name='capital accumulation']
  k = (1-dep)*k(-1)+exp(zeta)*x*(1-kappa/2*(x/x(-1)-1)^2);
end;

steady_state_model;
  dep = delta;
end;

@#include "alt_shocks.mod"
