// ============================================================================
// Code for "From RBC to HANK: Building DSGE Models Block by Block"
// Appendix D. Capital adjustment costs
// Description: the cost depends on investment relative to capital instead of investment growth
// Run: dynare alt_capital
// Needs in the same folder: ch04_wages.mod and alt_shocks.mod
// Results: impulse responses in oo_.irfs, steady state in oo_.steady_state
// Author: Wenli Xu, Faculty of Finance, City University of Macau, wlxu@cityu.edu.mo
// Version: December 2026, run with Dynare 7.1 under MATLAB R2021a and GNU Octave 11
// ============================================================================
@#define CASE = 1
parameters phik;
phik = 10;                // cost coefficient; the elasticity of the price of capital to the investment rate is phik*delta = 0.25

@#include "ch04_wages.mod"

model_replace('investment demand');
  [name='investment demand']
  1 = q*exp(zeta)*(1-phik*(x/k(-1)-delta));
end;
model_replace('value of capital');
  [name='value of capital']
  q = beta*lam(+1)/lam*(rk(+1)*u(+1)-au(+1)+(1-delta)*q(+1)
      +q(+1)*exp(zeta(+1))*phik*(x(+1)/k*(x(+1)/k-delta)-(x(+1)/k-delta)^2/2));
end;
model_replace('capital accumulation');
  [name='capital accumulation']
  k = (1-delta)*k(-1)+exp(zeta)*(x-phik/2*(x/k(-1)-delta)^2*k(-1));
end;

@#include "alt_shocks.mod"
