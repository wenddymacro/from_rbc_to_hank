// ============================================================================
// Code for "From RBC to HANK: Building DSGE Models Block by Block"
// Appendix D. Intermediate inputs and fixed costs
// Description: firms buy each other's products as inputs and pay a fixed cost
// Run: dynare alt_materials
// Option: -DMAT=0, no intermediate inputs
// Option: -DFIX=0, no fixed cost
// Needs in the same folder: ch04_wages.mod and alt_shocks.mod
// Results: impulse responses in oo_.irfs, steady state in oo_.steady_state
// Author: Wenli Xu, Faculty of Finance, City University of Macau, wlxu@cityu.edu.mo
// Version: December 2026, run with Dynare 7.1 under MATLAB R2021a and GNU Octave 11
// ============================================================================
@#define CASE = 1
@#ifndef MAT
@#define MAT = 0.5
@#endif
@#ifndef FIX
@#define FIX = 1          // 1: a fixed cost that makes steady-state profits zero; 0: none
@#endif
parameters mat fix;
mat = @{MAT};             // output elasticity of intermediate inputs

@#include "ch04_wages.mod"
var yg mi;                // gross output, intermediate inputs; y is value added

model_replace('production function (*)');
  [name='gross output']
  yg = exp(a)*mi^mat*((u*k(-1))^alpha*nd^(1-alpha))^(1-mat);
  [name='market for goods: value added plus materials']
  (y+mi)*dp = yg-fix;
  [name='demand for intermediate inputs']
  mi = mat*mc*yg;
end;
model_replace('labour demand (*)');
  [name='labour demand']
  w = (1-mat)*(1-alpha)*mc*yg/nd;
end;
model_replace('capital demand');
  [name='capital demand']
  rk = (1-mat)*alpha*mc*yg/(u*k(-1));
end;
model_replace('present value of revenue');     // every good is sold to final users and to other firms
  [name='present value of revenue']
  f1 = lam*(y+mi)+beta*theta*infl(+1)^(eps-1)*f1(+1);
end;
model_replace('present value of cost');
  [name='present value of cost']
  f2 = lam*mc*(y+mi)+beta*theta*infl(+1)^eps*f2(+1);
end;

steady_state_model;
  yg   = n*((mat*mc)^mat*((1-mat)*alpha*mc/rk)^((1-mat)*alpha))^(1/((1-alpha)*(1-mat)));
  mi   = mat*mc*yg;
  k    = (1-mat)*alpha*mc*yg/rk;
  fix  = @{FIX}*(1-mc)*yg;
  yss  = yg-mi-fix;
  y    = yss;
  x    = delta*k;
  gss  = gy*y;
  g    = gss;
  c    = y-x-g;
  w    = (1-mat)*(1-alpha)*mc*yg/n;
  lam  = ((1-h)*c)^(-sigma);
  chi  = (epsw-1)/epsw*lam*w/n^phi;
  f1   = lam*(y+mi)/(1-beta*theta);
  f2   = mc*f1;
  h1   = lam*w*n/(1-beta*thetaw);
  h2   = chi*n^(1+phi)/(1-beta*thetaw);
end;

@#include "alt_shocks.mod"
