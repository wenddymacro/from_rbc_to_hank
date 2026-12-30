// ============================================================================
// Code for "From RBC to HANK: Building DSGE Models Block by Block"
// Appendix D. Public services in utility
// Description: government purchases may substitute for or complement private consumption
// Run: dynare alt_publicgood
// Option: -DTHG=-0.3, a negative value means complements
// Needs in the same folder: ch04_wages.mod and alt_shocks.mod
// Results: impulse responses in oo_.irfs, steady state in oo_.steady_state
// Author: Wenli Xu, Faculty of Finance, City University of Macau, wlxu@cityu.edu.mo
// Version: December 2026, run with Dynare 7.1 under MATLAB R2021a and GNU Octave 11
// ============================================================================
@#define CASE = 1
@#ifndef THG
@#define THG = 0.3
@#endif
parameters thg;
thg = @{THG};             // private consumption equivalent of public services; positive: substitutes, negative: complements

@#include "ch04_wages.mod"

model_replace('marginal utility');
  [name='marginal utility']
  lam = exp(z)*(c+thg*g-h*(c(-1)+thg*g(-1)))^(-sigma);
end;

steady_state_model;
  lam  = ((1-h)*(c+thg*g))^(-sigma);
  chi  = (epsw-1)/epsw*lam*w/n^phi;
  f1   = lam*y/(1-beta*theta);
  f2   = mc*f1;
  h1   = lam*w*n/(1-beta*thetaw);
  h2   = chi*n^(1+phi)/(1-beta*thetaw);
end;

@#include "alt_shocks.mod"
