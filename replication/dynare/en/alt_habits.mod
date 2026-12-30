// ============================================================================
// Code for "From RBC to HANK: Building DSGE Models Block by Block"
// Appendix D. Internal habits and a fixed reference level
// Description: the reference for habits becomes own past consumption or a fixed steady-state level
// Run: dynare alt_habits
// Option: -DFIXED=1, the reference is steady-state consumption
// Needs in the same folder: ch04_wages.mod and alt_shocks.mod
// Results: impulse responses in oo_.irfs, steady state in oo_.steady_state
// Author: Wenli Xu, Faculty of Finance, City University of Macau, wlxu@cityu.edu.mo
// Version: December 2026, run with Dynare 7.1 under MATLAB R2021a and GNU Octave 11
// ============================================================================
@#define CASE = 1
@#ifndef FIXED
@#define FIXED = 0        // 0: own past consumption; 1: fixed steady-state consumption
@#endif
@#if FIXED
parameters css;
@#endif
@#include "ch04_wages.mod"

model_replace('marginal utility');
  [name='marginal utility']
@#if FIXED
  lam = exp(z)*(c-h*css)^(-sigma);
@#else
  lam = exp(z)*(c-h*c(-1))^(-sigma)-beta*h*exp(z(+1))*(c(+1)-h*c)^(-sigma);
@#endif
end;

steady_state_model;       // marginal utility changes, so everything that depends on it is recomputed
@#if FIXED
  css  = c;
@#else
  lam  = (1-beta*h)*((1-h)*c)^(-sigma);
@#endif
  chi  = (epsw-1)/epsw*lam*w/n^phi;
  f1   = lam*y/(1-beta*theta);
  f2   = mc*f1;
  h1   = lam*w*n/(1-beta*thetaw);
  h2   = chi*n^(1+phi)/(1-beta*thetaw);
end;

@#include "alt_shocks.mod"
