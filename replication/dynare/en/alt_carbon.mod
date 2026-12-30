// ============================================================================
// Code for "From RBC to HANK: Building DSGE Models Block by Block"
// Appendix F. Cap-and-trade and an intensity target
// Description: emissions, or emissions per unit of output, are given and the allowance market sets the carbon price
// Run: dynare alt_carbon
// Option: -DTOOL=2, intensity target
// Needs in the same folder: ch08_climate.mod and alt_shocks.mod
// Results: impulse responses in oo_.irfs, steady state in oo_.steady_state
// Author: Wenli Xu, Faculty of Finance, City University of Macau, wlxu@cityu.edu.mo
// Version: December 2026, run with Dynare 7.1 under MATLAB R2021a and GNU Octave 11
// ============================================================================
@#define CASE = 1
@#ifndef TOOL
@#define TOOL = 1         // 1: a cap on emissions; 2: a cap on emissions per unit of output
@#endif
parameters limss;
@#include "ch08_climate.mod"
var lim;                  // the limit on emissions

model_replace('carbon price (*)');
  [name='allowance market']
@#if TOOL == 1
  em = lim;
@#else
  em = lim*y;
@#endif
  [name='limit; a positive epc tightens it']
  log(lim/limss) = rhopc*log(lim(-1)/limss)-epc;
end;

steady_state_model;
@#if TOOL == 1
  limss = em;
@#else
  limss = em/y;
@#endif
  lim = limss;
end;

shocks;
  var ekc; stderr 0.01;
  var epc; stderr 0.01;
end;
@#include "alt_shocks.mod"
