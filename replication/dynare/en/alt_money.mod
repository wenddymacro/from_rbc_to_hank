// ============================================================================
// Code for "From RBC to HANK: Building DSGE Models Block by Block"
// Appendix D. Money: motives for holding it and a quantity rule
// Description: money enters utility or saves transaction costs; policy follows an interest-rate or a money-growth rule
// Run: dynare alt_money
// Option: -DMOTIVE=2, money saves transaction costs
// Option: -DQUANTITY=1, money-growth rule
// Needs in the same folder: ch04_wages.mod and alt_shocks.mod
// Results: impulse responses in oo_.irfs, steady state in oo_.steady_state
// Author: Wenli Xu, Faculty of Finance, City University of Macau, wlxu@cityu.edu.mo
// Version: December 2026, run with Dynare 7.1 under MATLAB R2021a and GNU Octave 11
// ============================================================================
@#define CASE = 1
@#ifndef MOTIVE
@#define MOTIVE = 1       // 1: balances in utility; 2: balances save transaction costs
@#endif
@#ifndef QUANTITY
@#define QUANTITY = 0     // 0: interest-rate rule; 1: money-growth rule
@#endif
@#if MOTIVE == 1
parameters rmy sigm chim;
rmy  = 1;                 // real balances relative to quarterly output
sigm = 5;                 // elasticity of the marginal utility of money
@#else
parameters txa txb;
txa = 0.0111;             // part of the transaction cost that rises with velocity
txb = 0.07524;            // part that falls with velocity
@#endif
@#if QUANTITY
parameters rhom;
rhom = 0.5;               // persistence of money growth
@#endif

@#include "ch04_wages.mod"
var rm v;                 // real balances, velocity
@#if QUANTITY
var gm;                   // gross quarterly growth of nominal money
@#endif

model;
  [name='velocity']
  v = c/rm;
@#if MOTIVE == 1
  [name='money demand']
  chim*exp(z)*rm^(-sigm)/lam = 1-1/rn;
@#else
  [name='money demand']
  txa*v^2-txb = 1-1/rn;
@#endif
@#if QUANTITY
  [name='nominal money stock']
  rm*infl = gm*rm(-1);
@#endif
end;
@#if MOTIVE == 2
model_replace('marginal utility');
  [name='marginal utility']
  lam*(1+2*txa*v-2*sqrt(txa*txb)) = exp(z)*(c-h*c(-1))^(-sigma);
end;
model_replace('resource constraint');
  [name='resource constraint']
  y = c*(1+txa*v+txb/v-2*sqrt(txa*txb))+x+g+au*k(-1);
end;
@#endif
@#if QUANTITY
model_replace('monetary policy rule');
  [name='money growth; a positive er is a contraction']
  log(gm) = rhom*log(gm(-1))-er;
end;
@#endif

steady_state_model;
@#if QUANTITY
  gm = 1;
@#endif
@#if MOTIVE == 1
  rm   = rmy*y;
  v    = c/rm;
  chim = (1-beta)*lam*rm^sigm;
@#else
  v    = sqrt((1-beta+txb)/txa);
  c    = (y-x-g)/(1+txa*v+txb/v-2*sqrt(txa*txb));
  rm   = c/v;
  lam  = ((1-h)*c)^(-sigma)/(1+2*txa*v-2*sqrt(txa*txb));
  chi  = (epsw-1)/epsw*lam*w/n^phi;
  f1   = lam*y/(1-beta*theta);
  f2   = mc*f1;
  h1   = lam*w*n/(1-beta*thetaw);
  h2   = chi*n^(1+phi)/(1-beta*thetaw);
@#endif
end;

@#include "alt_shocks.mod"
