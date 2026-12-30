// ============================================================================
// Code for "From RBC to HANK: Building DSGE Models Block by Block"
// Chapter 1. The real business cycle model
// Description: households choose consumption, hours and capital, firms are competitive; quarterly, all quantities real and per capita
// Run: dynare ch01_rbc
// Results: impulse responses in oo_.irfs, steady state in oo_.steady_state
// Author: Wenli Xu, Faculty of Finance, City University of Macau, wlxu@cityu.edu.mo
// Version: December 2026, run with Dynare 7.1 under MATLAB R2021a and GNU Octave 11
// ============================================================================

var y c x n k       // output, consumption, investment, hours, end-of-period capital
    w rk rr lam     // wage, rental rate, real rate, marginal utility
    a g;            // productivity, government purchases
varexo ea eg;       // productivity and government spending shocks

parameters beta sigma phi chi alpha delta rhoa rhog nss gy gss;
beta  = 0.99;       // discount factor
sigma = 2;          // relative risk aversion
phi   = 1;          // inverse Frisch elasticity
alpha = 0.33;       // capital share
delta = 0.025;      // depreciation rate
rhoa  = 0.95;       // persistence of productivity
rhog  = 0.90;       // persistence of government purchases
nss   = 0.3;        // steady-state hours
gy    = 0.2;        // share of government purchases in output

// Equation numbers as in the tables of the section "The Complete Model"
model;
  [name='marginal utility']   // (1)
  lam = c^(-sigma);
  [name='labour supply']   // (2)
  chi*n^phi = lam*w;
  [name='Euler equation for capital']   // (3)
  lam = beta*lam(+1)*(rk(+1)+1-delta);
  [name='real interest rate']   // (4)
  1 = beta*lam(+1)/lam*rr;
  [name='production function']   // (5)
  y = exp(a)*k(-1)^alpha*n^(1-alpha);
  [name='labour demand']   // (6)
  w = (1-alpha)*y/n;
  [name='capital demand']   // (7)
  rk = alpha*y/k(-1);
  [name='capital accumulation']   // (8)
  k = (1-delta)*k(-1)+x;
  [name='resource constraint']   // (9)
  y = c+x+g;
  [name='productivity']   // (10)
  a = rhoa*a(-1)+ea;
  [name='government purchases']   // (11)
  log(g/gss) = rhog*log(g(-1)/gss)+eg;
end;

steady_state_model;
  a   = 0;
  n   = nss;
  rr  = 1/beta;
  rk  = 1/beta-1+delta;
  k   = n*(alpha/rk)^(1/(1-alpha));
  y   = k^alpha*n^(1-alpha);
  x   = delta*k;
  gss = gy*y;
  g   = gss;
  c   = y-x-g;
  w   = (1-alpha)*y/n;
  lam = c^(-sigma);
  chi = lam*w/n^phi;      // backed out from the hours target
end;

steady;
check;

@#ifndef CASE
shocks;
  var ea; stderr 0.007;
  var eg; stderr 0.01;
end;

stoch_simul(order=1, irf=40, hp_filter=1600) y c x n w rr k a g rk;
@#endif
