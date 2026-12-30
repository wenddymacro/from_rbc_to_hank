// ============================================================================
// Code for "From RBC to HANK: Building DSGE Models Block by Block"
// Chapter 2. Real frictions: habits, investment adjustment costs, utilisation
// Description: adds three real frictions to Chapter 1 so that responses become hump-shaped
// Run: dynare ch02_frictions
// Results: impulse responses in oo_.irfs, steady state in oo_.steady_state
// Author: Wenli Xu, Faculty of Finance, City University of Macau, wlxu@cityu.edu.mo
// Version: December 2026, run with Dynare 7.1 under MATLAB R2021a and GNU Octave 11
// ============================================================================
// Lines that differ from Chapter 1 are marked (*)

var y c x n k w rk rr lam a g
    q u au          // (*) Tobin's q, utilisation, utilisation cost
    zeta z;         // (*) investment efficiency, preference
varexo ea eg ei ez;

parameters beta sigma phi chi alpha delta rhoa rhog nss gy gss
           h kappa psi a1 rhoi rhoz;
beta = 0.99; sigma = 2; phi = 1; alpha = 0.33; delta = 0.025;
rhoa = 0.95; rhog = 0.90; nss = 0.3; gy = 0.2;
h     = 0.7;        // (*) external habit
kappa = 4;          // (*) curvature of investment adjustment costs
psi   = 0.5;        // (*) curvature of utilisation costs, between 0 and 1
rhoi  = 0.90;       // (*) persistence of investment efficiency
rhoz  = 0.90;       // (*) persistence of preferences

// Equation numbers as in the tables of the section "The Complete Model"
model;
  [name='marginal utility (*)']   // (1)
  lam = exp(z)*(c-h*c(-1))^(-sigma);
  [name='labour supply (*)']   // (2)
  chi*exp(z)*n^phi = lam*w;
  [name='investment demand (*)']   // (3)
  1 = q*exp(zeta)*(1-kappa/2*(x/x(-1)-1)^2-kappa*(x/x(-1)-1)*x/x(-1))
      +beta*lam(+1)/lam*q(+1)*exp(zeta(+1))*kappa*(x(+1)/x-1)*(x(+1)/x)^2;
  [name='value of capital (*)']   // (4)
  q = beta*lam(+1)/lam*(rk(+1)*u(+1)-au(+1)+(1-delta)*q(+1));
  [name='utilisation (*)']   // (5)
  rk = a1*(1+psi/(1-psi)*(u-1));
  [name='utilisation cost (*)']   // (6)
  au = a1*((u-1)+psi/(1-psi)*(u-1)^2/2);
  [name='real interest rate']   // (7)
  1 = beta*lam(+1)/lam*rr;
  [name='production function (*)']   // (8)
  y = exp(a)*(u*k(-1))^alpha*n^(1-alpha);
  [name='labour demand']   // (9)
  w = (1-alpha)*y/n;
  [name='capital demand (*)']   // (10)
  rk = alpha*y/(u*k(-1));
  [name='capital accumulation (*)']   // (11)
  k = (1-delta)*k(-1)+exp(zeta)*x*(1-kappa/2*(x/x(-1)-1)^2);
  [name='resource constraint (*)']   // (12)
  y = c+x+g+au*k(-1);
  [name='productivity']   // (13)
  a = rhoa*a(-1)+ea;
  [name='government purchases']   // (14)
  log(g/gss) = rhog*log(g(-1)/gss)+eg;
  [name='investment efficiency (*)']   // (15)
  zeta = rhoi*zeta(-1)+ei;
  [name='preference (*)']   // (16)
  z = rhoz*z(-1)+ez;
end;

steady_state_model;
  a = 0; zeta = 0; z = 0;
  q = 1; u = 1; au = 0;
  n   = nss;
  rr  = 1/beta;
  rk  = 1/beta-1+delta;
  a1  = rk;               // makes steady-state utilisation equal to one
  k   = n*(alpha/rk)^(1/(1-alpha));
  y   = k^alpha*n^(1-alpha);
  x   = delta*k;
  gss = gy*y;
  g   = gss;
  c   = y-x-g;
  w   = (1-alpha)*y/n;
  lam = ((1-h)*c)^(-sigma);
  chi = lam*w/n^phi;
end;

steady;
check;

@#ifndef CASE
shocks;
  var ea; stderr 0.007;
  var eg; stderr 0.01;
  var ei; stderr 0.01;
  var ez; stderr 0.01;
end;

stoch_simul(order=1, irf=40) y c x n w rr q u k rk a g;
@#endif
