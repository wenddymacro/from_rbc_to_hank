// ============================================================================
// Code for "From RBC to HANK: Building DSGE Models Block by Block"
// Chapter 9. The two-agent New Keynesian model (TANK)
// Description: adds households that cannot save, public debt and transfers
// Run: dynare ch09_tank
// Option: -DLH=0.001, share of the hand-to-mouth; near zero it is a representative household
// Results: impulse responses in oo_.irfs, steady state in oo_.steady_state
// Author: Wenli Xu, Faculty of Finance, City University of Macau, wlxu@cityu.edu.mo
// Version: December 2026, run with Dynare 7.1 under MATLAB R2021a and GNU Octave 11
// ============================================================================
// Skeleton: Chapter 4 without habits and variable utilisation; lines that differ are marked (*)

var y c x n k w rk rr lam a g q mc infl pstar dp f1 f2 rn nd piw wstar dw h1 h2 z
    cs ch           // (*) consumption of savers and of hand-to-mouth households
    lamh lamu       // (*) marginal utility of the hand-to-mouth and of the union
    d               // (*) firm profits
    b t tr trh;     // (*) public debt, tax, universal transfer, targeted transfer
varexo ea eg ez er etr etrh;

parameters beta sigma phi chi alpha delta rhoa rhog rhoz nss gy gss kappa
           eps theta rhor phipi phiy rnss yss epsw thetaw
           lh dh th dss phib tss rhotr;
beta = 0.99; sigma = 2; phi = 1; alpha = 0.33; delta = 0.025;
rhoa = 0.95; rhog = 0.90; rhoz = 0.90; nss = 0.3; gy = 0.2; kappa = 4;
eps = 6; theta = 0.75; rhor = 0.8; phipi = 1.7; phiy = 0.125;
epsw = 6; thetaw = 0.75;
@#ifndef LH
@#define LH = 0.3
@#endif
lh    = @{LH};      // (*) share of hand-to-mouth households
dh    = 0;          // (*) payment to each hand-to-mouth household per unit change in profits
phib  = 0.05;       // (*) response of taxes to debt
rhotr = 0;          // (*) persistence of transfers

// Equation numbers as in the tables of the section "The Complete Model"
model;
  [name='marginal utility of savers (*)']   // (1)
  lam = exp(z)*cs^(-sigma);
  [name='marginal utility of the hand-to-mouth (*)']   // (2)
  lamh = exp(z)*ch^(-sigma);
  [name='marginal utility used by the union (*)']   // (3)
  lamu = (1-lh)*lam+lh*lamh;
  [name='budget of the hand-to-mouth (*)']   // (4)
  ch = w*nd-t+tr+trh+dh*(d-dss)+th;
  [name='aggregate consumption (*)']   // (5)
  c = lh*ch+(1-lh)*cs;
  [name='profits (*)']   // (6)
  d = y-w*nd-rk*k(-1);
  [name='government budget (*)']   // (7)
  b+t = rn(-1)/infl*b(-1)+g+tr+lh*trh;
  [name='fiscal rule (*)']   // (8)
  t = tss+phib*b(-1);
  [name='universal transfer (*)']   // (9)
  tr/yss = rhotr*tr(-1)/yss+etr;
  [name='targeted transfer (*)']   // (10)
  lh*trh/yss = rhotr*lh*trh(-1)/yss+etrh;
  [name='nominal bond Euler equation']   // (11)
  1 = beta*lam(+1)/lam*rn/infl(+1);
  [name='real interest rate']   // (12)
  rr = rn/infl(+1);
  [name='wage inflation']   // (13)
  piw = infl*w/w(-1);
  [name='present value of labour income (*)']   // (14)
  h1 = lamu*w*nd+beta*thetaw*piw(+1)^(epsw-1)*h1(+1);
  [name='present value of labour disutility']   // (15)
  h2 = chi*exp(z)*nd^(1+phi)+beta*thetaw*piw(+1)^(epsw*(1+phi))*h2(+1);
  [name='optimal reset wage']   // (16)
  wstar^(1+epsw*phi) = epsw/(epsw-1)*h2/h1;
  [name='wage index']   // (17)
  1 = thetaw*piw^(epsw-1)+(1-thetaw)*wstar^(1-epsw);
  [name='wage dispersion']   // (18)
  dw = (1-thetaw)*wstar^(-epsw)+thetaw*piw^epsw*dw(-1);
  [name='hours and effective labour']   // (19)
  n = dw*nd;
  [name='investment demand']   // (20)
  1 = q*(1-kappa/2*(x/x(-1)-1)^2-kappa*(x/x(-1)-1)*x/x(-1))
      +beta*lam(+1)/lam*q(+1)*kappa*(x(+1)/x-1)*(x(+1)/x)^2;
  [name='value of capital']   // (21)
  q = beta*lam(+1)/lam*(rk(+1)+(1-delta)*q(+1));
  [name='production function']   // (22)
  y*dp = exp(a)*k(-1)^alpha*nd^(1-alpha);
  [name='labour demand']   // (23)
  w = (1-alpha)*mc*y*dp/nd;
  [name='capital demand']   // (24)
  rk = alpha*mc*y*dp/k(-1);
  [name='present value of revenue']   // (25)
  f1 = lam*y+beta*theta*infl(+1)^(eps-1)*f1(+1);
  [name='present value of cost']   // (26)
  f2 = lam*mc*y+beta*theta*infl(+1)^eps*f2(+1);
  [name='optimal reset price']   // (27)
  pstar = eps/(eps-1)*f2/f1;
  [name='price index']   // (28)
  1 = theta*infl^(eps-1)+(1-theta)*pstar^(1-eps);
  [name='price dispersion']   // (29)
  dp = (1-theta)*pstar^(-eps)+theta*infl^eps*dp(-1);
  [name='capital accumulation']   // (30)
  k = (1-delta)*k(-1)+x*(1-kappa/2*(x/x(-1)-1)^2);
  [name='resource constraint']   // (31)
  y = c+x+g;
  [name='monetary policy rule']   // (32)
  rn/rnss = (rn(-1)/rnss)^rhor*(infl^phipi*(y/yss)^phiy)^(1-rhor)*exp(er);
  [name='productivity']   // (33)
  a = rhoa*a(-1)+ea;
  [name='government purchases']   // (34)
  log(g/gss) = rhog*log(g(-1)/gss)+eg;
  [name='preference']   // (35)
  z = rhoz*z(-1)+ez;
end;

steady_state_model;
  a = 0; z = 0; q = 1; infl = 1; pstar = 1; dp = 1; piw = 1; wstar = 1; dw = 1;
  b = 0; tr = 0; trh = 0;
  mc   = (eps-1)/eps;
  n    = nss;
  nd   = n;
  rnss = 1/beta;
  rn   = rnss;
  rr   = rnss;
  rk   = 1/beta-1+delta;
  k    = n*(alpha*mc/rk)^(1/(1-alpha));
  yss  = k^alpha*n^(1-alpha);
  y    = yss;
  x    = delta*k;
  gss  = gy*y;
  g    = gss;
  tss  = g;
  t    = tss;
  c    = y-x-g;
  w    = (1-alpha)*mc*y/n;
  dss  = y-w*n-rk*k;
  d    = dss;
  cs   = c;                       // (*) a steady-state transfer equalises consumption
  ch   = c;
  th   = ch-(w*n-t);
  lam  = cs^(-sigma);
  lamh = ch^(-sigma);
  lamu = (1-lh)*lam+lh*lamh;
  chi  = (epsw-1)/epsw*lamu*w/n^phi;
  f1   = lam*y/(1-beta*theta);
  f2   = mc*f1;
  h1   = lamu*w*n/(1-beta*thetaw);
  h2   = chi*n^(1+phi)/(1-beta*thetaw);
end;

steady;
check;

@#ifndef CASE
shocks;
  var ea; stderr 0.007;
  var eg; stderr 0.01;
  var ez; stderr 0.01;
  var er; stderr 0.0025;
  var etr; stderr 0.01;      // 1% of output
  var etrh; stderr 0.01;
end;

stoch_simul(order=1, irf=40) y c cs ch x n w infl rn rr d b t tr trh q k;
@#endif
