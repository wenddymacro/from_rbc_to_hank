// ============================================================================
// Code for "From RBC to HANK: Building DSGE Models Block by Block"
// Chapter 10. The tractable HANK model (THANK)
// Description: adds the risk of losing income and precautionary saving to Chapter 9
// Run: dynare ch10_thank
// Option: -DCYC=5 or -5, cyclicality of income risk; positive means risk rises in recessions
// Results: impulse responses in oo_.irfs, steady state in oo_.steady_state
// Author: Wenli Xu, Faculty of Finance, City University of Macau, wlxu@cityu.edu.mo
// Version: December 2026, run with Dynare 7.1 under MATLAB R2021a and GNU Octave 11
// ============================================================================
// Lines that differ from Chapter 9 are marked (*)

var y c x n k w rk rr lam a g q mc infl pstar dp f1 f2 rn nd piw wstar dw h1 h2 z
    cs ch           // consumption of savers and of hand-to-mouth households
    lamh lamu       // marginal utility of the hand-to-mouth and of the union
    d               // firm profits
    t tr trh        // tax, universal transfer, targeted transfer
    hr v;           // (*) probability of losing income, income-risk process
varexo ea eg ez er etr etrh ev;   // (*) the income-risk shock ev is new

parameters beta sigma phi chi alpha delta rhoa rhog rhoz nss gy gss kappa
           eps theta rhor phipi phiy rnss yss epsw thetaw
           lh dh th dss rhotr
           sbar gap cyc rhov;
beta = 0.99; sigma = 2; phi = 1; alpha = 0.33; delta = 0.025;
rhoa = 0.95; rhog = 0.90; rhoz = 0.90; nss = 0.3; gy = 0.2; kappa = 4;
eps = 6; theta = 0.75; rhor = 0.8; phipi = 1.7; phiy = 0.125;
epsw = 6; thetaw = 0.75;
@#ifndef LH
@#define LH = 0.3
@#endif
lh    = @{LH};      // share of hand-to-mouth households
dh    = 0;          // payment to each hand-to-mouth household per unit change in profits
rhotr = 0;          // persistence of transfers
sbar  = 0.98;       // (*) probability that a saver remains a saver
gap   = 1.2;        // (*) steady-state consumption gap cs/ch
@#ifndef CYC
@#define CYC = 0
@#endif
cyc   = @{CYC};     // (*) cyclicality of risk, positive if risk rises in recessions
rhov  = 0.90;       // (*) persistence of the risk shock

// Equation numbers as in the tables of the section "The Complete Model"
model;
  [name='marginal utility of savers']   // (1)
  lam = exp(z)*cs^(-sigma);
  [name='marginal utility of the hand-to-mouth']   // (2)
  lamh = exp(z)*ch^(-sigma);
  [name='marginal utility used by the union']   // (3)
  lamu = (1-lh)*lam+lh*lamh;
  [name='budget of the hand-to-mouth']   // (4)
  ch = w*nd-t+tr+trh+dh*(d-dss)+th;
  [name='aggregate consumption']   // (5)
  c = lh*ch+(1-lh)*cs;
  [name='profits']   // (6)
  d = y-w*nd-rk*k(-1);
  [name='balanced budget (*)']   // (7)
  t = g+tr+lh*trh;
  [name='universal transfer']   // (8)
  tr/yss = rhotr*tr(-1)/yss+etr;
  [name='targeted transfer']   // (9)
  lh*trh/yss = rhotr*lh*trh(-1)/yss+etrh;
  [name='probability of losing income (*)']   // (10)
  hr = (1-sbar)*(y/yss)^(-cyc)*exp(v);
  [name='income-risk process (*)']   // (11)
  v = rhov*v(-1)+ev;
  [name='nominal bond Euler equation with self-insurance (*)']   // (12)
  1 = beta*((1-hr(+1))*lam(+1)+hr(+1)*lamh(+1))/lam*rn/infl(+1);
  [name='real interest rate']   // (13)
  rr = rn/infl(+1);
  [name='wage inflation']   // (14)
  piw = infl*w/w(-1);
  [name='present value of labour income']   // (15)
  h1 = lamu*w*nd+beta*thetaw*piw(+1)^(epsw-1)*h1(+1);
  [name='present value of labour disutility']   // (16)
  h2 = chi*exp(z)*nd^(1+phi)+beta*thetaw*piw(+1)^(epsw*(1+phi))*h2(+1);
  [name='optimal reset wage']   // (17)
  wstar^(1+epsw*phi) = epsw/(epsw-1)*h2/h1;
  [name='wage index']   // (18)
  1 = thetaw*piw^(epsw-1)+(1-thetaw)*wstar^(1-epsw);
  [name='wage dispersion']   // (19)
  dw = (1-thetaw)*wstar^(-epsw)+thetaw*piw^epsw*dw(-1);
  [name='hours and effective labour']   // (20)
  n = dw*nd;
  [name='investment demand']   // (21)
  1 = q*(1-kappa/2*(x/x(-1)-1)^2-kappa*(x/x(-1)-1)*x/x(-1))
      +beta*lam(+1)/lam*q(+1)*kappa*(x(+1)/x-1)*(x(+1)/x)^2;
  [name='value of capital']   // (22)
  q = beta*lam(+1)/lam*(rk(+1)+(1-delta)*q(+1));
  [name='production function']   // (23)
  y*dp = exp(a)*k(-1)^alpha*nd^(1-alpha);
  [name='labour demand']   // (24)
  w = (1-alpha)*mc*y*dp/nd;
  [name='capital demand']   // (25)
  rk = alpha*mc*y*dp/k(-1);
  [name='present value of revenue']   // (26)
  f1 = lam*y+beta*theta*infl(+1)^(eps-1)*f1(+1);
  [name='present value of cost']   // (27)
  f2 = lam*mc*y+beta*theta*infl(+1)^eps*f2(+1);
  [name='optimal reset price']   // (28)
  pstar = eps/(eps-1)*f2/f1;
  [name='price index']   // (29)
  1 = theta*infl^(eps-1)+(1-theta)*pstar^(1-eps);
  [name='price dispersion']   // (30)
  dp = (1-theta)*pstar^(-eps)+theta*infl^eps*dp(-1);
  [name='capital accumulation']   // (31)
  k = (1-delta)*k(-1)+x*(1-kappa/2*(x/x(-1)-1)^2);
  [name='resource constraint']   // (32)
  y = c+x+g;
  [name='monetary policy rule']   // (33)
  rn/rnss = (rn(-1)/rnss)^rhor*(infl^phipi*(y/yss)^phiy)^(1-rhor)*exp(er);
  [name='productivity']   // (34)
  a = rhoa*a(-1)+ea;
  [name='government purchases']   // (35)
  log(g/gss) = rhog*log(g(-1)/gss)+eg;
  [name='preference']   // (36)
  z = rhoz*z(-1)+ez;
end;

steady_state_model;
  a = 0; z = 0; q = 1; infl = 1; pstar = 1; dp = 1; piw = 1; wstar = 1; dw = 1;
  v = 0; hr = 1-sbar; tr = 0; trh = 0;
  mc   = (eps-1)/eps;
  n    = nss;
  nd   = n;
  rnss = 1/(beta*(sbar+(1-sbar)*gap^sigma));   // (*) precautionary saving lowers the interest rate
  rn   = rnss;
  rr   = rnss;
  rk   = 1/beta-1+delta;
  k    = n*(alpha*mc/rk)^(1/(1-alpha));
  yss  = k^alpha*n^(1-alpha);
  y    = yss;
  x    = delta*k;
  gss  = gy*y;
  g    = gss;
  t    = g;
  c    = y-x-g;
  w    = (1-alpha)*mc*y/n;
  dss  = y-w*n-rk*k;
  d    = dss;
  ch   = c/(lh+(1-lh)*gap);       // (*) savers consume more
  cs   = gap*ch;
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
  var ev; stderr 0.25;       // (*) risk rises by one quarter
end;

stoch_simul(order=1, irf=40) y c cs ch x n w infl rn rr d t tr trh q k hr v;
@#endif
