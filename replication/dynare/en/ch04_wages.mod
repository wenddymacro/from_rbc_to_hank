// ============================================================================
// Code for "From RBC to HANK: Building DSGE Models Block by Block"
// Chapter 4. Sticky wages: the complete medium-scale model
// Description: adds differentiated labour and Calvo wages to Chapter 3; later chapters and the appendices start from this file
// Run: dynare ch04_wages
// Results: impulse responses in oo_.irfs, steady state in oo_.steady_state
// Author: Wenli Xu, Faculty of Finance, City University of Macau, wlxu@cityu.edu.mo
// Version: December 2026, run with Dynare 7.1 under MATLAB R2021a and GNU Octave 11
// ============================================================================
// Lines that differ from Chapter 3 are marked (*)

var y c x n k w rk rr lam a g q u au zeta z mc infl pstar dp f1 f2 rn
    nd piw wstar dw h1 h2;   // (*) effective labour, wage inflation, reset wage, dispersion, two present values
varexo ea eg ei ez er;

parameters beta sigma phi chi alpha delta rhoa rhog nss gy gss h kappa psi a1 rhoi rhoz
           eps theta rhor phipi phiy rnss yss
           epsw thetaw;
beta = 0.99; sigma = 2; phi = 1; alpha = 0.33; delta = 0.025;
rhoa = 0.95; rhog = 0.90; nss = 0.3; gy = 0.2;
h = 0.7; kappa = 4; psi = 0.5; rhoi = 0.90; rhoz = 0.90;
eps = 6; theta = 0.75; rhor = 0.8; phipi = 1.7; phiy = 0.125;
epsw   = 6;         // (*) elasticity of substitution between labour types
thetaw = 0.75;      // (*) probability of keeping the wage

// Equation numbers as in the tables of the section "The Complete Model"
model;
  [name='marginal utility']   // (1)
  lam = exp(z)*(c-h*c(-1))^(-sigma);
  [name='wage inflation (*)']   // (2)
  piw = infl*w/w(-1);
  [name='present value of labour income (*)']   // (3)
  h1 = lam*w*nd+beta*thetaw*piw(+1)^(epsw-1)*h1(+1);
  [name='present value of labour disutility (*)']   // (4)
  h2 = chi*exp(z)*nd^(1+phi)+beta*thetaw*piw(+1)^(epsw*(1+phi))*h2(+1);
  [name='optimal reset wage (*)']   // (5)
  wstar^(1+epsw*phi) = epsw/(epsw-1)*h2/h1;
  [name='wage index (*)']   // (6)
  1 = thetaw*piw^(epsw-1)+(1-thetaw)*wstar^(1-epsw);
  [name='wage dispersion (*)']   // (7)
  dw = (1-thetaw)*wstar^(-epsw)+thetaw*piw^epsw*dw(-1);
  [name='hours and effective labour (*)']   // (8)
  n = dw*nd;
  [name='investment demand']   // (9)
  1 = q*exp(zeta)*(1-kappa/2*(x/x(-1)-1)^2-kappa*(x/x(-1)-1)*x/x(-1))
      +beta*lam(+1)/lam*q(+1)*exp(zeta(+1))*kappa*(x(+1)/x-1)*(x(+1)/x)^2;
  [name='value of capital']   // (10)
  q = beta*lam(+1)/lam*(rk(+1)*u(+1)-au(+1)+(1-delta)*q(+1));
  [name='utilisation']   // (11)
  rk = a1*(1+psi/(1-psi)*(u-1));
  [name='utilisation cost']   // (12)
  au = a1*((u-1)+psi/(1-psi)*(u-1)^2/2);
  [name='nominal bond Euler equation']   // (13)
  1 = beta*lam(+1)/lam*rn/infl(+1);
  [name='real interest rate']   // (14)
  rr = rn/infl(+1);
  [name='production function (*)']   // (15)
  y*dp = exp(a)*(u*k(-1))^alpha*nd^(1-alpha);
  [name='labour demand (*)']   // (16)
  w = (1-alpha)*mc*y*dp/nd;
  [name='capital demand']   // (17)
  rk = alpha*mc*y*dp/(u*k(-1));
  [name='present value of revenue']   // (18)
  f1 = lam*y+beta*theta*infl(+1)^(eps-1)*f1(+1);
  [name='present value of cost']   // (19)
  f2 = lam*mc*y+beta*theta*infl(+1)^eps*f2(+1);
  [name='optimal reset price']   // (20)
  pstar = eps/(eps-1)*f2/f1;
  [name='price index']   // (21)
  1 = theta*infl^(eps-1)+(1-theta)*pstar^(1-eps);
  [name='price dispersion']   // (22)
  dp = (1-theta)*pstar^(-eps)+theta*infl^eps*dp(-1);
  [name='capital accumulation']   // (23)
  k = (1-delta)*k(-1)+exp(zeta)*x*(1-kappa/2*(x/x(-1)-1)^2);
  [name='resource constraint']   // (24)
  y = c+x+g+au*k(-1);
  [name='monetary policy rule']   // (25)
  rn/rnss = (rn(-1)/rnss)^rhor*(infl^phipi*(y/yss)^phiy)^(1-rhor)*exp(er);
  [name='productivity']   // (26)
  a = rhoa*a(-1)+ea;
  [name='government purchases']   // (27)
  log(g/gss) = rhog*log(g(-1)/gss)+eg;
  [name='investment efficiency']   // (28)
  zeta = rhoi*zeta(-1)+ei;
  [name='preference']   // (29)
  z = rhoz*z(-1)+ez;
end;

steady_state_model;
  a = 0; zeta = 0; z = 0;
  q = 1; u = 1; au = 0;
  infl = 1; pstar = 1; dp = 1; piw = 1; wstar = 1; dw = 1;
  mc   = (eps-1)/eps;
  n    = nss;
  nd   = n;
  rnss = 1/beta;
  rn   = rnss;
  rr   = rnss;
  rk   = 1/beta-1+delta;
  a1   = rk;
  k    = n*(alpha*mc/rk)^(1/(1-alpha));
  yss  = k^alpha*n^(1-alpha);
  y    = yss;
  x    = delta*k;
  gss  = gy*y;
  g    = gss;
  c    = y-x-g;
  w    = (1-alpha)*mc*y/n;
  lam  = ((1-h)*c)^(-sigma);
  chi  = (epsw-1)/epsw*lam*w/n^phi;   // (*) allows for the wage markup
  f1   = lam*y/(1-beta*theta);
  f2   = mc*f1;
  h1   = lam*w*n/(1-beta*thetaw);
  h2   = chi*n^(1+phi)/(1-beta*thetaw);
end;

steady;
check;

@#ifndef CASE
shocks;
  var ea; stderr 0.007;
  var eg; stderr 0.01;
  var ei; stderr 0.01;
  var ez; stderr 0.01;
  var er; stderr 0.0025;
end;

stoch_simul(order=1, irf=40) y c x n w infl piw rn rr mc q u k dp dw rk a g;
@#endif
