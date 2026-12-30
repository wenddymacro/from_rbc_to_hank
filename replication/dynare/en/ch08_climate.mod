// ============================================================================
// Code for "From RBC to HANK: Building DSGE Models Block by Block"
// Chapter 8. Climate and carbon pricing
// Description: adds emissions, a carbon stock, climate damage, abatement and a carbon price to Chapter 4
// Run: dynare ch08_climate
// Results: impulse responses in oo_.irfs, steady state in oo_.steady_state
// Author: Wenli Xu, Faculty of Finance, City University of Macau, wlxu@cityu.edu.mo
// Version: December 2026, run with Dynare 7.1 under MATLAB R2021a and GNU Octave 11
// ============================================================================
// Lines that differ from Chapter 4 are marked (*)

var y c x n k w rk rr lam a g q u au zeta z mc infl pstar dp f1 f2 rn
    nd piw wstar dw h1 h2
    yg mcn          // (*) gross output, marginal cost net of climate items
    ab abc          // (*) abatement rate, abatement cost as a share of output
    em m dam        // (*) emissions, carbon stock, damage factor
    kc pc crev;     // (*) emission intensity, carbon price, carbon revenue
varexo ea eg ei ez er ekc epc;   // (*) shocks to emission intensity and to the carbon price

parameters beta sigma phi chi alpha delta rhoa rhog nss gy gss h kappa psi a1 rhoi rhoz
           eps theta rhor phipi phiy rnss yss
           epsw thetaw
           thab1 thab2 dm damss xim erow rhokc rhopc abss pcss;
beta = 0.99; sigma = 2; phi = 1; alpha = 0.33; delta = 0.025;
rhoa = 0.95; rhog = 0.90; nss = 0.3; gy = 0.2;
h = 0.7; kappa = 4; psi = 0.5; rhoi = 0.90; rhoz = 0.90;
eps = 6; theta = 0.75; rhor = 0.8; phipi = 1.7; phiy = 0.125;
epsw = 6; thetaw = 0.75;
thab1 = 0.074;      // (*) cost of full abatement as a share of output
thab2 = 2.6;        // (*) curvature of abatement costs
dm    = 0.0021;     // (*) quarterly decay of the carbon stock
damss = 0.005;      // (*) steady-state climate damage
erow  = 0;          // (*) emissions of the rest of the world
rhokc = 0.90;       // (*) persistence of emission intensity
rhopc = 0.90;       // (*) persistence of the carbon price
abss  = 0.20;       // (*) steady-state abatement rate

// Equation numbers as in the tables of the section "The Complete Model"
model;
  [name='marginal utility']   // (1)
  lam = exp(z)*(c-h*c(-1))^(-sigma);
  [name='wage inflation']   // (2)
  piw = infl*w/w(-1);
  [name='present value of labour income']   // (3)
  h1 = lam*w*nd+beta*thetaw*piw(+1)^(epsw-1)*h1(+1);
  [name='present value of labour disutility']   // (4)
  h2 = chi*exp(z)*nd^(1+phi)+beta*thetaw*piw(+1)^(epsw*(1+phi))*h2(+1);
  [name='optimal reset wage']   // (5)
  wstar^(1+epsw*phi) = epsw/(epsw-1)*h2/h1;
  [name='wage index']   // (6)
  1 = thetaw*piw^(epsw-1)+(1-thetaw)*wstar^(1-epsw);
  [name='wage dispersion']   // (7)
  dw = (1-thetaw)*wstar^(-epsw)+thetaw*piw^epsw*dw(-1);
  [name='hours and effective labour']   // (8)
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
  [name='gross output (*)']   // (15)
  yg = exp(a)*dam*(u*k(-1))^alpha*nd^(1-alpha);
  [name='net output (*)']   // (16)
  y*dp = (1-abc)*yg;
  [name='abatement cost (*)']   // (17)
  abc = thab1*ab^thab2;
  [name='optimal abatement (*)']   // (18)
  pc*kc = thab1*thab2*ab^(thab2-1);
  [name='net marginal cost (*)']   // (19)
  mcn = mc-abc-pc*kc*(1-ab);
  [name='emissions (*)']   // (20)
  em = kc*(1-ab)*yg;
  [name='carbon stock (*)']   // (21)
  m = (1-dm)*m(-1)+em+erow;
  [name='climate damage (*)']   // (22)
  dam = exp(-xim*m);
  [name='carbon revenue (*)']   // (23)
  crev = pc*em;
  [name='emission intensity (*)']   // (24)
  log(kc) = rhokc*log(kc(-1))+ekc;
  [name='carbon price (*)']   // (25)
  log(pc/pcss) = rhopc*log(pc(-1)/pcss)+epc;
  [name='labour demand (*)']   // (26)
  w = (1-alpha)*mcn*yg/nd;
  [name='capital demand (*)']   // (27)
  rk = alpha*mcn*yg/(u*k(-1));
  [name='present value of revenue']   // (28)
  f1 = lam*y+beta*theta*infl(+1)^(eps-1)*f1(+1);
  [name='present value of cost']   // (29)
  f2 = lam*mc*y+beta*theta*infl(+1)^eps*f2(+1);
  [name='optimal reset price']   // (30)
  pstar = eps/(eps-1)*f2/f1;
  [name='price index']   // (31)
  1 = theta*infl^(eps-1)+(1-theta)*pstar^(1-eps);
  [name='price dispersion']   // (32)
  dp = (1-theta)*pstar^(-eps)+theta*infl^eps*dp(-1);
  [name='capital accumulation']   // (33)
  k = (1-delta)*k(-1)+exp(zeta)*x*(1-kappa/2*(x/x(-1)-1)^2);
  [name='resource constraint']   // (34)
  y = c+x+g+au*k(-1);
  [name='monetary policy rule']   // (35)
  rn/rnss = (rn(-1)/rnss)^rhor*(infl^phipi*(y/yss)^phiy)^(1-rhor)*exp(er);
  [name='productivity']   // (36)
  a = rhoa*a(-1)+ea;
  [name='government purchases']   // (37)
  log(g/gss) = rhog*log(g(-1)/gss)+eg;
  [name='investment efficiency']   // (38)
  zeta = rhoi*zeta(-1)+ei;
  [name='preference']   // (39)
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
  kc = 1; ab = abss; dam = 1-damss;
  abc  = thab1*ab^thab2;
  pcss = thab1*thab2*ab^(thab2-1);       // (*) carbon price consistent with abatement
  pc   = pcss;
  mcn  = mc-abc-pc*(1-ab);
  k    = n*(alpha*mcn*dam/rk)^(1/(1-alpha));
  yg   = dam*k^alpha*n^(1-alpha);
  yss  = (1-abc)*yg;
  em   = (1-ab)*yg;
  m    = (em+erow)/dm;
  xim  = -log(dam)/m;                    // (*) backed out from the damage target
  crev = pc*em;
  y    = yss;
  x    = delta*k;
  gss  = gy*y;
  g    = gss;
  c    = y-x-g;
  w    = (1-alpha)*mcn*yg/n;
  lam  = ((1-h)*c)^(-sigma);
  chi  = (epsw-1)/epsw*lam*w/n^phi;   // allows for the wage markup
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
  var ekc; stderr 0.01;
  var epc; stderr 0.10;
end;

stoch_simul(order=1, irf=40) y c x n w infl rn rr q u k yg em m dam ab pc crev mcn;
@#endif
