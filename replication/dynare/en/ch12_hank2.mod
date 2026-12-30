// ============================================================================
// Code for "From RBC to HANK: Building DSGE Models Block by Block"
// Chapter 12. The two-asset HANK model
// Description: households hold liquid and illiquid assets and pay a cost to move between them; needs Dynare 7
// Run: dynare ch12_hank2
// Needs in the same folder: hank2_steady.m
// Results: impulse responses in oo_.irfs, steady state in oo_.steady_state
// Author: Wenli Xu, Faculty of Finance, City University of Macau, wlxu@cityu.edu.mo
// Version: December 2026, run with Dynare 7.1 under MATLAB R2021a and GNU Octave 11
// ============================================================================
// Lines that differ from Chapter 11 are marked (*)

heterogeneity_dimension households;      

var y c x n k w rk rr a g q mc infl pstar dp f1 f2 rn nd piw wstar dw h1 h2 z
    lamu            // marginal utility used by the union
    d v ra          // net payouts, equity value of the fund, asset return
    inc             // average non-asset income
    b t tr          // public debt, tax, universal transfer
    rb liq          // (*) return on and stock of liquid assets
    cost            // (*) total adjustment costs
    atot;           // sum of illiquid assets, used to verify asset-market clearing
varexo ea eg ez er etr;

var(heterogeneity=households) ci ai bi feei Va Vb mui;    // (*) liquid assets bi, adjustment cost feei and two marginal values are new
varexo(heterogeneity=households) ei;                      // idiosyncratic labour efficiency

parameters beta sigma phi chi alpha delta rhoa rhog rhoz nss gy gss kappa
           eps theta rhor phipi phiy rnss yss epsw thetaw phib tss rhotr
           wy rhoe sde betah share
           chi1 chi0 piv xib;
beta = 0.99; sigma = 2; phi = 1; alpha = 0.33; delta = 0.025;
rhoa = 0.95; rhog = 0.90; rhoz = 0.90; nss = 0.3; gy = 0.2; kappa = 4;
eps = 6; theta = 0.75; rhor = 0.8; phipi = 1.7; phiy = 0.125;
epsw = 6; thetaw = 0.75; phib = 0.05; rhotr = 0;
wy    = 14;         // (*) household assets over quarterly output, both types
rhoe  = 0.966;      // persistence of individual efficiency
sde   = 0.92;       // (*) standard deviation of log efficiency
chi1  = 6.4;        // (*) scale of the adjustment cost
chi0  = 0.25;       // (*) constant in its denominator, in units of average income
xib   = 0.0075;     // (*) quarterly intermediation cost of liquid assets
chi = 1; gss = 1; rnss = 1; yss = 1; tss = 1; betah = 0.98; share = 0.5; piv = 0.1;   // overwritten by hank2_steady

// Equation numbers as in the tables of the section "The Complete Model"
model(heterogeneity=households);         
  // (1) (*) liquid assets: Euler equation complementary to the non-negativity constraint
  exp(z)*ci^(-sigma)-betah*Vb(+1) = 0 _|_ bi >= 0;
  // (2) (*) illiquid assets: the marginal adjustment cost enters
  exp(z)*ci^(-sigma)*(1+chi1*(ai-ra*ai(-1))/(ra*ai(-1)+piv))-betah*Va(+1) = 0 _|_ ai >= 0;
  ci+ai+bi+feei = ra*ai(-1)+rb*bi(-1)+inc*ei+tr;          // (3) (*) budget constraint
  feei = chi1/2*(ai-ra*ai(-1))^2/(ra*ai(-1)+piv);         // (4) (*) adjustment cost
  Vb = rb*exp(z)*ci^(-sigma);                             // (5) (*) marginal value of liquid assets
  // (6) (*) marginal value of illiquid assets
  Va = ra*exp(z)*ci^(-sigma)*(1+chi1*((ai-ra*ai(-1))/(ra*ai(-1)+piv)+((ai-ra*ai(-1))/(ra*ai(-1)+piv))^2/2));
  mui = ei*exp(z)*ci^(-sigma);                            // (7) marginal utility weighted by productivity
end;

model;
  [name='aggregate consumption']   // (1)
  c = SUM(ci);
  [name='marginal utility used by the union']   // (2)
  lamu = SUM(mui);
  [name='illiquid assets']   // (3)
  atot = SUM(ai);
  [name='liquid assets (*)']   // (4)
  liq = SUM(bi);
  [name='adjustment costs (*)']   // (5)
  cost = SUM(feei);
  [name='return on liquid assets (*)']   // (6)
  rb = rn(-1)/infl-xib;
  [name='net payouts of firms']   // (7)
  d = y-w*nd-x;
  [name='equity value of the fund']   // (8)
  v = infl(+1)/rn*(v(+1)+share*d(+1));
  [name='return on illiquid assets (*)']   // (9)
  ra = (v+share*d+rn(-1)/infl*(b(-1)-liq(-1)))/(v(-1)+b(-1)-liq(-1));
  [name='non-asset income']   // (10)
  inc = w*nd-t+(1-share)*d;
  [name='government budget']   // (11)
  b+t = rn(-1)/infl*b(-1)+g+tr;
  [name='fiscal rule']   // (12)
  t = tss+phib*b(-1);
  [name='universal transfer']   // (13)
  tr/yss = rhotr*tr(-1)/yss+etr;
  [name='real interest rate']   // (14)
  rr = rn/infl(+1);
  [name='wage inflation']   // (15)
  piw = infl*w/w(-1);
  [name='present value of labour income']   // (16)
  h1 = lamu*w*nd+beta*thetaw*piw(+1)^(epsw-1)*h1(+1);
  [name='present value of labour disutility']   // (17)
  h2 = chi*exp(z)*nd^(1+phi)+beta*thetaw*piw(+1)^(epsw*(1+phi))*h2(+1);
  [name='optimal reset wage']   // (18)
  wstar^(1+epsw*phi) = epsw/(epsw-1)*h2/h1;
  [name='wage index']   // (19)
  1 = thetaw*piw^(epsw-1)+(1-thetaw)*wstar^(1-epsw);
  [name='wage dispersion']   // (20)
  dw = (1-thetaw)*wstar^(-epsw)+thetaw*piw^epsw*dw(-1);
  [name='hours and effective labour']   // (21)
  n = dw*nd;
  [name='investment demand']   // (22)
  1 = q*(1-kappa/2*(x/x(-1)-1)^2-kappa*(x/x(-1)-1)*x/x(-1))
      +infl(+1)/rn*q(+1)*kappa*(x(+1)/x-1)*(x(+1)/x)^2;
  [name='value of capital']   // (23)
  q = infl(+1)/rn*(rk(+1)+(1-delta)*q(+1));
  [name='production function']   // (24)
  y*dp = exp(a)*k(-1)^alpha*nd^(1-alpha);
  [name='labour demand']   // (25)
  w = (1-alpha)*mc*y*dp/nd;
  [name='capital demand']   // (26)
  rk = alpha*mc*y*dp/k(-1);
  [name='present value of revenue']   // (27)
  f1 = y+theta*infl(+1)/rn*infl(+1)^(eps-1)*f1(+1);
  [name='present value of cost']   // (28)
  f2 = mc*y+theta*infl(+1)/rn*infl(+1)^eps*f2(+1);
  [name='optimal reset price']   // (29)
  pstar = eps/(eps-1)*f2/f1;
  [name='price index']   // (30)
  1 = theta*infl^(eps-1)+(1-theta)*pstar^(1-eps);
  [name='price dispersion']   // (31)
  dp = (1-theta)*pstar^(-eps)+theta*infl^eps*dp(-1);
  [name='capital accumulation']   // (32)
  k = (1-delta)*k(-1)+x*(1-kappa/2*(x/x(-1)-1)^2);
  [name='resource constraint (*)']   // (33)
  y = c+x+g+cost+xib*liq(-1);
  [name='monetary policy rule']   // (34)
  rn/rnss = (rn(-1)/rnss)^rhor*(infl^phipi*(y/yss)^phiy)^(1-rhor)*exp(er);
  [name='productivity']   // (35)
  a = rhoa*a(-1)+ea;
  [name='government purchases']   // (36)
  log(g/gss) = rhog*log(g(-1)/gss)+eg;
  [name='preference']   // (37)
  z = rhoz*z(-1)+ez;
end;

verbatim;
  % solve the steady state and store the backed-out parameters
  given = cell2struct(num2cell(M_.params(:)), cellstr(M_.param_names), 1);
  [ss, found] = hank2_steady(given);
  names = fieldnames(found);
  for j = 1:numel(names), set_param_value(names{j}, found.(names{j})); end
end;

@#ifndef CASE
heterogeneity_load_steady_state(variable=ss, tolf=1e-6);
heterogeneity_solve(truncation_horizon=300);

shocks;
  var ea; stderr 0.007;
  var eg; stderr 0.01;
  var ez; stderr 0.01;
  var er; stderr 0.0025;
  var etr; stderr 0.01;
end;

heterogeneity_simulate(irf=40) y c x k n w infl rn rr ra rb inc v liq cost b t tr atot q;
@#endif
