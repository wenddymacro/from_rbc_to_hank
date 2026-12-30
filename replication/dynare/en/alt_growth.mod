// ============================================================================
// Code for "From RBC to HANK: Building DSGE Models Block by Block"
// Appendix E. A common technology trend and the balanced growth path
// Description: quantities are divided by the trend level Z(t), capital is the end-of-period stock divided by Z(t); the growth shock egz is new
// Run: dynare alt_growth
// Needs in the same folder: ch04_wages.mod and alt_shocks.mod
// Results: impulse responses in oo_.irfs, steady state in oo_.steady_state
// Author: Wenli Xu, Faculty of Finance, City University of Macau, wlxu@cityu.edu.mo
// Version: December 2026, run with Dynare 7.1 under MATLAB R2021a and GNU Octave 11
// ============================================================================
@#define CASE = 1
parameters gzss rhogz;
gzss  = 1.005;            // gross quarterly trend growth, about 2% a year
rhogz = 0.5;              // persistence of the growth shock

@#include "ch04_wages.mod"
var gz;                   // gross growth of the trend, Z(t)/Z(t-1)
varexo egz;

model;
  [name='trend growth']
  log(gz/gzss) = rhogz*log(gz(-1)/gzss)+egz;
end;
model_replace('marginal utility');
  [name='marginal utility']
  lam = exp(z)*(c-h*c(-1)/gz)^(-sigma);
end;
model_replace('wage inflation (*)');
  [name='wage inflation relative to trend growth, which contracts pass on']
  piw = infl*w/w(-1)*gz/gzss;
end;
model_replace('present value of labour income (*)');
  [name='present value of labour income']
  h1 = lam*w*nd+beta*thetaw*gz(+1)^(1-sigma)*piw(+1)^(epsw-1)*h1(+1);
end;
model_replace('present value of labour disutility (*)');
  [name='present value of labour disutility']
  h2 = chi*exp(z)*nd^(1+phi)+beta*thetaw*gz(+1)^(1-sigma)*piw(+1)^(epsw*(1+phi))*h2(+1);
end;
model_replace('investment demand');
  [name='investment demand']
  1 = q*exp(zeta)*(1-kappa/2*(x/x(-1)-1)^2-kappa*(x/x(-1)-1)*x/x(-1))
      +beta*gz(+1)^(1-sigma)*lam(+1)/lam*q(+1)*exp(zeta(+1))*kappa*(x(+1)/x-1)*(x(+1)/x)^2;
end;
model_replace('value of capital');
  [name='value of capital']
  q = beta*gz(+1)^(-sigma)*lam(+1)/lam*(rk(+1)*u(+1)-au(+1)+(1-delta)*q(+1));
end;
model_replace('nominal bond Euler equation');
  [name='nominal bond Euler equation']
  1 = beta*gz(+1)^(-sigma)*lam(+1)/lam*rn/infl(+1);
end;
model_replace('production function (*)');
  [name='production function']
  y*dp = exp(a)*(u*k(-1)/gz)^alpha*nd^(1-alpha);
end;
model_replace('capital demand');
  [name='capital demand']
  rk = alpha*mc*y*dp/(u*k(-1)/gz);
end;
model_replace('present value of revenue');
  [name='present value of revenue']
  f1 = lam*y+beta*theta*gz(+1)^(1-sigma)*infl(+1)^(eps-1)*f1(+1);
end;
model_replace('present value of cost');
  [name='present value of cost']
  f2 = lam*mc*y+beta*theta*gz(+1)^(1-sigma)*infl(+1)^eps*f2(+1);
end;
model_replace('capital accumulation');
  [name='capital accumulation']
  k = (1-delta)*k(-1)/gz+exp(zeta)*x*(1-kappa/2*(x/x(-1)-1)^2);
end;
model_replace('resource constraint');
  [name='resource constraint']
  y = c+x+g+au*k(-1)/gz;
end;

steady_state_model;
  gz   = gzss;
  rnss = gzss^sigma/beta;            // faster growth means a higher interest rate
  rn   = rnss;
  rr   = rnss;
  rk   = rnss-1+delta;
  a1   = rk;
  k    = gz*n*(alpha*mc/rk)^(1/(1-alpha));
  yss  = (k/gz)^alpha*n^(1-alpha);
  y    = yss;
  x    = (gz-1+delta)*k/gz;          // investment must also keep up with the trend
  gss  = gy*y;
  g    = gss;
  c    = y-x-g;
  w    = (1-alpha)*mc*y/n;
  lam  = ((1-h/gz)*c)^(-sigma);
  chi  = (epsw-1)/epsw*lam*w/n^phi;
  f1   = lam*y/(1-beta*theta*gz^(1-sigma));
  f2   = mc*f1;
  h1   = lam*w*n/(1-beta*thetaw*gz^(1-sigma));
  h2   = chi*n^(1+phi)/(1-beta*thetaw*gz^(1-sigma));
end;

beta = 0.998;                        // gives a steady-state real rate of 4.8% a year
steady;
check;

shocks;
  var egz; stderr 0.001;
end;
@#include "alt_shocks.mod"
