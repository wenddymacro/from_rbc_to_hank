// ============================================================================
// Code for "From RBC to HANK: Building DSGE Models Block by Block"
// Appendix C. The flexible-price counterpart and the output gap
// Description: solves the economy with flexible prices and wages alongside, which defines natural output, the natural rate and the output gap
// Run: dynare alt_gap
// Option: -DGAPRULE=0, the rate still responds to output relative to steady state
// Needs in the same folder: ch04_wages.mod and alt_shocks.mod
// Results: impulse responses in oo_.irfs, steady state in oo_.steady_state
// Author: Wenli Xu, Faculty of Finance, City University of Macau, wlxu@cityu.edu.mo
// Version: December 2026, run with Dynare 7.1 under MATLAB R2021a and GNU Octave 11
// ============================================================================
@#define CASE = 1
@#ifndef GAPRULE
@#define GAPRULE = 1      // 1: the rate responds to the output gap; 0: to output relative to steady state
@#endif
@#include "ch04_wages.mod"
var yf cf xf nf kf wf rkf lamf qf uf auf rrf gap;   // the economy with flexible prices and wages, and the output gap

model;
  [name='natural marginal utility']
  lamf = exp(z)*(cf-h*cf(-1))^(-sigma);
  [name='natural hours']
  epsw/(epsw-1)*chi*exp(z)*nf^phi = lamf*wf;
  [name='natural investment demand']
  1 = qf*exp(zeta)*(1-kappa/2*(xf/xf(-1)-1)^2-kappa*(xf/xf(-1)-1)*xf/xf(-1))
      +beta*lamf(+1)/lamf*qf(+1)*exp(zeta(+1))*kappa*(xf(+1)/xf-1)*(xf(+1)/xf)^2;
  [name='natural value of capital']
  qf = beta*lamf(+1)/lamf*(rkf(+1)*uf(+1)-auf(+1)+(1-delta)*qf(+1));
  [name='natural utilisation']
  rkf = a1*(1+psi/(1-psi)*(uf-1));
  [name='natural utilisation cost']
  auf = a1*((uf-1)+psi/(1-psi)*(uf-1)^2/2);
  [name='natural real rate']
  1 = beta*lamf(+1)/lamf*rrf;
  [name='natural output']
  yf = exp(a)*(uf*kf(-1))^alpha*nf^(1-alpha);
  [name='natural labour demand, marginal cost at its flexible-price level']
  wf = (1-alpha)*(eps-1)/eps*yf/nf;
  [name='natural capital demand']
  rkf = alpha*(eps-1)/eps*yf/(uf*kf(-1));
  [name='natural capital accumulation']
  kf = (1-delta)*kf(-1)+exp(zeta)*xf*(1-kappa/2*(xf/xf(-1)-1)^2);
  [name='natural resource constraint']
  yf = cf+xf+g+auf*kf(-1);
  [name='output gap']
  gap = log(y/yf);
end;
@#if GAPRULE
model_replace('monetary policy rule');
  [name='monetary policy rule']
  rn/rnss = (rn(-1)/rnss)^rhor*(infl^phipi*(y/yf)^phiy)^(1-rhor)*exp(er);
end;
@#endif

steady_state_model;
  yf = y; cf = c; xf = x; nf = n; kf = k; wf = w; rkf = rk; lamf = lam; qf = 1; uf = 1; auf = 0; rrf = rr; gap = 0;
end;

@#include "alt_shocks.mod"
