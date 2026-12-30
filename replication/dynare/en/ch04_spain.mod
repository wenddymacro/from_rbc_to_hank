// ============================================================================
// Code for "From RBC to HANK: Building DSGE Models Block by Block"
// Chapter 4 case. Wage rigidity when the interest rate is set elsewhere (Spain, 2008-2013)
// Description: a higher risk premium for two years; fixed rate against Taylor rule, sticky against more flexible wages
// Run: dynare ch04_spain
// Option: -DPEG=8 or 0, quarters of a fixed rate, 0 follows the rule
// Option: -DTHW=0.75 or 0.5, probability of no wage change
// Needs in the same folder: ch04_wages.mod
// Results: the plotted series are in the structure keep
// Author: Wenli Xu, Faculty of Finance, City University of Macau, wlxu@cityu.edu.mo
// Version: December 2026, run with Dynare 7.1 under MATLAB R2021a and GNU Octave 11
// ============================================================================
@#define CASE = 1
@#include "ch04_wages.mod"

@#ifndef THW
@#define THW = 0.75
@#endif
@#ifndef PEG
@#define PEG = 8
@#endif
thetaw = @{THW};
varexo peg rp;         // the nominal rate is fixed when peg equals one; risk premium
model_replace('monetary policy rule');
  rn/rnss = ((rn(-1)/rnss)^rhor*(infl^phipi*(y/yss)^phiy)^(1-rhor))^(1-peg)*exp(er);
end;
model_replace('nominal bond Euler equation');
  lam = beta*lam(+1)*rn*exp(rp)/infl(+1);
end;
steady;

shocks;                // the premium rises for two years, by 2 points in the first four quarters and 1 point in the next four
  var rp; periods 1:4 5:8; values 0.005 0.0025;
@#if PEG > 0
  var peg; periods 1:@{PEG}; values 1;
@#endif
end;
perfect_foresight_setup(periods=200);
perfect_foresight_solver;

verbatim;
  row = @(v) oo_.endo_simul(strcmp(cellstr(M_.endo_names),v),1:33);
  for v = {'y','c','x','n','w'}, r = row(v{1});  keep.(v{1}) = 100*(r/r(1)-1); end
  keep.infl = 400*(row('infl')-1);  keep.piw = 400*(row('piw')-1);  keep.rr = 400*(row('rr')-1/beta);
end;
