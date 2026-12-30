// ============================================================================
// Code for "From RBC to HANK: Building DSGE Models Block by Block"
// Chapter 3 case. The Fed's deviations from the Taylor rule in 2021-2023
// Description: feeds the estimated deviations from the rule quarter by quarter and sums the impulse responses
// Run: dynare ch03_fed
// Option: -DWAGES=1, uses the Chapter 4 model with sticky wages
// Needs in the same folder: ch03_nk.mod, ch04_wages.mod
// Results: the plotted series are in the structure keep
// Author: Wenli Xu, Faculty of Finance, City University of Macau, wlxu@cityu.edu.mo
// Version: December 2026, run with Dynare 7.1 under MATLAB R2021a and GNU Octave 11
// ============================================================================
@#define CASE = 1
@#ifndef WAGES
@#define WAGES = 0      // set to 1 to use the Chapter 4 model
@#endif
@#if WAGES
@#include "ch04_wages.mod"
@#else
@#include "ch03_nk.mod"
@#endif

shocks;
  var er; stderr 0.0025;
end;
stoch_simul(order=1, irf=24, nograph, noprint);

verbatim;
  % Rule deviations computed from the data, from 2021Q1, annualised percentage points
  dev = [-0.81 -1.80 -1.49 -1.76 -1.89 -0.84 -0.15 0.43 0.16 0.11 0.50 0.27];
  T = numel(dev);  keep.pi = zeros(1,T);  keep.y = zeros(1,T);  keep.r = zeros(1,T);
  yss0 = oo_.steady_state(strcmp(cellstr(M_.endo_names),'y'));
  for s = 1:T                                      % each quarter's deviation is a new surprise
    size0 = dev(s)/400/0.0025;  h = 1:T-s+1;
    keep.pi(s:T) = keep.pi(s:T)+400*size0*oo_.irfs.infl_er(h);
    keep.r(s:T)  = keep.r(s:T)+400*size0*oo_.irfs.rn_er(h);
    keep.y(s:T)  = keep.y(s:T)+100*size0*oo_.irfs.y_er(h)/yss0;
  end
end;
