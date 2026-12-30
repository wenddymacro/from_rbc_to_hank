// ============================================================================
// Code for "From RBC to HANK: Building DSGE Models Block by Block"
// Chapter 9 case. The 2008 US tax rebates
// Description: a one-off transfer worth 2.7% of quarterly output
// Run: dynare ch09_rebate
// Needs in the same folder: ch09_tank.mod
// Results: the plotted series are in the structure keep
// Author: Wenli Xu, Faculty of Finance, City University of Macau, wlxu@cityu.edu.mo
// Version: December 2026, run with Dynare 7.1 under MATLAB R2021a and GNU Octave 11
// ============================================================================
@#define CASE = 1
@#include "ch09_tank.mod"

shocks;
  var etr; stderr 0.027;
end;
stoch_simul(order=1, irf=12, nograph, noprint);

verbatim;
  at = @(v) oo_.steady_state(strcmp(cellstr(M_.endo_names),v));
  for v = {'y','c','cs','ch','x'}, keep.(v{1}) = 100*oo_.irfs.([v{1} '_etr'])/at(v{1}); end
  keep.share = sum(oo_.irfs.c_etr(1:4))/(0.027*at('y'));   % first-year consumption over the rebate
  keep.impact = oo_.irfs.c_etr(1)/(0.027*at('y'));
end;
