// ============================================================================
// Code for "From RBC to HANK: Building DSGE Models Block by Block"
// Chapter 6 case. The 2008 financial crisis
// Description: capital quality falls by 5%, with and without central bank credit
// Run: dynare ch06_crisis
// Option: -DPOLICY=10, response of central bank credit to the spread
// Needs in the same folder: ch06_banks.mod
// Results: the plotted series are in the structure keep
// Author: Wenli Xu, Faculty of Finance, City University of Macau, wlxu@cityu.edu.mo
// Version: December 2026, run with Dynare 7.1 under MATLAB R2021a and GNU Octave 11
// ============================================================================
@#define CASE = 1
@#include "ch06_banks.mod"

shocks;
  var exi; stderr 0.05;
end;
stoch_simul(order=1, irf=24, nograph, noprint);

verbatim;
  at = @(v) oo_.steady_state(strcmp(cellstr(M_.endo_names),v));
  for v = {'y','c','x','n','nw','q'}, keep.(v{1}) = -100*oo_.irfs.([v{1} '_exi'])/at(v{1}); end
  keep.spread = -400*oo_.irfs.spread_exi;  keep.infl = -400*oo_.irfs.infl_exi;  keep.rn = -400*oo_.irfs.rn_exi;
  keep.cb = zeros(1,24);  if isfield(oo_.irfs,'cb_exi'), keep.cb = -100*oo_.irfs.cb_exi; end
end;
