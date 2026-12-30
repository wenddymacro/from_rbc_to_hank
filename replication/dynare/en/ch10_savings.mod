// ============================================================================
// Code for "From RBC to HANK: Building DSGE Models Block by Block"
// Chapter 10 case. China's 2022 saving surge
// Description: driven by a shock to income risk; compares a rate cut with a targeted transfer
// Run: dynare ch10_savings
// Needs in the same folder: ch10_thank.mod
// Results: the plotted series are in the structure keep
// Author: Wenli Xu, Faculty of Finance, City University of Macau, wlxu@cityu.edu.mo
// Version: December 2026, run with Dynare 7.1 under MATLAB R2021a and GNU Octave 11
// ============================================================================
@#define CASE = 1
@#include "ch10_thank.mod"

shocks;
  var ev; stderr 1;
  var er; stderr 0.0025;
  var etrh; stderr 0.01;
end;
stoch_simul(order=1, irf=16, nograph, noprint);

verbatim;
  at = @(v) oo_.steady_state(strcmp(cellstr(M_.endo_names),v));
  c0 = at('c');  y0 = at('y');
  % In 2022 real consumption per head grew 3.1 points less than income; match an average fall of 3.1% in the first year
  keep.scale = -0.031/mean(oo_.irfs.c_ev(1:4)/c0);
  for v = {'y','c','cs','ch','x'}, keep.(v{1}) = 100*keep.scale*oo_.irfs.([v{1} '_ev'])/at(v{1}); end
  keep.infl = 400*keep.scale*oo_.irfs.infl_ev;  keep.rn = 400*keep.scale*oo_.irfs.rn_ev;
  keep.risk = (1-sbar)*(1+keep.scale);             % quarterly probability of falling into the low-income state
  keep.y_cut = -100*oo_.irfs.y_er/y0;  keep.c_cut = -100*oo_.irfs.c_er/c0;       % a rate cut of 25 basis points per quarter
  keep.y_tr = 100*oo_.irfs.y_etrh/y0;  keep.c_tr = 100*oo_.irfs.c_etrh/c0;       % a transfer of 1% of output to low-income households
end;
