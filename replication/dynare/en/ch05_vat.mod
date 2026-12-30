// ============================================================================
// Code for "From RBC to HANK: Building DSGE Models Block by Block"
// Chapter 5 case. China's 2019 VAT cut
// Description: perfect-foresight paths after a two-point fall in the effective consumption tax
// Run: dynare ch05_vat
// Option: -DLAST=4, the cut lasts four quarters
// Option: -DFIRST=5, announced a year ahead
// Needs in the same folder: ch05_fiscal.mod
// Results: the plotted series are in the structure keep
// Author: Wenli Xu, Faculty of Finance, City University of Macau, wlxu@cityu.edu.mo
// Version: December 2026, run with Dynare 7.1 under MATLAB R2021a and GNU Octave 11
// ============================================================================
@#define CASE = 1
@#include "ch05_fiscal.mod"

phiy = 0;              // long-run output changes, so the rate responds to inflation only

@#ifndef FIRST
@#define FIRST = 1
@#endif
@#ifndef LAST
@#define LAST = 200
@#endif
rhot = 0;              // the tax rate is set directly by policy
steady;
shocks;
  var etc; periods @{FIRST}:@{LAST}; values -0.02;
end;
perfect_foresight_setup(periods=400);
perfect_foresight_solver;

verbatim;
  row = @(v) oo_.endo_simul(strcmp(cellstr(M_.endo_names),v),1:41);
  for v = {'y','c','x','n','w'}, r = row(v{1});  keep.(v{1}) = 100*(r/r(1)-1); end
  keep.infl = 400*(row('infl')-1);  keep.rr = 400*(row('rr')-1/beta);
  y0 = oo_.steady_state(strcmp(cellstr(M_.endo_names),'y'));
  keep.rev = row('rev');  keep.rev = 100*(keep.rev-keep.rev(1))/y0;
  keep.debt = 100*(row('qb').*row('b')/y0/4-dy/4);   % percentage points of annual output
end;
