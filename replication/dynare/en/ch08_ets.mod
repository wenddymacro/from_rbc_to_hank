// ============================================================================
// Code for "From RBC to HANK: Building DSGE Models Block by Block"
// Chapter 8 case. China's carbon market
// Description: perfect-foresight paths as the carbon price rises from almost zero to a target
// Run: dynare ch08_ets
// Option: -DTARGET=200, target price in yuan per tonne
// Option: -DYEARS=10, years to reach the target
// Needs in the same folder: ch08_climate.mod
// Results: the plotted series are in the structure keep
// Author: Wenli Xu, Faculty of Finance, City University of Macau, wlxu@cityu.edu.mo
// Version: December 2026, run with Dynare 7.1 under MATLAB R2021a and GNU Octave 11
// ============================================================================
@#define CASE = 1
@#include "ch08_climate.mod"

phiy = 0;              // long-run output changes, so the rate responds to inflation only

@#ifndef TARGET
@#define TARGET = 100
@#endif
@#ifndef YEARS
@#define YEARS = 5
@#endif
// about 97 tonnes per million yuan of output, 60% coverage; prices are converted into shares of gross output
abss = 0.01;           // almost no abatement at the start
rhopc = 0;
steady;
verbatim;
  goal = @{TARGET}*0.6*97/1e6;                    % carbon cost per unit of output
  start = thab1*thab2*0.01^(thab2-1);
  ramp = min((1:400)'/(4*@{YEARS}),1);
  pcpath = log((start+(goal-start)*ramp)/start);
end;
shocks;
  var epc; periods 1:400; values (pcpath);
end;
perfect_foresight_setup(periods=800);
perfect_foresight_solver;

verbatim;
  row = @(v) oo_.endo_simul(strcmp(cellstr(M_.endo_names),v),1:81);
  for v = {'y','c','x','n','em','w'}, r = row(v{1});  keep.(v{1}) = 100*(r/r(1)-1); end
  keep.infl = 400*(row('infl')-1);  keep.ab = 100*row('ab');  keep.crev = 100*row('crev')./row('y');  keep.pc = row('pc');
end;
