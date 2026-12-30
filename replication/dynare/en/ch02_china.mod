// ============================================================================
// Code for "From RBC to HANK: Building DSGE Models Block by Block"
// Chapter 2 case. China's 2009 investment drive
// Description: the export slump enters as a fall in purchases g, the drive as higher investment efficiency
// Run: dynare ch02_china
// Needs in the same folder: ch02_frictions.mod
// Results: the plotted series are in the structure keep
// Author: Wenli Xu, Faculty of Finance, City University of Macau, wlxu@cityu.edu.mo
// Version: December 2026, run with Dynare 7.1 under MATLAB R2021a and GNU Octave 11
// ============================================================================
@#define CASE = 1
@#include "ch02_frictions.mod"

shocks;
  var ei; stderr 0.01;
  var eg; stderr 0.01;
end;
stoch_simul(order=1, irf=8, nograph, noprint);

verbatim;
  pos = @(v) strcmp(cellstr(M_.endo_names),v);  yss0 = oo_.steady_state(pos('y'));
  names = {'y','c','x','g'};  keep = struct();
  for j = 1:4
    for s = {'ei','eg'}
      key = [names{j} '_' s{1}];  r = zeros(1,8);
      if isfield(oo_.irfs,key), r = oo_.irfs.(key); end
      keep.(key) = 100*mean(r(1:4))/yss0;          % contribution to output in the first year
    end
  end
  % Data: net exports from 0.8 to -3.6, capital formation from 4.6 to 8.4
  keep.scale = [keep.x_ei keep.x_eg; keep.g_ei keep.g_eg]\[8.4-4.6; -3.6-0.8];
  gdp = @(s) keep.(['c_' s])+keep.(['x_' s])+keep.(['g_' s]);  % GDP, excluding utilisation costs
  keep.with = [gdp('ei') gdp('eg'); keep.c_ei keep.c_eg; keep.x_ei keep.x_eg]*keep.scale;
  alone = -4.4/keep.g_eg;                          % the export slump alone
  keep.without = [gdp('eg'); keep.c_eg; keep.x_eg]*alone;
end;
