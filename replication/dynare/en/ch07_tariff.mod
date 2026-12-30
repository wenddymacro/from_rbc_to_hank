// ============================================================================
// Code for "From RBC to HANK: Building DSGE Models Block by Block"
// Chapter 7 case. US-China tariffs in 2018-2019
// Description: H is the United States, F is China; perfect-foresight paths with tariffs phased in over four quarters
// Run: dynare ch07_tariff
// Option: -DRETALIATE=0, the other country does not retaliate
// Needs in the same folder: ch07_open.mod
// Results: the plotted series are in the structure keep
// Author: Wenli Xu, Faculty of Finance, City University of Macau, wlxu@cityu.edu.mo
// Version: December 2026, run with Dynare 7.1 under MATLAB R2021a and GNU Octave 11
// ============================================================================
@#define CASE = 1
@#include "ch07_open.mod"

phiy = 0;              // long-run output changes, so the rate responds to inflation only

om = 0.025;            // bilateral trade as a share of private spending
rhotar = 0;            // tariffs are set directly by policy
steady;
@#ifndef RETALIATE
@#define RETALIATE = 1
@#endif
shocks;                // average US tariffs rise by 18 points, Chinese tariffs by 13, phased in over four quarters
  var et_H; periods 1 2 3 4:200; values (log(1.03)) (log(1.09)) (log(1.12)) (log(1.18));
@#if RETALIATE
  var et_F; periods 1 2 3 4:200; values (log(1.03)) (log(1.08)) (log(1.10)) (log(1.13));
@#endif
end;
perfect_foresight_setup(periods=400);
perfect_foresight_solver;

verbatim;
  row = @(v) oo_.endo_simul(strcmp(cellstr(M_.endo_names),v),1:25);
  for v = {'gdp_H','gdp_F','y_H','y_F','c_H','c_F','x_H','x_F','im_H','im_F','rer','pm_H','n_H','n_F'}
    r = row(v{1});  keep.(v{1}) = 100*(r/r(1)-1);
  end
  keep.infl_H = 400*(row('infl_H')-1);  keep.infl_F = 400*(row('infl_F')-1);
  base = row('y_H');  keep.tb_H = 100*row('tb_H')/base(1);
end;
