// ============================================================================
// Code for "From RBC to HANK: Building DSGE Models Block by Block"
// Appendix C. Calvo and Rotemberg after a large shock
// Description: perfect-foresight paths after a large one-off deviation from the interest-rate rule, fully non-linear
// Run: dynare alt_largeshock
// Option: -DROTEMBERG=0, uses the Calvo model of Chapter 4
// Option: -DSIZE=0.02, size and sign of the deviation
// Needs in the same folder: alt_rotemberg.mod, ch04_wages.mod
// Results: the plotted series are in the structure keep
// Author: Wenli Xu, Faculty of Finance, City University of Macau, wlxu@cityu.edu.mo
// Version: December 2026, run with Dynare 7.1 under MATLAB R2021a and GNU Octave 11
// ============================================================================
@#define CASE = 1
@#ifndef ROTEMBERG
@#define ROTEMBERG = 1    // 1: adjustment costs; 0: the Calvo model of Chapter 4
@#endif
@#ifndef SIZE
@#define SIZE = -0.02     // one-off deviation from the interest-rate rule, quarterly
@#endif
@#if ROTEMBERG
@#include "alt_rotemberg.mod"
@#else
@#include "ch04_wages.mod"
@#endif

shocks;
  var er; periods 1; values (@{SIZE});
end;
perfect_foresight_setup(periods=200);
perfect_foresight_solver(noprint);

verbatim;
  at = @(v) strcmp(cellstr(M_.endo_names),v);  path = @(v) oo_.endo_simul(at(v),2:41);
  for v = {'y','c','n'}, keep.(v{1}) = 100*(path(v{1})/oo_.steady_state(at(v{1}))-1); end
  keep.infl = 400*(path('infl')-1);  keep.rn = 400*(path('rn')-1/beta);
end;
