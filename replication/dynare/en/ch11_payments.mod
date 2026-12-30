// ============================================================================
// Code for "From RBC to HANK: Building DSGE Models Block by Block"
// Chapter 11 case. The three rounds of US payments in 2020-2021
// Description: applies the size of the payments to the impulse responses of a transfer
// Run: dynare ch11_payments
// Needs in the same folder: ch11_hank1.mod, hank1_steady.m
// Results: the plotted series are in the structure keep
// Author: Wenli Xu, Faculty of Finance, City University of Macau, wlxu@cityu.edu.mo
// Version: December 2026, run with Dynare 7.1 under MATLAB R2021a and GNU Octave 11
// ============================================================================
@#define CASE = 1
@#include "ch11_hank1.mod"

verbatim;
  at = @(v) ss.agg.(v);  T = 20;  pay = zeros(1,T);
  pay([1 4]) = [5.5 9.7];        % 2020Q2 and 2021Q1, percent of quarterly output
  for v = {'y','c','atot','b','infl'}
    r = zeros(1,T);  f = reshape(oo_.irfs.([v{1} '_etr']),1,[])/0.01;
    for s = find(pay), r(s:T) = r(s:T)+pay(s)*f(1:T-s+1); end
    keep.(v{1}) = r;
  end
  keep.y = keep.y/at('y');  keep.c = keep.c/at('c');
  keep.atot = keep.atot/at('y');  keep.b = keep.b/at('y');  keep.infl = 4*keep.infl;
  keep.impact = oo_.irfs.c_etr(1)/(0.01*at('y'));  keep.share = cumsum(oo_.irfs.c_etr)/(0.01*at('y'));
end;
