// ============================================================================
// Code for "From RBC to HANK: Building DSGE Models Block by Block"
// Chapter 12 case. China's 2023 cut in existing mortgage rates
// Description: consumption responses by group to lower interest payments; only the steady state is needed, no dynamics are solved
// Run: dynare ch12_mortgage
// Needs in the same folder: ch12_hank2.mod, hank2_steady.m
// Results: the plotted series are in the structure keep
// Author: Wenli Xu, Faculty of Finance, City University of Macau, wlxu@cityu.edu.mo
// Version: December 2026, run with Dynare 7.1 under MATLAB R2021a and GNU Octave 11
// ============================================================================
@#define CASE = 1
@#include "ch12_hank2.mod"

verbatim;
  [~, ~, more] = hank2_steady(given);
  T = 40;  size0 = 0.031;                    % interest savings of 800 yuan per quarter, 3.1% of average income
  once = zeros(1,T);  once(1) = size0;       % a one-off payment
  flow = size0*ones(1,T);                    % lower interest for ten years
  keep.share = more.share;  keep.mpc = more.mpc;
  A = more.respond(once)/size0;  B = more.respond(flow)/size0;
  keep.once1 = A(1,:);  keep.once2 = A(2,:);  keep.once3 = A(3,:);
  keep.flow1 = B(1,:);  keep.flow2 = B(2,:);  keep.flow3 = B(3,:);
end;
