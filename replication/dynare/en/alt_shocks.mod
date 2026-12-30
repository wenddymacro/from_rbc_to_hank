// ============================================================================
// Code for "From RBC to HANK: Building DSGE Models Block by Block"
// Appendices. Shocks and solution commands shared by the replacement files
// Description: standard deviations of five shocks and a first-order solution; called by other files, not run on its own
// Author: Wenli Xu, Faculty of Finance, City University of Macau, wlxu@cityu.edu.mo
// Version: December 2026, run with Dynare 7.1 under MATLAB R2021a and GNU Octave 11
// ============================================================================
shocks;
  var ea; stderr 0.007;
  var eg; stderr 0.01;
  var ei; stderr 0.01;
  var ez; stderr 0.01;
  var er; stderr 0.0025;
end;

stoch_simul(order=1, irf=40, noprint, nograph);
