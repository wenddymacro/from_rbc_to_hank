// ============================================================================
// Code for "From RBC to HANK: Building DSGE Models Block by Block"
// Chapter 1 case. Japan's lost decade
// Description: annual perfect-foresight paths driven by slower productivity growth and shorter statutory hours
// Run: dynare ch01_japan
// Option: -DHOURS=1, adds the cut in statutory hours
// Results: the plotted series are in the structure keep
// Author: Wenli Xu, Faculty of Finance, City University of Macau, wlxu@cityu.edu.mo
// Version: December 2026, run with Dynare 7.1 under MATLAB R2021a and GNU Octave 11
// ============================================================================
// Quantities are divided by working-age population and by efficiency z = A^(1/(1-alpha))

var yh ch xh nh kh;     // detrended output, consumption, investment, employment, capital
varexo gz gn hw;        // growth factors of efficiency and population, hours per worker
@#ifndef HOURS
@#define HOURS = 0
@#endif

parameters alpha beta delta phi chi gy;
alpha = 0.36; beta = 0.976; delta = 0.089; phi = 1; chi = 1; gy = 0.15;

model;
  yh = (kh(-1)/(gz*gn))^alpha*(hw*nh)^(1-alpha);
  kh = (1-delta)*kh(-1)/(gz*gn)+xh;
  (1-gy)*yh = ch+xh;
  1/ch = beta/ch(+1)/gz(+1)*(alpha*yh(+1)*gz(+1)*gn(+1)/kh+1-delta);
  chi*nh^(1+phi) = (1-alpha)*yh/ch;
end;

steady_state_model;
  ky = alpha/(gz/beta-1+delta);                     // capital-output ratio
  nh = ((1-alpha)/(chi*(1-gy-ky*(gz*gn-1+delta))))^(1/(1+phi));
  yh = ky^(alpha/(1-alpha))*hw*nh;
  kh = ky*yh*gz*gn;
  xh = kh*(1-(1-delta)/(gz*gn));
  ch = (1-gy)*yh-xh;
end;

initval;                // balanced growth before 1991
  gz = exp(0.0436); gn = exp(0.0091); hw = 1;
end;
steady;

endval;                 // long-run growth after 2000
  gz = exp(0.0120); gn = exp(-0.0070);
  hw = @{1-0.078*HOURS};
end;
steady;

verbatim;
  % Actual growth rates in 1992-2000, computed from the Penn World Table
  dz = [-0.07 -0.44 0.12 1.69 2.55 0.51 -1.19 0.37 3.23]/100;
  dn = [0.40 0.28 0.15 0.00 -0.11 -0.19 -0.17 -0.28 -0.38]/100;
  gzpath = exp(dz)';  gnpath = exp(dn)';
  % hours per worker, 1991 = 1
  hwpath = [0.979 0.952 0.947 0.948 0.950 0.936 0.926 0.918 0.922]'.^@{HOURS};
end;

shocks;
  var gz; periods 1:9; values (gzpath);
  var gn; periods 1:9; values (gnpath);
  var hw; periods 1:9; values (hwpath);
end;

perfect_foresight_setup(periods=200);
perfect_foresight_solver;

verbatim;
  path = @(v) oo_.endo_simul(strcmp(cellstr(M_.endo_names),v),1:10);  % column 1 is 1991
  y = path('yh');  n = path('nh').*[1 hwpath'];  k = path('kh');
  keep.y = 100*exp([0 cumsum(dz)]).*y/y(1);  keep.n = 100*n/n(1);     % 1991 = 100
  growth = exp([0.0436+0.0091 dz+dn]);
  ky = [k(1) k(1:9)]./growth./y;             % beginning-of-year capital over output
  keep.ky = 100*ky/ky(1);
end;
