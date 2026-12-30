// ============================================================================
// 《从 RBC 到 HANK：用搭积木的方法学习动态随机一般均衡模型》随书代码 || Code for "From RBC to HANK: Building DSGE Models Block by Block"
// 第 3 章案例 2021 至 2023 年美联储对泰勒规则的偏离 || Chapter 3 case. The Fed's deviations from the Taylor rule in 2021-2023
// 说明：把估算的规则偏离逐季代入，累加脉冲响应 || Description: feeds the estimated deviations from the rule quarter by quarter and sums the impulse responses
// 运行：dynare ch03_fed || Run: dynare ch03_fed
// 选项：-DWAGES=1，改用第 4 章带粘性工资的模型 || Option: -DWAGES=1, uses the Chapter 4 model with sticky wages
// 需要同一文件夹中的 ch03_nk.mod、ch04_wages.mod || Needs in the same folder: ch03_nk.mod, ch04_wages.mod
// 结果：画图所用的序列在结构 keep 中 || Results: the plotted series are in the structure keep
// 作者：许文立，澳门城市大学金融学院，wlxu@cityu.edu.mo || Author: Wenli Xu, Faculty of Finance, City University of Macau, wlxu@cityu.edu.mo
// 版本：2026 年 12 月，在 Dynare 7.1 下用 MATLAB R2021a 与 GNU Octave 11 运行通过 || Version: December 2026, run with Dynare 7.1 under MATLAB R2021a and GNU Octave 11
// ============================================================================
@#define CASE = 1
@#ifndef WAGES
@#define WAGES = 0      // 取 1 时改用第 4 章的模型 || set to 1 to use the Chapter 4 model
@#endif
@#if WAGES
@#include "ch04_wages.mod"
@#else
@#include "ch03_nk.mod"
@#endif

shocks;
  var er; stderr 0.0025;
end;
stoch_simul(order=1, irf=24, nograph, noprint);

verbatim;
  % 由数据算出的规则偏离，2021 年一季度起，年化百分点 || Rule deviations computed from the data, from 2021Q1, annualised percentage points
  dev = [-0.81 -1.80 -1.49 -1.76 -1.89 -0.84 -0.15 0.43 0.16 0.11 0.50 0.27];
  T = numel(dev);  keep.pi = zeros(1,T);  keep.y = zeros(1,T);  keep.r = zeros(1,T);
  yss0 = oo_.steady_state(strcmp(cellstr(M_.endo_names),'y'));
  for s = 1:T                                      % 每个季度的偏离都是新的意外 || each quarter's deviation is a new surprise
    size0 = dev(s)/400/0.0025;  h = 1:T-s+1;
    keep.pi(s:T) = keep.pi(s:T)+400*size0*oo_.irfs.infl_er(h);
    keep.r(s:T)  = keep.r(s:T)+400*size0*oo_.irfs.rn_er(h);
    keep.y(s:T)  = keep.y(s:T)+100*size0*oo_.irfs.y_er(h)/yss0;
  end
end;
