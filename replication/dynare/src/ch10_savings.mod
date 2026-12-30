// ============================================================================
// 《从 RBC 到 HANK：用搭积木的方法学习动态随机一般均衡模型》随书代码 || Code for "From RBC to HANK: Building DSGE Models Block by Block"
// 第 10 章案例 2022 年中国居民储蓄上升 || Chapter 10 case. China's 2022 saving surge
// 说明：由收入风险冲击推动，并比较降息与定向转移 || Description: driven by a shock to income risk; compares a rate cut with a targeted transfer
// 运行：dynare ch10_savings || Run: dynare ch10_savings
// 需要同一文件夹中的 ch10_thank.mod || Needs in the same folder: ch10_thank.mod
// 结果：画图所用的序列在结构 keep 中 || Results: the plotted series are in the structure keep
// 作者：许文立，澳门城市大学金融学院，wlxu@cityu.edu.mo || Author: Wenli Xu, Faculty of Finance, City University of Macau, wlxu@cityu.edu.mo
// 版本：2026 年 12 月，在 Dynare 7.1 下用 MATLAB R2021a 与 GNU Octave 11 运行通过 || Version: December 2026, run with Dynare 7.1 under MATLAB R2021a and GNU Octave 11
// ============================================================================
@#define CASE = 1
@#include "ch10_thank.mod"

shocks;
  var ev; stderr 1;
  var er; stderr 0.0025;
  var etrh; stderr 0.01;
end;
stoch_simul(order=1, irf=16, nograph, noprint);

verbatim;
  at = @(v) oo_.steady_state(strcmp(cellstr(M_.endo_names),v));
  c0 = at('c');  y0 = at('y');
  % 2022 年人均消费实际增速比收入低 3.1 个百分点；令第一年消费平均低 3.1% || In 2022 real consumption per head grew 3.1 points less than income; match an average fall of 3.1% in the first year
  keep.scale = -0.031/mean(oo_.irfs.c_ev(1:4)/c0);
  for v = {'y','c','cs','ch','x'}, keep.(v{1}) = 100*keep.scale*oo_.irfs.([v{1} '_ev'])/at(v{1}); end
  keep.infl = 400*keep.scale*oo_.irfs.infl_ev;  keep.rn = 400*keep.scale*oo_.irfs.rn_ev;
  keep.risk = (1-sbar)*(1+keep.scale);             % 每季度落入低收入状态的概率 || quarterly probability of falling into the low-income state
  keep.y_cut = -100*oo_.irfs.y_er/y0;  keep.c_cut = -100*oo_.irfs.c_er/c0;       % 降息 25 个基点（季度） || a rate cut of 25 basis points per quarter
  keep.y_tr = 100*oo_.irfs.y_etrh/y0;  keep.c_tr = 100*oo_.irfs.c_etrh/c0;       % 向低收入家庭转移 1% 的产出 || a transfer of 1% of output to low-income households
end;
