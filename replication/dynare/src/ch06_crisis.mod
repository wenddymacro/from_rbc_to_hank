// ============================================================================
// 《从 RBC 到 HANK：用搭积木的方法学习动态随机一般均衡模型》随书代码 || Code for "From RBC to HANK: Building DSGE Models Block by Block"
// 第 6 章案例 2008 年金融危机 || Chapter 6 case. The 2008 financial crisis
// 说明：资本质量下降 5%，比较有无央行信贷 || Description: capital quality falls by 5%, with and without central bank credit
// 运行：dynare ch06_crisis || Run: dynare ch06_crisis
// 选项：-DPOLICY=10，央行信贷对利差的反应系数 || Option: -DPOLICY=10, response of central bank credit to the spread
// 需要同一文件夹中的 ch06_banks.mod || Needs in the same folder: ch06_banks.mod
// 结果：画图所用的序列在结构 keep 中 || Results: the plotted series are in the structure keep
// 作者：许文立，澳门城市大学金融学院，wlxu@cityu.edu.mo || Author: Wenli Xu, Faculty of Finance, City University of Macau, wlxu@cityu.edu.mo
// 版本：2026 年 12 月，在 Dynare 7.1 下用 MATLAB R2021a 与 GNU Octave 11 运行通过 || Version: December 2026, run with Dynare 7.1 under MATLAB R2021a and GNU Octave 11
// ============================================================================
@#define CASE = 1
@#include "ch06_banks.mod"

shocks;
  var exi; stderr 0.05;
end;
stoch_simul(order=1, irf=24, nograph, noprint);

verbatim;
  at = @(v) oo_.steady_state(strcmp(cellstr(M_.endo_names),v));
  for v = {'y','c','x','n','nw','q'}, keep.(v{1}) = -100*oo_.irfs.([v{1} '_exi'])/at(v{1}); end
  keep.spread = -400*oo_.irfs.spread_exi;  keep.infl = -400*oo_.irfs.infl_exi;  keep.rn = -400*oo_.irfs.rn_exi;
  keep.cb = zeros(1,24);  if isfield(oo_.irfs,'cb_exi'), keep.cb = -100*oo_.irfs.cb_exi; end
end;
