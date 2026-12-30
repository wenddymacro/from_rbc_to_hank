// ============================================================================
// 《从 RBC 到 HANK：用搭积木的方法学习动态随机一般均衡模型》随书代码 || Code for "From RBC to HANK: Building DSGE Models Block by Block"
// 第 5 章案例 中国 2019 年增值税下调 || Chapter 5 case. China's 2019 VAT cut
// 说明：有效增值税率下降 2 个百分点的完全预见路径 || Description: perfect-foresight paths after a two-point fall in the effective consumption tax
// 运行：dynare ch05_vat || Run: dynare ch05_vat
// 选项：-DLAST=4，减税只持续四个季度 || Option: -DLAST=4, the cut lasts four quarters
// 选项：-DFIRST=5，提前一年公布 || Option: -DFIRST=5, announced a year ahead
// 需要同一文件夹中的 ch05_fiscal.mod || Needs in the same folder: ch05_fiscal.mod
// 结果：画图所用的序列在结构 keep 中 || Results: the plotted series are in the structure keep
// 作者：许文立，澳门城市大学金融学院，wlxu@cityu.edu.mo || Author: Wenli Xu, Faculty of Finance, City University of Macau, wlxu@cityu.edu.mo
// 版本：2026 年 12 月，在 Dynare 7.1 下用 MATLAB R2021a 与 GNU Octave 11 运行通过 || Version: December 2026, run with Dynare 7.1 under MATLAB R2021a and GNU Octave 11
// ============================================================================
@#define CASE = 1
@#include "ch05_fiscal.mod"

phiy = 0;              // 长期产出水平会变，利率只对通胀反应 || long-run output changes, so the rate responds to inflation only

@#ifndef FIRST
@#define FIRST = 1
@#endif
@#ifndef LAST
@#define LAST = 200
@#endif
rhot = 0;              // 税率由政策直接给定 || the tax rate is set directly by policy
steady;
shocks;
  var etc; periods @{FIRST}:@{LAST}; values -0.02;
end;
perfect_foresight_setup(periods=400);
perfect_foresight_solver;

verbatim;
  row = @(v) oo_.endo_simul(strcmp(cellstr(M_.endo_names),v),1:41);
  for v = {'y','c','x','n','w'}, r = row(v{1});  keep.(v{1}) = 100*(r/r(1)-1); end
  keep.infl = 400*(row('infl')-1);  keep.rr = 400*(row('rr')-1/beta);
  y0 = oo_.steady_state(strcmp(cellstr(M_.endo_names),'y'));
  keep.rev = row('rev');  keep.rev = 100*(keep.rev-keep.rev(1))/y0;
  keep.debt = 100*(row('qb').*row('b')/y0/4-dy/4);   % 占年产出的百分点 || percentage points of annual output
end;
