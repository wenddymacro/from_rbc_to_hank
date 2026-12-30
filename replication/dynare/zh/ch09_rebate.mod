// ============================================================================
// 《从 RBC 到 HANK：用搭积木的方法学习动态随机一般均衡模型》随书代码
// 第 9 章案例 2008 年美国退税
// 说明：一次性转移支付，规模相当于季度产出的 2.7%
// 运行：dynare ch09_rebate
// 需要同一文件夹中的 ch09_tank.mod
// 结果：画图所用的序列在结构 keep 中
// 作者：许文立，澳门城市大学金融学院，wlxu@cityu.edu.mo
// 版本：2026 年 12 月，在 Dynare 7.1 下用 MATLAB R2021a 与 GNU Octave 11 运行通过
// ============================================================================
@#define CASE = 1
@#include "ch09_tank.mod"

shocks;
  var etr; stderr 0.027;
end;
stoch_simul(order=1, irf=12, nograph, noprint);

verbatim;
  at = @(v) oo_.steady_state(strcmp(cellstr(M_.endo_names),v));
  for v = {'y','c','cs','ch','x'}, keep.(v{1}) = 100*oo_.irfs.([v{1} '_etr'])/at(v{1}); end
  keep.share = sum(oo_.irfs.c_etr(1:4))/(0.027*at('y'));   % 一年内消费增量与退税之比
  keep.impact = oo_.irfs.c_etr(1)/(0.027*at('y'));
end;
