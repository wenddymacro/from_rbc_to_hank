// ============================================================================
// 《从 RBC 到 HANK：用搭积木的方法学习动态随机一般均衡模型》随书代码 || Code for "From RBC to HANK: Building DSGE Models Block by Block"
// 第 8 章案例 中国碳市场 || Chapter 8 case. China's carbon market
// 说明：碳价由极低水平升到目标价的完全预见路径 || Description: perfect-foresight paths as the carbon price rises from almost zero to a target
// 运行：dynare ch08_ets || Run: dynare ch08_ets
// 选项：-DTARGET=200，目标碳价，元/吨 || Option: -DTARGET=200, target price in yuan per tonne
// 选项：-DYEARS=10，达到目标的年数 || Option: -DYEARS=10, years to reach the target
// 需要同一文件夹中的 ch08_climate.mod || Needs in the same folder: ch08_climate.mod
// 结果：画图所用的序列在结构 keep 中 || Results: the plotted series are in the structure keep
// 作者：许文立，澳门城市大学金融学院，wlxu@cityu.edu.mo || Author: Wenli Xu, Faculty of Finance, City University of Macau, wlxu@cityu.edu.mo
// 版本：2026 年 12 月，在 Dynare 7.1 下用 MATLAB R2021a 与 GNU Octave 11 运行通过 || Version: December 2026, run with Dynare 7.1 under MATLAB R2021a and GNU Octave 11
// ============================================================================
@#define CASE = 1
@#include "ch08_climate.mod"

phiy = 0;              // 长期产出水平会变，利率只对通胀反应 || long-run output changes, so the rate responds to inflation only

@#ifndef TARGET
@#define TARGET = 100
@#endif
@#ifndef YEARS
@#define YEARS = 5
@#endif
// 每百万元产出约排放 97 吨，覆盖率 60%；碳价换算为占毛产出的比重 || about 97 tonnes per million yuan of output, 60% coverage; prices are converted into shares of gross output
abss = 0.01;           // 起点几乎没有减排 || almost no abatement at the start
rhopc = 0;
steady;
verbatim;
  goal = @{TARGET}*0.6*97/1e6;                    % 单位产出的碳成本 || carbon cost per unit of output
  start = thab1*thab2*0.01^(thab2-1);
  ramp = min((1:400)'/(4*@{YEARS}),1);
  pcpath = log((start+(goal-start)*ramp)/start);
end;
shocks;
  var epc; periods 1:400; values (pcpath);
end;
perfect_foresight_setup(periods=800);
perfect_foresight_solver;

verbatim;
  row = @(v) oo_.endo_simul(strcmp(cellstr(M_.endo_names),v),1:81);
  for v = {'y','c','x','n','em','w'}, r = row(v{1});  keep.(v{1}) = 100*(r/r(1)-1); end
  keep.infl = 400*(row('infl')-1);  keep.ab = 100*row('ab');  keep.crev = 100*row('crev')./row('y');  keep.pc = row('pc');
end;
