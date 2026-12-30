// ============================================================================
// 《从 RBC 到 HANK：用搭积木的方法学习动态随机一般均衡模型》随书代码 || Code for "From RBC to HANK: Building DSGE Models Block by Block"
// 第 4 章案例 利率由别处决定时的工资刚性（西班牙，2008 至 2013 年） || Chapter 4 case. Wage rigidity when the interest rate is set elsewhere (Spain, 2008-2013)
// 说明：风险溢价上升两年，比较利率固定与泰勒规则、工资粘性与较灵活 || Description: a higher risk premium for two years; fixed rate against Taylor rule, sticky against more flexible wages
// 运行：dynare ch04_spain || Run: dynare ch04_spain
// 选项：-DPEG=8 或 0，利率固定的季度数，0 表示按规则调整 || Option: -DPEG=8 or 0, quarters of a fixed rate, 0 follows the rule
// 选项：-DTHW=0.75 或 0.5，工资不变的概率 || Option: -DTHW=0.75 or 0.5, probability of no wage change
// 需要同一文件夹中的 ch04_wages.mod || Needs in the same folder: ch04_wages.mod
// 结果：画图所用的序列在结构 keep 中 || Results: the plotted series are in the structure keep
// 作者：许文立，澳门城市大学金融学院，wlxu@cityu.edu.mo || Author: Wenli Xu, Faculty of Finance, City University of Macau, wlxu@cityu.edu.mo
// 版本：2026 年 12 月，在 Dynare 7.1 下用 MATLAB R2021a 与 GNU Octave 11 运行通过 || Version: December 2026, run with Dynare 7.1 under MATLAB R2021a and GNU Octave 11
// ============================================================================
@#define CASE = 1
@#include "ch04_wages.mod"

@#ifndef THW
@#define THW = 0.75
@#endif
@#ifndef PEG
@#define PEG = 8
@#endif
thetaw = @{THW};
varexo peg rp;         // 为一时名义利率固定不变；风险溢价 || the nominal rate is fixed when peg equals one; risk premium
model_replace('monetary policy rule');
  rn/rnss = ((rn(-1)/rnss)^rhor*(infl^phipi*(y/yss)^phiy)^(1-rhor))^(1-peg)*exp(er);
end;
model_replace('nominal bond Euler equation');
  lam = beta*lam(+1)*rn*exp(rp)/infl(+1);
end;
steady;

shocks;                // 风险溢价上升两年，前四季 2 个百分点，后四季 1 个百分点 || the premium rises for two years, by 2 points in the first four quarters and 1 point in the next four
  var rp; periods 1:4 5:8; values 0.005 0.0025;
@#if PEG > 0
  var peg; periods 1:@{PEG}; values 1;
@#endif
end;
perfect_foresight_setup(periods=200);
perfect_foresight_solver;

verbatim;
  row = @(v) oo_.endo_simul(strcmp(cellstr(M_.endo_names),v),1:33);
  for v = {'y','c','x','n','w'}, r = row(v{1});  keep.(v{1}) = 100*(r/r(1)-1); end
  keep.infl = 400*(row('infl')-1);  keep.piw = 400*(row('piw')-1);  keep.rr = 400*(row('rr')-1/beta);
end;
