// ============================================================================
// 《从 RBC 到 HANK：用搭积木的方法学习动态随机一般均衡模型》随书代码 || Code for "From RBC to HANK: Building DSGE Models Block by Block"
// 附录 F 总量控制与强度目标 || Appendix F. Cap-and-trade and an intensity target
// 说明：给定排放总量或单位产出的排放，碳价由配额市场决定 || Description: emissions, or emissions per unit of output, are given and the allowance market sets the carbon price
// 运行：dynare alt_carbon || Run: dynare alt_carbon
// 选项：-DTOOL=2，强度目标 || Option: -DTOOL=2, intensity target
// 需要同一文件夹中的 ch08_climate.mod 与 alt_shocks.mod || Needs in the same folder: ch08_climate.mod and alt_shocks.mod
// 结果：脉冲响应在 oo_.irfs，稳态在 oo_.steady_state || Results: impulse responses in oo_.irfs, steady state in oo_.steady_state
// 作者：许文立，澳门城市大学金融学院，wlxu@cityu.edu.mo || Author: Wenli Xu, Faculty of Finance, City University of Macau, wlxu@cityu.edu.mo
// 版本：2026 年 12 月，在 Dynare 7.1 下用 MATLAB R2021a 与 GNU Octave 11 运行通过 || Version: December 2026, run with Dynare 7.1 under MATLAB R2021a and GNU Octave 11
// ============================================================================
@#define CASE = 1
@#ifndef TOOL
@#define TOOL = 1         // 1：给定排放总量；2：给定单位产出的排放 || 1: a cap on emissions; 2: a cap on emissions per unit of output
@#endif
parameters limss;
@#include "ch08_climate.mod"
var lim;                  // 排放上限 || the limit on emissions

model_replace('carbon price (*)');
  [name='allowance market']
@#if TOOL == 1
  em = lim;
@#else
  em = lim*y;
@#endif
  [name='limit; a positive epc tightens it']
  log(lim/limss) = rhopc*log(lim(-1)/limss)-epc;
end;

steady_state_model;
@#if TOOL == 1
  limss = em;
@#else
  limss = em/y;
@#endif
  lim = limss;
end;

shocks;
  var ekc; stderr 0.01;
  var epc; stderr 0.01;
end;
@#include "alt_shocks.mod"
