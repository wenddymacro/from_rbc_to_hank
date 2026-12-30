// ============================================================================
// 《从 RBC 到 HANK：用搭积木的方法学习动态随机一般均衡模型》随书代码
// 附录 F 总量控制与强度目标
// 说明：给定排放总量或单位产出的排放，碳价由配额市场决定
// 运行：dynare alt_carbon
// 选项：-DTOOL=2，强度目标
// 需要同一文件夹中的 ch08_climate.mod 与 alt_shocks.mod
// 结果：脉冲响应在 oo_.irfs，稳态在 oo_.steady_state
// 作者：许文立，澳门城市大学金融学院，wlxu@cityu.edu.mo
// 版本：2026 年 12 月，在 Dynare 7.1 下用 MATLAB R2021a 与 GNU Octave 11 运行通过
// ============================================================================
@#define CASE = 1
@#ifndef TOOL
@#define TOOL = 1         // 1：给定排放总量；2：给定单位产出的排放
@#endif
parameters limss;
@#include "ch08_climate.mod"
var lim;                  // 排放上限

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
