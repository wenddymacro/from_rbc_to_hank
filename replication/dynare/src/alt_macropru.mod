// ============================================================================
// 《从 RBC 到 HANK：用搭积木的方法学习动态随机一般均衡模型》随书代码 || Code for "From RBC to HANK: Building DSGE Models Block by Block"
// 附录 F 逆周期宏观审慎费率 || Appendix F. A countercyclical macroprudential levy
// 说明：对银行资产按信贷与产出之比征费，信贷收缩时转为补贴 || Description: a levy on bank assets that rises with the ratio of credit to output and becomes a subsidy when credit contracts
// 运行：dynare alt_macropru || Run: dynare alt_macropru
// 选项：-DKMP=0，关闭该政策，回到第 6 章 || Option: -DKMP=0, switches the policy off and returns to Chapter 6
// 需要同一文件夹中的 ch06_banks.mod 与 alt_shocks.mod || Needs in the same folder: ch06_banks.mod and alt_shocks.mod
// 结果：脉冲响应在 oo_.irfs，稳态在 oo_.steady_state || Results: impulse responses in oo_.irfs, steady state in oo_.steady_state
// 作者：许文立，澳门城市大学金融学院，wlxu@cityu.edu.mo || Author: Wenli Xu, Faculty of Finance, City University of Macau, wlxu@cityu.edu.mo
// 版本：2026 年 12 月，在 Dynare 7.1 下用 MATLAB R2021a 与 GNU Octave 11 运行通过 || Version: December 2026, run with Dynare 7.1 under MATLAB R2021a and GNU Octave 11
// ============================================================================
@#define CASE = 1
@#ifndef KMP
@#define KMP = 0.02
@#endif
parameters kmp kyss;
kmp = @{KMP};             // 费率对信贷与产出之比的反应 || response of the levy to the ratio of credit to output

@#include "ch06_banks.mod"
var levy;                 // 对银行资产征收的费率，负为补贴 || levy on bank assets; negative means a subsidy

model;
  [name='macroprudential rule']
  levy = kmp*log(q*k/y/kyss);
end;
model_replace('marginal value of bank assets (*)');
  [name='marginal value of bank assets']
  nub = beta*lam(+1)/lam*(1-surv+surv*vt*lev(+1))*(rkr(+1)-(1+levy)*rd(+1));
end;
model_replace('bank net worth (*)');
  [name='bank net worth']
  nw = surv*((rkr-(1+levy(-1))*rd)*lev(-1)+rd)*nw(-1)*exp(enw)+ent*q*k(-1);
end;

steady_state_model;
  levy = 0; kyss = k/y;
end;

shocks;
  var exi; stderr 0.05;
  var enw; stderr 0.01;
end;
@#include "alt_shocks.mod"
