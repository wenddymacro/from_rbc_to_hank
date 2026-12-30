// ============================================================================
// 《从 RBC 到 HANK：用搭积木的方法学习动态随机一般均衡模型》随书代码
// 附录 D 货币：持有动机与数量规则
// 说明：货币进入效用或节省交易费用；政策用利率规则或货币增长规则
// 运行：dynare alt_money
// 选项：-DMOTIVE=2，货币节省交易费用
// 选项：-DQUANTITY=1，货币增长规则
// 需要同一文件夹中的 ch04_wages.mod 与 alt_shocks.mod
// 结果：脉冲响应在 oo_.irfs，稳态在 oo_.steady_state
// 作者：许文立，澳门城市大学金融学院，wlxu@cityu.edu.mo
// 版本：2026 年 12 月，在 Dynare 7.1 下用 MATLAB R2021a 与 GNU Octave 11 运行通过
// ============================================================================
@#define CASE = 1
@#ifndef MOTIVE
@#define MOTIVE = 1       // 1：余额进入效用；2：余额节省交易费用
@#endif
@#ifndef QUANTITY
@#define QUANTITY = 0     // 0：利率规则；1：货币增长规则
@#endif
@#if MOTIVE == 1
parameters rmy sigm chim;
rmy  = 1;                 // 实际余额与季度产出之比
sigm = 5;                 // 货币边际效用的弹性
@#else
parameters txa txb;
txa = 0.0111;             // 交易费用中随流通速度上升的部分
txb = 0.07524;            // 随流通速度下降的部分
@#endif
@#if QUANTITY
parameters rhom;
rhom = 0.5;               // 货币增速的持久性
@#endif

@#include "ch04_wages.mod"
var rm v;                 // 实际余额 流通速度
@#if QUANTITY
var gm;                   // 名义货币的季度总增长率
@#endif

model;
  [name='velocity']
  v = c/rm;
@#if MOTIVE == 1
  [name='money demand']
  chim*exp(z)*rm^(-sigm)/lam = 1-1/rn;
@#else
  [name='money demand']
  txa*v^2-txb = 1-1/rn;
@#endif
@#if QUANTITY
  [name='nominal money stock']
  rm*infl = gm*rm(-1);
@#endif
end;
@#if MOTIVE == 2
model_replace('marginal utility');
  [name='marginal utility']
  lam*(1+2*txa*v-2*sqrt(txa*txb)) = exp(z)*(c-h*c(-1))^(-sigma);
end;
model_replace('resource constraint');
  [name='resource constraint']
  y = c*(1+txa*v+txb/v-2*sqrt(txa*txb))+x+g+au*k(-1);
end;
@#endif
@#if QUANTITY
model_replace('monetary policy rule');
  [name='money growth; a positive er is a contraction']
  log(gm) = rhom*log(gm(-1))-er;
end;
@#endif

steady_state_model;
@#if QUANTITY
  gm = 1;
@#endif
@#if MOTIVE == 1
  rm   = rmy*y;
  v    = c/rm;
  chim = (1-beta)*lam*rm^sigm;
@#else
  v    = sqrt((1-beta+txb)/txa);
  c    = (y-x-g)/(1+txa*v+txb/v-2*sqrt(txa*txb));
  rm   = c/v;
  lam  = ((1-h)*c)^(-sigma)/(1+2*txa*v-2*sqrt(txa*txb));
  chi  = (epsw-1)/epsw*lam*w/n^phi;
  f1   = lam*y/(1-beta*theta);
  f2   = mc*f1;
  h1   = lam*w*n/(1-beta*thetaw);
  h2   = chi*n^(1+phi)/(1-beta*thetaw);
@#endif
end;

@#include "alt_shocks.mod"
