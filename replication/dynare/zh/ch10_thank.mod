// ============================================================================
// 《从 RBC 到 HANK：用搭积木的方法学习动态随机一般均衡模型》随书代码
// 第 10 章 易处理的 HANK 模型（THANK）
// 说明：在第 9 章上加入失去收入的风险与预防性储蓄
// 运行：dynare ch10_thank
// 选项：-DCYC=5 或 -5，收入风险的周期性，正值表示衰退时风险上升
// 结果：脉冲响应在 oo_.irfs，稳态在 oo_.steady_state
// 作者：许文立，澳门城市大学金融学院，wlxu@cityu.edu.mo
// 版本：2026 年 12 月，在 Dynare 7.1 下用 MATLAB R2021a 与 GNU Octave 11 运行通过
// ============================================================================
// 与第 9 章不同之处标有 (*)

var y c x n k w rk rr lam a g q mc infl pstar dp f1 f2 rn nd piw wstar dw h1 h2 z
    cs ch           // 储蓄者与月光族的消费
    lamh lamu       // 月光族与工会的边际效用
    d               // 企业利润
    t tr trh        // 税 普遍转移 定向转移
    hr v;           // (*) 失去收入的概率 收入风险冲击
varexo ea eg ez er etr etrh ev;   // (*) 新增收入风险冲击 ev

parameters beta sigma phi chi alpha delta rhoa rhog rhoz nss gy gss kappa
           eps theta rhor phipi phiy rnss yss epsw thetaw
           lh dh th dss rhotr
           sbar gap cyc rhov;
beta = 0.99; sigma = 2; phi = 1; alpha = 0.33; delta = 0.025;
rhoa = 0.95; rhog = 0.90; rhoz = 0.90; nss = 0.3; gy = 0.2; kappa = 4;
eps = 6; theta = 0.75; rhor = 0.8; phipi = 1.7; phiy = 0.125;
epsw = 6; thetaw = 0.75;
@#ifndef LH
@#define LH = 0.3
@#endif
lh    = @{LH};      // 月光族占比
dh    = 0;          // 月光族每单位总利润变动的所得
rhotr = 0;          // 转移支付的持久性
sbar  = 0.98;       // (*) 储蓄者下季仍为储蓄者的概率
gap   = 1.2;        // (*) 稳态消费差距 cs/ch
@#ifndef CYC
@#define CYC = 0
@#endif
cyc   = @{CYC};     // (*) 风险的周期性，正值表示衰退时风险上升
rhov  = 0.90;       // (*) 风险冲击的持久性

// 方程的编号与书中“完整模型”一节的表相同
model;
  [name='marginal utility of savers']   // (1) 储蓄者的边际效用
  lam = exp(z)*cs^(-sigma);
  [name='marginal utility of the hand-to-mouth']   // (2) 月光族的边际效用
  lamh = exp(z)*ch^(-sigma);
  [name='marginal utility used by the union']   // (3) 工会使用的边际效用
  lamu = (1-lh)*lam+lh*lamh;
  [name='budget of the hand-to-mouth']   // (4) 月光族的预算
  ch = w*nd-t+tr+trh+dh*(d-dss)+th;
  [name='aggregate consumption']   // (5) 总消费
  c = lh*ch+(1-lh)*cs;
  [name='profits']   // (6) 利润
  d = y-w*nd-rk*k(-1);
  [name='balanced budget (*)']   // (7) 平衡预算
  t = g+tr+lh*trh;
  [name='universal transfer']   // (8) 普遍转移
  tr/yss = rhotr*tr(-1)/yss+etr;
  [name='targeted transfer']   // (9) 定向转移
  lh*trh/yss = rhotr*lh*trh(-1)/yss+etrh;
  [name='probability of losing income (*)']   // (10) 失去收入的概率
  hr = (1-sbar)*(y/yss)^(-cyc)*exp(v);
  [name='income-risk process (*)']   // (11) 收入风险冲击
  v = rhov*v(-1)+ev;
  [name='nominal bond Euler equation with self-insurance (*)']   // (12) 名义债券的欧拉方程（含自我保险）
  1 = beta*((1-hr(+1))*lam(+1)+hr(+1)*lamh(+1))/lam*rn/infl(+1);
  [name='real interest rate']   // (13) 实际利率
  rr = rn/infl(+1);
  [name='wage inflation']   // (14) 工资涨幅
  piw = infl*w/w(-1);
  [name='present value of labour income']   // (15) 劳动收入的现值
  h1 = lamu*w*nd+beta*thetaw*piw(+1)^(epsw-1)*h1(+1);
  [name='present value of labour disutility']   // (16) 劳动负效用的现值
  h2 = chi*exp(z)*nd^(1+phi)+beta*thetaw*piw(+1)^(epsw*(1+phi))*h2(+1);
  [name='optimal reset wage']   // (17) 最优重设工资
  wstar^(1+epsw*phi) = epsw/(epsw-1)*h2/h1;
  [name='wage index']   // (18) 工资指数
  1 = thetaw*piw^(epsw-1)+(1-thetaw)*wstar^(1-epsw);
  [name='wage dispersion']   // (19) 工资离散度
  dw = (1-thetaw)*wstar^(-epsw)+thetaw*piw^epsw*dw(-1);
  [name='hours and effective labour']   // (20) 总工时与有效劳动
  n = dw*nd;
  [name='investment demand']   // (21) 投资需求
  1 = q*(1-kappa/2*(x/x(-1)-1)^2-kappa*(x/x(-1)-1)*x/x(-1))
      +beta*lam(+1)/lam*q(+1)*kappa*(x(+1)/x-1)*(x(+1)/x)^2;
  [name='value of capital']   // (22) 资本价值
  q = beta*lam(+1)/lam*(rk(+1)+(1-delta)*q(+1));
  [name='production function']   // (23) 生产函数
  y*dp = exp(a)*k(-1)^alpha*nd^(1-alpha);
  [name='labour demand']   // (24) 劳动需求
  w = (1-alpha)*mc*y*dp/nd;
  [name='capital demand']   // (25) 资本需求
  rk = alpha*mc*y*dp/k(-1);
  [name='present value of revenue']   // (26) 收入的现值
  f1 = lam*y+beta*theta*infl(+1)^(eps-1)*f1(+1);
  [name='present value of cost']   // (27) 成本的现值
  f2 = lam*mc*y+beta*theta*infl(+1)^eps*f2(+1);
  [name='optimal reset price']   // (28) 最优重定价格
  pstar = eps/(eps-1)*f2/f1;
  [name='price index']   // (29) 价格指数
  1 = theta*infl^(eps-1)+(1-theta)*pstar^(1-eps);
  [name='price dispersion']   // (30) 价格离散度
  dp = (1-theta)*pstar^(-eps)+theta*infl^eps*dp(-1);
  [name='capital accumulation']   // (31) 资本积累
  k = (1-delta)*k(-1)+x*(1-kappa/2*(x/x(-1)-1)^2);
  [name='resource constraint']   // (32) 资源约束
  y = c+x+g;
  [name='monetary policy rule']   // (33) 货币政策规则
  rn/rnss = (rn(-1)/rnss)^rhor*(infl^phipi*(y/yss)^phiy)^(1-rhor)*exp(er);
  [name='productivity']   // (34) 生产率
  a = rhoa*a(-1)+ea;
  [name='government purchases']   // (35) 政府购买
  log(g/gss) = rhog*log(g(-1)/gss)+eg;
  [name='preference']   // (36) 偏好
  z = rhoz*z(-1)+ez;
end;

steady_state_model;
  a = 0; z = 0; q = 1; infl = 1; pstar = 1; dp = 1; piw = 1; wstar = 1; dw = 1;
  v = 0; hr = 1-sbar; tr = 0; trh = 0;
  mc   = (eps-1)/eps;
  n    = nss;
  nd   = n;
  rnss = 1/(beta*(sbar+(1-sbar)*gap^sigma));   // (*) 预防性储蓄压低利率
  rn   = rnss;
  rr   = rnss;
  rk   = 1/beta-1+delta;
  k    = n*(alpha*mc/rk)^(1/(1-alpha));
  yss  = k^alpha*n^(1-alpha);
  y    = yss;
  x    = delta*k;
  gss  = gy*y;
  g    = gss;
  t    = g;
  c    = y-x-g;
  w    = (1-alpha)*mc*y/n;
  dss  = y-w*n-rk*k;
  d    = dss;
  ch   = c/(lh+(1-lh)*gap);       // (*) 储蓄者消费较高
  cs   = gap*ch;
  th   = ch-(w*n-t);
  lam  = cs^(-sigma);
  lamh = ch^(-sigma);
  lamu = (1-lh)*lam+lh*lamh;
  chi  = (epsw-1)/epsw*lamu*w/n^phi;
  f1   = lam*y/(1-beta*theta);
  f2   = mc*f1;
  h1   = lamu*w*n/(1-beta*thetaw);
  h2   = chi*n^(1+phi)/(1-beta*thetaw);
end;

steady;
check;

@#ifndef CASE
shocks;
  var ea; stderr 0.007;
  var eg; stderr 0.01;
  var ez; stderr 0.01;
  var er; stderr 0.0025;
  var etr; stderr 0.01;      // 占产出的 1%
  var etrh; stderr 0.01;
  var ev; stderr 0.25;       // (*) 风险上升四分之一
end;

stoch_simul(order=1, irf=40) y c cs ch x n w infl rn rr d t tr trh q k hr v;
@#endif
