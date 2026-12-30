// ============================================================================
// 《从 RBC 到 HANK：用搭积木的方法学习动态随机一般均衡模型》随书代码 || Code for "From RBC to HANK: Building DSGE Models Block by Block"
// 第 5 章 财政部门：税收、长期债券与财政规则 || Chapter 5. Fiscal policy: taxes, long-term debt and a fiscal rule
// 说明：在第 4 章上加入三种扭曲性税、一次性税与长期国债 || Description: adds three distortionary taxes, a lump-sum tax and long-term debt to Chapter 4
// 运行：dynare ch05_fiscal || Run: dynare ch05_fiscal
// 结果：脉冲响应在 oo_.irfs，稳态在 oo_.steady_state || Results: impulse responses in oo_.irfs, steady state in oo_.steady_state
// 作者：许文立，澳门城市大学金融学院，wlxu@cityu.edu.mo || Author: Wenli Xu, Faculty of Finance, City University of Macau, wlxu@cityu.edu.mo
// 版本：2026 年 12 月，在 Dynare 7.1 下用 MATLAB R2021a 与 GNU Octave 11 运行通过 || Version: December 2026, run with Dynare 7.1 under MATLAB R2021a and GNU Octave 11
// ============================================================================
// 与第 4 章不同之处标有 (*) || Lines that differ from Chapter 4 are marked (*)

var y c x n k w rk rr lam a g q u au zeta z mc infl pstar dp f1 f2 rn
    nd piw wstar dw h1 h2
    tc tl tk t rev  // (*) 增值税率 劳动税率 资本税率 一次性税 税收 || (*) consumption, labour and capital tax rates, lump-sum tax, revenue
    b qb;           // (*) 债券数量 债券价格 || (*) quantity and price of bonds
varexo ea eg ei ez er etc etl etk et;   // (*) 三种税率与一次性税的冲击 || (*) shocks to the three tax rates and to the lump-sum tax

parameters beta sigma phi chi alpha delta rhoa rhog nss gy gss h kappa psi a1 rhoi rhoz
           eps theta rhor phipi phiy rnss yss
           epsw thetaw
           tcss tlss tkss rhot omega dy phib tss bss qbss;
beta = 0.99; sigma = 2; phi = 1; alpha = 0.33; delta = 0.025;
rhoa = 0.95; rhog = 0.90; nss = 0.3; gy = 0.2;
h = 0.7; kappa = 4; psi = 0.5; rhoi = 0.90; rhoz = 0.90;
eps = 6; theta = 0.75; rhor = 0.8; phipi = 1.7; phiy = 0.125;
epsw = 6; thetaw = 0.75;
tcss  = 0.10;       // (*) 稳态增值税率 || (*) steady-state consumption tax rate
tlss  = 0.15;       // (*) 稳态劳动税率 || (*) steady-state labour tax rate
tkss  = 0.15;       // (*) 稳态资本税率 || (*) steady-state capital tax rate
rhot  = 0.90;       // (*) 税率持久性 || (*) persistence of tax rates
omega = 0.95;       // (*) 息票衰减率，决定债券久期 || (*) coupon decay, which sets bond duration
dy    = 2.4;        // (*) 债务与季度产出之比，相当于年产出的 60% || (*) debt over quarterly output, i.e. 60% of annual output
phib  = 0.05;       // (*) 一次性税对债务的反应 || (*) response of the lump-sum tax to debt

// 方程的编号与书中“完整模型”一节的表相同 || Equation numbers as in the tables of the section "The Complete Model"
model;
  [name='marginal utility (*)']   // (1) 边际效用 || (1)
  (1+tc)*lam = exp(z)*(c-h*c(-1))^(-sigma);
  [name='wage inflation']   // (2) 工资涨幅 || (2)
  piw = infl*w/w(-1);
  [name='present value of labour income (*)']   // (3) 劳动收入的现值 || (3)
  h1 = lam*(1-tl)*w*nd+beta*thetaw*piw(+1)^(epsw-1)*h1(+1);
  [name='present value of labour disutility']   // (4) 劳动负效用的现值 || (4)
  h2 = chi*exp(z)*nd^(1+phi)+beta*thetaw*piw(+1)^(epsw*(1+phi))*h2(+1);
  [name='optimal reset wage']   // (5) 最优重设工资 || (5)
  wstar^(1+epsw*phi) = epsw/(epsw-1)*h2/h1;
  [name='wage index']   // (6) 工资指数 || (6)
  1 = thetaw*piw^(epsw-1)+(1-thetaw)*wstar^(1-epsw);
  [name='wage dispersion']   // (7) 工资离散度 || (7)
  dw = (1-thetaw)*wstar^(-epsw)+thetaw*piw^epsw*dw(-1);
  [name='hours and effective labour']   // (8) 总工时与有效劳动 || (8)
  n = dw*nd;
  [name='investment demand']   // (9) 投资需求 || (9)
  1 = q*exp(zeta)*(1-kappa/2*(x/x(-1)-1)^2-kappa*(x/x(-1)-1)*x/x(-1))
      +beta*lam(+1)/lam*q(+1)*exp(zeta(+1))*kappa*(x(+1)/x-1)*(x(+1)/x)^2;
  [name='value of capital (*)']   // (10) 资本价值 || (10)
  q = beta*lam(+1)/lam*((1-tk(+1))*rk(+1)*u(+1)-au(+1)+(1-delta)*q(+1));
  [name='utilisation (*)']   // (11) 利用率 || (11)
  (1-tk)*rk = a1*(1+psi/(1-psi)*(u-1));
  [name='utilisation cost']   // (12) 利用成本 || (12)
  au = a1*((u-1)+psi/(1-psi)*(u-1)^2/2);
  [name='nominal bond Euler equation']   // (13) 名义债券的欧拉方程 || (13)
  1 = beta*lam(+1)/lam*rn/infl(+1);
  [name='real interest rate']   // (14) 实际利率 || (14)
  rr = rn/infl(+1);
  [name='production function']   // (15) 生产函数 || (15)
  y*dp = exp(a)*(u*k(-1))^alpha*nd^(1-alpha);
  [name='labour demand']   // (16) 劳动需求 || (16)
  w = (1-alpha)*mc*y*dp/nd;
  [name='capital demand']   // (17) 资本需求 || (17)
  rk = alpha*mc*y*dp/(u*k(-1));
  [name='present value of revenue']   // (18) 收入的现值 || (18)
  f1 = lam*y+beta*theta*infl(+1)^(eps-1)*f1(+1);
  [name='present value of cost']   // (19) 成本的现值 || (19)
  f2 = lam*mc*y+beta*theta*infl(+1)^eps*f2(+1);
  [name='optimal reset price']   // (20) 最优重定价格 || (20)
  pstar = eps/(eps-1)*f2/f1;
  [name='price index']   // (21) 价格指数 || (21)
  1 = theta*infl^(eps-1)+(1-theta)*pstar^(1-eps);
  [name='price dispersion']   // (22) 价格离散度 || (22)
  dp = (1-theta)*pstar^(-eps)+theta*infl^eps*dp(-1);
  [name='capital accumulation']   // (23) 资本积累 || (23)
  k = (1-delta)*k(-1)+exp(zeta)*x*(1-kappa/2*(x/x(-1)-1)^2);
  [name='resource constraint']   // (24) 资源约束 || (24)
  y = c+x+g+au*k(-1);
  [name='monetary policy rule']   // (25) 货币政策规则 || (25)
  rn/rnss = (rn(-1)/rnss)^rhor*(infl^phipi*(y/yss)^phiy)^(1-rhor)*exp(er);
  [name='productivity']   // (26) 生产率 || (26)
  a = rhoa*a(-1)+ea;
  [name='government purchases']   // (27) 政府购买 || (27)
  log(g/gss) = rhog*log(g(-1)/gss)+eg;
  [name='investment efficiency']   // (28) 投资效率 || (28)
  zeta = rhoi*zeta(-1)+ei;
  [name='preference']   // (29) 偏好 || (29)
  z = rhoz*z(-1)+ez;
  [name='consumption tax rate (*)']   // (30) 增值税率 || (30)
  tc = (1-rhot)*tcss+rhot*tc(-1)+etc;
  [name='labour tax rate (*)']   // (31) 劳动税率 || (31)
  tl = (1-rhot)*tlss+rhot*tl(-1)+etl;
  [name='capital tax rate (*)']   // (32) 资本税率 || (32)
  tk = (1-rhot)*tkss+rhot*tk(-1)+etk;
  [name='tax revenue (*)']   // (33) 税收 || (33)
  rev = tc*c+tl*w*nd+tk*rk*u*k(-1);
  [name='bond price (*)']   // (34) 债券价格 || (34)
  qb = beta*lam(+1)/lam*(1+omega*qb(+1))/infl(+1);
  [name='fiscal rule (*)']   // (35) 财政规则 || (35)
  t = tss+phib*qbss*(b(-1)-bss)-et;
  [name='government budget (*)']   // (36) 政府预算 || (36)
  qb*b+t+rev = g+(1+omega*qb)*b(-1)/infl;
end;

steady_state_model;
  a = 0; zeta = 0; z = 0;
  q = 1; u = 1; au = 0;
  infl = 1; pstar = 1; dp = 1; piw = 1; wstar = 1; dw = 1;
  mc   = (eps-1)/eps;
  n    = nss;
  nd   = n;
  rnss = 1/beta;
  rn   = rnss;
  rr   = rnss;
  tc = tcss; tl = tlss; tk = tkss;
  rk   = (1/beta-1+delta)/(1-tk);   // (*) 税前租金 || (*) rental rate before tax
  a1   = (1-tk)*rk;
  k    = n*(alpha*mc/rk)^(1/(1-alpha));
  yss  = k^alpha*n^(1-alpha);
  y    = yss;
  x    = delta*k;
  gss  = gy*y;
  g    = gss;
  c    = y-x-g;
  w    = (1-alpha)*mc*y/n;
  lam  = ((1-h)*c)^(-sigma)/(1+tc);
  chi  = (epsw-1)/epsw*(1-tl)*lam*w/n^phi;
  f1   = lam*y/(1-beta*theta);
  f2   = mc*f1;
  h1   = lam*(1-tl)*w*n/(1-beta*thetaw);
  h2   = chi*n^(1+phi)/(1-beta*thetaw);
  rev  = tc*c+tl*w*n+tk*rk*k;
  qbss = beta/(1-beta*omega);
  qb   = qbss;
  bss  = dy*y/qb;
  b    = bss;
  tss  = g+(1/beta-1)*qb*b-rev;     // (*) 平衡预算 || (*) balances the budget
  t    = tss;
end;

steady;
check;

@#ifndef CASE
shocks;
  var ea; stderr 0.007;
  var eg; stderr 0.01;
  var ei; stderr 0.01;
  var ez; stderr 0.01;
  var er; stderr 0.0025;
  var etc; stderr 0.01;
  var etl; stderr 0.01;
  var etk; stderr 0.01;
  var et; stderr 0.01;
end;

stoch_simul(order=1, irf=40) y c x n w infl rn rr q u k tc tl tk t rev b qb;
@#endif
