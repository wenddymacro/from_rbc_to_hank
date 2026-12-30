// ============================================================================
// 《从 RBC 到 HANK：用搭积木的方法学习动态随机一般均衡模型》随书代码 || Code for "From RBC to HANK: Building DSGE Models Block by Block"
// 第 6 章 银行部门：Gertler–Karadi 金融摩擦 || Chapter 6. Banks: Gertler-Karadi financial frictions
// 说明：在第 4 章上加入受净值约束的银行与央行信贷政策 || Description: adds banks constrained by their net worth and central bank credit policy to Chapter 4
// 运行：dynare ch06_banks || Run: dynare ch06_banks
// 结果：脉冲响应在 oo_.irfs，稳态在 oo_.steady_state || Results: impulse responses in oo_.irfs, steady state in oo_.steady_state
// 作者：许文立，澳门城市大学金融学院，wlxu@cityu.edu.mo || Author: Wenli Xu, Faculty of Finance, City University of Macau, wlxu@cityu.edu.mo
// 版本：2026 年 12 月，在 Dynare 7.1 下用 MATLAB R2021a 与 GNU Octave 11 运行通过 || Version: December 2026, run with Dynare 7.1 under MATLAB R2021a and GNU Octave 11
// ============================================================================
// 与第 4 章不同之处标有 (*) || Lines that differ from Chapter 4 are marked (*)

var y c x n k w rk rr lam a g q u au zeta z mc infl pstar dp f1 f2 rn
    nd piw wstar dw h1 h2
    xi rkr rd       // (*) 资本质量 资本回报 存款回报 || (*) capital quality, return on capital, return on deposits
    nw lev          // (*) 银行净值 杠杆率 || (*) bank net worth, leverage
    nub etab        // (*) 资产与净值的边际价值 || (*) marginal values of assets and of net worth
    spread cb;      // (*) 信贷利差 央行信贷份额 || (*) credit spread, share of central bank credit
varexo ea eg ei ez er exi enw;   // (*) 资本质量冲击 银行净值冲击 || (*) shocks to capital quality and to bank net worth

parameters beta sigma phi chi alpha delta rhoa rhog nss gy gss h kappa psi a1 rhoi rhoz
           eps theta rhor phipi phiy rnss yss
           epsw thetaw
           surv levss spss rhoxi nucb costcb vt ent;
beta = 0.99; sigma = 2; phi = 1; alpha = 0.33; delta = 0.025;
rhoa = 0.95; rhog = 0.90; nss = 0.3; gy = 0.2;
h = 0.7; kappa = 4; psi = 0.5; rhoi = 0.90; rhoz = 0.90;
eps = 6; theta = 0.75; rhor = 0.8; phipi = 1.7; phiy = 0.125;
epsw = 6; thetaw = 0.75;
surv   = 0.972;     // (*) 银行家留任概率 || (*) survival probability of bankers
levss  = 4;         // (*) 稳态杠杆率 || (*) steady-state leverage
spss   = 0.0025;    // (*) 稳态季度利差，年化 1 个百分点 || (*) steady-state quarterly spread, one percentage point a year
rhoxi  = 0.66;      // (*) 资本质量持久性 || (*) persistence of capital quality
@#ifndef POLICY
@#define POLICY = 0
@#endif
nucb   = @{POLICY}; // (*) 央行信贷对利差的反应，零表示不干预 || (*) response of central bank credit to the spread, zero means no intervention
costcb = 0.001;     // (*) 央行信贷的效率成本 || (*) efficiency cost of central bank credit

// 方程的编号与书中“完整模型”一节的表相同 || Equation numbers as in the tables of the section "The Complete Model"
model;
  [name='marginal utility']   // (1) 边际效用 || (1)
  lam = exp(z)*(c-h*c(-1))^(-sigma);
  [name='wage inflation']   // (2) 工资涨幅 || (2)
  piw = infl*w/w(-1);
  [name='present value of labour income']   // (3) 劳动收入的现值 || (3)
  h1 = lam*w*nd+beta*thetaw*piw(+1)^(epsw-1)*h1(+1);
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
  [name='return on capital (*)']   // (10) 资本回报 || (10)
  rkr = xi*(rk*u-au+(1-delta)*q)/q(-1);
  [name='return on deposits (*)']   // (11) 存款回报 || (11)
  rd = rn(-1)/infl;
  [name='marginal value of bank assets (*)']   // (12) 银行资产的边际价值 || (12)
  nub = beta*lam(+1)/lam*(1-surv+surv*vt*lev(+1))*(rkr(+1)-rd(+1));
  [name='marginal value of net worth (*)']   // (13) 净值的边际价值 || (13)
  etab = beta*lam(+1)/lam*(1-surv+surv*vt*lev(+1))*rd(+1);
  [name='incentive constraint (*)']   // (14) 激励约束（杠杆率） || (14)
  lev = etab/(vt-nub);
  [name='supply of bank credit (*)']   // (15) 信贷供给 || (15)
  (1-cb)*q*k = lev*nw;
  [name='bank net worth (*)']   // (16) 银行净值 || (16)
  nw = surv*((rkr-rd)*lev(-1)+rd)*nw(-1)*exp(enw)+ent*q*k(-1);
  [name='credit spread (*)']   // (17) 信贷利差 || (17)
  spread = rkr(+1)-rd(+1);
  [name='central bank credit (*)']   // (18) 央行信贷 || (18)
  cb = nucb*(spread-spss);
  [name='capital quality (*)']   // (19) 资本质量 || (19)
  log(xi) = rhoxi*log(xi(-1))+exi;
  [name='utilisation']   // (20) 利用率 || (20)
  rk = a1*(1+psi/(1-psi)*(u-1));
  [name='utilisation cost']   // (21) 利用成本 || (21)
  au = a1*((u-1)+psi/(1-psi)*(u-1)^2/2);
  [name='nominal bond Euler equation']   // (22) 名义债券的欧拉方程 || (22)
  1 = beta*lam(+1)/lam*rn/infl(+1);
  [name='real interest rate']   // (23) 实际利率 || (23)
  rr = rn/infl(+1);
  [name='production function (*)']   // (24) 生产函数 || (24)
  y*dp = exp(a)*(u*xi*k(-1))^alpha*nd^(1-alpha);
  [name='labour demand']   // (25) 劳动需求 || (25)
  w = (1-alpha)*mc*y*dp/nd;
  [name='capital demand (*)']   // (26) 资本需求 || (26)
  rk = alpha*mc*y*dp/(u*xi*k(-1));
  [name='present value of revenue']   // (27) 收入的现值 || (27)
  f1 = lam*y+beta*theta*infl(+1)^(eps-1)*f1(+1);
  [name='present value of cost']   // (28) 成本的现值 || (28)
  f2 = lam*mc*y+beta*theta*infl(+1)^eps*f2(+1);
  [name='optimal reset price']   // (29) 最优重定价格 || (29)
  pstar = eps/(eps-1)*f2/f1;
  [name='price index']   // (30) 价格指数 || (30)
  1 = theta*infl^(eps-1)+(1-theta)*pstar^(1-eps);
  [name='price dispersion']   // (31) 价格离散度 || (31)
  dp = (1-theta)*pstar^(-eps)+theta*infl^eps*dp(-1);
  [name='capital accumulation (*)']   // (32) 资本积累 || (32)
  k = (1-delta)*xi*k(-1)+exp(zeta)*x*(1-kappa/2*(x/x(-1)-1)^2);
  [name='resource constraint (*)']   // (33) 资源约束 || (33)
  y = c+x+g+au*xi*k(-1)+costcb*cb*q*k;
  [name='monetary policy rule']   // (34) 货币政策规则 || (34)
  rn/rnss = (rn(-1)/rnss)^rhor*(infl^phipi*(y/yss)^phiy)^(1-rhor)*exp(er);
  [name='productivity']   // (35) 生产率 || (35)
  a = rhoa*a(-1)+ea;
  [name='government purchases']   // (36) 政府购买 || (36)
  log(g/gss) = rhog*log(g(-1)/gss)+eg;
  [name='investment efficiency']   // (37) 投资效率 || (37)
  zeta = rhoi*zeta(-1)+ei;
  [name='preference']   // (38) 偏好 || (38)
  z = rhoz*z(-1)+ez;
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
  xi = 1; cb = 0; lev = levss; spread = spss;
  rd   = 1/beta;
  rkr  = rd+spss;         // (*) 资本回报高于存款利率 || (*) capital earns more than deposits
  rk   = rkr-1+delta;
  a1   = rk;
  k    = n*(alpha*mc/rk)^(1/(1-alpha));
  yss  = k^alpha*n^(1-alpha);
  y    = yss;
  x    = delta*k;
  gss  = gy*y;
  g    = gss;
  c    = y-x-g;
  w    = (1-alpha)*mc*y/n;
  lam  = ((1-h)*c)^(-sigma);
  chi  = (epsw-1)/epsw*lam*w/n^phi;   // 计入工资加成 || allows for the wage markup
  f1   = lam*y/(1-beta*theta);
  f2   = mc*f1;
  h1   = lam*w*n/(1-beta*thetaw);
  h2   = chi*n^(1+phi)/(1-beta*thetaw);
  nw   = k/lev;
  ent  = (1-surv*(spss*lev+rd))/lev;                // (*) 新银行家的启动资金 || (*) start-up funds of new bankers
  vt   = (1+beta*spss*lev)*(1-surv)/(1-surv*(1+beta*spss*lev))/lev;   // (*) 可转移比例 || (*) divertible share
  nub  = beta*(1-surv+surv*vt*lev)*spss;
  etab = 1-surv+surv*vt*lev;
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
  var exi; stderr 0.05;
  var enw; stderr 0.01;
end;

stoch_simul(order=1, irf=40) y c x n w infl rn rr q u k nw lev spread rkr rd cb xi;
@#endif
