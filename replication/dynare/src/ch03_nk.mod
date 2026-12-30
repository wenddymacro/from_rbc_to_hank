// ============================================================================
// 《从 RBC 到 HANK：用搭积木的方法学习动态随机一般均衡模型》随书代码 || Code for "From RBC to HANK: Building DSGE Models Block by Block"
// 第 3 章 粘性价格：新凯恩斯模型 || Chapter 3. Sticky prices: the New Keynesian model
// 说明：在第 2 章上加入垄断竞争、Calvo 定价与泰勒规则 || Description: adds monopolistic competition, Calvo pricing and a Taylor rule to Chapter 2
// 运行：dynare ch03_nk || Run: dynare ch03_nk
// 结果：脉冲响应在 oo_.irfs，稳态在 oo_.steady_state || Results: impulse responses in oo_.irfs, steady state in oo_.steady_state
// 作者：许文立，澳门城市大学金融学院，wlxu@cityu.edu.mo || Author: Wenli Xu, Faculty of Finance, City University of Macau, wlxu@cityu.edu.mo
// 版本：2026 年 12 月，在 Dynare 7.1 下用 MATLAB R2021a 与 GNU Octave 11 运行通过 || Version: December 2026, run with Dynare 7.1 under MATLAB R2021a and GNU Octave 11
// ============================================================================
// 与第 2 章不同之处标有 (*) || Lines that differ from Chapter 2 are marked (*)

var y c x n k w rk rr lam a g q u au zeta z
    mc infl pstar dp f1 f2   // (*) 边际成本 通胀 重定价 离散度 两个现值 || (*) marginal cost, inflation, reset price, dispersion, two present values
    rn;                      // (*) 名义利率 || (*) nominal interest rate
varexo ea eg ei ez er;       // (*) 新增货币政策冲击 er || (*) monetary policy shock er is new

parameters beta sigma phi chi alpha delta rhoa rhog nss gy gss h kappa psi a1 rhoi rhoz
           eps theta rhor phipi phiy rnss yss;
beta = 0.99; sigma = 2; phi = 1; alpha = 0.33; delta = 0.025;
rhoa = 0.95; rhog = 0.90; nss = 0.3; gy = 0.2;
h = 0.7; kappa = 4; psi = 0.5; rhoi = 0.90; rhoz = 0.90;
eps   = 6;          // (*) 商品替代弹性 || (*) elasticity of substitution between goods
theta = 0.75;       // (*) 价格不变的概率 || (*) probability of keeping the price
rhor  = 0.8;        // (*) 利率平滑 || (*) interest-rate smoothing
phipi = 1.7;        // (*) 对通胀的反应 || (*) response to inflation
phiy  = 0.125;      // (*) 对产出的反应 || (*) response to output

// 方程的编号与书中“完整模型”一节的表相同 || Equation numbers as in the tables of the section "The Complete Model"
model;
  [name='marginal utility']   // (1) 边际效用 || (1)
  lam = exp(z)*(c-h*c(-1))^(-sigma);
  [name='labour supply']   // (2) 劳动供给 || (2)
  chi*exp(z)*n^phi = lam*w;
  [name='investment demand']   // (3) 投资需求 || (3)
  1 = q*exp(zeta)*(1-kappa/2*(x/x(-1)-1)^2-kappa*(x/x(-1)-1)*x/x(-1))
      +beta*lam(+1)/lam*q(+1)*exp(zeta(+1))*kappa*(x(+1)/x-1)*(x(+1)/x)^2;
  [name='value of capital']   // (4) 资本价值 || (4)
  q = beta*lam(+1)/lam*(rk(+1)*u(+1)-au(+1)+(1-delta)*q(+1));
  [name='utilisation']   // (5) 利用率 || (5)
  rk = a1*(1+psi/(1-psi)*(u-1));
  [name='utilisation cost']   // (6) 利用成本 || (6)
  au = a1*((u-1)+psi/(1-psi)*(u-1)^2/2);
  [name='nominal bond Euler equation (*)']   // (7) 名义债券的欧拉方程 || (7)
  1 = beta*lam(+1)/lam*rn/infl(+1);
  [name='real interest rate (*)']   // (8) 实际利率 || (8)
  rr = rn/infl(+1);
  [name='production function (*)']   // (9) 生产函数 || (9)
  y*dp = exp(a)*(u*k(-1))^alpha*n^(1-alpha);
  [name='labour demand (*)']   // (10) 劳动需求 || (10)
  w = (1-alpha)*mc*y*dp/n;
  [name='capital demand (*)']   // (11) 资本需求 || (11)
  rk = alpha*mc*y*dp/(u*k(-1));
  [name='present value of revenue (*)']   // (12) 收入的现值 || (12)
  f1 = lam*y+beta*theta*infl(+1)^(eps-1)*f1(+1);
  [name='present value of cost (*)']   // (13) 成本的现值 || (13)
  f2 = lam*mc*y+beta*theta*infl(+1)^eps*f2(+1);
  [name='optimal reset price (*)']   // (14) 最优重定价格 || (14)
  pstar = eps/(eps-1)*f2/f1;
  [name='price index (*)']   // (15) 价格指数 || (15)
  1 = theta*infl^(eps-1)+(1-theta)*pstar^(1-eps);
  [name='price dispersion (*)']   // (16) 价格离散度 || (16)
  dp = (1-theta)*pstar^(-eps)+theta*infl^eps*dp(-1);
  [name='capital accumulation']   // (17) 资本积累 || (17)
  k = (1-delta)*k(-1)+exp(zeta)*x*(1-kappa/2*(x/x(-1)-1)^2);
  [name='resource constraint']   // (18) 资源约束 || (18)
  y = c+x+g+au*k(-1);
  [name='monetary policy rule (*)']   // (19) 货币政策规则 || (19)
  rn/rnss = (rn(-1)/rnss)^rhor*(infl^phipi*(y/yss)^phiy)^(1-rhor)*exp(er);
  [name='productivity']   // (20) 生产率 || (20)
  a = rhoa*a(-1)+ea;
  [name='government purchases']   // (21) 政府购买 || (21)
  log(g/gss) = rhog*log(g(-1)/gss)+eg;
  [name='investment efficiency']   // (22) 投资效率 || (22)
  zeta = rhoi*zeta(-1)+ei;
  [name='preference']   // (23) 偏好 || (23)
  z = rhoz*z(-1)+ez;
end;

steady_state_model;
  a = 0; zeta = 0; z = 0;
  q = 1; u = 1; au = 0;
  infl = 1; pstar = 1; dp = 1;
  mc   = (eps-1)/eps;     // 加成的倒数 || inverse of the markup
  n    = nss;
  rnss = 1/beta;
  rn   = rnss;
  rr   = rnss;
  rk   = 1/beta-1+delta;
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
  chi  = lam*w/n^phi;
  f1   = lam*y/(1-beta*theta);
  f2   = mc*f1;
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
end;

stoch_simul(order=1, irf=40) y c x n w infl rn rr mc q u k dp rk a g;
@#endif
