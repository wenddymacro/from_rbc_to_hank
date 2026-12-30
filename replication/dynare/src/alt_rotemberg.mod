// ============================================================================
// 《从 RBC 到 HANK：用搭积木的方法学习动态随机一般均衡模型》随书代码 || Code for "From RBC to HANK: Building DSGE Models Block by Block"
// 附录 C Rotemberg 调价成本 || Appendix C. Rotemberg adjustment costs
// 说明：价格与工资都用二次调整成本代替 Calvo 合约；完整模型，不调用其他章的文件 || Description: quadratic adjustment costs replace Calvo contracts for prices and wages; a complete model that calls no chapter file
// 运行：dynare alt_rotemberg || Run: dynare alt_rotemberg
// 需要同一文件夹中的 alt_shocks.mod || Needs in the same folder: alt_shocks.mod
// 结果：脉冲响应在 oo_.irfs，稳态在 oo_.steady_state || Results: impulse responses in oo_.irfs, steady state in oo_.steady_state
// 作者：许文立，澳门城市大学金融学院，wlxu@cityu.edu.mo || Author: Wenli Xu, Faculty of Finance, City University of Macau, wlxu@cityu.edu.mo
// 版本：2026 年 12 月，在 Dynare 7.1 下用 MATLAB R2021a 与 GNU Octave 11 运行通过 || Version: December 2026, run with Dynare 7.1 under MATLAB R2021a and GNU Octave 11
// ============================================================================
// 与第 4 章不同之处标有 (*) || Lines that differ from Chapter 4 are marked (*)

var y c x n k w rk rr lam a g q u au zeta z mc infl rn piw
    mrs acp;                 // (*) 劳动的边际补偿 调价成本 || (*) marginal rate of substitution, cost of price adjustment
varexo ea eg ei ez er;

parameters beta sigma phi chi alpha delta rhoa rhog nss gy gss h kappa psi a1 rhoi rhoz
           eps theta rhor phipi phiy rnss yss
           epsw thetaw phip phiw;
beta = 0.99; sigma = 2; phi = 1; alpha = 0.33; delta = 0.025;
rhoa = 0.95; rhog = 0.90; nss = 0.3; gy = 0.2;
h = 0.7; kappa = 4; psi = 0.5; rhoi = 0.90; rhoz = 0.90;
eps = 6; theta = 0.75; rhor = 0.8; phipi = 1.7; phiy = 0.125;
epsw = 6; thetaw = 0.75;     // 两个 theta 只用来换算下面的成本系数 || the two thetas serve only to compute the cost coefficients below
phip = (eps-1)*theta/((1-theta)*(1-beta*theta));    // (*) 调价成本，与 Calvo 的一阶响应相同 || (*) price adjustment cost with the same first-order responses as Calvo
phiw = (epsw-1)*thetaw*(1+epsw*phi)/((1-thetaw)*(1-beta*thetaw));    // (*) 工资调整成本 || (*) wage adjustment cost

model;
  [name='marginal utility']
  lam = exp(z)*(c-h*c(-1))^(-sigma);
  [name='wage inflation']
  piw = infl*w/w(-1);
  [name='marginal rate of substitution (*)']
  mrs = chi*exp(z)*n^phi/lam;
  [name='wage setting (*)']
  piw*(piw-1) = (epsw-1)/phiw*(epsw/(epsw-1)*mrs/w-1)+beta*lam(+1)/lam*w(+1)*n(+1)/(w*n)*piw(+1)*(piw(+1)-1);
  [name='investment demand']
  1 = q*exp(zeta)*(1-kappa/2*(x/x(-1)-1)^2-kappa*(x/x(-1)-1)*x/x(-1))
      +beta*lam(+1)/lam*q(+1)*exp(zeta(+1))*kappa*(x(+1)/x-1)*(x(+1)/x)^2;
  [name='value of capital']
  q = beta*lam(+1)/lam*(rk(+1)*u(+1)-au(+1)+(1-delta)*q(+1));
  [name='utilisation']
  rk = a1*(1+psi/(1-psi)*(u-1));
  [name='utilisation cost']
  au = a1*((u-1)+psi/(1-psi)*(u-1)^2/2);
  [name='nominal bond Euler equation']
  1 = beta*lam(+1)/lam*rn/infl(+1);
  [name='real interest rate']
  rr = rn/infl(+1);
  [name='production function (*)']
  y = exp(a)*(u*k(-1))^alpha*n^(1-alpha);
  [name='labour demand (*)']
  w = (1-alpha)*mc*y/n;
  [name='capital demand (*)']
  rk = alpha*mc*y/(u*k(-1));
  [name='price setting (*)']
  infl*(infl-1) = (eps-1)/phip*(eps/(eps-1)*mc-1)+beta*lam(+1)/lam*y(+1)/y*infl(+1)*(infl(+1)-1);
  [name='cost of price adjustment (*)']
  acp = phip/2*(infl-1)^2*y;
  [name='capital accumulation']
  k = (1-delta)*k(-1)+exp(zeta)*x*(1-kappa/2*(x/x(-1)-1)^2);
  [name='resource constraint (*)']
  y = c+x+g+au*k(-1)+acp;
  [name='monetary policy rule']
  rn/rnss = (rn(-1)/rnss)^rhor*(infl^phipi*(y/yss)^phiy)^(1-rhor)*exp(er);
  [name='productivity']
  a = rhoa*a(-1)+ea;
  [name='government purchases']
  log(g/gss) = rhog*log(g(-1)/gss)+eg;
  [name='investment efficiency']
  zeta = rhoi*zeta(-1)+ei;
  [name='preference']
  z = rhoz*z(-1)+ez;
end;

steady_state_model;
  a = 0; zeta = 0; z = 0;
  q = 1; u = 1; au = 0;
  infl = 1; piw = 1; acp = 0;
  mc   = (eps-1)/eps;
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
  chi  = (epsw-1)/epsw*lam*w/n^phi;
  mrs  = chi*n^phi/lam;
end;

steady;
check;

@#ifndef CASE
@#include "alt_shocks.mod"
@#endif
