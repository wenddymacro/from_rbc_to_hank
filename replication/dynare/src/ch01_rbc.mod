// ============================================================================
// 《从 RBC 到 HANK：用搭积木的方法学习动态随机一般均衡模型》随书代码 || Code for "From RBC to HANK: Building DSGE Models Block by Block"
// 第 1 章 实际经济周期模型 || Chapter 1. The real business cycle model
// 说明：家庭选择消费、工时与资本，企业完全竞争；季度频率，所有数量为人均实际值 || Description: households choose consumption, hours and capital, firms are competitive; quarterly, all quantities real and per capita
// 运行：dynare ch01_rbc || Run: dynare ch01_rbc
// 结果：脉冲响应在 oo_.irfs，稳态在 oo_.steady_state || Results: impulse responses in oo_.irfs, steady state in oo_.steady_state
// 作者：许文立，澳门城市大学金融学院，wlxu@cityu.edu.mo || Author: Wenli Xu, Faculty of Finance, City University of Macau, wlxu@cityu.edu.mo
// 版本：2026 年 12 月，在 Dynare 7.1 下用 MATLAB R2021a 与 GNU Octave 11 运行通过 || Version: December 2026, run with Dynare 7.1 under MATLAB R2021a and GNU Octave 11
// ============================================================================

var y c x n k       // 产出 消费 投资 工时 期末资本 || output, consumption, investment, hours, end-of-period capital
    w rk rr lam     // 工资 资本租金 实际利率 边际效用 || wage, rental rate, real rate, marginal utility
    a g;            // 生产率 政府购买 || productivity, government purchases
varexo ea eg;       // 生产率冲击 政府购买冲击 || productivity and government spending shocks

parameters beta sigma phi chi alpha delta rhoa rhog nss gy gss;
beta  = 0.99;       // 贴现因子 || discount factor
sigma = 2;          // 相对风险厌恶系数 || relative risk aversion
phi   = 1;          // Frisch 弹性的倒数 || inverse Frisch elasticity
alpha = 0.33;       // 资本份额 || capital share
delta = 0.025;      // 折旧率 || depreciation rate
rhoa  = 0.95;       // 生产率持久性 || persistence of productivity
rhog  = 0.90;       // 政府购买持久性 || persistence of government purchases
nss   = 0.3;        // 稳态工时 || steady-state hours
gy    = 0.2;        // 政府购买占产出比重 || share of government purchases in output

// 方程的编号与书中“完整模型”一节的表相同 || Equation numbers as in the tables of the section "The Complete Model"
model;
  [name='marginal utility']   // (1) 边际效用 || (1)
  lam = c^(-sigma);
  [name='labour supply']   // (2) 劳动供给 || (2)
  chi*n^phi = lam*w;
  [name='Euler equation for capital']   // (3) 资本的欧拉方程 || (3)
  lam = beta*lam(+1)*(rk(+1)+1-delta);
  [name='real interest rate']   // (4) 实际利率 || (4)
  1 = beta*lam(+1)/lam*rr;
  [name='production function']   // (5) 生产函数 || (5)
  y = exp(a)*k(-1)^alpha*n^(1-alpha);
  [name='labour demand']   // (6) 劳动需求 || (6)
  w = (1-alpha)*y/n;
  [name='capital demand']   // (7) 资本需求 || (7)
  rk = alpha*y/k(-1);
  [name='capital accumulation']   // (8) 资本积累 || (8)
  k = (1-delta)*k(-1)+x;
  [name='resource constraint']   // (9) 资源约束 || (9)
  y = c+x+g;
  [name='productivity']   // (10) 生产率 || (10)
  a = rhoa*a(-1)+ea;
  [name='government purchases']   // (11) 政府购买 || (11)
  log(g/gss) = rhog*log(g(-1)/gss)+eg;
end;

steady_state_model;
  a   = 0;
  n   = nss;
  rr  = 1/beta;
  rk  = 1/beta-1+delta;
  k   = n*(alpha/rk)^(1/(1-alpha));
  y   = k^alpha*n^(1-alpha);
  x   = delta*k;
  gss = gy*y;
  g   = gss;
  c   = y-x-g;
  w   = (1-alpha)*y/n;
  lam = c^(-sigma);
  chi = lam*w/n^phi;      // 由工时目标反推 || backed out from the hours target
end;

steady;
check;

@#ifndef CASE
shocks;
  var ea; stderr 0.007;
  var eg; stderr 0.01;
end;

stoch_simul(order=1, irf=40, hp_filter=1600) y c x n w rr k a g rk;
@#endif
