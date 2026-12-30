// ============================================================================
// 《从 RBC 到 HANK：用搭积木的方法学习动态随机一般均衡模型》随书代码
// 第 1 章 实际经济周期模型
// 说明：家庭选择消费、工时与资本，企业完全竞争；季度频率，所有数量为人均实际值
// 运行：dynare ch01_rbc
// 结果：脉冲响应在 oo_.irfs，稳态在 oo_.steady_state
// 作者：许文立，澳门城市大学金融学院，wlxu@cityu.edu.mo
// 版本：2026 年 12 月，在 Dynare 7.1 下用 MATLAB R2021a 与 GNU Octave 11 运行通过
// ============================================================================

var y c x n k       // 产出 消费 投资 工时 期末资本
    w rk rr lam     // 工资 资本租金 实际利率 边际效用
    a g;            // 生产率 政府购买
varexo ea eg;       // 生产率冲击 政府购买冲击

parameters beta sigma phi chi alpha delta rhoa rhog nss gy gss;
beta  = 0.99;       // 贴现因子
sigma = 2;          // 相对风险厌恶系数
phi   = 1;          // Frisch 弹性的倒数
alpha = 0.33;       // 资本份额
delta = 0.025;      // 折旧率
rhoa  = 0.95;       // 生产率持久性
rhog  = 0.90;       // 政府购买持久性
nss   = 0.3;        // 稳态工时
gy    = 0.2;        // 政府购买占产出比重

// 方程的编号与书中“完整模型”一节的表相同
model;
  [name='marginal utility']   // (1) 边际效用
  lam = c^(-sigma);
  [name='labour supply']   // (2) 劳动供给
  chi*n^phi = lam*w;
  [name='Euler equation for capital']   // (3) 资本的欧拉方程
  lam = beta*lam(+1)*(rk(+1)+1-delta);
  [name='real interest rate']   // (4) 实际利率
  1 = beta*lam(+1)/lam*rr;
  [name='production function']   // (5) 生产函数
  y = exp(a)*k(-1)^alpha*n^(1-alpha);
  [name='labour demand']   // (6) 劳动需求
  w = (1-alpha)*y/n;
  [name='capital demand']   // (7) 资本需求
  rk = alpha*y/k(-1);
  [name='capital accumulation']   // (8) 资本积累
  k = (1-delta)*k(-1)+x;
  [name='resource constraint']   // (9) 资源约束
  y = c+x+g;
  [name='productivity']   // (10) 生产率
  a = rhoa*a(-1)+ea;
  [name='government purchases']   // (11) 政府购买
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
  chi = lam*w/n^phi;      // 由工时目标反推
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
