// ============================================================================
// 《从 RBC 到 HANK：用搭积木的方法学习动态随机一般均衡模型》随书代码 || Code for "From RBC to HANK: Building DSGE Models Block by Block"
// 第 11 章 一资产 HANK 模型 || Chapter 11. The one-asset HANK model
// 说明：家庭面对个人收入风险与借款约束，总量由财富分布加总得到；需要 Dynare 7 || Description: households face idiosyncratic income risk and a borrowing limit, aggregates are sums over the wealth distribution; needs Dynare 7
// 运行：dynare ch11_hank1 || Run: dynare ch11_hank1
// 需要同一文件夹中的 hank1_steady.m || Needs in the same folder: hank1_steady.m
// 结果：脉冲响应在 oo_.irfs，稳态在 oo_.steady_state || Results: impulse responses in oo_.irfs, steady state in oo_.steady_state
// 作者：许文立，澳门城市大学金融学院，wlxu@cityu.edu.mo || Author: Wenli Xu, Faculty of Finance, City University of Macau, wlxu@cityu.edu.mo
// 版本：2026 年 12 月，在 Dynare 7.1 下用 MATLAB R2021a 与 GNU Octave 11 运行通过 || Version: December 2026, run with Dynare 7.1 under MATLAB R2021a and GNU Octave 11
// ============================================================================
// 与第 9 章不同之处标有 (*) || Lines that differ from Chapter 9 are marked (*)

heterogeneity_dimension households;                       // (*)

var y c x n k w rk rr a g q mc infl pstar dp f1 f2 rn nd piw wstar dw h1 h2 z
    lamu            // 工会使用的边际效用 || marginal utility used by the union
    d v ra          // (*) 净派息 基金的股权价值 资产回报 || (*) net payouts, equity value of the fund, asset return
    inc             // (*) 人均非资产收入 || (*) average non-asset income
    b t tr          // 政府债务 税 普遍转移 || public debt, tax, universal transfer
    atot;           // (*) 家庭资产总和，用来检验资产市场出清 || (*) sum of household assets, used to verify asset-market clearing
varexo ea eg ez er etr;

var(heterogeneity=households) ci ai Va mui;               // (*) 每户的消费 资产 资产边际价值 加权边际效用 || (*) household consumption, assets, marginal value of assets, weighted marginal utility
varexo(heterogeneity=households) ei;                      // (*) 个人劳动效率 || (*) idiosyncratic labour efficiency

parameters beta sigma phi chi alpha delta rhoa rhog rhoz nss gy gss kappa
           eps theta rhor phipi phiy rnss yss epsw thetaw phib tss rhotr
           wy rhoe sde betah share;
beta = 0.99; sigma = 2; phi = 1; alpha = 0.33; delta = 0.025;
rhoa = 0.95; rhog = 0.90; rhoz = 0.90; nss = 0.3; gy = 0.2; kappa = 4;
eps = 6; theta = 0.75; rhor = 0.8; phipi = 1.7; phiy = 0.125;
epsw = 6; thetaw = 0.75; phib = 0.05; rhotr = 0;
wy    = 2;          // (*) 家庭资产与季度产出之比 || (*) household assets over quarterly output
rhoe  = 0.966;      // (*) 个人效率的持久性 || (*) persistence of individual efficiency
sde   = 0.5;        // (*) 对数效率的标准差 || (*) standard deviation of log efficiency
chi = 1; gss = 1; rnss = 1; yss = 1; tss = 1; betah = 0.98; share = 0.2;   // 由 hank1_steady 覆盖 || overwritten by hank1_steady

// 方程的编号与书中“完整模型”一节的表相同 || Equation numbers as in the tables of the section "The Complete Model"
model(heterogeneity=households);                          // (*)
  exp(z)*ci^(-sigma)-betah*Va(+1) = 0 _|_ ai >= 0;        // (1) 欧拉方程与借贷约束互补 || (1) Euler equation complementary to the borrowing constraint
  ci+ai = ra*ai(-1)+inc*ei+tr;                            // (2) 预算约束 || (2) budget constraint
  Va = ra*exp(z)*ci^(-sigma);                             // (3) 包络条件 || (3) envelope condition
  mui = ei*exp(z)*ci^(-sigma);                            // (4) 按效率加权的边际效用 || (4) marginal utility weighted by productivity
end;

model;
  [name='aggregate consumption (*)']   // (1) 总消费 || (1)
  c = SUM(ci);
  [name='marginal utility used by the union (*)']   // (2) 工会使用的边际效用 || (2)
  lamu = SUM(mui);
  [name='household assets (*)']   // (3) 家庭资产总和 || (3)
  atot = SUM(ai);
  [name='net payouts of firms (*)']   // (4) 企业净派息 || (4)
  d = y-w*nd-x;
  [name='equity value of the fund (*)']   // (5) 基金的股权价值 || (5)
  v = infl(+1)/rn*(v(+1)+share*d(+1));
  [name='return on household assets (*)']   // (6) 资产回报 || (6)
  ra = (v+share*d+rn(-1)/infl*b(-1))/(v(-1)+b(-1));
  [name='non-asset income (*)']   // (7) 非资产收入 || (7)
  inc = w*nd-t+(1-share)*d;
  [name='government budget (*)']   // (8) 政府预算 || (8)
  b+t = rn(-1)/infl*b(-1)+g+tr;
  [name='fiscal rule']   // (9) 财政规则 || (9)
  t = tss+phib*b(-1);
  [name='universal transfer']   // (10) 普遍转移 || (10)
  tr/yss = rhotr*tr(-1)/yss+etr;
  [name='real interest rate']   // (11) 实际利率 || (11)
  rr = rn/infl(+1);
  [name='wage inflation']   // (12) 工资涨幅 || (12)
  piw = infl*w/w(-1);
  [name='present value of labour income']   // (13) 劳动收入的现值 || (13)
  h1 = lamu*w*nd+beta*thetaw*piw(+1)^(epsw-1)*h1(+1);
  [name='present value of labour disutility']   // (14) 劳动负效用的现值 || (14)
  h2 = chi*exp(z)*nd^(1+phi)+beta*thetaw*piw(+1)^(epsw*(1+phi))*h2(+1);
  [name='optimal reset wage']   // (15) 最优重设工资 || (15)
  wstar^(1+epsw*phi) = epsw/(epsw-1)*h2/h1;
  [name='wage index']   // (16) 工资指数 || (16)
  1 = thetaw*piw^(epsw-1)+(1-thetaw)*wstar^(1-epsw);
  [name='wage dispersion']   // (17) 工资离散度 || (17)
  dw = (1-thetaw)*wstar^(-epsw)+thetaw*piw^epsw*dw(-1);
  [name='hours and effective labour']   // (18) 总工时与有效劳动 || (18)
  n = dw*nd;
  [name='investment demand (*)']   // (19) 投资需求 || (19)
  1 = q*(1-kappa/2*(x/x(-1)-1)^2-kappa*(x/x(-1)-1)*x/x(-1))
      +infl(+1)/rn*q(+1)*kappa*(x(+1)/x-1)*(x(+1)/x)^2;
  [name='value of capital (*)']   // (20) 资本价值 || (20)
  q = infl(+1)/rn*(rk(+1)+(1-delta)*q(+1));
  [name='production function']   // (21) 生产函数 || (21)
  y*dp = exp(a)*k(-1)^alpha*nd^(1-alpha);
  [name='labour demand']   // (22) 劳动需求 || (22)
  w = (1-alpha)*mc*y*dp/nd;
  [name='capital demand']   // (23) 资本需求 || (23)
  rk = alpha*mc*y*dp/k(-1);
  [name='present value of revenue (*)']   // (24) 收入的现值 || (24)
  f1 = y+theta*infl(+1)/rn*infl(+1)^(eps-1)*f1(+1);
  [name='present value of cost (*)']   // (25) 成本的现值 || (25)
  f2 = mc*y+theta*infl(+1)/rn*infl(+1)^eps*f2(+1);
  [name='optimal reset price']   // (26) 最优重定价格 || (26)
  pstar = eps/(eps-1)*f2/f1;
  [name='price index']   // (27) 价格指数 || (27)
  1 = theta*infl^(eps-1)+(1-theta)*pstar^(1-eps);
  [name='price dispersion']   // (28) 价格离散度 || (28)
  dp = (1-theta)*pstar^(-eps)+theta*infl^eps*dp(-1);
  [name='capital accumulation']   // (29) 资本积累 || (29)
  k = (1-delta)*k(-1)+x*(1-kappa/2*(x/x(-1)-1)^2);
  [name='resource constraint']   // (30) 资源约束 || (30)
  y = c+x+g;
  [name='monetary policy rule']   // (31) 货币政策规则 || (31)
  rn/rnss = (rn(-1)/rnss)^rhor*(infl^phipi*(y/yss)^phiy)^(1-rhor)*exp(er);
  [name='productivity']   // (32) 生产率 || (32)
  a = rhoa*a(-1)+ea;
  [name='government purchases']   // (33) 政府购买 || (33)
  log(g/gss) = rhog*log(g(-1)/gss)+eg;
  [name='preference']   // (34) 偏好 || (34)
  z = rhoz*z(-1)+ez;
end;

verbatim;
  % (*) 求稳态并写回反推的参数 || (*) solve the steady state and store the backed-out parameters
  given = cell2struct(num2cell(M_.params(:)), cellstr(M_.param_names), 1);
  [ss, found] = hank1_steady(given);
  names = fieldnames(found);
  for j = 1:numel(names), set_param_value(names{j}, found.(names{j})); end
end;

heterogeneity_load_steady_state(variable=ss, tolf=1e-6);  // (*)
heterogeneity_solve(truncation_horizon=300);              // (*)

shocks;
  var ea; stderr 0.007;
  var eg; stderr 0.01;
  var ez; stderr 0.01;
  var er; stderr 0.0025;
  var etr; stderr 0.01;
end;

heterogeneity_simulate(irf=40) y c x k n w infl rn rr ra inc v b t tr atot q;   // (*)
