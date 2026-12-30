// ============================================================================
// 《从 RBC 到 HANK：用搭积木的方法学习动态随机一般均衡模型》随书代码 || Code for "From RBC to HANK: Building DSGE Models Block by Block"
// 第 12 章 两资产 HANK 模型 || Chapter 12. The two-asset HANK model
// 说明：家庭同时持有流动与非流动资产，在两者之间转移要付费用；需要 Dynare 7 || Description: households hold liquid and illiquid assets and pay a cost to move between them; needs Dynare 7
// 运行：dynare ch12_hank2 || Run: dynare ch12_hank2
// 需要同一文件夹中的 hank2_steady.m || Needs in the same folder: hank2_steady.m
// 结果：脉冲响应在 oo_.irfs，稳态在 oo_.steady_state || Results: impulse responses in oo_.irfs, steady state in oo_.steady_state
// 作者：许文立，澳门城市大学金融学院，wlxu@cityu.edu.mo || Author: Wenli Xu, Faculty of Finance, City University of Macau, wlxu@cityu.edu.mo
// 版本：2026 年 12 月，在 Dynare 7.1 下用 MATLAB R2021a 与 GNU Octave 11 运行通过 || Version: December 2026, run with Dynare 7.1 under MATLAB R2021a and GNU Octave 11
// ============================================================================
// 与第 11 章不同之处标有 (*) || Lines that differ from Chapter 11 are marked (*)

heterogeneity_dimension households;      

var y c x n k w rk rr a g q mc infl pstar dp f1 f2 rn nd piw wstar dw h1 h2 z
    lamu            // 工会使用的边际效用 || marginal utility used by the union
    d v ra          // 净派息 基金的股权价值 资产回报 || net payouts, equity value of the fund, asset return
    inc             // 人均非资产收入 || average non-asset income
    b t tr          // 政府债务 税 普遍转移 || public debt, tax, universal transfer
    rb liq          // (*) 流动资产的回报与总量 || (*) return on and stock of liquid assets
    cost            // (*) 调整成本总和 || (*) total adjustment costs
    atot;           // 非流动资产总和，用来检验资产市场出清 || sum of illiquid assets, used to verify asset-market clearing
varexo ea eg ez er etr;

var(heterogeneity=households) ci ai bi feei Va Vb mui;    // (*) 新增流动资产 bi、调整成本 feei 与两种边际价值 || (*) liquid assets bi, adjustment cost feei and two marginal values are new
varexo(heterogeneity=households) ei;                      // 个人劳动效率 || idiosyncratic labour efficiency

parameters beta sigma phi chi alpha delta rhoa rhog rhoz nss gy gss kappa
           eps theta rhor phipi phiy rnss yss epsw thetaw phib tss rhotr
           wy rhoe sde betah share
           chi1 chi0 piv xib;
beta = 0.99; sigma = 2; phi = 1; alpha = 0.33; delta = 0.025;
rhoa = 0.95; rhog = 0.90; rhoz = 0.90; nss = 0.3; gy = 0.2; kappa = 4;
eps = 6; theta = 0.75; rhor = 0.8; phipi = 1.7; phiy = 0.125;
epsw = 6; thetaw = 0.75; phib = 0.05; rhotr = 0;
wy    = 14;         // (*) 家庭资产与季度产出之比，两类资产合计 || (*) household assets over quarterly output, both types
rhoe  = 0.966;      // 个人效率的持久性 || persistence of individual efficiency
sde   = 0.92;       // (*) 对数效率的标准差 || (*) standard deviation of log efficiency
chi1  = 6.4;        // (*) 调整成本系数 || (*) scale of the adjustment cost
chi0  = 0.25;       // (*) 调整成本分母的常数，以人均收入计 || (*) constant in its denominator, in units of average income
xib   = 0.0075;     // (*) 流动资产的季度中介成本 || (*) quarterly intermediation cost of liquid assets
chi = 1; gss = 1; rnss = 1; yss = 1; tss = 1; betah = 0.98; share = 0.5; piv = 0.1;   // 由 hank2_steady 覆盖 || overwritten by hank2_steady

// 方程的编号与书中“完整模型”一节的表相同 || Equation numbers as in the tables of the section "The Complete Model"
model(heterogeneity=households);         
  // (1) (*) 流动资产：欧拉方程与非负约束互补 || (1) (*) liquid assets: Euler equation complementary to the non-negativity constraint
  exp(z)*ci^(-sigma)-betah*Vb(+1) = 0 _|_ bi >= 0;
  // (2) (*) 非流动资产：多了边际调整成本 || (2) (*) illiquid assets: the marginal adjustment cost enters
  exp(z)*ci^(-sigma)*(1+chi1*(ai-ra*ai(-1))/(ra*ai(-1)+piv))-betah*Va(+1) = 0 _|_ ai >= 0;
  ci+ai+bi+feei = ra*ai(-1)+rb*bi(-1)+inc*ei+tr;          // (3) (*) 预算约束 || (3) (*) budget constraint
  feei = chi1/2*(ai-ra*ai(-1))^2/(ra*ai(-1)+piv);         // (4) (*) 调整成本 || (4) (*) adjustment cost
  Vb = rb*exp(z)*ci^(-sigma);                             // (5) (*) 流动资产的边际价值 || (5) (*) marginal value of liquid assets
  // (6) (*) 非流动资产的边际价值 || (6) (*) marginal value of illiquid assets
  Va = ra*exp(z)*ci^(-sigma)*(1+chi1*((ai-ra*ai(-1))/(ra*ai(-1)+piv)+((ai-ra*ai(-1))/(ra*ai(-1)+piv))^2/2));
  mui = ei*exp(z)*ci^(-sigma);                            // (7) 按效率加权的边际效用 || (7) marginal utility weighted by productivity
end;

model;
  [name='aggregate consumption']   // (1) 总消费 || (1)
  c = SUM(ci);
  [name='marginal utility used by the union']   // (2) 工会使用的边际效用 || (2)
  lamu = SUM(mui);
  [name='illiquid assets']   // (3) 非流动资产总和 || (3)
  atot = SUM(ai);
  [name='liquid assets (*)']   // (4) 流动资产总和 || (4)
  liq = SUM(bi);
  [name='adjustment costs (*)']   // (5) 调整成本合计 || (5)
  cost = SUM(feei);
  [name='return on liquid assets (*)']   // (6) 流动资产回报 || (6)
  rb = rn(-1)/infl-xib;
  [name='net payouts of firms']   // (7) 企业净派息 || (7)
  d = y-w*nd-x;
  [name='equity value of the fund']   // (8) 基金的股权价值 || (8)
  v = infl(+1)/rn*(v(+1)+share*d(+1));
  [name='return on illiquid assets (*)']   // (9) 非流动资产回报 || (9)
  ra = (v+share*d+rn(-1)/infl*(b(-1)-liq(-1)))/(v(-1)+b(-1)-liq(-1));
  [name='non-asset income']   // (10) 非资产收入 || (10)
  inc = w*nd-t+(1-share)*d;
  [name='government budget']   // (11) 政府预算 || (11)
  b+t = rn(-1)/infl*b(-1)+g+tr;
  [name='fiscal rule']   // (12) 财政规则 || (12)
  t = tss+phib*b(-1);
  [name='universal transfer']   // (13) 普遍转移 || (13)
  tr/yss = rhotr*tr(-1)/yss+etr;
  [name='real interest rate']   // (14) 实际利率 || (14)
  rr = rn/infl(+1);
  [name='wage inflation']   // (15) 工资涨幅 || (15)
  piw = infl*w/w(-1);
  [name='present value of labour income']   // (16) 劳动收入的现值 || (16)
  h1 = lamu*w*nd+beta*thetaw*piw(+1)^(epsw-1)*h1(+1);
  [name='present value of labour disutility']   // (17) 劳动负效用的现值 || (17)
  h2 = chi*exp(z)*nd^(1+phi)+beta*thetaw*piw(+1)^(epsw*(1+phi))*h2(+1);
  [name='optimal reset wage']   // (18) 最优重设工资 || (18)
  wstar^(1+epsw*phi) = epsw/(epsw-1)*h2/h1;
  [name='wage index']   // (19) 工资指数 || (19)
  1 = thetaw*piw^(epsw-1)+(1-thetaw)*wstar^(1-epsw);
  [name='wage dispersion']   // (20) 工资离散度 || (20)
  dw = (1-thetaw)*wstar^(-epsw)+thetaw*piw^epsw*dw(-1);
  [name='hours and effective labour']   // (21) 总工时与有效劳动 || (21)
  n = dw*nd;
  [name='investment demand']   // (22) 投资需求 || (22)
  1 = q*(1-kappa/2*(x/x(-1)-1)^2-kappa*(x/x(-1)-1)*x/x(-1))
      +infl(+1)/rn*q(+1)*kappa*(x(+1)/x-1)*(x(+1)/x)^2;
  [name='value of capital']   // (23) 资本价值 || (23)
  q = infl(+1)/rn*(rk(+1)+(1-delta)*q(+1));
  [name='production function']   // (24) 生产函数 || (24)
  y*dp = exp(a)*k(-1)^alpha*nd^(1-alpha);
  [name='labour demand']   // (25) 劳动需求 || (25)
  w = (1-alpha)*mc*y*dp/nd;
  [name='capital demand']   // (26) 资本需求 || (26)
  rk = alpha*mc*y*dp/k(-1);
  [name='present value of revenue']   // (27) 收入的现值 || (27)
  f1 = y+theta*infl(+1)/rn*infl(+1)^(eps-1)*f1(+1);
  [name='present value of cost']   // (28) 成本的现值 || (28)
  f2 = mc*y+theta*infl(+1)/rn*infl(+1)^eps*f2(+1);
  [name='optimal reset price']   // (29) 最优重定价格 || (29)
  pstar = eps/(eps-1)*f2/f1;
  [name='price index']   // (30) 价格指数 || (30)
  1 = theta*infl^(eps-1)+(1-theta)*pstar^(1-eps);
  [name='price dispersion']   // (31) 价格离散度 || (31)
  dp = (1-theta)*pstar^(-eps)+theta*infl^eps*dp(-1);
  [name='capital accumulation']   // (32) 资本积累 || (32)
  k = (1-delta)*k(-1)+x*(1-kappa/2*(x/x(-1)-1)^2);
  [name='resource constraint (*)']   // (33) 资源约束 || (33)
  y = c+x+g+cost+xib*liq(-1);
  [name='monetary policy rule']   // (34) 货币政策规则 || (34)
  rn/rnss = (rn(-1)/rnss)^rhor*(infl^phipi*(y/yss)^phiy)^(1-rhor)*exp(er);
  [name='productivity']   // (35) 生产率 || (35)
  a = rhoa*a(-1)+ea;
  [name='government purchases']   // (36) 政府购买 || (36)
  log(g/gss) = rhog*log(g(-1)/gss)+eg;
  [name='preference']   // (37) 偏好 || (37)
  z = rhoz*z(-1)+ez;
end;

verbatim;
  % 求稳态并写回反推的参数 || solve the steady state and store the backed-out parameters
  given = cell2struct(num2cell(M_.params(:)), cellstr(M_.param_names), 1);
  [ss, found] = hank2_steady(given);
  names = fieldnames(found);
  for j = 1:numel(names), set_param_value(names{j}, found.(names{j})); end
end;

@#ifndef CASE
heterogeneity_load_steady_state(variable=ss, tolf=1e-6);
heterogeneity_solve(truncation_horizon=300);

shocks;
  var ea; stderr 0.007;
  var eg; stderr 0.01;
  var ez; stderr 0.01;
  var er; stderr 0.0025;
  var etr; stderr 0.01;
end;

heterogeneity_simulate(irf=40) y c x k n w infl rn rr ra rb inc v liq cost b t tr atot q;
@#endif
