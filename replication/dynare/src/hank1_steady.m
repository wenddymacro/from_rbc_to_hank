% ============================================================================
% 《从 RBC 到 HANK：用搭积木的方法学习动态随机一般均衡模型》随书代码 || Code for "From RBC to HANK: Building DSGE Models Block by Block"
% 第 11 章 一资产 HANK 模型的稳态 || Chapter 11. Steady state of the one-asset HANK model
% 说明：离散收入过程，用内生网格法求决策、直方图法求分布，再对贴现因子求根 || Description: discretises income, solves decisions with the endogenous grid method and the distribution with the histogram method, then searches for the discount factor
% 用法：由 ch11_hank1.mod 调用：[ss, par] = hank1_steady(p) || Usage: called by ch11_hank1.mod: [ss, par] = hank1_steady(p)
% 作者：许文立，澳门城市大学金融学院，wlxu@cityu.edu.mo || Author: Wenli Xu, Faculty of Finance, City University of Macau, wlxu@cityu.edu.mo
% 版本：2026 年 12 月，在 Dynare 7.1 下用 MATLAB R2021a 与 GNU Octave 11 运行通过 || Version: December 2026, run with Dynare 7.1 under MATLAB R2021a and GNU Octave 11
% ============================================================================
function [ss, par] = hank1_steady(p)
% 一资产 HANK 模型的稳态，结构按 Dynare 的要求排列 || Steady state of the one-asset HANK model, arranged as Dynare requires
% 输入 p：.mod 中已赋值的参数；输出 ss：稳态结构，par：反推出的参数 || Input p: parameters set in the .mod file; output ss: steady state, par: backed-out parameters

% ---- 总量，与第 9 章相同 || Aggregates, as in Chapter 9
R = 1/p.beta;  mc = (p.eps-1)/p.eps;  n = p.nss;  rk = R-1+p.delta;
k = n*(p.alpha*mc/rk)^(1/(1-p.alpha));  y = k^p.alpha*n^(1-p.alpha);
x = p.delta*k;  g = p.gy*y;  c = y-x-g;  w = (1-p.alpha)*mc*y/n;
d = y-w*n-x;                       % 利润加租金减投资 || profits plus rents minus investment
W = p.wy*y;                        % 家庭资产总值 || total household assets
share = W*(R-1)/d;                 % 可交易的派息比例 || tradable share of payouts
Z = w*n-g+(1-share)*d;             % 人均非资产收入 || average non-asset income

% ---- 收入风险：Rouwenhorst 离散 || Income risk: Rouwenhorst discretisation
ne = 7;  pr = (1+p.rhoe)/2;  P = 1;
for m = 2:ne
  O = zeros(m-1,1);
  P = pr*[P O; O' 0]+(1-pr)*[O P; 0 O']+(1-pr)*[O' 0; P O]+pr*[0 O'; O P];
  P(2:end-1,:) = P(2:end-1,:)/2;
end
pe = arrayfun(@(j) nchoosek(ne-1,j), 0:ne-1)'/2^(ne-1);
e = exp(linspace(-1,1,ne)'*p.sde*sqrt(ne-1));  e = e/(pe'*e);

% ---- 资产网格在零附近加密 || The asset grid is denser near zero
na = 200;  top = max(150,40*W/Z)*Z;
a = Z*(logspace(log10(0.25),log10(top/Z+0.25),na)-0.25);

% ---- 反推贴现因子，使资产需求等于 W || Back out the discount factor so that asset demand equals W
Va = R*(0.1*R*a+0.5*Z*e).^(-p.sigma);
s = [log(0.012) log(0.011)];  f = [NaN NaN];      % 割线法，s 是 log(1-betah*R) || secant method on s = log(1-betah*R)
for it = 1:40
  betah = (1-exp(s(2)))/R;
  tol = 1e-11;  if it < 4, tol = 1e-8; end
  [ci,ai,Va,ends] = policy(Va,betah,R,Z,e,a,P,p.sigma,tol);
  D = stationary(ai,a,P);
  f(2) = log(sum(sum(D.*ai))/W);
  if abs(f(2)) < 1e-9 && it > 3, break; end
  if it == 1, step = 0.6*f(2); else, step = -f(2)*(s(2)-s(1))/(f(2)-f(1)); end
  s = [s(2) s(2)+max(min(step,0.5),-0.5)];  f(1) = f(2);
end
mui = e.*ci.^(-p.sigma);
lamu = sum(sum(D.*mui));

% ---- 季度边际消费倾向：额外给每户 dm 的收入 || Quarterly MPC: give each household dm of extra income
dm = 1e-6*Z;
mpc = (R*a+Z*e+dm-savings(ends,R*a+Z*e+dm,a)-ci)/dm;

% ---- 参数与稳态结构 || Parameters and the steady-state structure
par = struct('share',share,'betah',betah,'rnss',R,'yss',y,'gss',g,'tss',g, ...
             'chi',(p.epsw-1)/p.epsw*lamu*w/n^p.phi);
ss.agg = struct('y',y,'c',c,'x',x,'n',n,'nd',n,'k',k,'w',w,'rk',rk,'rr',R,'rn',R,'a',0,'g',g,'z',0, ...
  'q',1,'mc',mc,'infl',1,'pstar',1,'dp',1,'f1',y/(1-p.theta/R),'f2',mc*y/(1-p.theta/R), ...
  'piw',1,'wstar',1,'dw',1,'h1',lamu*w*n/(1-p.beta*p.thetaw), ...
  'h2',par.chi*n^(1+p.phi)/(1-p.beta*p.thetaw), ...
  'lamu',lamu,'d',d,'v',W,'ra',R,'inc',Z,'b',0,'t',g,'tr',0,'atot',W);
ss.pol = struct('grids',struct('ei',e,'ai',a'),'values',struct('ci',ci,'ai',ai,'Va',Va,'mui',mui));
ss.pol.order = {'ei','ai'};
ss.shocks = struct('grids',struct('ei',e),'Pi',struct('ei',P));
ss.d = struct('grids',struct('ei',e,'ai',a'),'hist',D);
ss.d.order = {'ei','ai'};
fprintf('beta_h = %.6f, A/Y = %.2f, MPC = %.3f, constrained = %.1f%%\n', ...
        betah, W/y, sum(sum(D.*mpc)), 100*sum(sum(D.*(ai<=1e-12))));
end

function [ci,ai,Va,ends] = policy(Va,betah,R,Z,e,a,P,sigma,tol)
% 内生网格法 || The endogenous grid method
cash = R*a+Z*e;  before = NaN;
for it = 1:20000
  ends = (betah*P*Va).^(-1/sigma)+a;        % 期末资产对应的期初现金 || cash on hand that leads to each end-of-period asset
  ai = savings(ends,cash,a);
  ci = cash-ai;
  step = log(R*ci.^(-sigma))-log(Va);  gap = max(abs(step(:)));
  jump = 0;                                 % 每 25 步按几何级数外推一次 || extrapolate geometrically every 25 steps
  if mod(it,25) == 0 && gap > 10*tol, jump = min(gap/before,0.995);  jump = jump/(1-jump); end
  Va = Va.*exp(step*(1+jump));  before = gap;
  if gap < tol, break; end
end
end

function ai = savings(ends,cash,a)
% 由现金反查期末资产。各效率状态错开后只需一次插值 || Invert cash on hand into assets; the efficiency states are staggered so that one interpolation suffices
[ne,na] = size(cash);  lift = 2*max(cash(:))*(0:ne-1)';
nodes = [zeros(ne,1) ends]+lift;  values = repmat([0 a],ne,1);  query = (min(cash,ends(:,end))+lift)';
ai = reshape(interp1(reshape(nodes',1,[]),reshape(values',1,[]),query(:)'),na,ne)';
ai(cash <= ends(:,1)) = 0;                  % 借贷约束 || borrowing constraint
end

function D = stationary(ai,a,P)
% 直方图法：按权重分到相邻节点，再求平稳分布 || Histogram method: split mass between neighbouring nodes, then solve for the stationary distribution
[ne,na] = size(ai);
[~,i] = histc(ai,[a(1:end-1) inf]);  i = min(max(i,1),na-1);
w = (ai-reshape(a(i),ne,na))./reshape(a(i+1)-a(i),ne,na);
from = repmat((1:ne)',1,na);  col = reshape(1:ne*na,ne,na);
T = sparse(ne*na,ne*na);
for j = 1:ne                                % 下期效率状态 j || next period's efficiency state j
  pj = reshape(P(from(:),j),ne,na);
  T = T+sparse(j+(i(:)-1)*ne,col(:),(1-w(:)).*pj(:),ne*na,ne*na) ...
       +sparse(j+i(:)*ne,col(:),w(:).*pj(:),ne*na,ne*na);
end
M = T-speye(ne*na);  M(1,:) = 1;
D = reshape(M\[1; zeros(ne*na-1,1)],ne,na);
D = max(D,0)/sum(sum(max(D,0)));
end
