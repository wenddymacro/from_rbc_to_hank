% ============================================================================
% 《从 RBC 到 HANK：用搭积木的方法学习动态随机一般均衡模型》随书代码 || Code for "From RBC to HANK: Building DSGE Models Block by Block"
% 第 12 章 两资产 HANK 模型的稳态 || Chapter 12. Steady state of the two-asset HANK model
% 说明：做法同 hank1_steady.m，家庭在流动与非流动资产之间选择，用二维内生网格法 || Description: as hank1_steady.m, with a choice between liquid and illiquid assets solved by the two-dimensional endogenous grid method
% 用法：由 ch12_hank2.mod 调用：[ss, par, more] = hank2_steady(p) || Usage: called by ch12_hank2.mod: [ss, par, more] = hank2_steady(p)
% 作者：许文立，澳门城市大学金融学院，wlxu@cityu.edu.mo || Author: Wenli Xu, Faculty of Finance, City University of Macau, wlxu@cityu.edu.mo
% 版本：2026 年 12 月，在 Dynare 7.1 下用 MATLAB R2021a 与 GNU Octave 11 运行通过 || Version: December 2026, run with Dynare 7.1 under MATLAB R2021a and GNU Octave 11
% ============================================================================
function [ss, par, more] = hank2_steady(p)
% 两资产 HANK 模型的稳态，结构按 Dynare 的要求排列 || Steady state of the two-asset HANK model, arranged as Dynare requires
% 数组次序为（效率，期初流动资产 b，期初非流动资产 a） || Arrays are ordered as (efficiency, initial liquid assets b, initial illiquid assets a)

% ---- 总量 || Aggregates
R = 1/p.beta;  Rb = R-p.xib;  mc = (p.eps-1)/p.eps;  n = p.nss;  rk = R-1+p.delta;
k = n*(p.alpha*mc/rk)^(1/(1-p.alpha));  y = k^p.alpha*n^(1-p.alpha);
x = p.delta*k;  g = p.gy*y;  w = (1-p.alpha)*mc*y/n;
d = y-w*n-x;  W = p.wy*y;  share = W*(R-1)/d;
Z = w*n-g+(1-share)*d;                       % 人均非资产收入 || average non-asset income

% ---- 收入风险 || Income risk
ne = 3;  pr = (1+p.rhoe)/2;  P = 1;
for m = 2:ne
  O = zeros(m-1,1);
  P = pr*[P O; O' 0]+(1-pr)*[O P; 0 O']+(1-pr)*[O' 0; P O]+pr*[0 O'; O P];
  P(2:end-1,:) = P(2:end-1,:)/2;
end
pe = arrayfun(@(j) nchoosek(ne-1,j), 0:ne-1)'/2^(ne-1);
e = exp(linspace(-1,1,ne)'*p.sde*sqrt(ne-1));  e = e/(pe'*e);

% ---- 以人均非资产收入为单位的网格 || Grids, in units of average non-asset income
dense = @(top,n) logspace(log10(0.25),log10(top+0.25),n)-0.25;
s.b = dense(max(50,4*W/Z),40);  s.a = dense(max(400,120*W/Z),50);
s.m = fliplr(dense(1,40));                   % 流动性约束的乘子 || multiplier on the liquidity constraint
s.e = e;  s.P = P;  s.R = R;  s.Rb = Rb;  s.sigma = p.sigma;  s.chi1 = p.chi1;  s.chi0 = p.chi0;
na = numel(s.a);  nb = numel(s.b);

% ---- 反推贴现因子，使两类资产之和等于 W || Back out the discount factor so that both assets sum to W
[~,B,A] = ndgrid(e,s.b,s.a);
V.a = 1./(0.6+1.1*B+A);  V.b = 1./(0.5+B+1.2*A);
q = [log(0.0150) log(0.0145)];  f = [NaN NaN];
for it = 1:40
  betah = (1-exp(q(2)))/R;
  tol = 1e-10;  if it < 4, tol = 1e-7; end
  [V,c,ai,bi,fee,slope] = policy(V,betah,s,tol);
  D = stationary(ai,bi,s);
  f(2) = log((sum(D(:).*ai(:))+sum(D(:).*bi(:)))/(W/Z));
  if abs(f(2)) < 1e-9 && it > 3, break; end
  if it == 1, step = 0.6*f(2); else, step = -f(2)*(q(2)-q(1))/(f(2)-f(1)); end
  q = [q(2) q(2)+max(min(step,0.5),-0.5)];  f(1) = f(2);
end

% ---- 边际消费倾向：额外的流动资产相当于一次性收入 || MPC: extra liquid assets are equivalent to a one-time payment
dm = 1e-6;  [~,c1] = policy(V,betah,s,NaN,dm);
mpc = (c1-c)/dm;
poor = bi <= 1e-9;  rich = poor & A > 0.01;  none = poor & ~rich;
group = [sum(D(none)) sum(D(rich)) sum(D(~poor)); ...
         sum(D(none).*mpc(none))/sum(D(none)) sum(D(rich).*mpc(rich))/sum(D(rich)) sum(D(~poor).*mpc(~poor))/sum(D(~poor))];

% ---- 换回总量单位 || Back to aggregate units
liq = Z*sum(D(:).*bi(:));  cost = Z*sum(D(:).*fee(:));
C = Z*sum(D(:).*c(:));
mui = e.*(Z*c).^(-p.sigma);  lamu = sum(D(:).*mui(:));
par = struct('share',share,'betah',betah,'rnss',R,'yss',y,'gss',g,'tss',g,'piv',p.chi0*Z, ...
             'chi',(p.epsw-1)/p.epsw*lamu*w/n^p.phi);
ss.agg = struct('y',y,'c',C,'x',x,'n',n,'nd',n,'k',k,'w',w,'rk',rk,'rr',R,'rn',R,'a',0,'g',g,'z',0, ...
  'q',1,'mc',mc,'infl',1,'pstar',1,'dp',1,'f1',y/(1-p.theta/R),'f2',mc*y/(1-p.theta/R), ...
  'piw',1,'wstar',1,'dw',1,'h1',lamu*w*n/(1-p.beta*p.thetaw), ...
  'h2',par.chi*n^(1+p.phi)/(1-p.beta*p.thetaw), ...
  'lamu',lamu,'d',d,'v',W,'ra',R,'rb',Rb,'inc',Z,'b',0,'t',g,'tr',0,'liq',liq,'cost',cost,'atot',W-liq);
u = (Z*c).^(-p.sigma);
ss.pol.grids = struct('ei',e,'bi',Z*s.b','ai',Z*s.a');
ss.pol.values = struct('ci',Z*c,'ai',Z*ai,'bi',Z*bi,'feei',Z*fee,'Va',(R-slope).*u,'Vb',Rb*u,'mui',mui);
ss.pol.order = {'ei','bi','ai'};
ss.shocks = struct('grids',struct('ei',e),'Pi',struct('ei',P));
ss.d = struct('grids',ss.pol.grids,'hist',D);
ss.d.order = {'ei','bi','ai'};
more = struct('Z',Z,'share',group(1,:),'mpc',group(2,:), ...
  'respond',@(flow) respond(flow,V,betah,s,D,c,ai,bi,{none,rich,~poor}));   % 供案例使用 || used by the case study
fprintf('beta_h = %.6f, B/Y = %.3f, A/Y = %.2f, MPC = %.3f\n', betah, liq/y, (W-liq)/y, sum(D(:).*mpc(:)));
fprintf('share  poor HtM %.3f, wealthy HtM %.3f, others %.3f\n', group(1,:));
fprintf('MPC    poor HtM %.3f, wealthy HtM %.3f, others %.3f\n', group(2,:));
end

function [V,c,ai,bi,fee,slope] = policy(V,betah,s,tol,gift)
% 两维内生网格法（Auclert 等，2021，附录） || Two-dimensional endogenous grid method (Auclert et al., 2021, appendix)
if nargin < 5, gift = 0; end
ne = numel(s.e);  nb = numel(s.b);  na = numel(s.a);
[E,B,A] = ndgrid(s.e,s.b,s.a);
room = s.R*s.a+s.chi0;                       % 调整成本的分母 || denominator of the adjustment cost
marg = s.chi1*(s.a'-s.R*s.a)./room;          % 边际调整成本（期末 a'，期初 a） || marginal adjustment cost, by next a' (rows) and current a (columns)
before = NaN;
for it = 1:20000
  Wa = reshape(betah*s.P*V.a(:,:),ne,nb,na);  Wb = reshape(betah*s.P*V.b(:,:),ne,nb,na);
  % 流动性约束不起作用：在期末 b 的节点上求解 || Liquidity constraint slack: solve at nodes of next-period b
  [a1,c1,b1] = invert(Wa./Wb,Wb,ones(1,nb),s.b,s,marg,room,gift);
  % 流动性约束起作用：在乘子的节点上求解，期末 b 为零 || Liquidity constraint binding: solve at nodes of the multiplier, next-period b is zero
  f = 1+s.m;  edge = repmat(Wb(:,1,:),1,numel(f));
  [a0,c0,b0] = invert(repmat(Wa(:,1,:)./Wb(:,1,:),1,numel(f))./f,edge,f,0*f,s,marg,room,gift);
  bi = lookup1(b1,repmat(s.b,[ne 1 na]),s.b);
  ai = lookup1(b1,a1,s.b);  low = lookup1(b0,a0,s.b);
  tight = bi <= 0;  bi(tight) = 0;  ai(tight) = low(tight);
  r3 = reshape(room,1,1,na);  z = (ai-s.R*A)./r3;
  fee = s.chi1/2*z.^2.*r3;  slope = -s.R*s.chi1*(z+z.^2/2);
  c = E+s.Rb*B+s.R*A+gift-bi-ai-fee;
  u = c.^(-s.sigma);
  if gift > 0, V.a = (s.R-slope).*u;  V.b = s.Rb*u;  return; end
  da = log((s.R-slope).*u)-log(V.a);  db = log(s.Rb*u)-log(V.b);
  gap = max(max(abs(da(:))),max(abs(db(:))));
  jump = 0;
  if mod(it,40) == 0 && gap > 10*tol, jump = min(gap/before,0.98);  jump = jump/(1-jump); end
  V.a = V.a.*exp(da*(1+jump));  V.b = V.b.*exp(db*(1+jump));  before = gap;
  if gap < tol, break; end
end
end

function [a1,c,b0] = invert(ratio,Wb,f,b1,s,marg,room,gift)
% 由“边际价值之比 = 1 + 边际调整成本”求期末 a，再由欧拉方程求消费与期初 b || Next-period a from "ratio of marginal values = 1 + marginal adjustment cost"; then consumption and current b
[ne,nn,na] = size(Wb);
gap = reshape(ratio,ne*nn,na,1)-1-reshape(marg,1,na,na);    % （节点，期末 a，期初 a） || (node, next a, current a)
i = min(max(sum(gap > 0,2),1),na-1);                        % 变号位置 || position of the sign change
col = reshape(0:na-1,1,1,na);  row = repmat((1:ne*nn)',[1 1 na]);
lo = gap(row+(i-1)*ne*nn+col*ne*nn*na);  hi = gap(row+i*ne*nn+col*ne*nn*na);
w = min(max(lo./(lo-hi),0),1);
a1 = (1-w).*reshape(s.a(i),size(i))+w.*reshape(s.a(i+1),size(i));
val = (1-w).*Wb(row+(i-1)*ne*nn)+w.*Wb(row+i*ne*nn);
a1 = reshape(a1,ne,nn,na);
c = (f.*reshape(val,ne,nn,na)).^(-1/s.sigma);
r3 = reshape(room,1,1,na);  A = reshape(s.a,1,1,na);
b0 = (c+a1+s.chi1/2*((a1-s.R*A)./r3).^2.*r3+b1-s.e-s.R*A-gift)/s.Rb;
end

function out = lookup1(x,v,grid)
% 对每个（效率，a）沿第二维作线性插值 || Linear interpolation along the second dimension for every (efficiency, a)
[ne,nn,na] = size(x);  nb = numel(grid);
x = reshape(permute(x,[2 1 3]),nn,[]);  v = reshape(permute(v,[2 1 3]),nn,[]);  m = ne*na;
i = zeros(nb,m);
for j = 1:nb, i(j,:) = sum(x <= grid(j)+1e-15,1); end
i = min(max(i,1),nn-1)+nn*(0:m-1);
w = min(max((grid'-x(i))./(x(i+1)-x(i)),0),1);
out = permute(reshape((1-w).*v(i)+w.*v(i+1),nb,ne,na),[2 1 3]);
end

function path = respond(flow,V,betah,s,D,c,ai,bi,masks)
% 各组家庭对一串事先知道的额外收入 flow 的消费反应 || Consumption response of each group to a pre-announced stream of extra income
T = numel(flow);  cc = cell(1,T);  K = cell(1,T);  W = V;
for t = T:-1:1                               % 由后向前逐期求解 || solve backwards, one period at a time
  [W,cc{t},a1,b1] = policy(W,betah,s,NaN,max(flow(t),1e-12));
  K{t} = kernel(a1,b1,s);
end
K0 = kernel(ai,bi,s);  path = zeros(numel(masks),T);
for j = 1:numel(masks)
  H = D(:).*masks{j}(:);  H = H/sum(H);  G = H;
  for t = 1:T
    path(j,t) = sum(G.*cc{t}(:))-sum(H.*c(:));
    G = K{t}*G;  H = K0*H;
  end
end
end

function T = kernel(ai,bi,s)
% 直方图法：每户分到四个相邻节点 || Histogram method: every household is split between four neighbouring nodes
[ne,nb,na] = size(ai);  N = ne*nb*na;
[i,u] = locate(bi,s.b);  [j,w] = locate(ai,s.a);
from = repmat((1:ne)',[1 nb na]);  col = (1:N)';  T = sparse(N,N);
for h = 1:ne
  pj = reshape(s.P(from(:),h),[],1);
  at = @(di,dj) h+(i(:)+di-1)*ne+(j(:)+dj-1)*ne*nb;
  T = T+sparse([at(0,0); at(1,0); at(0,1); at(1,1)],[col; col; col; col], ...
      [(1-u(:)).*(1-w(:)).*pj; u(:).*(1-w(:)).*pj; (1-u(:)).*w(:).*pj; u(:).*w(:).*pj],N,N);
end
end

function D = stationary(ai,bi,s)
[ne,nb,na] = size(ai);  N = ne*nb*na;
M = kernel(ai,bi,s)-speye(N);  M(1,:) = 1;
D = M\[1; zeros(N-1,1)];
D = max(D,0);  D = reshape(D/sum(D),ne,nb,na);
end

function [i,w] = locate(x,grid)
i = ones(size(x));
for m = 2:numel(grid)-1, i(x >= grid(m)) = m; end
w = (x-reshape(grid(i),size(x)))./reshape(grid(i+1)-grid(i),size(x));
end
