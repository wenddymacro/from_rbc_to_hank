% ============================================================================
% Code for "From RBC to HANK: Building DSGE Models Block by Block"
% Chapter 11. Steady state of the one-asset HANK model
% Description: discretises income, solves decisions with the endogenous grid method and the distribution with the histogram method, then searches for the discount factor
% Usage: called by ch11_hank1.mod: [ss, par] = hank1_steady(p)
% Author: Wenli Xu, Faculty of Finance, City University of Macau, wlxu@cityu.edu.mo
% Version: December 2026, run with Dynare 7.1 under MATLAB R2021a and GNU Octave 11
% ============================================================================
function [ss, par] = hank1_steady(p)
% Steady state of the one-asset HANK model, arranged as Dynare requires
% Input p: parameters set in the .mod file; output ss: steady state, par: backed-out parameters

% Aggregates, as in Chapter 9
R = 1/p.beta;  mc = (p.eps-1)/p.eps;  n = p.nss;  rk = R-1+p.delta;
k = n*(p.alpha*mc/rk)^(1/(1-p.alpha));  y = k^p.alpha*n^(1-p.alpha);
x = p.delta*k;  g = p.gy*y;  c = y-x-g;  w = (1-p.alpha)*mc*y/n;
d = y-w*n-x;                       % profits plus rents minus investment
W = p.wy*y;                        % total household assets
share = W*(R-1)/d;                 % tradable share of payouts
Z = w*n-g+(1-share)*d;             % average non-asset income

% Income risk: Rouwenhorst discretisation
ne = 7;  pr = (1+p.rhoe)/2;  P = 1;
for m = 2:ne
  O = zeros(m-1,1);
  P = pr*[P O; O' 0]+(1-pr)*[O P; 0 O']+(1-pr)*[O' 0; P O]+pr*[0 O'; O P];
  P(2:end-1,:) = P(2:end-1,:)/2;
end
pe = arrayfun(@(j) nchoosek(ne-1,j), 0:ne-1)'/2^(ne-1);
e = exp(linspace(-1,1,ne)'*p.sde*sqrt(ne-1));  e = e/(pe'*e);

% The asset grid is denser near zero
na = 200;  top = max(150,40*W/Z)*Z;
a = Z*(logspace(log10(0.25),log10(top/Z+0.25),na)-0.25);

% Back out the discount factor so that asset demand equals W
Va = R*(0.1*R*a+0.5*Z*e).^(-p.sigma);
s = [log(0.012) log(0.011)];  f = [NaN NaN];      % secant method on s = log(1-betah*R)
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

% Quarterly MPC: give each household dm of extra income
dm = 1e-6*Z;
mpc = (R*a+Z*e+dm-savings(ends,R*a+Z*e+dm,a)-ci)/dm;

% Parameters and the steady-state structure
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
% The endogenous grid method
cash = R*a+Z*e;  before = NaN;
for it = 1:20000
  ends = (betah*P*Va).^(-1/sigma)+a;        % cash on hand that leads to each end-of-period asset
  ai = savings(ends,cash,a);
  ci = cash-ai;
  step = log(R*ci.^(-sigma))-log(Va);  gap = max(abs(step(:)));
  jump = 0;                                 % extrapolate geometrically every 25 steps
  if mod(it,25) == 0 && gap > 10*tol, jump = min(gap/before,0.995);  jump = jump/(1-jump); end
  Va = Va.*exp(step*(1+jump));  before = gap;
  if gap < tol, break; end
end
end

function ai = savings(ends,cash,a)
% Invert cash on hand into assets; the efficiency states are staggered so that one interpolation suffices
[ne,na] = size(cash);  lift = 2*max(cash(:))*(0:ne-1)';
nodes = [zeros(ne,1) ends]+lift;  values = repmat([0 a],ne,1);  query = (min(cash,ends(:,end))+lift)';
ai = reshape(interp1(reshape(nodes',1,[]),reshape(values',1,[]),query(:)'),na,ne)';
ai(cash <= ends(:,1)) = 0;                  % borrowing constraint
end

function D = stationary(ai,a,P)
% Histogram method: split mass between neighbouring nodes, then solve for the stationary distribution
[ne,na] = size(ai);
[~,i] = histc(ai,[a(1:end-1) inf]);  i = min(max(i,1),na-1);
w = (ai-reshape(a(i),ne,na))./reshape(a(i+1)-a(i),ne,na);
from = repmat((1:ne)',1,na);  col = reshape(1:ne*na,ne,na);
T = sparse(ne*na,ne*na);
for j = 1:ne                                % next period's efficiency state j
  pj = reshape(P(from(:),j),ne,na);
  T = T+sparse(j+(i(:)-1)*ne,col(:),(1-w(:)).*pj(:),ne*na,ne*na) ...
       +sparse(j+i(:)*ne,col(:),w(:).*pj(:),ne*na,ne*na);
end
M = T-speye(ne*na);  M(1,:) = 1;
D = reshape(M\[1; zeros(ne*na-1,1)],ne,na);
D = max(D,0)/sum(sum(max(D,0)));
end
