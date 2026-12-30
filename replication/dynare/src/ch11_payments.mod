// ============================================================================
// 《从 RBC 到 HANK：用搭积木的方法学习动态随机一般均衡模型》随书代码 || Code for "From RBC to HANK: Building DSGE Models Block by Block"
// 第 11 章案例 2020 至 2021 年美国三轮现金发放 || Chapter 11 case. The three rounds of US payments in 2020-2021
// 说明：把两次发放的规模代入转移支付的脉冲响应 || Description: applies the size of the payments to the impulse responses of a transfer
// 运行：dynare ch11_payments || Run: dynare ch11_payments
// 需要同一文件夹中的 ch11_hank1.mod、hank1_steady.m || Needs in the same folder: ch11_hank1.mod, hank1_steady.m
// 结果：画图所用的序列在结构 keep 中 || Results: the plotted series are in the structure keep
// 作者：许文立，澳门城市大学金融学院，wlxu@cityu.edu.mo || Author: Wenli Xu, Faculty of Finance, City University of Macau, wlxu@cityu.edu.mo
// 版本：2026 年 12 月，在 Dynare 7.1 下用 MATLAB R2021a 与 GNU Octave 11 运行通过 || Version: December 2026, run with Dynare 7.1 under MATLAB R2021a and GNU Octave 11
// ============================================================================
@#define CASE = 1
@#include "ch11_hank1.mod"

verbatim;
  at = @(v) ss.agg.(v);  T = 20;  pay = zeros(1,T);
  pay([1 4]) = [5.5 9.7];        % 2020 年二季度与 2021 年一季度，占季度产出的百分比 || 2020Q2 and 2021Q1, percent of quarterly output
  for v = {'y','c','atot','b','infl'}
    r = zeros(1,T);  f = reshape(oo_.irfs.([v{1} '_etr']),1,[])/0.01;
    for s = find(pay), r(s:T) = r(s:T)+pay(s)*f(1:T-s+1); end
    keep.(v{1}) = r;
  end
  keep.y = keep.y/at('y');  keep.c = keep.c/at('c');
  keep.atot = keep.atot/at('y');  keep.b = keep.b/at('y');  keep.infl = 4*keep.infl;
  keep.impact = oo_.irfs.c_etr(1)/(0.01*at('y'));  keep.share = cumsum(oo_.irfs.c_etr)/(0.01*at('y'));
end;
