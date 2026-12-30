// ============================================================================
// 《从 RBC 到 HANK：用搭积木的方法学习动态随机一般均衡模型》随书代码
// 第 12 章案例 中国 2023 年存量房贷利率下调
// 说明：各类家庭对利息减少的消费反应；只用到稳态，不必求解动态
// 运行：dynare ch12_mortgage
// 需要同一文件夹中的 ch12_hank2.mod、hank2_steady.m
// 结果：画图所用的序列在结构 keep 中
// 作者：许文立，澳门城市大学金融学院，wlxu@cityu.edu.mo
// 版本：2026 年 12 月，在 Dynare 7.1 下用 MATLAB R2021a 与 GNU Octave 11 运行通过
// ============================================================================
@#define CASE = 1
@#include "ch12_hank2.mod"

verbatim;
  [~, ~, more] = hank2_steady(given);
  T = 40;  size0 = 0.031;                    % 每户每季度少付利息 800 元，占平均收入的 3.1%
  once = zeros(1,T);  once(1) = size0;       % 一次性发放
  flow = size0*ones(1,T);                    % 持续十年的利息减少
  keep.share = more.share;  keep.mpc = more.mpc;
  A = more.respond(once)/size0;  B = more.respond(flow)/size0;
  keep.once1 = A(1,:);  keep.once2 = A(2,:);  keep.once3 = A(3,:);
  keep.flow1 = B(1,:);  keep.flow2 = B(2,:);  keep.flow3 = B(3,:);
end;
