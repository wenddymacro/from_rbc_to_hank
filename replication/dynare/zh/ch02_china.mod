// ============================================================================
// 《从 RBC 到 HANK：用搭积木的方法学习动态随机一般均衡模型》随书代码
// 第 2 章案例 2009 年中国的投资扩张
// 说明：外需下滑记作政府购买下降，投资扩张记作投资效率上升
// 运行：dynare ch02_china
// 需要同一文件夹中的 ch02_frictions.mod
// 结果：画图所用的序列在结构 keep 中
// 作者：许文立，澳门城市大学金融学院，wlxu@cityu.edu.mo
// 版本：2026 年 12 月，在 Dynare 7.1 下用 MATLAB R2021a 与 GNU Octave 11 运行通过
// ============================================================================
@#define CASE = 1
@#include "ch02_frictions.mod"

shocks;
  var ei; stderr 0.01;
  var eg; stderr 0.01;
end;
stoch_simul(order=1, irf=8, nograph, noprint);

verbatim;
  pos = @(v) strcmp(cellstr(M_.endo_names),v);  yss0 = oo_.steady_state(pos('y'));
  names = {'y','c','x','g'};  keep = struct();
  for j = 1:4
    for s = {'ei','eg'}
      key = [names{j} '_' s{1}];  r = zeros(1,8);
      if isfield(oo_.irfs,key), r = oo_.irfs.(key); end
      keep.(key) = 100*mean(r(1:4))/yss0;          % 冲击后第一年对产出的贡献
    end
  end
  % 数据：外需贡献由 0.8 降到 -3.6，资本形成由 4.6 升到 8.4
  keep.scale = [keep.x_ei keep.x_eg; keep.g_ei keep.g_eg]\[8.4-4.6; -3.6-0.8];
  gdp = @(s) keep.(['c_' s])+keep.(['x_' s])+keep.(['g_' s]);  % 国内生产总值，不含利用成本
  keep.with = [gdp('ei') gdp('eg'); keep.c_ei keep.c_eg; keep.x_ei keep.x_eg]*keep.scale;
  alone = -4.4/keep.g_eg;                          % 只有外需下滑
  keep.without = [gdp('eg'); keep.c_eg; keep.x_eg]*alone;
end;
