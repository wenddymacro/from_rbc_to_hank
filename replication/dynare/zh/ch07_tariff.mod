// ============================================================================
// 《从 RBC 到 HANK：用搭积木的方法学习动态随机一般均衡模型》随书代码
// 第 7 章案例 2018 至 2019 年中美关税
// 说明：H 为美国，F 为中国；关税分四季到位的完全预见路径
// 运行：dynare ch07_tariff
// 选项：-DRETALIATE=0，对方不采取反制关税
// 需要同一文件夹中的 ch07_open.mod
// 结果：画图所用的序列在结构 keep 中
// 作者：许文立，澳门城市大学金融学院，wlxu@cityu.edu.mo
// 版本：2026 年 12 月，在 Dynare 7.1 下用 MATLAB R2021a 与 GNU Octave 11 运行通过
// ============================================================================
@#define CASE = 1
@#include "ch07_open.mod"

phiy = 0;              // 长期产出水平会变，利率只对通胀反应

om = 0.025;            // 双边贸易占私人支出的比重
rhotar = 0;            // 关税由政策直接给定
steady;
@#ifndef RETALIATE
@#define RETALIATE = 1
@#endif
shocks;                // 美国关税平均提高 18 个百分点，中国提高 13 个百分点，分四季到位
  var et_H; periods 1 2 3 4:200; values (log(1.03)) (log(1.09)) (log(1.12)) (log(1.18));
@#if RETALIATE
  var et_F; periods 1 2 3 4:200; values (log(1.03)) (log(1.08)) (log(1.10)) (log(1.13));
@#endif
end;
perfect_foresight_setup(periods=400);
perfect_foresight_solver;

verbatim;
  row = @(v) oo_.endo_simul(strcmp(cellstr(M_.endo_names),v),1:25);
  for v = {'gdp_H','gdp_F','y_H','y_F','c_H','c_F','x_H','x_F','im_H','im_F','rer','pm_H','n_H','n_F'}
    r = row(v{1});  keep.(v{1}) = 100*(r/r(1)-1);
  end
  keep.infl_H = 400*(row('infl_H')-1);  keep.infl_F = 400*(row('infl_F')-1);
  base = row('y_H');  keep.tb_H = 100*row('tb_H')/base(1);
end;
