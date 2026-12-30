// ============================================================================
// 《从 RBC 到 HANK：用搭积木的方法学习动态随机一般均衡模型》随书代码 || Code for "From RBC to HANK: Building DSGE Models Block by Block"
// 附录 C 大冲击下的 Calvo 与 Rotemberg || Appendix C. Calvo and Rotemberg after a large shock
// 说明：利率规则一次性大幅偏离后的完全预见路径，保留全部非线性 || Description: perfect-foresight paths after a large one-off deviation from the interest-rate rule, fully non-linear
// 运行：dynare alt_largeshock || Run: dynare alt_largeshock
// 选项：-DROTEMBERG=0，改用第 4 章的 Calvo 模型 || Option: -DROTEMBERG=0, uses the Calvo model of Chapter 4
// 选项：-DSIZE=0.02，偏离的大小与方向 || Option: -DSIZE=0.02, size and sign of the deviation
// 需要同一文件夹中的 alt_rotemberg.mod、ch04_wages.mod || Needs in the same folder: alt_rotemberg.mod, ch04_wages.mod
// 结果：画图所用的序列在结构 keep 中 || Results: the plotted series are in the structure keep
// 作者：许文立，澳门城市大学金融学院，wlxu@cityu.edu.mo || Author: Wenli Xu, Faculty of Finance, City University of Macau, wlxu@cityu.edu.mo
// 版本：2026 年 12 月，在 Dynare 7.1 下用 MATLAB R2021a 与 GNU Octave 11 运行通过 || Version: December 2026, run with Dynare 7.1 under MATLAB R2021a and GNU Octave 11
// ============================================================================
@#define CASE = 1
@#ifndef ROTEMBERG
@#define ROTEMBERG = 1    // 1：调价成本；0：第 4 章的 Calvo 模型 || 1: adjustment costs; 0: the Calvo model of Chapter 4
@#endif
@#ifndef SIZE
@#define SIZE = -0.02     // 利率规则的一次性偏离，季度 || one-off deviation from the interest-rate rule, quarterly
@#endif
@#if ROTEMBERG
@#include "alt_rotemberg.mod"
@#else
@#include "ch04_wages.mod"
@#endif

shocks;
  var er; periods 1; values (@{SIZE});
end;
perfect_foresight_setup(periods=200);
perfect_foresight_solver(noprint);

verbatim;
  at = @(v) strcmp(cellstr(M_.endo_names),v);  path = @(v) oo_.endo_simul(at(v),2:41);
  for v = {'y','c','n'}, keep.(v{1}) = 100*(path(v{1})/oo_.steady_state(at(v{1}))-1); end
  keep.infl = 400*(path('infl')-1);  keep.rn = 400*(path('rn')-1/beta);
end;
