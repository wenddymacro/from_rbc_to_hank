// ============================================================================
// 《从 RBC 到 HANK：用搭积木的方法学习动态随机一般均衡模型》随书代码 || Code for "From RBC to HANK: Building DSGE Models Block by Block"
// 第 1 章案例 日本“失去的十年” || Chapter 1 case. Japan's lost decade
// 说明：年度频率的完全预见路径，由生产率减速与法定工时缩短推动 || Description: annual perfect-foresight paths driven by slower productivity growth and shorter statutory hours
// 运行：dynare ch01_japan || Run: dynare ch01_japan
// 选项：-DHOURS=1，加入法定工时缩短 || Option: -DHOURS=1, adds the cut in statutory hours
// 结果：画图所用的序列在结构 keep 中 || Results: the plotted series are in the structure keep
// 作者：许文立，澳门城市大学金融学院，wlxu@cityu.edu.mo || Author: Wenli Xu, Faculty of Finance, City University of Macau, wlxu@cityu.edu.mo
// 版本：2026 年 12 月，在 Dynare 7.1 下用 MATLAB R2021a 与 GNU Octave 11 运行通过 || Version: December 2026, run with Dynare 7.1 under MATLAB R2021a and GNU Octave 11
// ============================================================================
// 数量除以劳动年龄人口与效率水平 z = A^(1/(1-alpha)) || Quantities are divided by working-age population and by efficiency z = A^(1/(1-alpha))

var yh ch xh nh kh;     // 去趋势的产出 消费 投资 就业 资本 || detrended output, consumption, investment, employment, capital
varexo gz gn hw;        // 效率与人口的增长因子，每人工时 || growth factors of efficiency and population, hours per worker
@#ifndef HOURS
@#define HOURS = 0
@#endif

parameters alpha beta delta phi chi gy;
alpha = 0.36; beta = 0.976; delta = 0.089; phi = 1; chi = 1; gy = 0.15;

model;
  yh = (kh(-1)/(gz*gn))^alpha*(hw*nh)^(1-alpha);
  kh = (1-delta)*kh(-1)/(gz*gn)+xh;
  (1-gy)*yh = ch+xh;
  1/ch = beta/ch(+1)/gz(+1)*(alpha*yh(+1)*gz(+1)*gn(+1)/kh+1-delta);
  chi*nh^(1+phi) = (1-alpha)*yh/ch;
end;

steady_state_model;
  ky = alpha/(gz/beta-1+delta);                     // 资本产出比 || capital-output ratio
  nh = ((1-alpha)/(chi*(1-gy-ky*(gz*gn-1+delta))))^(1/(1+phi));
  yh = ky^(alpha/(1-alpha))*hw*nh;
  kh = ky*yh*gz*gn;
  xh = kh*(1-(1-delta)/(gz*gn));
  ch = (1-gy)*yh-xh;
end;

initval;                // 1991 年以前的平衡增长路径 || balanced growth before 1991
  gz = exp(0.0436); gn = exp(0.0091); hw = 1;
end;
steady;

endval;                 // 2000 年以后的长期增长 || long-run growth after 2000
  gz = exp(0.0120); gn = exp(-0.0070);
  hw = @{1-0.078*HOURS};
end;
steady;

verbatim;
  % 1992 至 2000 年的实际增长率，由佩恩表计算 || Actual growth rates in 1992-2000, computed from the Penn World Table
  dz = [-0.07 -0.44 0.12 1.69 2.55 0.51 -1.19 0.37 3.23]/100;
  dn = [0.40 0.28 0.15 0.00 -0.11 -0.19 -0.17 -0.28 -0.38]/100;
  gzpath = exp(dz)';  gnpath = exp(dn)';
  % 每人工时，1991 年等于 1 || hours per worker, 1991 = 1
  hwpath = [0.979 0.952 0.947 0.948 0.950 0.936 0.926 0.918 0.922]'.^@{HOURS};
end;

shocks;
  var gz; periods 1:9; values (gzpath);
  var gn; periods 1:9; values (gnpath);
  var hw; periods 1:9; values (hwpath);
end;

perfect_foresight_setup(periods=200);
perfect_foresight_solver;

verbatim;
  path = @(v) oo_.endo_simul(strcmp(cellstr(M_.endo_names),v),1:10);  % 第 1 列是 1991 年 || column 1 is 1991
  y = path('yh');  n = path('nh').*[1 hwpath'];  k = path('kh');
  keep.y = 100*exp([0 cumsum(dz)]).*y/y(1);  keep.n = 100*n/n(1);     % 1991 年等于 100 || 1991 = 100
  growth = exp([0.0436+0.0091 dz+dn]);
  ky = [k(1) k(1:9)]./growth./y;             % 期初资本与产出之比 || beginning-of-year capital over output
  keep.ky = 100*ky/ky(1);
end;
