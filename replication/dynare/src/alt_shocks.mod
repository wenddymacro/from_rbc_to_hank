// ============================================================================
// 《从 RBC 到 HANK：用搭积木的方法学习动态随机一般均衡模型》随书代码 || Code for "From RBC to HANK: Building DSGE Models Block by Block"
// 附录 各替换文件共用的冲击与求解命令 || Appendices. Shocks and solution commands shared by the replacement files
// 说明：五种冲击的标准差与一阶近似求解；由其他文件调用，不单独运行 || Description: standard deviations of five shocks and a first-order solution; called by other files, not run on its own
// 作者：许文立，澳门城市大学金融学院，wlxu@cityu.edu.mo || Author: Wenli Xu, Faculty of Finance, City University of Macau, wlxu@cityu.edu.mo
// 版本：2026 年 12 月，在 Dynare 7.1 下用 MATLAB R2021a 与 GNU Octave 11 运行通过 || Version: December 2026, run with Dynare 7.1 under MATLAB R2021a and GNU Octave 11
// ============================================================================
shocks;
  var ea; stderr 0.007;
  var eg; stderr 0.01;
  var ei; stderr 0.01;
  var ez; stderr 0.01;
  var er; stderr 0.0025;
end;

stoch_simul(order=1, irf=40, noprint, nograph);
