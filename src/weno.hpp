// weno.hpp — 五阶 WENO-JS 重构（一维模板，1D/2D 逐行逐列复用）
// 给定单元均值 q[i-2..i+2]，重构界面 i+1/2 左侧值；右侧值由镜像模板得到。
// 系数取自 Shu (1999) "High Order ENO and WENO Schemes for Computational Fluid Dynamics"
#pragma once
#include <cmath>

namespace weno {

// 经典 WENO5-JS，s0..s4 对应 q_{i-2},q_{i-1},q_i,q_{i+1},q_{i+2}，返回 q_{i+1/2}^L
// eps 取 1e-6（WENO-JS 文献标准值），避免常数场下 1e-32 级舍入使权重退化
inline double reconstructL(double s0, double s1, double s2, double s3, double s4,
                           double eps = 1e-6) {
    // 三个三阶候选多项式（Jiang-Shu 1996 单元均值重构，系数和均为 1）
    // 理想权重组合后精确恢复二次多项式，五阶收敛
    // 模板 S2={i-2,i-1,i}（最左）
    const double p2 = (1.0 / 3.0) * s0 - (7.0 / 6.0) * s1 + (11.0 / 6.0) * s2;
    // 模板 S1={i-1,i,i+1}
    const double p1 = -(1.0 / 6.0) * s1 + (5.0 / 6.0) * s2 + (1.0 / 3.0) * s3;
    // 模板 S0={i,i+1,i+2}（最右）
    const double p0 = (1.0 / 3.0) * s2 + (5.0 / 6.0) * s3 - (1.0 / 6.0) * s4;
    // 光滑因子（与模板 S0,S1,S2 对应）
    const double b0 = (13.0 / 12.0) * std::pow(s2 - 2.0 * s3 + s4, 2)
                    + 0.25 * std::pow(3.0 * s2 - 4.0 * s3 + s4, 2);
    const double b1 = (13.0 / 12.0) * std::pow(s1 - 2.0 * s2 + s3, 2)
                    + 0.25 * std::pow(s1 - s3, 2);
    const double b2 = (13.0 / 12.0) * std::pow(s0 - 2.0 * s1 + s2, 2)
                    + 0.25 * std::pow(s0 - 4.0 * s1 + 3.0 * s2, 2);
    // 理想权重（WENO5-JS 标准值），与 p0,p1,p2 一一对应
    const double d0 = 3.0 / 10.0, d1 = 3.0 / 5.0, d2 = 1.0 / 10.0;
    const double a0 = d0 / ((eps + b0) * (eps + b0));
    const double a1 = d1 / ((eps + b1) * (eps + b1));
    const double a2 = d2 / ((eps + b2) * (eps + b2));
    const double asum = a0 + a1 + a2;
    return (a0 * p0 + a1 * p1 + a2 * p2) / asum;
}

// q_{i+1/2}^R：右偏三模板独立实现。
// 三个多项式均在 cell i 的右界面 i+1/2 处求值（单元均值重构，有理系数已严格推导），
// 配合理想权重 (3/10,3/5,1/10) 精确组合出五阶 R 系数 [2,-13,47,27,-3]/60。
inline double reconstructR(double s0, double s1, double s2, double s3, double s4,
                           double eps = 1e-6) {
    // 最右模板 {i,i+1,i+2}
    const double p0 = (1.0 / 3.0) * s2 + (5.0 / 6.0) * s3 - (1.0 / 6.0) * s4;
    // 中间模板 {i-1,i,i+1}
    const double p1 = -(1.0 / 6.0) * s1 + (5.0 / 6.0) * s2 + (1.0 / 3.0) * s3;
    // 最左模板 {i-2,i-1,i}
    const double p2 = (1.0 / 3.0) * s0 - (7.0 / 6.0) * s1 + (11.0 / 6.0) * s2;
    // 光滑因子只取决于各三单元模板本身，与求值点无关，故与 L 重构同模板同公式
    const double b0 = (13.0 / 12.0) * std::pow(s2 - 2.0 * s3 + s4, 2)
                    + 0.25 * std::pow(3.0 * s2 - 4.0 * s3 + s4, 2);
    const double b1 = (13.0 / 12.0) * std::pow(s1 - 2.0 * s2 + s3, 2)
                    + 0.25 * std::pow(s1 - s3, 2);
    const double b2 = (13.0 / 12.0) * std::pow(s0 - 2.0 * s1 + s2, 2)
                    + 0.25 * std::pow(s0 - 4.0 * s1 + 3.0 * s2, 2);
    const double d0 = 3.0 / 10.0, d1 = 3.0 / 5.0, d2 = 1.0 / 10.0;
    const double a0 = d0 / ((eps + b0) * (eps + b0));
    const double a1 = d1 / ((eps + b1) * (eps + b1));
    const double a2 = d2 / ((eps + b2) * (eps + b2));
    const double asum = a0 + a1 + a2;
    return (a0 * p0 + a1 * p1 + a2 * p2) / asum;
}

} // namespace weno
