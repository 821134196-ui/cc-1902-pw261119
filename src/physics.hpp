// physics.hpp — 物理参数与输沙模型（Meyer-Peter–Müller 型）
#pragma once
#include <cmath>

namespace phys {

struct Params {
    double g = 9.81;          // 重力加速度 m/s^2
    double porosity = 0.4;    // 床沙孔隙率
    double mpm_crit = 0.047;  // MPM 临界 Shields 数
    double mpm_A = 8.0;       // MPM 系数 qs* = A (theta - thetac)^(3/2)
    double dry_tol = 1e-6;    // 近干判据（m）：水深低于此值视为干床
    double morpho_h = 0.03;   // 形态输沙截止水深（m）：低于此值输沙率平滑归零，
                              // 抑制薄层中 theta~1/h 导致的输沙率发散与棋盘振荡
    double h_vel = 1e-3;      // 流速评估/动量阻尼水深（m）：更薄的薄膜按 h/h_vel
                              // 平滑衰减动量，使干湿锋处 u=hu/h 有界、时间步不崩溃
    double eps_h = 1e-12;     // 安全水深，防除零与负水深
};

// 无量纲剪应力（Shields 参数），这里采用基于流速的简化形式
// theta = u^2 / (g (s-1) d50)，常数折入 mpm_A 后直接以 u^2/g 驱动
// qs = mpm_A * (max(|u|,0)^2/g 折算) ... 具体见 sedimentFlux
inline double shieldsTheta(double u, double h, const Params& P) {
    // 等效 Shields 数：把粒径/密度常数吸收进系数，保留临界阈值结构
    const double hh = std::max(h, P.eps_h);
    return u * u / (P.g * hh);
}

// 单宽体积输沙率的标量大小（实体沙方，不含孔隙）；方向由调用处流速矢量决定
inline double sedimentFlux(double speed, double h, const Params& P) {
    double theta = shieldsTheta(speed, h, P);
    double excess = theta - P.mpm_crit;
    if (excess <= 0.0) return 0.0;
    return P.mpm_A * std::pow(excess, 1.5);
}

} // namespace phys
