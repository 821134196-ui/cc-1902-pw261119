// main1d.cpp — 一维算例驱动：静水沙坝 / 漫顶溃决冲刷
#include "solver1d.hpp"
#include <cstdio>
#include <cmath>
#include <vector>
#include <string>
#include <algorithm>
#include <fstream>

using namespace sw1d;

// 高斯型可动沙坝
static double damBed(double x, double xc, double hc, double w) {
    return hc * std::exp(-std::pow((x - xc) / w, 2));
}

static int runStill(int n, int steps) {
    const double L = 40.0;
    phys::Params P;
    Solver S(n, L, P);
    const double level = 0.8;          // 静水位
    auto init = [&](double x, double& h, double& hu, double& b) {
        b = damBed(x, L / 2, 0.5, 2.0);
        h = level - b;
        hu = 0.0;
    };
    S.initialize(init);
    std::vector<double> eta0(n), b0(n);
    for (int c = 0; c < n; ++c) { eta0[c] = S.h()[c + 3] + S.b()[c + 3]; b0[c] = S.b()[c + 3]; }
    double dt0 = 0.05 * S.dx() / std::sqrt(P.g * level); // 固定步长，确定性测试
    for (int k = 0; k < steps; ++k) S.advance(dt0);
    double dEta = 0.0, dB = 0.0, dHu = 0.0;
    for (int c = 0; c < n; ++c) {
        const int i = c + 3;
        dEta = std::max(dEta, std::fabs(S.h()[i] + S.b()[i] - eta0[c]));
        dB   = std::max(dB,   std::fabs(S.b()[i] - b0[c]));
        dHu  = std::max(dHu,  std::fabs(S.hu()[i]));
    }
    auto D = S.diagnose(0, n - 1, 0.0);
    std::printf("[still-1d] N=%d steps=%d t=%.4f  d_eta=%.3e  d_b=%.3e  max|hu|=%.3e"
                "  min_h=%.3e  dV_water(rel)=%.3e\n",
                n, S.steps(), S.time(), dEta, dB, dHu, D.min_h, 0.0);
    S.writeField("results/still_1d_field.csv");
    return (dEta < 1e-12 && dB < 1e-12) ? 0 : 2;
}

static int runBreach(int n) {
    const double L = 40.0, xc = 20.0;
    phys::Params P;
    P.mpm_crit = 0.030;
    P.mpm_A = 8.0;
    Solver S(n, L, P);
    S.setCfl(0.4);
    const double zL = 0.75, zR = 0.45;   // 初始上下游水位（全程湿床）
    auto init = [&](double x, double& h, double& hu, double& b) {
        b = damBed(x, xc, 0.3, 4.0);
        double eta = (x <= xc ? zL : zR);
        h = std::max(P.eps_h, eta - b);
        hu = 0.0;
    };
    S.initialize(init);
    auto D0 = S.diagnose(0, n - 1, xc);
    const int dlo = (int)((xc - 4.0) / (L / n)), dhi = (int)((xc + 4.0) / (L / n));
    const double T = 10.0;
    S.run(T, 2000000, 0.1, "results/breach_curves.csv", dlo, dhi, xc);
    auto D1 = S.diagnose(dlo, dhi, xc);
    double dVw = std::fabs(D1.water_volume - D0.water_volume) / D0.water_volume;
    double dVs = std::fabs(D1.sediment_volume - D0.sediment_volume) /
                 std::max(std::fabs(D0.sediment_volume), 1e-30);
    std::printf("[breach-1d] N=%d steps=%d t=%.3f\n"
                "  water: V0=%.10f V1=%.10f rel_err=%.3e\n"
                "  sediment: V0=%.10f V1=%.10f rel_err=%.3e\n"
                "  crest: %.6f -> %.6f  (eroded %.6f m)  min_h=%.3e\n",
                n, S.steps(), S.time(),
                D0.water_volume, D1.water_volume, dVw,
                D0.sediment_volume, D1.sediment_volume, dVs,
                D0.crest_z, D1.crest_z, D0.crest_z - D1.crest_z, D1.min_h);
    S.writeField("results/breach_1d_field_final.csv");
    // 保存初始场供绘图
    Solver S2(n, L, P);
    S2.initialize(init);
    S2.writeField("results/breach_1d_field_init.csv");
    return (dVw < 1e-9 && dVs < 1e-9 && D1.min_h > 0.0) ? 0 : 2;
}

static int runJump(int n) {
    // Stoker 湿底溃坝：初始水深间断产生向右传播的水激波（水跃），有解析解
    const double L = 40.0, x0 = 20.0, hL = 1.0, hR = 0.25;
    phys::Params P;
    P.mpm_crit = 1e9;                       // 关闭输沙，聚焦水动力学
    Solver S(n, L, P);
    S.setCfl(0.45);
    S.initialize([&](double x, double& h, double& hu, double& b) {
        b = 0.0; h = (x <= x0 ? hL : hR); hu = 0.0;
    });
    // Stoker 解析解（湿底溃坝：左稀疏波 + 右传播水激波）
    // 间断条件：2(sqrt(g hL)-sqrt(g hm)) = (hm-hR) sqrt( (g/2)(1/hm + 1/hR) )
    // 右侧为激波 RH 关系，左侧为稀疏波 Riemann 不变量
    auto stoker = [&](double& hm, double& um, double& S) {
        double lo = hR, hi = hL;
        for (int it = 0; it < 100; ++it) {
            double m = 0.5 * (lo + hi);
            double f = 2.0 * (std::sqrt(P.g * hL) - std::sqrt(P.g * m))
                     - (m - hR) * std::sqrt(0.5 * P.g * (1.0 / m + 1.0 / hR));
            if (f > 0.0) lo = m; else hi = m;
        }
        hm = 0.5 * (lo + hi);
        um = 2.0 * (std::sqrt(P.g * hL) - std::sqrt(P.g * hm));
        S = hm * um / (hm - hR);
    };
    double hm, um, Sth;
    stoker(hm, um, Sth);
    // 运行前需告知激波判据：用激波后流速塌陷识别
    std::ofstream cf("results/jump_curves.csv");
    cf << "time,jump_x_numerical,jump_x_theory\n";
    const double T = 1.5;                   // 激波尚未到达右墙
    double next_out = 0.1, max_err = 0.0;
    while (S.time() < T && S.steps() < 1000000) {
        S.advance();
        if (S.time() >= next_out - 1e-12) {
            // 移动水激波 = 单网格水深向下跳变最大处（稀疏波连续渐变、跳变小，可区分）
            const double dx = L / n;
            double drop_max = 0.0; int drop_c = -1;
            for (int c = (int)(x0 / dx); c < n - 1; ++c) {
                double drop = S.h()[c + 3] - S.h()[c + 4];
                if (drop > drop_max) { drop_max = drop; drop_c = c; }
            }
            double jx = (drop_c >= 0) ? (drop_c + 1.0) * dx : -1.0;
            double jxth = x0 + Sth * S.time();
            cf << S.time() << ',' << jx << ',' << jxth << '\n';
            if (jx > 0.0) max_err = std::max(max_err, std::fabs(jx - jxth));
            next_out += 0.1;
        }
    }
    cf.flush();
    std::printf("[jump-1d] N=%d t=%.3f shock S_theory=%.4f  max|x_num-x_th|=%.4f (dx=%.4f)\n",
                n, S.time(), Sth, max_err, L / n);
    S.writeField("results/jump_1d_field.csv");
    return max_err < 5.0 * (L / n) ? 0 : 2;   // 误差容限 5 个单元
}

int main(int argc, char** argv) {
    std::string cs = argc > 1 ? argv[1] : "all";
    int n = argc > 2 ? std::atoi(argv[2]) : 800;
    int rc = 0;
    if (cs == "still" || cs == "all") rc |= runStill(n > 0 ? n : 400, 1000);
    if (cs == "breach" || cs == "all") rc |= runBreach(n > 0 ? n : 800);
    if (cs == "jump" || cs == "all") rc |= runJump(n > 0 ? n : 600);
    std::printf(rc == 0 ? "RESULT: PASS\n" : "RESULT: FAIL\n");
    return rc;
}
