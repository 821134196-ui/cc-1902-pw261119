// main2d.cpp — 二维算例驱动
//  still   : 静水高斯沙坝，1000 步后水面/床面扰动 < 1e-12
//  drydam  : 干底溃坝（含真干单元），供 AddressSanitizer 验证
//  breach  : 二维漫顶冲刷，水/沙体积各自守恒
//  mem     : 80 万单元 RSS 峰值测试
#include "solver2d.hpp"
#include <cstdio>
#include <cmath>
#include <vector>
#include <string>
#include <fstream>
#include <sys/resource.h>

using namespace sw2d;

static double gaussBed(double x, double y, double xc, double yc, double hc, double w) {
    double r2 = std::pow((x - xc) / w, 2) + std::pow((y - yc) / w, 2);
    return hc * std::exp(-r2);
}

static long peakRssKb() {
    struct rusage ru;
    getrusage(RUSAGE_SELF, &ru);
    return ru.ru_maxrss; // Linux: KB
}

static int runStill(int nx, int ny, int steps) {
    const double Lx = 40.0, Ly = 20.0;
    phys::Params P;
    Solver S(nx, ny, Lx, Ly, P);
    const double level = 0.8;
    auto init = [&](double x, double y, double& h, double& hu, double& hv, double& b) {
        b = gaussBed(x, y, Lx / 2, Ly / 2, 0.5, 3.0);
        h = level - b; hu = hv = 0.0;
    };
    S.initialize(init);
    const int n = nx * ny;
    std::vector<double> eta0(n), b0(n);
    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i) {
            int id = (i + 3) + (nx + 6) * (j + 3), c = i + nx * j;
            eta0[c] = S.h()[id] + S.b()[id];
            b0[c] = S.b()[id];
        }
    double dt = 0.05 * std::min(Lx / nx, Ly / ny) / std::sqrt(P.g * level);
    for (int k = 0; k < steps; ++k) S.advance(dt);
    double dEta = 0.0, dB = 0.0, dQ = 0.0, minH = 1e300;
    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i) {
            int id = (i + 3) + (nx + 6) * (j + 3), c = i + nx * j;
            dEta = std::max(dEta, std::fabs(S.h()[id] + S.b()[id] - eta0[c]));
            dB   = std::max(dB,   std::fabs(S.b()[id] - b0[c]));
            dQ   = std::max(dQ, std::max(std::fabs(S.hu()[id]), std::fabs(S.hv()[id])));
            minH = std::min(minH, S.h()[id]);
        }
    std::printf("[still-2d] N=%dx%d steps=%d t=%.4f d_eta=%.3e d_b=%.3e max|Q|=%.3e min_h=%.3e\n",
                nx, ny, S.steps(), S.time(), dEta, dB, dQ, minH);
    return (dEta < 1e-12 && dB < 1e-12) ? 0 : 2;
}

// 干底溃坝：左半有水右半完全干涸，含真实干单元与干湿锋
static int runDryDam(int nx, int ny) {
    const double Lx = 40.0, Ly = 10.0;
    phys::Params P;
    P.dry_tol = 1e-6;
    Solver S(nx, ny, Lx, Ly, P);
    S.setCfl(0.35);
    int negCount = 0;
    auto init = [&](double x, double /*y*/, double& h, double& hu, double& hv, double& b) {
        b = 0.0;
        h = (x < 10.0 ? 1.0 : 0.0);   // 右半真干
        hu = hv = 0.0;
    };
    S.initialize(init);
    const double T = 3.0;
    while (S.time() < T && S.steps() < 500000) {
        S.advance();
        for (int j = 0; j < ny; ++j)
            for (int i = 0; i < nx; ++i) {
                int id = (i + 3) + (nx + 6) * (j + 3);
                if (S.h()[id] < 0.0) ++negCount;
            }
    }
    double minH = 1e300, maxH = 0.0;
    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i) {
            int id = (i + 3) + (nx + 6) * (j + 3);
            minH = std::min(minH, S.h()[id]);
            maxH = std::max(maxH, S.h()[id]);
        }
    std::printf("[drydam-2d] N=%dx%d steps=%d t=%.3f min_h=%.3e max_h=%.3f neg_cells=%d\n",
                nx, ny, S.steps(), S.time(), minH, maxH, negCount);
    return (negCount == 0 && minH >= 0.0) ? 0 : 2;
}

static int runBreach(int nx, int ny) {
    const double Lx = 40.0, Ly = 20.0, xc = 20.0, yc = 10.0;
    phys::Params P;
    P.mpm_crit = 0.030;
    P.mpm_A = 8.0;
    Solver S(nx, ny, Lx, Ly, P);
    S.setCfl(0.4);
    const double zL = 0.75, zR = 0.45;   // 全程湿床（尾水位高于坝脚）
    auto init = [&](double x, double y, double& h, double& hu, double& hv, double& b) {
        b = gaussBed(x, y, xc, yc, 0.3, 4.0);
        double eta = (x <= xc ? zL : zR);
        h = std::max(P.eps_h, eta - b);
        hu = hv = 0.0;
    };
    S.initialize(init);
    int ilo = (int)((xc - 5) / (Lx / nx)), ihi = (int)((xc + 5) / (Lx / nx));
    int jlo = (int)((yc - 5) / (Ly / ny)), jhi = (int)((yc + 5) / (Ly / ny));
    auto D0 = S.diagnose(ilo, ihi, jlo, jhi);
    S.run(10.0, 2000000, 0.2, "results/breach2d_curves.csv", ilo, ihi, jlo, jhi);
    auto D1 = S.diagnose(ilo, ihi, jlo, jhi);
    double dVw = std::fabs(D1.water_volume - D0.water_volume) / D0.water_volume;
    double dVs = std::fabs(D1.sediment_volume - D0.sediment_volume) /
                 std::max(std::fabs(D0.sediment_volume), 1e-30);
    std::printf("[breach-2d] N=%dx%d steps=%d t=%.3f\n"
                "  water rel_err=%.3e  sediment rel_err=%.3e  crest %.6f->%.6f min_h=%.3e\n",
                nx, ny, S.steps(), S.time(), dVw, dVs, D0.crest_z, D1.crest_z, D1.min_h);
    return (dVw < 1e-9 && dVs < 1e-9) ? 0 : 2;
}

static int runMem(int target) {
    // 选择接近 target 单元、网格规整的分辨率
    int nx = target, ny = 1;
    if (target > 1) {
        int root = (int)std::round(std::sqrt((double)target));
        nx = root; ny = root;
        while (nx * ny > target) --nx;
    }
    long rss0 = peakRssKb();
    phys::Params P;
    Solver S(nx, ny, 100.0, 100.0, P);
    S.initialize([&](double x, double y, double& h, double& hu, double& hv, double& b) {
        b = 0.2 * std::exp(-(x * x + y * y));
        h = 1.0; hu = hv = 0.0;
    });
    for (int k = 0; k < 5; ++k) S.advance();
    long rss = peakRssKb();
    long mib = (rss - rss0) / 1024;
    std::printf("[mem] cells=%d (%dx%d) peak RSS delta=%ld MiB (total %ld MiB)\n",
                nx * ny, nx, ny, mib, rss / 1024);
    return mib <= 200 ? 0 : 2;
}

int main(int argc, char** argv) {
    std::string cs = argc > 1 ? argv[1] : "all";
    int rc = 0;
    if (cs == "still")       rc = runStill(200, 100, 1000);
    else if (cs == "drydam") rc = runDryDam(160, 40);
    else if (cs == "breach") rc = runBreach(200, 100);
    else if (cs == "mem")    rc = runMem(argc > 2 ? std::atoi(argv[2]) : 800000);
    else {
        rc |= runStill(200, 100, 1000);
        rc |= runDryDam(160, 40);
        rc |= runBreach(200, 100);
        rc |= runMem(800000);
    }
    std::printf(rc == 0 ? "RESULT: PASS\n" : "RESULT: FAIL\n");
    return rc;
}
