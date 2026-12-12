// solver2d.hpp — 二维 SWE-Exner 耦合有限体积求解器（维度分裂，WENO5+HR+Rusanov）
// 状态：h, hu(x流量), hv(y流量), b；eta=h+b
#pragma once
#include <vector>
#include <string>
#include <functional>
#include "physics.hpp"

namespace sw2d {

struct Diagnostics {
    double water_volume = 0.0;
    double sediment_volume = 0.0;
    double min_h = 1.0e300, max_h = 0.0;
    double crest_z = 0.0;
};

class Solver {
public:
    Solver(int nx, int ny, double Lx, double Ly, const phys::Params& P);

    void initialize(const std::function<void(double x, double y,
                                             double& h, double& hu, double& hv, double& b)>& fcn);
    void setCfl(double cfl) { cfl_ = cfl; }

    void advance(double fixed_dt = 0.0);
    double computeDt() const;
    void run(double t_end, int max_steps, double out_interval,
             const std::string& curve_csv, int dam_ilo, int dam_ihi,
             int dam_jlo, int dam_jhi);

    Diagnostics diagnose(int ilo, int ihi, int jlo, int jhi) const;

    int nx() const { return nx_; }
    int ny() const { return ny_; }
    double time() const { return t_; }
    int steps() const { return step_; }
    const std::vector<double>& h() const { return h_; }
    const std::vector<double>& b() const { return b_; }
    const std::vector<double>& hu() const { return hu_; }
    const std::vector<double>& hv() const { return hv_; }

private:
    static constexpr int G = 3;
    inline int idx(int i, int j) const { return i + (nx_ + 2 * G) * j; }

    void applyBoundary();
    // dir=0:x 方向界面通量, dir=1:y 方向；结果累加到 dh/dhu/dhv
    void computeRHS(const std::vector<double>& h, const std::vector<double>& hu,
                    const std::vector<double>& hv,
                    std::vector<double>& dh, std::vector<double>& dhu,
                    std::vector<double>& dhv) const;
    void exnerStep(double dt);
    void positivity(std::vector<double>& h, std::vector<double>& hu,
                    std::vector<double>& hv) const;

    int nx_, ny_;
    double Lx_, Ly_, dx_, dy_, t_ = 0.0, cfl_ = 0.4;
    int step_ = 0;
    phys::Params P_;

    std::vector<double> h_, hu_, hv_, b_;
    std::vector<double> h1_, hu1_, hv1_, h2_, hu2_, hv2_;
    std::vector<double> dh_, dhu_, dhv_;
};

} // namespace sw2d
