// solver1d.hpp — 一维 SWE-Exner 耦合有限体积求解器
// 状态：h(水深), hu(单宽流量), b(床面高程)，eta=h+b 为自由水面
#pragma once
#include <vector>
#include <string>
#include <functional>
#include "physics.hpp"

namespace sw1d {

struct Diagnostics {
    double water_volume = 0.0;
    double sediment_volume = 0.0;
    double max_h = 0.0, min_h = 0.0;
    double max_abs_hu = 0.0;
    double crest_z = 0.0;     // 坝顶（区域内 b 最大值）
    double jump_x = -1.0;     // 水跃位置（Fr 由超临界转亚临界处）
};

struct Snapshot {
    double t = 0.0;
    Diagnostics diag;
};

class Solver {
public:
    // nCell: 内部单元数; 闭边界（反射墙），域长 L
    Solver(int nCell, double L, const phys::Params& P);

    // 由初始场回调初始化
    void initialize(const std::function<void(double x, double& h, double& hu, double& b)>& fcn);

    void setCfl(double cfl) { cfl_ = cfl; }

    // 边界类型：WALL 反射墙（默认）；TRANSMISSIVE 左端超临界入流、右端出流
    enum BC { WALL, TRANSMISSIVE };
    void setBC(BC bc, double in_h, double in_u, double out_h) {
        bc_ = bc; in_h_ = in_h; in_u_ = in_u; out_h_ = out_h;
    }

    // 推进到 t_end，maxSteps 兜底；每 outInterval 时间记录一条曲线
    void run(double t_end, int max_steps, double out_interval,
             const std::string& curve_csv, int dam_lo, int dam_hi,
             double jump_search_x0);

    // 单步（供测试精确控制步数）
    void advance(double fixed_dt = 0.0);

    Diagnostics diagnose(int dam_lo, int dam_hi, double jump_search_x0) const;
    void writeField(const std::string& csv) const;

    int nCell() const { return n_; }
    double time() const { return t_; }
    int steps() const { return step_; }
    double dx() const { return dx_; }
    const std::vector<double>& h() const { return h_; }
    const std::vector<double>& b() const { return b_; }
    const std::vector<double>& hu() const { return hu_; }

private:
    static constexpr int G = 3; // 单侧虚单元数（WENO5 模板要求）

    void applyBoundary();
    double computeDt() const;
    // 一个完整 RK3 阶段的右端项 L(U)，结果写入 dh/dhu
    void computeRHS(const std::vector<double>& h, const std::vector<double>& hu,
                    std::vector<double>& dh, std::vector<double>& dhu) const;
    // 单界面静水重构 + Rusanov 通量
    void faceFlux(double etaL, double uL, double etaR, double uR,
                  double bLcell, double bRcell, double hLcell, double hRcell,
                  double& fmass, double& fmom, double& smax) const;
    void exnerStep(double dt);
    void positivity(std::vector<double>& h, std::vector<double>& hu) const;

    int n_;
    double L_, dx_, t_ = 0.0, cfl_ = 0.45;
    int step_ = 0;
    phys::Params P_;
    BC bc_ = WALL;
    double in_h_ = 0.0, in_u_ = 0.0, out_h_ = 0.0;

    std::vector<double> h_, hu_, b_;
    // RK 阶段缓冲
    std::vector<double> h1_, hu1_, h2_, hu2_;
    std::vector<double> dh_, dhu_;
};

} // namespace sw1d
