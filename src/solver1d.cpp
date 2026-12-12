// solver1d.cpp — 一维 SWE-Exner 耦合求解器实现
// 方法：有限体积 + WENO5(eta,u) + Audusse 静水重构 + Rusnov 通量 + SSP-RK3
//       Exner 方程算子分裂（MPM 输沙率，迎风格式，子循环保正）
#include "solver1d.hpp"
#include "weno.hpp"
#include <cmath>
#include <fstream>
#include <functional>
#include <algorithm>
#include <stdexcept>
#include <cstdio>

namespace sw1d {

Solver::Solver(int nCell, double L, const phys::Params& P)
    : n_(nCell), L_(L), dx_(L / nCell), P_(P) {
    const int sz = n_ + 2 * G;
    h_.assign(sz, 0.0); hu_.assign(sz, 0.0); b_.assign(sz, 0.0);
    h1_.assign(sz, 0.0); hu1_.assign(sz, 0.0);
    h2_.assign(sz, 0.0); hu2_.assign(sz, 0.0);
    dh_.assign(sz, 0.0); dhu_.assign(sz, 0.0);
}

void Solver::initialize(const std::function<void(double, double&, double&, double&)>& fcn) {
    for (int i = 0; i < n_; ++i) {
        double x = (i + 0.5) * dx_;
        double hh, qq, bb;
        fcn(x, hh, qq, bb);
        h_[G + i] = std::max(hh, P_.eps_h);
        hu_[G + i] = qq;
        b_[G + i] = bb;
    }
    applyBoundary();
}

void Solver::applyBoundary() {
    if (bc_ == TRANSMISSIVE) {
        // 左端：给定超临界入流（h,u 固定，平底 b=0）；右端：零梯度出流
        for (int k = 0; k < G; ++k) {
            const int gl = G - 1 - k;
            b_[gl] = b_[G];
            h_[gl] = in_h_;
            hu_[gl] = in_h_ * in_u_;
            // 右端亚临界出流：强制下游水深，流量由内部外推
            const int gr = G + n_ + k, ir = G + n_ - 1;
            b_[gr] = b_[ir];
            h_[gr] = out_h_;
            hu_[gr] = hu_[ir];
        }
        return;
    }
    // 竖直反射墙：虚单元床面复制最近内部单元（不做几何镜像），
    // 水面 eta 随床面保持恒定，hu 反号 → ghost 区严格静水、边界通量零
    for (int k = 0; k < G; ++k) {
        const int gl = G - 1 - k, il = G;
        b_[gl] = b_[il];
        h_[gl] = std::max(P_.eps_h, (h_[il] + b_[il]) - b_[gl]);
        hu_[gl] = -hu_[il];
        const int gr = G + n_ + k, ir = G + n_ - 1;
        b_[gr] = b_[ir];
        h_[gr] = std::max(P_.eps_h, (h_[ir] + b_[ir]) - b_[gr]);
        hu_[gr] = -hu_[ir];
    }
}

void Solver::faceFlux(double etaL, double uL, double etaR, double uR,
                      double bLcell, double bRcell, double /*hLcell*/, double /*hRcell*/,
                      double& fmass, double& fmom, double& smax) const {
    // Audusse 静水重构：界面处单一床面值
    const double bf = std::max(bLcell, bRcell);
    const double hL = std::max(0.0, etaL - bf);
    const double hR = std::max(0.0, etaR - bf);
    const double qL = hL * uL, qR = hR * uR;
    const double cL = std::sqrt(P_.g * std::max(hL, P_.eps_h));
    const double cR = std::sqrt(P_.g * std::max(hR, P_.eps_h));
    smax = std::max(std::fabs(uL) + cL, std::fabs(uR) + cR);
    fmass = 0.5 * (qL + qR) - 0.5 * smax * (hR - hL);
    const double pL = qL * uL + 0.5 * P_.g * hL * hL;
    const double pR = qR * uR + 0.5 * P_.g * hR * hR;
    fmom = 0.5 * (pL + pR) - 0.5 * smax * (qR - qL);
}

void Solver::computeRHS(const std::vector<double>& h, const std::vector<double>& hu,
                        std::vector<double>& dh, std::vector<double>& dhu) const {
    const int sz = n_ + 2 * G;
    static thread_local std::vector<double> eta, u;
    if ((int)eta.size() != sz) { eta.assign(sz, 0.0); u.assign(sz, 0.0); }
    for (int j = 0; j < sz; ++j) {
        eta[j] = h[j] + b_[j];
        u[j] = hu[j] / std::max(h[j], P_.eps_h);
    }
    // 界面通量与界面水深（下标 f：单元 f-1 与 f 之间）
    const int nf = n_ + 1;
    static thread_local std::vector<double> fm, fp, hLf, hRf, sp;
    if ((int)fm.size() != nf) {
        fm.assign(nf, 0); fp.assign(nf, 0); hLf.assign(nf, 0);
        hRf.assign(nf, 0); sp.assign(nf, 0);
    }
    for (int f = 0; f < nf; ++f) {
        const int i = G + f;          // 界面 i 位于单元 i-1 与 i 之间
        if (bc_ == WALL && (f == 0 || f == n_)) {
            // 竖直墙边界：直接施加墙通量，不依赖虚单元重构
            const int ic = (f == 0 ? i : i - 1);     // 相邻内部单元
            const double hc = h[ic];
            sp[f] = std::sqrt(P_.g * std::max(hc, P_.eps_h));
            fm[f] = 0.0;
            fp[f] = 0.5 * P_.g * hc * hc;            // 墙侧静水压力
            hLf[f] = hc; hRf[f] = hc;                // 源项在墙界面无床面落差
            continue;
        }
        const double bL = b_[i - 1], bR = b_[i];
        const double bf = std::max(bL, bR);
        double etaL, etaR, uL, uR;
        // 近干界面降为一阶分段常量，避免 WENO 在干湿锋处越界
        if (h[i - 1] < P_.dry_tol || h[i] < P_.dry_tol) {
            etaL = eta[i - 1]; etaR = eta[i];
            uL = u[i - 1];     uR = u[i];
        } else {
            // Audusse 静水重构标准做法：分别重构水面 eta 与流速 u
            etaL = weno::reconstructL(eta[i - 3], eta[i - 2], eta[i - 1], eta[i], eta[i + 1]);
            etaR = weno::reconstructR(eta[i - 2], eta[i - 1], eta[i], eta[i + 1], eta[i + 2]);
            uL   = weno::reconstructL(u[i - 3], u[i - 2], u[i - 1], u[i], u[i + 1]);
            uR   = weno::reconstructR(u[i - 2], u[i - 1], u[i], u[i + 1], u[i + 2]);
        }
        hLf[f] = std::max(0.0, etaL - bf);
        hRf[f] = std::max(0.0, etaR - bf);
        faceFlux(etaL, uL, etaR, uR, bL, bR, h[i - 1], h[i], fm[f], fp[f], sp[f]);
    }
    for (int c = 0; c < n_; ++c) {
        const int i = G + c;
        dh[i]  = -(fm[c + 1] - fm[c]) / dx_;
        dhu[i] = -(fp[c + 1] - fp[c]) / dx_
               + 0.5 * P_.g * (hLf[c + 1] * hLf[c + 1] - hRf[c] * hRf[c]) / dx_;
    }
}

double Solver::computeDt() const {
    double smax = 0.0;
    for (int i = G; i <= G + n_; ++i) {
        // 近干薄膜动量已阻尼：用 max(h,h_vel) 评估流速，干湿锋速度有界
        const double hL = h_[i - 1], hR = h_[i];
        const double uL = hu_[i - 1] / std::max(hL, P_.h_vel);
        const double uR = hu_[i]     / std::max(hR, P_.h_vel);
        const double cL = std::sqrt(P_.g * std::max(hL, P_.eps_h));
        const double cR = std::sqrt(P_.g * std::max(hR, P_.eps_h));
        smax = std::max(smax, std::max(std::fabs(uL) + cL, std::fabs(uR) + cR));
    }
    return cfl_ * dx_ / std::max(smax, 1e-30);
}

void Solver::positivity(std::vector<double>& h, std::vector<double>& hu) const {
    // 守恒型正性限幅（Zhang-Shu 思想）：若出现低于地板的水深，不直接抬升（那会注入质量），
    // 而是把全场水深朝域内均值做仿射收缩，令最小值恰好等于地板，单元水量总和严格不变。
    double hmin = 1e300, hsum = 0.0;
    for (int c = 0; c < n_; ++c) {
        const int i = G + c;
        hmin = std::min(hmin, h[i]);
        hsum += h[i];
    }
    const double hmean = hsum / n_;
    if (hmin < P_.eps_h && hmean > P_.eps_h) {
        const double theta = (hmean - P_.eps_h) / (hmean - hmin);
        for (int c = 0; c < n_; ++c) {
            const int i = G + c;
            h[i] = theta * h[i] + (1.0 - theta) * hmean;
        }
    }
    // 近干薄膜动量处理（标准干湿处理）：
    //  · h ≤ dry_tol：直接清空动量；
    //  · dry_tol < h ≤ h_vel：按 h/h_vel 平滑衰减动量，使 u=hu/h 在干湿锋有界，
    //    避免薄层虚假流速压垮时间步。只改 hu 不改 h/b，不影响水/沙体积守恒。
    for (int c = 0; c < n_; ++c) {
        const int i = G + c;
        if (h[i] <= P_.dry_tol) hu[i] = 0.0;
        else if (h[i] <= P_.h_vel) hu[i] *= h[i] / P_.h_vel;
    }
}

void Solver::exnerStep(double dt) {
    // Exner：(1-por) b_t + dQs/dx = 0，迎风格式。
    // 形态截止（morpho_h）+ 自适应水深受限子循环：
    //  · 水深低于 morpho_h 的薄膜在物理上无法起动床沙，将其“冻结”——与之相邻的
    //    界面输沙通量置零，故薄膜既不冲不淤（不会被抽干），也不会因 1/h 发散而
    //    用极小分母压垮全局时间步；
    //  · 仅在形态活跃单元（h>morpho_h）上统计床面变化速率，保证 |db| ≤ frac·h；
    //  · 每个子步按当前场重算通量，同步 h-=db 保持 eta=h+b。
    // 内部活跃区通量散度求和为零、冻结界面通量为零 → 水、沙体积各自严格守恒。
    const double rcp = 1.0 - P_.porosity;
    const double denom = rcp * dx_;
    const double frac = 0.1;                          // 单子步床面变化 ≤ 0.1 当地水深
    static thread_local std::vector<double> qs, Qf;
    if ((int)qs.size() != n_) { qs.assign(n_, 0.0); Qf.assign(n_ + 1, 0.0); }

    // 重算 qs、面通量 Qf；仅统计形态活跃单元，返回 max |dQs/dx| / h
    auto fluxes = [&]() {
        double ratio = 0.0;
        for (int c = 0; c < n_; ++c) {
            const int i = G + c;
            if (h_[i] <= P_.morpho_h) { qs[c] = 0.0; continue; }   // 冻结薄膜
            const double hh = h_[i], uu = hu_[i] / hh;
            const double qmag = phys::sedimentFlux(std::fabs(uu), hh, P_);
            qs[c] = (uu >= 0.0 ? qmag : -qmag);
        }
        Qf[0] = 0.0; Qf[n_] = 0.0;                     // 闭边界无输沙
        for (int f = 1; f < n_; ++f) {
            const int i = G + f;
            // 任一邻域为薄膜/干床则冻结该界面
            if (h_[i - 1] <= P_.morpho_h || h_[i] <= P_.morpho_h) { Qf[f] = 0.0; continue; }
            const double uf = 0.5 * (hu_[i - 1] / h_[i - 1] + hu_[i] / h_[i]);
            Qf[f] = (uf >= 0.0) ? qs[f - 1] : qs[f];
        }
        for (int c = 0; c < n_; ++c) {
            const int i = G + c;
            if (h_[i] > P_.morpho_h) {
                const double r = std::fabs(Qf[c + 1] - Qf[c]) / (denom * h_[i]);
                if (std::isfinite(r)) ratio = std::max(ratio, r);
            }
        }
        return ratio;
    };

    double trem = dt;
    const double t_floor = 1e-12 * dt;
    for (int guard = 0; guard < 200000; ++guard) {
        if (!(trem > t_floor)) break;                  // 剩余时间耗尽（含 NaN 防护）
        const double ratio = fluxes();
        if (!(ratio > 0.0)) break;                     // 无形态输沙，立即退出
        const double dts = std::min(trem, frac / ratio);   // 保证 |db| ≤ frac·h
        for (int c = 0; c < n_; ++c) {
            const int i = G + c;
            const double db = -dts * (Qf[c + 1] - Qf[c]) / denom;
            b_[i] += db;
            h_[i] -= db;                               // 保持 eta=h+b，水体体积守恒
        }
        trem -= dts;
    }
}

void Solver::advance(double fixed_dt) {
    applyBoundary();
    const double dt = fixed_dt > 0.0 ? fixed_dt : computeDt();

    // SSP-RK3：U1 = U + dt L(U)
    computeRHS(h_, hu_, dh_, dhu_);
    for (int c = 0; c < n_; ++c) {
        const int i = G + c;
        h1_[i]  = h_[i]  + dt * dh_[i];
        hu1_[i] = hu_[i] + dt * dhu_[i];
    }
    positivity(h1_, hu1_);

    // U2 = 3/4 U + 1/4(U1 + dt L(U1))
    applyBoundary(); // 虚单元随 h1/hu1 更新（借用主数组交换）
    h_.swap(h1_); hu_.swap(hu1_);
    computeRHS(h_, hu_, dh_, dhu_);
    for (int c = 0; c < n_; ++c) {
        const int i = G + c;
        h2_[i]  = 0.75 * h1_[i]  + 0.25 * (h_[i]  + dt * dh_[i]);
        hu2_[i] = 0.75 * hu1_[i] + 0.25 * (hu_[i] + dt * dhu_[i]);
    }
    positivity(h2_, hu2_);

    // U3 = 1/3 U0 + 2/3(U2 + dt L(U2))；此时 h1_ 仍保存 U0，h_ 保存 U2
    h_.swap(h2_); hu_.swap(hu2_);
    applyBoundary();
    computeRHS(h_, hu_, dh_, dhu_);
    for (int c = 0; c < n_; ++c) {
        const int i = G + c;
        h_[i]  = (1.0 / 3.0) * h1_[i]  + (2.0 / 3.0) * (h_[i]  + dt * dh_[i]);
        hu_[i] = (1.0 / 3.0) * hu1_[i] + (2.0 / 3.0) * (hu_[i] + dt * dhu_[i]);
    }
    positivity(h_, hu_);
    applyBoundary();

    // Exner 算子分裂（床面演化，水深保持不变 → 水体体积不受影响）
    exnerStep(dt);
    applyBoundary();

    t_ += dt;
    ++step_;
}

Diagnostics Solver::diagnose(int dam_lo, int dam_hi, double jump_search_x0) const {
    Diagnostics D;
    double wv = 0.0, sv = 0.0;
    D.min_h = 1e300;
    for (int c = 0; c < n_; ++c) {
        const int i = G + c;
        wv += h_[i] * dx_;
        sv += (1.0 - P_.porosity) * b_[i] * dx_;
        D.max_h = std::max(D.max_h, h_[i]);
        D.min_h = std::min(D.min_h, h_[i]);
        D.max_abs_hu = std::max(D.max_abs_hu, std::fabs(hu_[i]));
    }
    D.water_volume = wv;
    D.sediment_volume = sv;
    // 坝顶高程：原坝顶位置（坝段中心单元）的床面高程，追踪真实冲刷
    const int cc = (std::max(0, dam_lo) + std::min(n_ - 1, dam_hi)) / 2;
    D.crest_z = b_[G + cc];
    // 水跃识别（两种机制）：
    //  (1) Fr 由超临界(>1)转亚临界(<1) 的定常水跃；
    //  (2) 向下的压缩间断（移动水激波，可能全程亚临界）：取单网格水深下降最大处，
    //      稀疏波是连续渐变、单网格跳变小，可与激波区分。
    const int c0 = std::min(n_ - 1, std::max(0, (int)(jump_search_x0 / dx_)));
    bool was_super = false, found_fr = false;
    double drop_max = 0.0; int drop_c = -1;
    for (int c = c0; c < n_; ++c) {
        const int i = G + c;
        const double hh = std::max(h_[i], P_.eps_h);
        const double uu = hu_[i] / hh;
        const double fr = std::fabs(uu) / std::sqrt(P_.g * hh);
        if (fr > 1.0) was_super = true;
        if (was_super && fr < 1.0 && !found_fr) {
            D.jump_x = (c + 0.5) * dx_; found_fr = true;
        }
        if (c + 1 < n_) {
            const double drop = h_[i] - h_[G + c + 1];   // 向下跳变为正
            if (drop > drop_max) { drop_max = drop; drop_c = c; }
        }
    }
    // 没有 Fr 转换时，若存在显著向下间断（> 当地水深 15%），取其位置
    if (!found_fr && drop_c >= 0 && drop_max > 0.15 * h_[G + drop_c])
        D.jump_x = (drop_c + 1.0) * dx_;
    return D;
}

void Solver::writeField(const std::string& csv) const {
    std::ofstream f(csv);
    if (!f) throw std::runtime_error("cannot write " + csv);
    f << "x,h,hu,b,eta,u\n";
    for (int c = 0; c < n_; ++c) {
        const int i = G + c;
        double x = (c + 0.5) * dx_;
        f << x << ',' << h_[i] << ',' << hu_[i] << ',' << b_[i] << ','
          << h_[i] + b_[i] << ',' << hu_[i] / std::max(h_[i], P_.eps_h) << '\n';
    }
}

void Solver::run(double t_end, int max_steps, double out_interval,
                 const std::string& curve_csv, int dam_lo, int dam_hi,
                 double jump_search_x0) {
    std::ofstream cf(curve_csv);
    if (!cf) throw std::runtime_error("cannot write " + curve_csv);
    cf << "time,crest_z,jump_x,water_volume,sediment_volume\n";
    auto record = [&]() {
        Diagnostics D = diagnose(dam_lo, dam_hi, jump_search_x0);
        cf << t_ << ',' << D.crest_z << ',' << D.jump_x << ','
           << D.water_volume << ',' << D.sediment_volume << '\n';
    };
    record();
    double next_out = out_interval;
    while (t_ < t_end - 1e-15 && step_ < max_steps) {
        double dt = computeDt();
        if (t_ + dt > t_end) dt = t_end - t_;
        advance(dt);
        if (t_ >= next_out - 1e-15 || t_ >= t_end - 1e-15) { record(); next_out += out_interval; }
    }
    cf.flush();
}

} // namespace sw1d
