// solver2d.cpp — 二维 SWE-Exner 求解器实现
// 维度分裂：x、y 方向分别做 WENO5(eta,u/v)+静水重构+Rusanov，闭边界墙通量
#include "solver2d.hpp"
#include "weno.hpp"
#include <cmath>
#include <fstream>
#include <algorithm>
#include <stdexcept>

namespace sw2d {

Solver::Solver(int nx, int ny, double Lx, double Ly, const phys::Params& P)
    : nx_(nx), ny_(ny), Lx_(Lx), Ly_(Ly), dx_(Lx / nx), dy_(Ly / ny), P_(P) {
    const int n = (nx_ + 2 * G) * (ny_ + 2 * G);
    h_.assign(n, 0); hu_.assign(n, 0); hv_.assign(n, 0); b_.assign(n, 0);
    h1_.assign(n, 0); hu1_.assign(n, 0); hv1_.assign(n, 0);
    h2_.assign(n, 0); hu2_.assign(n, 0); hv2_.assign(n, 0);
    dh_.assign(n, 0); dhu_.assign(n, 0); dhv_.assign(n, 0);
}

void Solver::initialize(const std::function<void(double, double, double&, double&,
                                                  double&, double&)>& fcn) {
    for (int j = 0; j < ny_; ++j)
        for (int i = 0; i < nx_; ++i) {
            double x = (i + 0.5) * dx_, y = (j + 0.5) * dy_;
            double hh, qx, qy, bb;
            fcn(x, y, hh, qx, qy, bb);
            const int id = idx(G + i, G + j);
            h_[id] = std::max(hh, P_.eps_h);
            hu_[id] = qx; hv_[id] = qy; b_[id] = bb;
        }
    applyBoundary();
}

void Solver::applyBoundary() {
    // 四面竖直反射墙：法向流量反号，切向流量镜像，床面复制最近内部单元
    auto setCell = [&](int ig, int jg, int ii, int jj, bool xwall) {
        const int g = idx(ig, jg), in = idx(ii, jj);
        b_[g] = b_[in];
        h_[g] = std::max(P_.eps_h, (h_[in] + b_[in]) - b_[g]);
        if (xwall) { hu_[g] = -hu_[in]; hv_[g] = hv_[in]; }
        else       { hu_[g] = hu_[in];  hv_[g] = -hv_[in]; }
    };
    for (int j = 0; j < ny_; ++j)
        for (int k = 0; k < G; ++k) {
            setCell(G - 1 - k, G + j, G, G + j, true);             // 西
            setCell(G + nx_ + k, G + j, G + nx_ - 1, G + j, true); // 东
        }
    for (int i = 0; i < nx_; ++i)
        for (int k = 0; k < G; ++k) {
            setCell(G + i, G - 1 - k, G + i, G, false);             // 南
            setCell(G + i, G + ny_ + k, G + i, G + ny_ - 1, false); // 北
        }
    // 四个角：复制最近内角，两个方向流量均反号
    for (int kj = 0; kj < G; ++kj)
        for (int ki = 0; ki < G; ++ki) {
            int sw = idx(G - 1 - ki, G - 1 - kj), in = idx(G, G);
            b_[sw] = b_[in]; h_[sw] = h_[in]; hu_[sw] = -hu_[in]; hv_[sw] = -hv_[in];
            int se = idx(G + nx_ + ki, G - 1 - kj); in = idx(G + nx_ - 1, G);
            b_[se] = b_[in]; h_[se] = h_[in]; hu_[se] = -hu_[in]; hv_[se] = -hv_[in];
            int nw = idx(G - 1 - ki, G + ny_ + kj); in = idx(G, G + ny_ - 1);
            b_[nw] = b_[in]; h_[nw] = h_[in]; hu_[nw] = -hu_[in]; hv_[nw] = -hv_[in];
            int ne = idx(G + nx_ + ki, G + ny_ + kj); in = idx(G + nx_ - 1, G + ny_ - 1);
            b_[ne] = b_[in]; h_[ne] = h_[in]; hu_[ne] = -hu_[in]; hv_[ne] = -hv_[in];
        }
}

// 单方向 Rusanov 通量：vn 法向速度，vt 切向速度
static inline void rusanov2d(double hL, double hR, double vnL, double vnR,
                             double vtL, double vtR, double g, double eps,
                             double& fm, double& fn, double& ft, double& smax) {
    const double cL = std::sqrt(g * std::max(hL, eps));
    const double cR = std::sqrt(g * std::max(hR, eps));
    smax = std::max(std::fabs(vnL) + cL, std::fabs(vnR) + cR);
    const double qnL = hL * vnL, qnR = hR * vnR;
    fm = 0.5 * (qnL + qnR) - 0.5 * smax * (hR - hL);
    const double pnL = qnL * vnL + 0.5 * g * hL * hL;
    const double pnR = qnR * vnR + 0.5 * g * hR * hR;
    fn = 0.5 * (pnL + pnR) - 0.5 * smax * (qnR - qnL);
    const double qtL = hL * vtL, qtR = hR * vtR;
    ft = 0.5 * (qnL * vtL + qnR * vtR) - 0.5 * smax * (qtR - qtL);
}

void Solver::computeRHS(const std::vector<double>& h, const std::vector<double>& hu,
                        const std::vector<double>& hv,
                        std::vector<double>& dh, std::vector<double>& dhu,
                        std::vector<double>& dhv) const {
    const int sx = nx_ + 2 * G, sy = ny_ + 2 * G;
    const int n = sx * sy;
    static thread_local std::vector<double> eta, u, v;
    if ((int)eta.size() != n) { eta.assign(n, 0); u.assign(n, 0); v.assign(n, 0); }
    for (int id = 0; id < n; ++id) {
        eta[id] = h[id] + b_[id];
        const double hh = std::max(h[id], P_.eps_h);
        u[id] = hu[id] / hh; v[id] = hv[id] / hh;
    }
    std::fill(dh.begin(), dh.end(), 0.0);
    std::fill(dhu.begin(), dhu.end(), 0.0);
    std::fill(dhv.begin(), dhv.end(), 0.0);

    // 界面 HR 水深暂存（与 1D 同构），用于逐单元谐平衡源项
    const int nfx = nx_ + 1, nfy = ny_ + 1;
    static thread_local std::vector<double> hxL, hxR, hyL, hyR;
    if ((int)hxL.size() != ny_ * nfx) {
        hxL.assign(ny_ * nfx, 0); hxR.assign(ny_ * nfx, 0);
        hyL.assign(nx_ * nfy, 0); hyR.assign(nx_ * nfy, 0);
    }

    // ---- x 方向界面通量 ----
    for (int j = 0; j < ny_; ++j) {
        for (int f = 0; f <= nx_; ++f) {
            const int iL = G + f - 1, iR = G + f, jj = G + j;
            const int idL = idx(iL, jj), idR = idx(iR, jj);
            double hL, hR, fm, fn, ft, smax;
            if (f == 0 || f == nx_) {
                const int idc = (f == 0 ? idR : idL);   // 相邻内部单元
                const double hc = h[idc];
                hL = hR = hc;
                fm = 0.0; fn = 0.5 * P_.g * hc * hc; ft = 0.0;
                smax = std::sqrt(P_.g * std::max(hc, P_.eps_h));
            } else {
                const double bf = std::max(b_[idL], b_[idR]);
                double etaL, etaR, uL, uR, vL, vR;
                if (h[idL] < P_.dry_tol || h[idR] < P_.dry_tol) {
                    etaL = eta[idL]; etaR = eta[idR];
                    uL = u[idL]; uR = u[idR]; vL = v[idL]; vR = v[idR];
                } else {
                    const int a = idx(iL - 2, jj), c0 = idx(iL - 1, jj),
                              d0 = idx(iL, jj), e = idx(iR, jj), e2 = idx(iR + 1, jj);
                    etaL = weno::reconstructL(eta[a], eta[c0], eta[d0], eta[e], eta[e2]);
                    etaR = weno::reconstructR(eta[c0], eta[d0], eta[e], eta[e2], eta[idx(iR + 2, jj)]);
                    uL = weno::reconstructL(u[a], u[c0], u[d0], u[e], u[e2]);
                    uR = weno::reconstructR(u[c0], u[d0], u[e], u[e2], u[idx(iR + 2, jj)]);
                    vL = weno::reconstructL(v[a], v[c0], v[d0], v[e], v[e2]);
                    vR = weno::reconstructR(v[c0], v[d0], v[e], v[e2], v[idx(iR + 2, jj)]);
                }
                hL = std::max(0.0, etaL - bf);
                hR = std::max(0.0, etaR - bf);
                rusanov2d(hL, hR, uL, uR, vL, vR, P_.g, P_.eps_h, fm, fn, ft, smax);
            }
            const int fc = j * nfx + f;
            hxL[fc] = hL; hxR[fc] = hR;
            dh[idL]  -= fm / dx_; dh[idR]  += fm / dx_;
            dhu[idL] -= fn / dx_; dhu[idR] += fn / dx_;
            dhv[idL] -= ft / dx_; dhv[idR] += ft / dx_;
        }
    }
    // x 方向床面坡度源项（与 1D 同构）：单元 i 东界面左侧水深、西界面右侧水深
    for (int j = 0; j < ny_; ++j) {
        const int jj = G + j;
        for (int i = 0; i < nx_; ++i) {
            const double hEa = hxL[j * nfx + i + 1];   // 东界面 f=i+1 的左侧（本单元）
            const double hWe = hxR[j * nfx + i];       // 西界面 f=i   的右侧（本单元）
            dhu[idx(G + i, jj)] += 0.5 * P_.g * (hEa * hEa - hWe * hWe) / dx_;
        }
    }
    // ---- y 方向界面通量 ----
    for (int i = 0; i < nx_; ++i) {
        for (int f = 0; f <= ny_; ++f) {
            const int jL = G + f - 1, jR = G + f, ii = G + i;
            const int idL = idx(ii, jL), idR = idx(ii, jR);
            double hL, hR, fm, fn, ft, smax;
            if (f == 0 || f == ny_) {
                const int idc = (f == 0 ? idR : idL);
                const double hc = h[idc];
                hL = hR = hc;
                fm = 0.0; fn = 0.5 * P_.g * hc * hc; ft = 0.0;
                smax = std::sqrt(P_.g * std::max(hc, P_.eps_h));
            } else {
                const double bf = std::max(b_[idL], b_[idR]);
                double etaL, etaR, uL, uR, vL, vR;
                if (h[idL] < P_.dry_tol || h[idR] < P_.dry_tol) {
                    etaL = eta[idL]; etaR = eta[idR];
                    uL = u[idL]; uR = u[idR]; vL = v[idL]; vR = v[idR];
                } else {
                    const int a = idx(ii, jL - 2), c0 = idx(ii, jL - 1),
                              d0 = idx(ii, jL), e = idx(ii, jR), e2 = idx(ii, jR + 1);
                    etaL = weno::reconstructL(eta[a], eta[c0], eta[d0], eta[e], eta[e2]);
                    etaR = weno::reconstructR(eta[c0], eta[d0], eta[e], eta[e2], eta[idx(ii, jR + 2)]);
                    uL = weno::reconstructL(u[a], u[c0], u[d0], u[e], u[e2]);
                    uR = weno::reconstructR(u[c0], u[d0], u[e], u[e2], u[idx(ii, jR + 2)]);
                    vL = weno::reconstructL(v[a], v[c0], v[d0], v[e], v[e2]);
                    vR = weno::reconstructR(v[c0], v[d0], v[e], v[e2], v[idx(ii, jR + 2)]);
                }
                hL = std::max(0.0, etaL - bf);
                hR = std::max(0.0, etaR - bf);
                rusanov2d(hL, hR, vL, vR, uL, uR, P_.g, P_.eps_h, fm, fn, ft, smax);
            }
            const int fc = i * nfy + f;
            hyL[fc] = hL; hyR[fc] = hR;
            dh[idL]  -= fm / dy_; dh[idR]  += fm / dy_;
            dhv[idL] -= fn / dy_; dhv[idR] += fn / dy_;
            dhu[idL] -= ft / dy_; dhu[idR] += ft / dy_;
        }
    }
    // y 方向床面坡度源项：单元 j 北界面左侧水深、南界面右侧水深
    for (int i = 0; i < nx_; ++i) {
        const int ii = G + i;
        for (int j = 0; j < ny_; ++j) {
            const double hNo = hyL[i * nfy + j + 1];   // 北界面 f=j+1 的左侧（本单元）
            const double hSo = hyR[i * nfy + j];       // 南界面 f=j   的右侧（本单元）
            dhv[idx(ii, G + j)] += 0.5 * P_.g * (hNo * hNo - hSo * hSo) / dy_;
        }
    }
}

double Solver::computeDt() const {
    double smax = 0.0;
    for (int j = 0; j < ny_; ++j)
        for (int i = 0; i < nx_; ++i) {
            const int id = idx(G + i, G + j);
            const double hh = h_[id];
            const double c = std::sqrt(P_.g * std::max(hh, P_.eps_h));
            // 近干薄膜动量已阻尼：用 max(h,h_vel) 评估流速，干湿锋速度有界
            const double hv_eff = std::max(hh, P_.h_vel);
            smax = std::max(smax, std::fabs(hu_[id]) / hv_eff + c);
            smax = std::max(smax, std::fabs(hv_[id]) / hv_eff + c);
        }
    return cfl_ / (smax / dx_ + smax / dy_ + 1e-30);
}

void Solver::positivity(std::vector<double>& h, std::vector<double>& hu,
                        std::vector<double>& hv) const {
    // 守恒型正性限幅（Zhang-Shu 思想）：把全场水深朝域内均值仿射收缩至地板，
    // 总水量严格不变，绝不靠抬升单元注入质量。
    const int nc = nx_ * ny_;
    double hmin = 1e300, hsum = 0.0;
    for (int j = 0; j < ny_; ++j)
        for (int i = 0; i < nx_; ++i) {
            const double hh = h[idx(G + i, G + j)];
            hmin = std::min(hmin, hh); hsum += hh;
        }
    const double hmean = hsum / nc;
    if (hmin < P_.eps_h && hmean > P_.eps_h) {
        const double theta = (hmean - P_.eps_h) / (hmean - hmin);
        for (int j = 0; j < ny_; ++j)
            for (int i = 0; i < nx_; ++i) {
                const int id = idx(G + i, G + j);
                h[id] = theta * h[id] + (1.0 - theta) * hmean;
            }
    }
    // 近干薄膜动量处理（标准干湿处理）：h ≤ dry_tol 清空；dry_tol < h ≤ h_vel
    // 按 h/h_vel 平滑衰减，使干湿锋 u=hu/h 有界。只改动量不改 h/b，不影响体积守恒。
    for (int j = 0; j < ny_; ++j)
        for (int i = 0; i < nx_; ++i) {
            const int id = idx(G + i, G + j);
            if (h[id] <= P_.dry_tol) { hu[id] = 0.0; hv[id] = 0.0; }
            else if (h[id] <= P_.h_vel) {
                const double damp = h[id] / P_.h_vel;
                hu[id] *= damp; hv[id] *= damp;
            }
        }
}

void Solver::exnerStep(double dt) {
    // 二维 Exner：(1-por) b_t + dQsx/dx + dQsy/dy = 0，迎风面通量，闭边界零通量。
    // 形态截止（morpho_h）+ 自适应水深受限子循环（与 1D 同构）：
    //  · h ≤ morpho_h 的薄膜冻结——相邻界面输沙通量置零，既不冲不淤（不被抽干），
    //    也不以 1/h 小分母压垮全局时间步；
    //  · 仅在形态活跃单元统计床面变化速率，保证 |db| ≤ frac·h；每子步重算通量，
    //    同步 h-=db 保持 eta=h+b。内部界面散度求和为零、冻结界面为零 → 水/沙严格守恒。
    const int nc = nx_ * ny_;
    const double rcp = 1.0 - P_.porosity;
    const double frac = 0.1;
    static thread_local std::vector<double> qsx, qsy, Qfx, Qfy, db;
    if ((int)qsx.size() != nc) {
        qsx.assign(nc, 0); qsy.assign(nc, 0);
        Qfx.assign(ny_ * (nx_ + 1), 0); Qfy.assign(nx_ * (ny_ + 1), 0);
        db.assign(nc, 0);
    }
    auto fluxes = [&]() {
        double ratio = 0.0;
        for (int j = 0; j < ny_; ++j)
            for (int i = 0; i < nx_; ++i) {
                const int id = idx(G + i, G + j), c = i + nx_ * j;
                if (h_[id] <= P_.morpho_h) { qsx[c] = 0.0; qsy[c] = 0.0; continue; } // 冻结薄膜
                const double hh = h_[id];
                const double sp = std::hypot(hu_[id], hv_[id]) / hh;
                const double qmag = phys::sedimentFlux(sp, hh, P_);
                const double inv = qmag / (sp * hh + P_.eps_h);     // = qmag/|Q|
                qsx[c] = inv * hu_[id];
                qsy[c] = inv * hv_[id];
            }
        std::fill(db.begin(), db.end(), 0.0);
        // x 方向迎风面通量并累积分散度
        for (int j = 0; j < ny_; ++j) {
            for (int f = 0; f <= nx_; ++f) {
                double q = 0.0;                                   // 墙界面零通量
                if (f > 0 && f < nx_) {
                    const int cL = f - 1 + nx_ * j, cR = f + nx_ * j;
                    const int idL = idx(G + f - 1, G + j), idR = idx(G + f, G + j);
                    if (h_[idL] > P_.morpho_h && h_[idR] > P_.morpho_h) {
                        const double uf = 0.5 * (hu_[idL] / h_[idL] + hu_[idR] / h_[idR]);
                        q = uf >= 0.0 ? qsx[cL] : qsx[cR];
                    }
                }
                Qfx[j * (nx_ + 1) + f] = q;
                if (f > 0) db[f - 1 + nx_ * j] -= q / (rcp * dx_);
                if (f < nx_) db[f + nx_ * j] += q / (rcp * dx_);
            }
        }
        // y 方向迎风面通量并累积分散度
        for (int i = 0; i < nx_; ++i) {
            for (int f = 0; f <= ny_; ++f) {
                double q = 0.0;
                if (f > 0 && f < ny_) {
                    const int cL = i + nx_ * (f - 1), cR = i + nx_ * f;
                    const int idL = idx(G + i, G + f - 1), idR = idx(G + i, G + f);
                    if (h_[idL] > P_.morpho_h && h_[idR] > P_.morpho_h) {
                        const double vf = 0.5 * (hv_[idL] / h_[idL] + hv_[idR] / h_[idR]);
                        q = vf >= 0.0 ? qsy[cL] : qsy[cR];
                    }
                }
                Qfy[i * (ny_ + 1) + f] = q;
                if (f > 0) db[i + nx_ * (f - 1)] -= q / (rcp * dy_);
                if (f < ny_) db[i + nx_ * f] += q / (rcp * dy_);
            }
        }
        for (int c = 0; c < nc; ++c) {
            const int id = idx(G + (c % nx_), G + (c / nx_));
            if (h_[id] > P_.morpho_h) {
                const double r = std::fabs(db[c]) / h_[id];
                if (std::isfinite(r)) ratio = std::max(ratio, r);
            }
        }
        return ratio;
    };

    double trem = dt;
    const double t_floor = 1e-12 * dt;
    for (int guard = 0; guard < 200000; ++guard) {
        if (!(trem > t_floor)) break;                      // NaN/剩余时间防护
        const double ratio = fluxes();
        if (!(ratio > 0.0)) break;                         // 无形态输沙
        const double dts = std::min(trem, frac / ratio);   // |db| ≤ frac·h
        for (int j = 0; j < ny_; ++j)
            for (int i = 0; i < nx_; ++i) {
                const int id = idx(G + i, G + j), c = i + nx_ * j;
                // db[c] 已累加 Exner 床面变化率 (Qwest-Qeast)/denom（含源项负号），
                // 直接乘 dts，不可再取负——否则符号反转成反扩散，激发棋盘振荡。
                const double dbv = dts * db[c];            // b_t = -div Qs/(1-por)
                b_[id] += dbv;
                h_[id] -= dbv;                              // 保持 eta=h+b
            }
        trem -= dts;
    }
}

void Solver::advance(double fixed_dt) {
    applyBoundary();
    const double dt = fixed_dt > 0.0 ? fixed_dt : computeDt();

    computeRHS(h_, hu_, hv_, dh_, dhu_, dhv_);
    for (int j = 0; j < ny_; ++j)
        for (int i = 0; i < nx_; ++i) {
            const int id = idx(G + i, G + j);
            h1_[id]  = h_[id]  + dt * dh_[id];
            hu1_[id] = hu_[id] + dt * dhu_[id];
            hv1_[id] = hv_[id] + dt * dhv_[id];
        }
    positivity(h1_, hu1_, hv1_);

    h_.swap(h1_); hu_.swap(hu1_); hv_.swap(hv1_);
    applyBoundary();
    computeRHS(h_, hu_, hv_, dh_, dhu_, dhv_);
    for (int j = 0; j < ny_; ++j)
        for (int i = 0; i < nx_; ++i) {
            const int id = idx(G + i, G + j);
            h2_[id]  = 0.75 * h1_[id]  + 0.25 * (h_[id]  + dt * dh_[id]);
            hu2_[id] = 0.75 * hu1_[id] + 0.25 * (hu_[id] + dt * dhu_[id]);
            hv2_[id] = 0.75 * hv1_[id] + 0.25 * (hv_[id] + dt * dhv_[id]);
        }
    positivity(h2_, hu2_, hv2_);

    h_.swap(h2_); hu_.swap(hu2_); hv_.swap(hv2_);
    applyBoundary();
    computeRHS(h_, hu_, hv_, dh_, dhu_, dhv_);
    for (int j = 0; j < ny_; ++j)
        for (int i = 0; i < nx_; ++i) {
            const int id = idx(G + i, G + j);
            h_[id]  = (1.0 / 3.0) * h1_[id]  + (2.0 / 3.0) * (h_[id]  + dt * dh_[id]);
            hu_[id] = (1.0 / 3.0) * hu1_[id] + (2.0 / 3.0) * (hu_[id] + dt * dhu_[id]);
            hv_[id] = (1.0 / 3.0) * hv1_[id] + (2.0 / 3.0) * (hv_[id] + dt * dhv_[id]);
        }
    positivity(h_, hu_, hv_);
    applyBoundary();

    exnerStep(dt);
    applyBoundary();
    t_ += dt;
    ++step_;
}

Diagnostics Solver::diagnose(int ilo, int ihi, int jlo, int jhi) const {
    Diagnostics D;
    double wv = 0.0, sv = 0.0;
    const double cell = dx_ * dy_;
    for (int j = 0; j < ny_; ++j)
        for (int i = 0; i < nx_; ++i) {
            const int id = idx(G + i, G + j);
            wv += h_[id] * cell;
            sv += (1.0 - P_.porosity) * b_[id] * cell;
            D.min_h = std::min(D.min_h, h_[id]);
            D.max_h = std::max(D.max_h, h_[id]);
        }
    D.water_volume = wv;
    D.sediment_volume = sv;
    // 坝顶高程：原坝顶（窗口中心单元所在的中心行）床面高程，追踪真实冲刷，
    // 而非窗口内 b 的最大值（那会追踪下游淤积）。
    const int ic = (std::max(0, ilo) + std::min(nx_ - 1, ihi)) / 2;
    const int jc = (std::max(0, jlo) + std::min(ny_ - 1, jhi)) / 2;
    D.crest_z = b_[idx(G + ic, G + jc)];
    return D;
}

void Solver::run(double t_end, int max_steps, double out_interval,
                 const std::string& curve_csv, int dam_ilo, int dam_ihi,
                 int dam_jlo, int dam_jhi) {
    std::ofstream cf(curve_csv);
    if (!cf) throw std::runtime_error("cannot write " + curve_csv);
    cf << "time,crest_z,water_volume,sediment_volume,min_h\n";
    auto record = [&]() {
        Diagnostics D = diagnose(dam_ilo, dam_ihi, dam_jlo, dam_jhi);
        cf << t_ << ',' << D.crest_z << ',' << D.water_volume << ','
           << D.sediment_volume << ',' << D.min_h << '\n';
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

} // namespace sw2d
