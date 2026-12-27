// fdtd_abs3d.cpp — Independent C++17 OpenMP full-vector 3D Yee Maxwell FDTD
// with exact 2x2 Crank-Nicolson ADE-Drude dispersion, Ohmic conductivity
// (uniform or grain-only heterogeneous), PEC spheres, physical-unit slab
// geometry, embedded point dipole in a documented air void, and machine-
// precision discrete Poynting + Joule/ADE + stored energy conservation.
//
// Units: c = 1, eps0 = 1, mu0 = 1, lambda0 = 1 (so omega0 = 2*pi, T0 = 1).
// Periodic BCs in x, y; passive impedance-matched absorbing sponge in z.
//
// Compile: g++ -O3 -std=c++17 -fopenmp fdtd_abs3d.cpp -o fdtd_abs3d

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

static constexpr double PI = 3.14159265358979323846;

struct Params {
    std::string mode = "dielectric";   // vacuum | dielectric | pec | drude_ag | uniform_check
    std::string loss_mode = "none";    // none | uniform | grain_only | drude
    std::string excite = "internal";   // internal | external
    double Lx = 6.0;
    double Ly = 6.0;
    double Lz_slab = 2.0;
    double L_pad = 1.2;                // pure background outside each slab face before sponge
    double L_sp = 1.2;                 // absorbing sponge thickness on each z side
    double z_mon_offset = 0.5;         // monitor distance outside each nominal slab face
    double z_src_int = 0.5;            // internal dipole depth inside slab (from z=0)
    double z_src_ext = -0.35;          // external dipole position outside slab
    double z_det_from_back = 0.4;      // internal detection slice distance from z=Lz_slab
    double r_sphere = 0.153846153846;  // 100 nm / 650 nm = 2/13
    double r_void = 0.22;              // air exclusion radius around embedded dipole
    double f_fill = 0.35;              // target sphere volume fraction (overlapping Poisson)
    double n_grain = 3.0;              // eps_inf = n_grain^2 for dielectric
    double sigma_loss = 0.0;           // Ohmic conductivity (uniform or grain_only)
    double gamma_u = 0.0;              // uniform loss rate sigma/eps_inf (if loss_mode==uniform)
    double wp = 0.0;                   // Drude plasma freq (rad per T0)
    double gd = 0.0;                   // Drude damping rate (rad per T0)
    double dx = 0.0625;                // 1/16 lambda0
    double cfl = 0.92;
    double t_max = 12.0;               // total time in units of T0
    double t0_pulse = 1.5;
    double sigma_t = 0.30;             // pulse temporal width (Gaussian envelope)
    double f_center = 1.0;             // carrier frequency (1/T0)
    double w_src = 0.12;               // spatial Gaussian width of dipole source
    double fwhm_det = 0.0;             // optional post-smoothing FWHM on detection plane (0=none)
    double sample_dt = 0.10;           // sampling interval for w^2(t) and T(t)
    uint64_t seed = 101;
    std::string out_json = "";
    std::string out_ts = "";
    double sp_sigma_max = 6.0;
};

struct Sphere {
    double x, y, z, r;
};

static uint64_t fnv1a_spheres(const std::vector<Sphere>& sp, double Lx, double Ly, double Lz_slab) {
    uint64_t h = 14695981039346656037ULL;
    auto mix = [&](const void* data, size_t n) {
        const unsigned char* p = static_cast<const unsigned char*>(data);
        for (size_t i = 0; i < n; ++i) {
            h ^= static_cast<uint64_t>(p[i]);
            h *= 1099511628211ULL;
        }
    };
    mix(&Lx, sizeof(Lx));
    mix(&Ly, sizeof(Ly));
    mix(&Lz_slab, sizeof(Lz_slab));
    uint64_t cnt = sp.size();
    mix(&cnt, sizeof(cnt));
    for (const auto& s : sp) {
        mix(&s.x, sizeof(s.x));
        mix(&s.y, sizeof(s.y));
        mix(&s.z, sizeof(s.z));
        mix(&s.r, sizeof(s.r));
    }
    return h;
}

static inline size_t idx3(int i, int j, int k, int Nx, int Ny) {
    return (static_cast<size_t>(k) * Ny + j) * Nx + i;
}

static inline int wrapi(int i, int N) {
    int r = i % N;
    return (r < 0) ? r + N : r;
}

static std::vector<Sphere> generate_spheres(const Params& p) {
    std::vector<Sphere> sp;
    if (p.mode == "vacuum" || p.mode == "uniform_check") return sp;
    // Overlapping Poisson spheres: f = 1 - exp(-N * V_s / V_slab)
    double V_slab = p.Lx * p.Ly * p.Lz_slab;
    double V_s = (4.0 / 3.0) * PI * p.r_sphere * p.r_sphere * p.r_sphere;
    double target = std::min(0.95, std::max(0.0, p.f_fill));
    int N = static_cast<int>(std::llround(-std::log(1.0 - target) * V_slab / V_s));
    std::mt19937_64 rng(p.seed);
    std::uniform_real_distribution<double> ux(0.0, p.Lx);
    std::uniform_real_distribution<double> uy(0.0, p.Ly);
    // Keep sphere centers strictly inside [r_sphere, Lz_slab - r_sphere] so slab faces
    // in physical units are exact and zero dielectric ever protrudes past nominal faces.
    double z_lo = p.r_sphere;
    double z_hi = p.Lz_slab - p.r_sphere;
    if (z_hi <= z_lo) throw std::runtime_error("Lz_slab must exceed 2*r_sphere");
    std::uniform_real_distribution<double> uz(z_lo, z_hi);
    double sx = 0.5 * p.Lx, sy = 0.5 * p.Ly;
    double sz = (p.excite == "internal") ? p.z_src_int : p.z_src_ext;
    int tries = 0;
    while (static_cast<int>(sp.size()) < N && tries < N * 50) {
        ++tries;
        double x = ux(rng), y = uy(rng), z = uz(rng);
        if (p.excite == "internal") {
            double ddx = x - sx;
            if (ddx > 0.5 * p.Lx) ddx -= p.Lx;
            if (ddx < -0.5 * p.Lx) ddx += p.Lx;
            double ddy = y - sy;
            if (ddy > 0.5 * p.Ly) ddy -= p.Ly;
            if (ddy < -0.5 * p.Ly) ddy += p.Ly;
            double ddz = z - sz;
            // Exclude spheres from entering the air void around the embedded dipole
            if (ddx * ddx + ddy * ddy + ddz * ddz < (p.r_void + p.r_sphere) * (p.r_void + p.r_sphere))
                continue;
        }
        sp.push_back({x, y, z, p.r_sphere});
    }
    return sp;
}

// unused helper removed for clean -Wall -Wextra -Werror build

struct Metrics {
    double t;
    double flux_t;
    double flux_r;
    double int_det;
    double pr_det;
    double w2_det;
    double rho2_det;
    double int_tmon;
    double pr_tmon;
    double w2_tmon;
    double rho2_tmon;
    double a_abs;
    double u_rem;
    double w_inj;
};

static void compute_plane_stats(const std::vector<double>& I, int Nx, int Ny, double dx,
                                double Lx, double Ly, double& sumI, double& pr,
                                double& w2, double& rho2) {
    double s1 = 0.0, s2 = 0.0, sr = 0.0;
    double cx = 0.5 * Lx, cy = 0.5 * Ly;
    for (int j = 0; j < Ny; ++j) {
        double y = j * dx;
        double ddy = y - cy;
        if (ddy > 0.5 * Ly) ddy -= Ly;
        if (ddy < -0.5 * Ly) ddy += Ly;
        for (int i = 0; i < Nx; ++i) {
            double v = I[j * Nx + i];
            double x = i * dx;
            double ddx = x - cx;
            if (ddx > 0.5 * Lx) ddx -= Lx;
            if (ddx < -0.5 * Lx) ddx += Lx;
            s1 += v;
            s2 += v * v;
            sr += v * (ddx * ddx + ddy * ddy);
        }
    }
    double dA = dx * dx;
    sumI = s1 * dA;
    if (s2 > 0.0 && s1 > 0.0) {
        pr = (s1 * s1 * dA) / s2;
        w2 = pr / (2.0 * PI);
        rho2 = sr / s1;
    } else {
        pr = 0.0;
        w2 = 0.0;
        rho2 = 0.0;
    }
}

static Params parse_args(int argc, char** argv) {
    Params p;
    for (int a = 1; a < argc; ++a) {
        std::string k = argv[a];
        auto next = [&]() -> std::string {
            if (a + 1 >= argc) throw std::runtime_error("Missing value for " + k);
            return argv[++a];
        };
        if (k == "--mode") p.mode = next();
        else if (k == "--loss_mode") p.loss_mode = next();
        else if (k == "--excite") p.excite = next();
        else if (k == "--Lx") p.Lx = std::stod(next());
        else if (k == "--Ly") p.Ly = std::stod(next());
        else if (k == "--Lz_slab") p.Lz_slab = std::stod(next());
        else if (k == "--L_pad") p.L_pad = std::stod(next());
        else if (k == "--L_sp") p.L_sp = std::stod(next());
        else if (k == "--z_mon_offset") p.z_mon_offset = std::stod(next());
        else if (k == "--z_src_int") p.z_src_int = std::stod(next());
        else if (k == "--z_src_ext") p.z_src_ext = std::stod(next());
        else if (k == "--z_det_from_back") p.z_det_from_back = std::stod(next());
        else if (k == "--r_sphere") p.r_sphere = std::stod(next());
        else if (k == "--r_void") p.r_void = std::stod(next());
        else if (k == "--f_fill") p.f_fill = std::stod(next());
        else if (k == "--n_grain") p.n_grain = std::stod(next());
        else if (k == "--sigma_loss") p.sigma_loss = std::stod(next());
        else if (k == "--gamma_u") p.gamma_u = std::stod(next());
        else if (k == "--wp") p.wp = std::stod(next());
        else if (k == "--gd") p.gd = std::stod(next());
        else if (k == "--dx") p.dx = std::stod(next());
        else if (k == "--cfl") p.cfl = std::stod(next());
        else if (k == "--t_max") p.t_max = std::stod(next());
        else if (k == "--t0_pulse") p.t0_pulse = std::stod(next());
        else if (k == "--sigma_t") p.sigma_t = std::stod(next());
        else if (k == "--f_center") p.f_center = std::stod(next());
        else if (k == "--w_src") p.w_src = std::stod(next());
        else if (k == "--fwhm_det") p.fwhm_det = std::stod(next());
        else if (k == "--sample_dt") p.sample_dt = std::stod(next());
        else if (k == "--seed") p.seed = std::stoull(next());
        else if (k == "--out_json") p.out_json = next();
        else if (k == "--out_ts") p.out_ts = next();
        else if (k == "--sp_sigma_max") p.sp_sigma_max = std::stod(next());
        else throw std::runtime_error("Unknown arg: " + k);
    }
    return p;
}

static std::vector<double> smooth_gaussian_periodic(const std::vector<double>& I, int Nx, int Ny,
                                                    double dx, double fwhm) {
    if (fwhm <= 0.0) return I;
    double sig = fwhm / (2.0 * std::sqrt(std::log(2.0))); // exp(-r^2/sig^2)
    int rad = std::max(1, static_cast<int>(std::ceil(3.0 * sig / dx)));
    rad = std::min(rad, std::min(Nx, Ny) / 2);
    std::vector<double> ker(2 * rad + 1);
    double ksum = 0.0;
    for (int d = -rad; d <= rad; ++d) {
        double v = std::exp(-(d * dx) * (d * dx) / (sig * sig));
        ker[d + rad] = v;
        ksum += v;
    }
    for (auto& v : ker) v /= ksum;
    std::vector<double> tmp(Nx * Ny, 0.0), out(Nx * Ny, 0.0);
    for (int j = 0; j < Ny; ++j)
        for (int i = 0; i < Nx; ++i) {
            double s = 0.0;
            for (int d = -rad; d <= rad; ++d) s += ker[d + rad] * I[j * Nx + wrapi(i + d, Nx)];
            tmp[j * Nx + i] = s;
        }
    for (int j = 0; j < Ny; ++j)
        for (int i = 0; i < Nx; ++i) {
            double s = 0.0;
            for (int d = -rad; d <= rad; ++d) s += ker[d + rad] * tmp[wrapi(j + d, Ny) * Nx + i];
            out[j * Nx + i] = s;
        }
    return out;
}

int main(int argc, char** argv) {
    Params p = parse_args(argc, argv);
    const double dx = p.dx;
    const int Nx = static_cast<int>(std::llround(p.Lx / dx));
    const int Ny = static_cast<int>(std::llround(p.Ly / dx));
    if (std::fabs(Nx * dx - p.Lx) > 1e-6 || std::fabs(Ny * dx - p.Ly) > 1e-6)
        throw std::runtime_error("Lx, Ly must be integer multiples of dx");
    const double z_min = -(p.L_sp + p.L_pad);
    const double z_max = p.Lz_slab + p.L_pad + p.L_sp;
    const int Nz = static_cast<int>(std::llround((z_max - z_min) / dx)) + 1;
    const double z_sp_lo = -p.L_pad;
    const double z_sp_hi = p.Lz_slab + p.L_pad;
    const double z_mon_r = -p.z_mon_offset;
    const double z_mon_t = p.Lz_slab + p.z_mon_offset;
    const int k_lo = static_cast<int>(std::llround((z_mon_r - z_min) / dx));
    const int k_hi = static_cast<int>(std::llround((z_mon_t - z_min) / dx));
    const int k_slab0 = static_cast<int>(std::llround((0.0 - z_min) / dx));
    const int k_slab1 = static_cast<int>(std::llround((p.Lz_slab - z_min) / dx));
    const double z_src = (p.excite == "internal") ? p.z_src_int : p.z_src_ext;
    const int k_src = static_cast<int>(std::llround((z_src - z_min) / dx));
    const double z_det = p.Lz_slab - p.z_det_from_back;
    const int k_det = static_cast<int>(std::llround((z_det - z_min) / dx));

    if (k_lo <= 2 || k_hi >= Nz - 3 || k_lo >= k_slab0 || k_hi <= k_slab1)
        throw std::runtime_error("Invalid physical monitor/sponge geometry");
    if (p.excite == "internal" && (k_src <= k_slab0 || k_src >= k_slab1))
        throw std::runtime_error("Internal source must lie strictly inside slab");
    if (p.excite == "external" && (k_src <= k_lo || k_src >= k_slab0))
        throw std::runtime_error("External source must lie strictly between R monitor and slab");

    // Generate spheres strictly in physical coordinates
    std::vector<Sphere> spheres = generate_spheres(p);
    uint64_t ghash = fnv1a_spheres(spheres, p.Lx, p.Ly, p.Lz_slab);

    // Spatial hash grid for fast Yee material filling
    double bsize = std::max(2.0 * p.r_sphere, 4.0 * dx);
    int bx = std::max(1, static_cast<int>(std::ceil(p.Lx / bsize)));
    int by = std::max(1, static_cast<int>(std::ceil(p.Ly / bsize)));
    double bsz_x = p.Lx / bx, bsz_y = p.Ly / by;
    double bsz_eff = std::max({bsz_x, bsz_y, bsize});
    int bz = std::max(1, static_cast<int>(std::ceil((z_max - z_min) / bsz_eff)));
    std::vector<std::vector<int>> buckets(static_cast<size_t>(bx) * by * bz);
    for (int sid = 0; sid < static_cast<int>(spheres.size()); ++sid) {
        int ix = wrapi(static_cast<int>(std::floor(spheres[sid].x / bsz_eff)), bx);
        int iy = wrapi(static_cast<int>(std::floor(spheres[sid].y / bsz_eff)), by);
        int iz = std::min(bz - 1, std::max(0, static_cast<int>(std::floor((spheres[sid].z - z_min) / bsz_eff))));
        buckets[(iz * by + iy) * bx + ix].push_back(sid);
    }

    auto inside_any = [&](double x, double y, double z) -> bool {
        if (spheres.empty() || z < -dx || z > p.Lz_slab + dx) return false;
        int iz = static_cast<int>(std::floor((z - z_min) / bsz_eff));
        int ix0 = wrapi(static_cast<int>(std::floor(x / bsz_eff)), bx);
        int iy0 = wrapi(static_cast<int>(std::floor(y / bsz_eff)), by);
        for (int di = -1; di <= 1; ++di) {
            int ix = wrapi(ix0 + di, bx);
            for (int dj = -1; dj <= 1; ++dj) {
                int iy = wrapi(iy0 + dj, by);
                for (int dz = -1; dz <= 1; ++dz) {
                    int jz = iz + dz;
                    if (jz < 0 || jz >= bz) continue;
                    for (int sid : buckets[(jz * by + iy) * bx + ix]) {
                        const auto& s = spheres[sid];
                        double ddx = x - s.x;
                        if (ddx > 0.5 * p.Lx) ddx -= p.Lx;
                        if (ddx < -0.5 * p.Lx) ddx += p.Lx;
                        double ddy = y - s.y;
                        if (ddy > 0.5 * p.Ly) ddy -= p.Ly;
                        if (ddy < -0.5 * p.Ly) ddy += p.Ly;
                        double ddz = z - s.z;
                        if (ddx * ddx + ddy * ddy + ddz * ddz <= s.r * s.r) return true;
                    }
                }
            }
        }
        return false;
    };

    const size_t Ntot = static_cast<size_t>(Nx) * Ny * Nz;
    const double dt = p.cfl * dx / std::sqrt(3.0);
    const int Nt = static_cast<int>(std::llround(p.t_max / dt));
    const double inv_dx = 1.0 / dx;
    const double eps_grain = p.n_grain * p.n_grain;
    const bool use_drude = (p.mode == "drude_ag" && p.wp > 0.0);
    const bool use_pec = (p.mode == "pec");

    // Material arrays on Yee edges: Ex, Ey, Ez
    std::vector<double> epsx(Ntot, 1.0), epsy(Ntot, 1.0), epsz(Ntot, 1.0);
    std::vector<double> sigx(Ntot, 0.0), sigy(Ntot, 0.0), sigz(Ntot, 0.0);
    std::vector<double> wpx2(Ntot, 0.0), wpy2(Ntot, 0.0), wpz2(Ntot, 0.0);
    std::vector<double> gdx(Ntot, 0.0), gdy(Ntot, 0.0), gdz(Ntot, 0.0);
    std::vector<uint8_t> pecx(Ntot, 0), pecy(Ntot, 0), pecz(Ntot, 0);
    // Matched magnetic sponge conductivity (strictly outside [z_sp_lo, z_sp_hi])
    std::vector<double> smx(Ntot, 0.0), smy(Ntot, 0.0), smz(Ntot, 0.0);

    auto sponge_sigma = [&](double z) -> double {
        if (z < z_sp_lo) {
            double u = std::min(1.0, (z_sp_lo - z) / p.L_sp);
            return p.sp_sigma_max * u * u * u;
        }
        if (z > z_sp_hi) {
            double u = std::min(1.0, (z - z_sp_hi) / p.L_sp);
            return p.sp_sigma_max * u * u * u;
        }
        return 0.0;
    };

    int n_mon_bad = 0;
    int n_slab_mat = 0;
    int n_slab_total = 0;
    #pragma omp parallel for collapse(2) reduction(+:n_mon_bad,n_slab_mat,n_slab_total)
    for (int k = 0; k < Nz; ++k) {
        for (int j = 0; j < Ny; ++j) {
            double z = z_min + k * dx;
            double z_h = z + 0.5 * dx;
            double y = j * dx;
            double y_h = y + 0.5 * dx;
            for (int i = 0; i < Nx; ++i) {
                double x = i * dx;
                double x_h = x + 0.5 * dx;
                size_t id = idx3(i, j, k, Nx, Ny);
                double sp_e = sponge_sigma(z);
                double sp_eh = sponge_sigma(z_h);
                smx[id] = sp_eh;
                smy[id] = sp_eh;
                smz[id] = sp_e;

                auto assign_edge = [&](double ex_p, double ey_p, double ez_p, double sp_loc,
                                       double& ep, double& sg, double& wp2, double& gd_loc,
                                       uint8_t& is_pec, bool count_slab) {
                    bool in_sp = inside_any(ex_p, ey_p, ez_p);
                    if (count_slab && ez_p >= 0.0 && ez_p <= p.Lz_slab) {
                        n_slab_total += 1;
                        if (in_sp) n_slab_mat += 1;
                    }
                    if (in_sp) {
                        if (use_pec) {
                            is_pec = 1;
                            ep = 1.0; sg = 0.0; wp2 = 0.0; gd_loc = 0.0;
                        } else if (use_drude) {
                            ep = 1.0; sg = 0.0; wp2 = p.wp * p.wp; gd_loc = p.gd;
                        } else {
                            ep = eps_grain;
                            if (p.loss_mode == "grain_only") sg = p.sigma_loss;
                            else if (p.loss_mode == "uniform") sg = p.gamma_u * ep;
                            else sg = 0.0;
                        }
                    } else {
                        ep = 1.0;
                        if (p.loss_mode == "uniform" && sp_loc == 0.0)
                            sg = p.gamma_u * ep;
                        else
                            sg = sp_loc;
                    }
                    if (ez_p >= z_mon_r - 0.1 * dx && ez_p <= z_mon_r + 0.1 * dx && in_sp) n_mon_bad += 1;
                    if (ez_p >= z_mon_t - 0.1 * dx && ez_p <= z_mon_t + 0.1 * dx && in_sp) n_mon_bad += 1;
                    if (p.excite == "external" && std::fabs(ez_p - z_src) <= 1.1 * dx && in_sp) n_mon_bad += 1;
                };
                assign_edge(x_h, y, z, sp_e, epsx[id], sigx[id], wpx2[id], gdx[id], pecx[id], true);
                assign_edge(x, y_h, z, sp_e, epsy[id], sigy[id], wpy2[id], gdy[id], pecy[id], false);
                assign_edge(x, y, z_h, sp_eh, epsz[id], sigz[id], wpz2[id], gdz[id], pecz[id], false);
            }
        }
    }
    if (n_mon_bad != 0) throw std::runtime_error("Scatterer material touched monitor/external source plane!");
    double f_measured = (n_slab_total > 0) ? static_cast<double>(n_slab_mat) / n_slab_total : 0.0;

    // Verify zero sponge inside monitor box [k_lo, k_hi]
    for (int k = k_lo; k <= k_hi; ++k) {
        double z = z_min + k * dx;
        if (sponge_sigma(z) != 0.0) throw std::runtime_error("Sponge entered monitor box!");
    }

    // Dynamic fields
    std::vector<double> Ex(Ntot, 0.0), Ey(Ntot, 0.0), Ez(Ntot, 0.0);
    std::vector<double> Hx(Ntot, 0.0), Hy(Ntot, 0.0), Hz(Ntot, 0.0);
    std::vector<double> Hx_prev(Ntot, 0.0), Hy_prev(Ntot, 0.0), Hz_prev(Ntot, 0.0);
    std::vector<double> Jx(Ntot, 0.0), Jy(Ntot, 0.0), Jz(Ntot, 0.0);

    // Precompute source spatial profile on Ex edges (centered at (Lx/2, Ly/2, z_src))
    struct SrcEntry { size_t id; double w; };
    std::vector<SrcEntry> src_entries;
    std::vector<double> src_mask(Ntot, 0.0);
    double cx = 0.5 * p.Lx, cy = 0.5 * p.Ly;
    double src_norm = 0.0;
    for (int k = std::max(0, k_src - 6); k <= std::min(Nz - 1, k_src + 6); ++k) {
        double z = z_min + k * dx;
        double ddz = z - z_src;
        for (int j = 0; j < Ny; ++j) {
            double y = j * dx;
            double ddy = y - cy;
            if (ddy > 0.5 * p.Ly) ddy -= p.Ly;
            if (ddy < -0.5 * p.Ly) ddy += p.Ly;
            for (int i = 0; i < Nx; ++i) {
                double x = i * dx + 0.5 * dx;
                double ddx = x - cx;
                if (ddx > 0.5 * p.Lx) ddx -= p.Lx;
                if (ddx < -0.5 * p.Lx) ddx += p.Lx;
                double r2 = ddx * ddx + ddy * ddy + ddz * ddz;
                if (p.excite == "internal" && r2 > p.r_void * p.r_void) continue;
                if (r2 <= (4.0 * p.w_src) * (4.0 * p.w_src)) {
                    double w = std::exp(-r2 / (p.w_src * p.w_src));
                    size_t id = idx3(i, j, k, Nx, Ny);
                    if (pecx[id]) throw std::runtime_error("Dipole source overlapped PEC!");
                    if (k <= k_lo || k >= k_hi) throw std::runtime_error("Dipole source outside monitor box!");
                    src_entries.push_back({id, w});
                    src_norm += w;
                }
            }
        }
    }
    if (src_entries.empty()) throw std::runtime_error("Empty dipole source!");
    double inv_sn = 1.0 / (src_norm * dx * dx * dx);
    for (auto& e : src_entries) {
        e.w *= inv_sn;
        src_mask[e.id] = e.w;
    }

    // Precompute E-update coefficients (exact 2x2 Crank-Nicolson ADE)
    const double two_dt = 2.0 / dt;
    auto coeff_E = [&](double ep, double sg, double wp2, double gd_loc,
                       double& inv_denom, double& c2_inv, double& two_ep_dt) {
        two_ep_dt = two_dt * ep;
        double c1 = two_ep_dt + sg;
        if (wp2 > 0.0) {
            double c2 = two_dt + gd_loc;
            c2_inv = 1.0 / c2;
            inv_denom = 1.0 / (c1 + wp2 * c2_inv);
        } else {
            c2_inv = 0.0;
            inv_denom = 1.0 / c1;
        }
    };

    double flux_t_cum = 0.0, flux_r_cum = 0.0, a_abs_cum = 0.0, w_inj_cum = 0.0;
    double max_ebal_rel = 0.0;
    std::vector<Metrics> series;
    std::vector<double> I_det(Nx * Ny, 0.0), I_tmon(Nx * Ny, 0.0);
    int sample_every = std::max(1, static_cast<int>(std::llround(p.sample_dt / dt)));
    double dV = dx * dx * dx;
    double dA = dx * dx;

    double T_peak_det = 0.0, t_peak_det = 0.0;
    double T_peak_mon = 0.0, t_peak_mon = 0.0;
    std::vector<double> Ebx_lo(Nx * Ny, 0.0), Eby_lo(Nx * Ny, 0.0);
    std::vector<double> Ebx_hi(Nx * Ny, 0.0), Eby_hi(Nx * Ny, 0.0);

    auto compute_u_rem = [&](const std::vector<double>& Hxp, const std::vector<double>& Hyp,
                             const std::vector<double>& Hzp) -> double {
        double u = 0.0;
        #pragma omp parallel for reduction(+:u)
        for (int k = k_lo; k <= k_hi; ++k) {
            for (int j = 0; j < Ny; ++j) {
                for (int i = 0; i < Nx; ++i) {
                    size_t id = idx3(i, j, k, Nx, Ny);
                    if (!pecx[id]) {
                        u += 0.5 * epsx[id] * Ex[id] * Ex[id];
                        if (wpx2[id] > 0.0) u += 0.5 * Jx[id] * Jx[id] / wpx2[id];
                    }
                    if (!pecy[id]) {
                        u += 0.5 * epsy[id] * Ey[id] * Ey[id];
                        if (wpy2[id] > 0.0) u += 0.5 * Jy[id] * Jy[id] / wpy2[id];
                    }
                    u += 0.5 * Hzp[id] * Hz[id];
                    if (k < k_hi) {
                        if (!pecz[id]) {
                            u += 0.5 * epsz[id] * Ez[id] * Ez[id];
                            if (wpz2[id] > 0.0) u += 0.5 * Jz[id] * Jz[id] / wpz2[id];
                        }
                        u += 0.5 * Hxp[id] * Hx[id];
                        u += 0.5 * Hyp[id] * Hy[id];
                    }
                }
            }
        }
        return u * dV;
    };

    auto step_H = [&]() {
        #pragma omp parallel for collapse(2)
        for (int k = 0; k < Nz; ++k) {
            for (int j = 0; j < Ny; ++j) {
                int jp = (j + 1 == Ny) ? 0 : j + 1;
                for (int i = 0; i < Nx; ++i) {
                    int ip = (i + 1 == Nx) ? 0 : i + 1;
                    size_t id = idx3(i, j, k, Nx, Ny);
                    Hx_prev[id] = Hx[id];
                    Hy_prev[id] = Hy[id];
                    Hz_prev[id] = Hz[id];
                    if (k < Nz - 1) {
                        double cE_x = (Ez[idx3(i, jp, k, Nx, Ny)] - Ez[id]) * inv_dx
                                    - (Ey[idx3(i, j, k + 1, Nx, Ny)] - Ey[id]) * inv_dx;
                        double cE_y = (Ex[idx3(i, j, k + 1, Nx, Ny)] - Ex[id]) * inv_dx
                                    - (Ez[idx3(ip, j, k, Nx, Ny)] - Ez[id]) * inv_dx;
                        double sx_m = smx[id], sy_m = smy[id];
                        Hx[id] = ((two_dt - sx_m) * Hx[id] - 2.0 * cE_x) / (two_dt + sx_m);
                        Hy[id] = ((two_dt - sy_m) * Hy[id] - 2.0 * cE_y) / (two_dt + sy_m);
                    }
                    double cE_z = (Ey[idx3(ip, j, k, Nx, Ny)] - Ey[id]) * inv_dx
                                - (Ex[idx3(i, jp, k, Nx, Ny)] - Ex[id]) * inv_dx;
                    double sz_m = smz[id];
                    Hz[id] = ((two_dt - sz_m) * Hz[id] - 2.0 * cE_z) / (two_dt + sz_m);
                }
            }
        }
    };

    for (int n = 0; n < Nt; ++n) {
        double t_half = (n + 0.5) * dt;
        // 1. Update H^{n+1/2} from E^n
        step_H();

        // Source waveform J_s(t_{n+1/2})
        double tau = t_half - p.t0_pulse;
        double j_amp = std::exp(-0.5 * (tau * tau) / (p.sigma_t * p.sigma_t))
                     * std::sin(2.0 * PI * p.f_center * t_half);

        // 2. Update E^{n+1} and J_d^{n+1} from H^{n+1/2} using exact 2x2 CN-ADE
        double step_abs = 0.0;
        double step_inj = 0.0;
        #pragma omp parallel for collapse(2) reduction(+:step_abs,step_inj)
        for (int k = 0; k < Nz; ++k) {
            for (int j = 0; j < Ny; ++j) {
                int jm = (j == 0) ? Ny - 1 : j - 1;
                for (int i = 0; i < Nx; ++i) {
                    int im = (i == 0) ? Nx - 1 : i - 1;
                    size_t id = idx3(i, j, k, Nx, Ny);
                    bool in_box_xy = (k >= k_lo && k <= k_hi);
                    bool in_box_z = (k >= k_lo && k < k_hi);
                    double km_Hy = (k > 0) ? Hy[idx3(i, j, k - 1, Nx, Ny)] : 0.0;
                    double km_Hx = (k > 0) ? Hx[idx3(i, j, k - 1, Nx, Ny)] : 0.0;

                    double cH_x = (Hz[id] - Hz[idx3(i, jm, k, Nx, Ny)]) * inv_dx
                                - (Hy[id] - km_Hy) * inv_dx;
                    double cH_y = (Hx[id] - km_Hx) * inv_dx
                                - (Hz[id] - Hz[idx3(im, j, k, Nx, Ny)]) * inv_dx;
                    double cH_z = (Hy[id] - Hy[idx3(im, j, k, Nx, Ny)]) * inv_dx
                                - (Hx[id] - Hx[idx3(i, jm, k, Nx, Ny)]) * inv_dx;

                    auto upd = [&](double& E, double& J, double cH, double ep, double sg,
                                   double wp2, double gd_loc, uint8_t is_pec, bool count_abs,
                                   double js, double& Ebar_out) {
                        if (is_pec) { E = 0.0; J = 0.0; Ebar_out = 0.0; return; }
                        double inv_den, c2_inv, two_ep_dt;
                        coeff_E(ep, sg, wp2, gd_loc, inv_den, c2_inv, two_ep_dt);
                        double rhs = two_ep_dt * E + cH - js;
                        if (wp2 > 0.0) rhs -= (two_dt * c2_inv) * J;
                        double Eb = rhs * inv_den;
                        double Jb = 0.0;
                        if (wp2 > 0.0) {
                            Jb = c2_inv * (two_dt * J + wp2 * Eb);
                            J = 2.0 * Jb - J;
                        }
                        E = 2.0 * Eb - E;
                        Ebar_out = Eb;
                        if (count_abs) {
                            step_abs += sg * Eb * Eb;
                            if (wp2 > 0.0) step_abs += (gd_loc / wp2) * Jb * Jb;
                        }
                        if (js != 0.0) step_inj += -Eb * js;
                    };
                    double js_x = src_mask[id] * j_amp;
                    double ebx, eby, ebz;
                    upd(Ex[id], Jx[id], cH_x, epsx[id], sigx[id], wpx2[id], gdx[id], pecx[id], in_box_xy, js_x, ebx);
                    upd(Ey[id], Jy[id], cH_y, epsy[id], sigy[id], wpy2[id], gdy[id], pecy[id], in_box_xy, 0.0, eby);
                    upd(Ez[id], Jz[id], cH_z, epsz[id], sigz[id], wpz2[id], gdz[id], pecz[id], in_box_z, 0.0, ebz);
                    if (k == k_lo) { Ebx_lo[j * Nx + i] = ebx; Eby_lo[j * Nx + i] = eby; }
                    if (k == k_hi) { Ebx_hi[j * Nx + i] = ebx; Eby_hi[j * Nx + i] = eby; }
                }
            }
        }

        // Exact discrete outward Poynting fluxes at z_mon_t (k_hi) and z_mon_r (k_lo)
        double ft = 0.0, fr = 0.0;
        for (int j = 0; j < Ny; ++j) {
            for (int i = 0; i < Nx; ++i) {
                size_t id_hi = idx3(i, j, k_hi, Nx, Ny);
                size_t id_lom = idx3(i, j, k_lo - 1, Nx, Ny);
                ft += Ebx_hi[j * Nx + i] * Hy[id_hi] - Eby_hi[j * Nx + i] * Hx[id_hi];
                fr += -Ebx_lo[j * Nx + i] * Hy[id_lom] + Eby_lo[j * Nx + i] * Hx[id_lom];
            }
        }
        flux_t_cum += dt * dA * ft;
        flux_r_cum += dt * dA * fr;
        a_abs_cum += dt * dV * step_abs;
        w_inj_cum += dt * dV * step_inj;

        if ((n + 1) % sample_every == 0 || n + 1 == Nt) {
            double t_cur = (n + 1) * dt;
            for (int j = 0; j < Ny; ++j) {
                int jm = (j == 0) ? Ny - 1 : j - 1;
                for (int i = 0; i < Nx; ++i) {
                    int im = (i == 0) ? Nx - 1 : i - 1;
                    size_t idd = idx3(i, j, k_det, Nx, Ny);
                    double ex_c = 0.5 * (Ex[idd] + Ex[idx3(im, j, k_det, Nx, Ny)]);
                    double ey_c = 0.5 * (Ey[idd] + Ey[idx3(i, jm, k_det, Nx, Ny)]);
                    double ez_c = 0.5 * (Ez[idd] + Ez[idx3(i, j, k_det - 1, Nx, Ny)]);
                    I_det[j * Nx + i] = ex_c * ex_c + ey_c * ey_c + ez_c * ez_c;
                    size_t idt = idx3(i, j, k_hi, Nx, Ny);
                    double ext_c = 0.5 * (Ex[idt] + Ex[idx3(im, j, k_hi, Nx, Ny)]);
                    double eyt_c = 0.5 * (Ey[idt] + Ey[idx3(i, jm, k_hi, Nx, Ny)]);
                    double ezt_c = 0.5 * (Ez[idt] + Ez[idx3(i, j, k_hi - 1, Nx, Ny)]);
                    I_tmon[j * Nx + i] = ext_c * ext_c + eyt_c * eyt_c + ezt_c * ezt_c;
                }
            }
            auto Id_s = smooth_gaussian_periodic(I_det, Nx, Ny, dx, p.fwhm_det);
            auto It_s = smooth_gaussian_periodic(I_tmon, Nx, Ny, dx, p.fwhm_det);
            Metrics m{};
            m.t = t_cur;
            m.flux_t = ft * dA;
            m.flux_r = fr * dA;
            compute_plane_stats(Id_s, Nx, Ny, dx, p.Lx, p.Ly, m.int_det, m.pr_det, m.w2_det, m.rho2_det);
            compute_plane_stats(It_s, Nx, Ny, dx, p.Lx, p.Ly, m.int_tmon, m.pr_tmon, m.w2_tmon, m.rho2_tmon);
            m.a_abs = a_abs_cum;
            m.w_inj = w_inj_cum;
            m.u_rem = 0.0;
            series.push_back(m);
            if (m.int_det > T_peak_det) { T_peak_det = m.int_det; t_peak_det = t_cur; }
            if (m.int_tmon > T_peak_mon) { T_peak_mon = m.int_tmon; t_peak_mon = t_cur; }
        }
    }

    // Final exact magnetic half-step for machine-precision U_H^N = (1/2) H^{N-1/2} . H^{N+1/2}
    step_H();
    double u_rem_final = compute_u_rem(Hx_prev, Hy_prev, Hz_prev);
    if (w_inj_cum <= 0.0) throw std::runtime_error("Non-positive injected energy!");
    double T_frac = flux_t_cum / w_inj_cum;
    double R_frac = flux_r_cum / w_inj_cum;
    double A_frac = a_abs_cum / w_inj_cum;
    double U_frac = u_rem_final / w_inj_cum;
    double ebal_err = (T_frac + R_frac + A_frac + U_frac) - 1.0;
    max_ebal_rel = std::fabs(ebal_err);
    if (!series.empty()) series.back().u_rem = u_rem_final;

    // Late-time summary metrics: mean w2_det and rho2_det over last 25% of t_max
    double w2_det_late = 0.0, rho2_det_late = 0.0, w2_mon_late = 0.0, rho2_mon_late = 0.0;
    double w2_det_mid = 0.0, w2_det_early = 0.0;
    int n_late = 0, n_mid = 0, n_early = 0;
    for (const auto& m : series) {
        if (m.t >= 0.75 * p.t_max) {
            w2_det_late += m.w2_det;
            rho2_det_late += m.rho2_det;
            w2_mon_late += m.w2_tmon;
            rho2_mon_late += m.rho2_tmon;
            ++n_late;
        } else if (m.t >= 0.40 * p.t_max && m.t < 0.65 * p.t_max) {
            w2_det_mid += m.w2_det;
            ++n_mid;
        } else if (m.t >= t_peak_det && m.t <= t_peak_det + 1.5) {
            w2_det_early += m.w2_det;
            ++n_early;
        }
    }
    if (n_late > 0) {
        w2_det_late /= n_late;
        rho2_det_late /= n_late;
        w2_mon_late /= n_late;
        rho2_mon_late /= n_late;
    }
    if (n_mid > 0) w2_det_mid /= n_mid;
    if (n_early > 0) w2_det_early /= n_early;
    double int_det_end = series.empty() ? 0.0 : series.back().int_det;
    double tail_ratio_det = (T_peak_det > 0.0) ? int_det_end / T_peak_det : 0.0;
    double int_mon_end = series.empty() ? 0.0 : series.back().int_tmon;
    double tail_ratio_mon = (T_peak_mon > 0.0) ? int_mon_end / T_peak_mon : 0.0;

    // Fit exponential decay rate of int_det for t in [t_peak + 1.0, 0.90*t_max]
    double sx = 0.0, sy = 0.0, sxx = 0.0, sxy = 0.0;
    int nf = 0;
    for (const auto& m : series) {
        if (m.t >= t_peak_det + 1.0 && m.t <= 0.90 * p.t_max && m.int_det > 1e-30 * T_peak_det) {
            double y = std::log(m.int_det);
            sx += m.t; sy += y; sxx += m.t * m.t; sxy += m.t * y; ++nf;
        }
    }
    double decay_rate = 0.0;
    if (nf >= 3 && (nf * sxx - sx * sx) > 0.0) {
        decay_rate = -(nf * sxy - sx * sy) / (nf * sxx - sx * sx);
    }

    if (!p.out_ts.empty()) {
        std::ofstream f(p.out_ts);
        f << "t,flux_t,flux_r,int_det,pr_det,w2_det,rho2_det,int_tmon,pr_tmon,w2_tmon,rho2_tmon,a_abs,w_inj\n";
        f << std::setprecision(10);
        for (const auto& m : series) {
            f << m.t << "," << m.flux_t << "," << m.flux_r << ","
              << m.int_det << "," << m.pr_det << "," << m.w2_det << "," << m.rho2_det << ","
              << m.int_tmon << "," << m.pr_tmon << "," << m.w2_tmon << "," << m.rho2_tmon << ","
              << m.a_abs << "," << m.w_inj << "\n";
        }
    }

    std::ostringstream oss;
    std::ostringstream hss;
    hss << std::hex << std::setfill('0') << std::setw(16) << ghash;
    oss << std::setprecision(12)
        << "{\n"
        << "  \"mode\": \"" << p.mode << "\",\n"
        << "  \"loss_mode\": \"" << p.loss_mode << "\",\n"
        << "  \"excite\": \"" << p.excite << "\",\n"
        << "  \"seed\": " << p.seed << ",\n"
        << "  \"dx\": " << dx << ",\n"
        << "  \"dt\": " << dt << ",\n"
        << "  \"Nt\": " << Nt << ",\n"
        << "  \"Nx\": " << Nx << ", \"Ny\": " << Ny << ", \"Nz\": " << Nz << ",\n"
        << "  \"Lx\": " << p.Lx << ", \"Ly\": " << p.Ly << ", \"Lz_slab\": " << p.Lz_slab << ",\n"
        << "  \"r_sphere\": " << p.r_sphere << ", \"r_void\": " << p.r_void << ",\n"
        << "  \"f_target\": " << p.f_fill << ", \"f_measured\": " << f_measured << ",\n"
        << "  \"n_spheres\": " << spheres.size() << ",\n"
        << "  \"grain_list_hash\": \"" << hss.str() << "\",\n"
        << "  \"n_mon_bad_cells\": " << n_mon_bad << ",\n"
        << "  \"n_grain\": " << p.n_grain << ",\n"
        << "  \"sigma_loss\": " << p.sigma_loss << ",\n"
        << "  \"gamma_u\": " << p.gamma_u << ",\n"
        << "  \"wp\": " << p.wp << ", \"gd\": " << p.gd << ",\n"
        << "  \"z_src\": " << z_src << ", \"z_det\": " << z_det << ",\n"
        << "  \"z_mon_r\": " << z_mon_r << ", \"z_mon_t\": " << z_mon_t << ",\n"
        << "  \"k_lo\": " << k_lo << ", \"k_hi\": " << k_hi << ", \"k_det\": " << k_det << ",\n"
        << "  \"t_max\": " << p.t_max << ", \"f_center\": " << p.f_center << ", \"sigma_t\": " << p.sigma_t << ",\n"
        << "  \"w_inj\": " << w_inj_cum << ",\n"
        << "  \"T_flux\": " << T_frac << ",\n"
        << "  \"R_flux\": " << R_frac << ",\n"
        << "  \"A_abs\": " << A_frac << ",\n"
        << "  \"U_rem\": " << U_frac << ",\n"
        << "  \"ebal_err\": " << ebal_err << ",\n"
        << "  \"abs_ebal_err\": " << max_ebal_rel << ",\n"
        << "  \"t_peak_det\": " << t_peak_det << ", \"int_peak_det\": " << T_peak_det << ",\n"
        << "  \"t_peak_mon\": " << t_peak_mon << ", \"int_peak_mon\": " << T_peak_mon << ",\n"
        << "  \"tail_ratio_det\": " << tail_ratio_det << ", \"tail_ratio_mon\": " << tail_ratio_mon << ",\n"
        << "  \"decay_rate_det\": " << decay_rate << ",\n"
        << "  \"w2_det_early\": " << w2_det_early << ",\n"
        << "  \"w2_det_mid\": " << w2_det_mid << ",\n"
        << "  \"w2_det_late\": " << w2_det_late << ",\n"
        << "  \"rho2_det_late\": " << rho2_det_late << ",\n"
        << "  \"w2_mon_late\": " << w2_mon_late << ",\n"
        << "  \"rho2_mon_late\": " << rho2_mon_late << "\n"
        << "}\n";

    if (!p.out_json.empty()) {
        std::ofstream fj(p.out_json);
        fj << oss.str();
    } else {
        std::cout << oss.str();
    }
    return 0;
}
