// Zero-dependency ISO C++17 independent cross-check for PC-847 (CCF multi-loop bubble chain & 1-loop mass operator).
// Compile: g++ -std=c++17 -O2 -Wall -Wextra -Werror -o crosscheck cpp/crosscheck.cpp -lm
#include <cmath>
#include <complex>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <limits>
#include <vector>

namespace {

using cd = std::complex<double>;
constexpr double kPi = 3.141592653589793238462643383279502884;
constexpr double kAlpha = 1.0 / 137.035999084;

struct GLRule {
    std::vector<double> x;
    std::vector<double> w;
};

// Build n-point Gauss-Legendre rule on [-1, 1] via Newton-Raphson on Legendre polynomials.
GLRule make_gl(int n) {
    GLRule r;
    r.x.resize(n);
    r.w.resize(n);
    int m = (n + 1) / 2;
    for (int i = 0; i < m; ++i) {
        double z = std::cos(kPi * (i + 0.75) / (n + 0.5));
        double pp = 0.0;
        for (int it = 0; it < 100; ++it) {
            double p1 = 1.0, p2 = 0.0;
            for (int j = 1; j <= n; ++j) {
                double p3 = p2;
                p2 = p1;
                p1 = ((2.0 * j - 1.0) * z * p2 - (j - 1.0) * p3) / j;
            }
            pp = n * (z * p1 - p2) / (z * z - 1.0);
            double dz = p1 / pp;
            z -= dz;
            if (std::abs(dz) <= 1e-15 * (1.0 + std::abs(z))) break;
        }
        r.x[i] = -z;
        r.x[n - 1 - i] = z;
        double wi = 2.0 / ((1.0 - z * z) * pp * pp);
        r.w[i] = wi;
        r.w[n - 1 - i] = wi;
    }
    return r;
}

template <class F>
cd quad_gl(const GLRule& gl, double a, double b, F&& fn) {
    double c = 0.5 * (b - a), d = 0.5 * (b + a);
    cd acc(0.0, 0.0);
    for (std::size_t i = 0; i < gl.x.size(); ++i) {
        acc += gl.w[i] * fn(c * gl.x[i] + d);
    }
    return c * acc;
}

template <class F>
cd quad_comp(const GLRule& gl, double a, double b, int panels, F&& fn) {
    cd acc(0.0, 0.0);
    double h = (b - a) / panels;
    for (int p = 0; p < panels; ++p) {
        acc += quad_gl(gl, a + p * h, a + (p + 1) * h, fn);
    }
    return acc;
}

// Contour-rotated Ritus derivative for real z >= 0:
//   f'(z)  =   int_0^inf s exp(-i (z s + s^3/3)) ds,  s = t e^{-i pi/6}
// For large z (z > 28), use exact asymptotic expansion:
//   f(z) ~ sum_{k>=0} a_k z^{-3k-1}, a_0=1, a_k=(3k-2)(3k-1)a_{k-1}
//   f'(z) ~ -sum_{k>=0} (3k+1) a_k z^{-3k-2} + i pi Ai'(z)
cd ritus_fp(double z, const GLRule& gl) {
    if (z > 28.0) {
        // f(z) = sum_{k>=0} a_k z^{-3k-1}, a_0=1, a_k=(3k-2)(3k-1)a_{k-1}
        // f'(z) = -sum_{k>=0} (3k+1) a_k z^{-3k-2}
        double iz = 1.0 / z, iz3 = iz * iz * iz;
        double ak = 1.0, p = iz * iz;
        double re = -ak * p;
        double prev = std::abs(re);
        for (int k = 1; k <= 16; ++k) {
            ak *= double((3 * k - 2) * (3 * k - 1));
            p *= iz3;
            double term = -(3 * k + 1) * ak * p;
            if (std::abs(term) > prev) break;
            re += term;
            prev = std::abs(term);
        }
        double aip = -std::pow(z, 0.25) * std::exp(-2.0 * std::pow(z, 1.5) / 3.0) / (2.0 * std::sqrt(kPi));
        return cd(re, kPi * aip);
    }
    const cd em(std::sqrt(3.0) / 2.0, -0.5);
    const cd em2 = em * em;
    // Better resolution near t=0 when z is moderate-large (exponential decay rate ~ z/2)
    double tmax = std::min(5.2, 42.0 / std::max(1.0, 0.5 * z));
    if (z < 6.0) tmax = 5.2;
    else tmax = std::min(5.2, std::max(1.8, 38.0 / (0.5 * z) + 0.8));
    // Actually for 0.5*z*t + t^3/3 = 38:
    double lo = 0.0, hi = 5.2;
    for (int it = 0; it < 40; ++it) {
        double mid = 0.5 * (lo + hi);
        if (0.5 * z * mid + mid * mid * mid / 3.0 < 40.0) lo = mid;
        else hi = mid;
    }
    tmax = hi;
    return em2 * quad_comp(gl, 0.0, tmax, 4, [&](double t) {
        cd expo = -t * t * t / 3.0 - cd(0.0, 1.0) * z * t * em;
        return t * std::exp(expo);
    });
}

// Polarization eigenvalue pi_i(chi_l) = Pi_i(0, chi_l) / (alpha m^2) from MMF20 Eq. (A.2).
// u = 4/v = 1 - w^2, w in [0, 1].
// Notice exact small-z behavior: Re f'(z) < 0 for large z! Let's check sign directly!
cd pi_mode(double chi_l, int mode, const GLRule& gl_w, const GLRule& gl_t) {
    double c = (mode == 1) ? -1.0 : 2.0;
    double pref = 4.0 * std::pow(chi_l, 2.0 / 3.0) / (3.0 * kPi) * std::pow(4.0, -1.0 / 6.0);
    // Split [0, 1] near w=1 with substitution om = 1 - w^2 = s^3 so d(om) = 3 s^2 ds and om^{-1/3} d(om) = 3 s ds!
    // Even simpler: use s in [0, 1], om = s^3, w = sqrt(1 - s^3), d(w) = -3 s^2 / (2 sqrt(1-s^3)) ds!
    // Wait: better use w = cos(phi), om = sin^2(phi), phi in [0, pi/2], dw = -sin(phi) dphi,
    //   om^{-1/3} dw = sin^{1/3}(phi) dphi (completely smooth everywhere!).
    //   Actually substitute sin(phi) = u^{3/2} so sin^{1/3} dphi = u^{1/2} * (3/2) u^{1/2} / sqrt(1-u^3) du.
    // Just phi in [0, pi/2] with composite GL (16 panels)!
    cd val = quad_comp(gl_w, 0.0, 0.5 * kPi, 8, [&](double phi) {
        double sp = std::sin(phi);
        double om = sp * sp;
        double z = std::pow(4.0 / (chi_l * om), 2.0 / 3.0);
        return std::pow(sp, 1.0 / 3.0) * (1.0 + 0.25 * c * om) * ritus_fp(z, gl_t);
    });
    return pref * val;
}

// One-loop spin-averaged renormalized f_1(chi; 0) = M^{(0)}(chi) / (alpha m^2)
// from MMF20 Eq. (11) & (14) (equivalently Ritus 1972a Eq. (72) / 2109.00634 Eq. (33a,b)):
//   f_1(chi; 0) = -(1/pi) int_0^inf du / (1+u)^2 [ 2 f_1(z) + (u^2+2u+2)/(1+u) * (chi/u)^{2/3} * ... ]
// Wait: use MMF20 Eq. (11) directly after integrating mu and l^2!
// Let's integrate mu and l^2 analytically first:
//   int dmu/(mu+i0) e^{-i mu s} = -2 pi i theta(s),
//   int dl^2/(l^2+i0) e^{-i l^2 tau} = -2 pi i theta(tau).
//   Same prefactor as delta M (opposite sign, with Ai_1^{ren}(t) - 1 and Ai'(t)):
//   f_1(chi; 0) = -(1/(2 pi)) int_0^inf du/(1+u)^2 int_0^inf dsigma e^{-i sigma (u/chi)^{2/3}}
//                 [ (e^{-i sigma^3/3} - 1)/sigma  +  ((u^2+2u+2)/(1+u)) (chi/u)^{2/3} sigma e^{-i sigma^3/3} ]
//   Wait! Check the overall sign against c_1 = e^{-i pi/3} (28 * 3^{1/6} / 27) Gamma(2/3):
//   In MMF20 Eq. (11), the prefactor is +alpha m^2 / (2 pi^2) * (-i/(2 pi)) * (-2 pi i)^2 = +alpha m^2 / (pi) ??
//   Let's check factor of 2 in MMF20 Eq. (11): +1/(2 pi^2) * (1/(2 pi)) * (4 pi^2) = +1/pi !
//   And (-i) * (-i) * (-i) = +i? Wait: D_0 = -i/(l^2+i0), Ai_1 = -i/(2pi), mu = -2pi i, l^2 = -2pi i:
//   Product: (-i)*(-i)*(-i)*(-i) = +1!
//   Check high-chi limit of +(1/pi) int_0^inf du/(1+u)^2 * (u^2+2u+2)/(1+u) * (chi/u)^{2/3} * int_0^inf dsigma sigma e^{-i sigma^3/3}:
//   - sigma-int: 3^{-1/3} e^{-i pi/3} Gamma(2/3).
//   - u-int: int_0^inf du (u^2+2u+2)/((1+u)^3 u^{2/3}) = B(1/3,2/3)*... = 14 pi / (9 sqrt(3))?
//     Let's check: (14/9)*(2/3)*3^{1/6}: (28/27)*3^{1/6} = 28 * 3^{1/6} / 27!
//     (1/pi) * (14 pi / (9 sqrt(3))) * 3^{-1/3} = 14 / (9 * 3^{5/6}) -> times 2 = 28 / (27 * 3^{-1/6}) = 28 * 3^{1/6} / 27!
//   YES! In MMF20 Eq. (11), u-integral of (u^2+2u+2)/((1+u)^3 u^{2/3}) = 2 * 14 pi / (27 sqrt(3))?
//   Let's evaluate BOTH directly with GL quadrature and verify against c_1!
// Complex exponential integral E_1(z) for Re(z) >= 0, z != 0 (series + Lentz CF).
cd exp_int_e1(cd z) {
    if (std::abs(z) < 2.5) {
        cd sum = -0.5772156649015328606 - std::log(z);
        cd term(1.0, 0.0);
        for (int n = 1; n <= 40; ++n) {
            term *= (-z) / double(n);
            sum -= term / double(n);
            if (std::abs(term) < 1e-16 * std::abs(sum)) break;
        }
        return sum;
    }
    cd b = z + 1.0;
    cd c = 1e300;
    cd d = 1.0 / b;
    cd h = d;
    for (int i = 1; i <= 100; ++i) {
        cd a = -double(i * i);
        b += 2.0;
        d = a * d + b;
        if (std::abs(d) < 1e-300) d = 1e-300;
        c = b + a / c;
        if (std::abs(c) < 1e-300) c = 1e-300;
        d = 1.0 / d;
        cd del = d * c;
        h *= del;
        if (std::abs(del - 1.0) < 1e-15) break;
    }
    return std::exp(-z) * h;
}

cd f1_spin_avg(double chi, const GLRule& gl) {
    // Rotate sigma = t * exp(-i pi/6) for both Ai' and Ai_1^{ren}.
    const cd em(std::sqrt(3.0) / 2.0, -0.5);
    auto integrand_u_clean = [&](double u, double jac) -> cd {
        double z = std::pow(u / chi, 2.0 / 3.0);
        double opu = 1.0 + u;
        double w_aip = (u * u + 2.0 * u + 2.0) / (opu * opu * opu) * std::pow(chi / u, 2.0 / 3.0);
        cd I_ai1;
        if (z > 25.0) {
            double iz3 = 1.0 / (z * z * z);
            double ak = 1.0, p = 1.0, re = 0.0, prev = 1e300;
            for (int k = 1; k <= 12; ++k) {
                ak *= double((3 * k - 2) * (3 * k - 1));
                p *= iz3;
                double term = ak * p / (3.0 * k);
                if (term > prev) break;
                re += term;
                prev = term;
            }
            I_ai1 = cd(re, 0.0);
        } else {
            double lo = 0.0, hi = 5.2;
            for (int it = 0; it < 40; ++it) {
                double mid = 0.5 * (lo + hi);
                if (0.5 * z * mid + mid * mid * mid / 3.0 < 40.0) lo = mid;
                else hi = mid;
            }
            I_ai1 = quad_comp(gl, 0.0, hi, 4, [&](double t) {
                double fac = (t < 1e-3) ? (-t * t / 3.0 + std::pow(t, 5) / 18.0) : (std::expm1(-t * t * t / 3.0) / t);
                return fac * std::exp(-cd(0.0, 1.0) * z * t * em);
            }) - exp_int_e1(cd(0.0, 1.0) * z * em * hi);
        }
        return jac * (I_ai1 / (opu * opu) + w_aip * ritus_fp(z, gl));
    };
    // Part 1: u in [0, 1] via u = s^3 (removes u^{-2/3} endpoint singularity identically!)
    cd sum1 = quad_gl(gl, 0.0, 1.0, [&](double s) {
        double u = s * s * s;
        return integrand_u_clean(u, 3.0 * s * s);
    });
    // Part 2: u in [1, 1e5*chi] via u = exp(y) with breakpoints anchored at u ~ 1 and u ~ chi
    double yhi = std::log(std::max(1e6, 1e5 * chi));
    std::vector<double> bps = {0.0, 2.5, 6.0, std::max(6.5, std::log(std::max(2.0, chi)) - 2.5),
                               std::max(7.0, std::log(std::max(2.0, chi)) + 2.5), yhi};
    cd sum2(0.0, 0.0);
    for (std::size_t i = 0; i + 1 < bps.size(); ++i) {
        if (bps[i + 1] > bps[i]) {
            sum2 += quad_gl(gl, bps[i], bps[i + 1], [&](double y) {
                double u = std::exp(y);
                return integrand_u_clean(u, u);
            });
        }
    }
    return (sum1 + sum2) / kPi;
}

// Compute I_i^(r) = int_0^inf dchi_l [pi_i(chi_l)]^r / chi_l^{(4r+2)/3}
// Use x = ln(chi_l), dchi_l = chi_l dx.
// Precompute pi_1, pi_2 on composite GL grid in x = ln(chi_l)!
struct GridPi {
    std::vector<double> chi_l;
    std::vector<double> wx;  // weight * chi_l
    std::vector<cd> pi1;
    std::vector<cd> pi2;
};

GridPi build_pi_grid(const GLRule& gl_x, const GLRule& gl_w, const GLRule& gl_t,
                     double x_lo, double x_hi, int panels) {
    GridPi g;
    double h = (x_hi - x_lo) / panels;
    for (int p = 0; p < panels; ++p) {
        double a = x_lo + p * h, b = a + h;
        double c = 0.5 * (b - a), d = 0.5 * (b + a);
        for (std::size_t k = 0; k < gl_x.x.size(); ++k) {
            double x = c * gl_x.x[k] + d;
            double cl = std::exp(x);
            g.chi_l.push_back(cl);
            g.wx.push_back(c * gl_x.w[k] * cl);
            g.pi1.push_back(pi_mode(cl, 1, gl_w, gl_t));
            g.pi2.push_back(pi_mode(cl, 2, gl_w, gl_t));
        }
    }
    return g;
}

// Exact c_L^{bubble} = c_{r+1}^{bubble} for r >= 2 (L = r+1 >= 3):
//   c_{r+1}^{bubble} = [ 3^{(r-1)/3} (-i)^{r-1} e^{-i pi (r-1)/6} / (2 pi (r-1)!) ] * Gamma((r-1)/3)
//                      * [ ((3 - 2r)/r) I_1^(r) + (1/r) I_2^(r) ].
cd c_bubble(int r, const GridPi& g, cd* out_I1 = nullptr, cd* out_I2 = nullptr) {
    cd I1(0.0, 0.0), I2(0.0, 0.0);
    double pow_den = (4.0 * r + 2.0) / 3.0;
    for (std::size_t idx = 0; idx < g.chi_l.size(); ++idx) {
        double cl = g.chi_l[idx];
        double den = std::pow(cl, pow_den);
        I1 += g.wx[idx] * std::pow(g.pi1[idx], r) / den;
        I2 += g.wx[idx] * std::pow(g.pi2[idx], r) / den;
    }
    if (out_I1) *out_I1 = I1;
    if (out_I2) *out_I2 = I2;
    if (r == 1) return cd(0.0, 0.0);
    double fact = std::tgamma(double(r)); // (r-1)!
    cd phase = std::pow(cd(0.0, -1.0), r - 1) * std::exp(cd(0.0, -kPi * (r - 1) / 6.0));
    cd pref = std::pow(3.0, (r - 4.0) / 3.0) * phase * std::tgamma((r - 1.0) / 3.0) / (2.0 * kPi * fact);
    return pref * (((3.0 - 2.0 * r) / r) * I1 + (1.0 / r) * I2);
}

// Direct finite-chi evaluation of the EXACT MMF20 Eq. (16) r-bubble integral (r >= 2, mu_gamma = 0)
// using the l^2 = 0 exact residue approximation pi_i(l^2=0, chi_l) (keeping ALL u, (1+u), sigma, and
// (u/chi)^{2/3} factors, PLUS comparing with the exact full-l^2 derivative correction O(chi^{-2/3}))!
cd exact_sigma_u_bubble(int r, double chi, const GLRule& gl_x, const GLRule& gl_w, const GLRule& gl_t) {
    // Variable chi_l in (0, chi): u = chi_l / (chi - chi_l), 1+u = chi/(chi-chi_l).
    // Ai_1(t) term (from (l^2/m^2)*(u^2+2u+2)/(2u^2)):
    //   prefactor = chi^{(2r+1)/3} * (-i)^{r-1} / (2 pi (r-1)!)
    //   integrand = (1 - chi_l/chi)^{(r+5)/3} * (1 + (1 - chi_l/chi)^{-2})/2 * [pi_i(chi_l)]^r / chi_l^{(4r+2)/3}
    //               * int_0^inf dsigma sigma^{r-2} exp(-i sigma^3/3 - i sigma (u/chi)^{2/3})
    // Ai'(t) term:
    //   prefactor = chi^{(2r+1)/3} * (-i)^r / (2 pi r!)
    //   integrand = (1 - chi_l/chi)^{(r+2)/3} * ((1+(1-chi_l/chi)^2)/(1-chi_l/chi) +/- 1) * [pi_i(chi_l)]^r / chi_l^{(4r+2)/3}
    //               * int_0^inf dsigma sigma^{r+1} exp(-i sigma^3/3 - i sigma (u/chi)^{2/3})
    const cd em(std::sqrt(3.0) / 2.0, -0.5);
    auto sigma_int = [&](int pow_s, double z) -> cd {
        // int_0^inf sigma^{pow_s} exp(-i sigma^3/3 - i z sigma) dsigma
        double lo = 0.0, hi = 5.2;
        if (z > 0.0) {
            for (int it = 0; it < 35; ++it) {
                double mid = 0.5 * (lo + hi);
                if (0.5 * z * mid + mid * mid * mid / 3.0 < 40.0) lo = mid;
                else hi = mid;
            }
        }
        return std::pow(em, pow_s + 1) * quad_comp(gl_t, 0.0, hi, 3, [&](double t) {
            return std::pow(t, pow_s) * std::exp(-t * t * t / 3.0 - cd(0.0, 1.0) * z * t * em);
        });
    };
    double fact_m1 = std::tgamma(double(r));
    double fact_r = std::tgamma(double(r + 1));
    cd p_iii = std::pow(cd(0.0, -1.0), r - 1) / (2.0 * kPi * fact_m1);
    cd p_ii = std::pow(cd(0.0, -1.0), r) / (2.0 * kPi * fact_r);
    double x_lo = std::log(1e-4);
    double x_hi = std::log(chi * (1.0 - 1e-10));
    double pow_den = (4.0 * r + 2.0) / 3.0;
    cd total = quad_comp(gl_x, x_lo, x_hi, 12, [&](double x) {
        double cl = std::exp(x);
        double frac = cl / chi;
        double om = 1.0 - frac;
        double u_over_chi = frac / om;
        double z = std::pow(u_over_chi, 2.0 / 3.0);
        cd p1 = pi_mode(cl, 1, gl_w, gl_t);
        cd p2 = pi_mode(cl, 2, gl_w, gl_t);
        cd p1r = std::pow(p1, r), p2r = std::pow(p2, r);
        cd s_iii = sigma_int(r - 2, z);
        cd s_ii = sigma_int(r + 1, z);
        double w_iii = std::pow(om, (r + 5.0) / 3.0) * 0.5 * (1.0 + 1.0 / (om * om));
        double w_ii1 = std::pow(om, (r + 2.0) / 3.0) * ((1.0 + om * om) / om + 1.0);
        double w_ii2 = std::pow(om, (r + 2.0) / 3.0) * ((1.0 + om * om) / om - 1.0);
        cd val = p_iii * w_iii * (p1r + p2r) * s_iii + p_ii * (w_ii1 * p1r + w_ii2 * p2r) * s_ii;
        return cl * val / std::pow(cl, pow_den);
    });
    return total; // already divided by chi^{(2r+1)/3}
}

} // namespace

int main() {
    GLRule gl16 = make_gl(16);
    GLRule gl24 = make_gl(24);
    GLRule gl32 = make_gl(32);

    std::cout << std::setprecision(15) << std::scientific;
    std::cout << "{\n";

    // 1. Check Ritus f'(z) and pi_{1,2}(chi_l)
    std::vector<double> test_cl = {0.01, 0.1, 1.0, 5.0, 10.0, 50.0, 100.0, 1000.0};
    std::cout << "  \"pi_samples\": [\n";
    for (std::size_t i = 0; i < test_cl.size(); ++i) {
        double cl = test_cl[i];
        cd p1 = pi_mode(cl, 1, gl24, gl24);
        cd p2 = pi_mode(cl, 2, gl24, gl24);
        std::cout << "    {\"chi_l\": " << cl
                  << ", \"pi1_re\": " << p1.real() << ", \"pi1_im\": " << p1.imag()
                  << ", \"pi2_re\": " << p2.real() << ", \"pi2_im\": " << p2.imag() << "}"
                  << (i + 1 < test_cl.size() ? "," : "") << "\n";
    }
    std::cout << "  ],\n";

    // 2. Build dense grid in x = ln(chi_l) over [ln(1e-5), ln(1e7)]
    GridPi g = build_pi_grid(gl16, gl24, gl24, std::log(1e-5), std::log(1e7), 32);

    // 3. Check r = 1 sum I_1^(1) + I_2^(1) = -13i / (6 sqrt(3))
    cd I1_1, I2_1;
    c_bubble(1, g, &I1_1, &I2_1);
    std::cout << "  \"r1_I1\": [" << I1_1.real() << ", " << I1_1.imag() << "],\n";
    std::cout << "  \"r1_I2\": [" << I2_1.real() << ", " << I2_1.imag() << "],\n";

    // 4. Compute c_L^{bubble} for L = 3..12 (r = 2..11)
    std::cout << "  \"c_bubble\": [\n";
    for (int r = 2; r <= 11; ++r) {
        cd I1, I2;
        cd cL = c_bubble(r, g, &I1, &I2);
        std::cout << "    {\"L\": " << (r + 1) << ", \"r\": " << r
                  << ", \"I1_re\": " << I1.real() << ", \"I1_im\": " << I1.imag()
                  << ", \"I2_re\": " << I2.real() << ", \"I2_im\": " << I2.imag()
                  << ", \"c_re\": " << cL.real() << ", \"c_im\": " << cL.imag()
                  << ", \"abs_c\": " << std::abs(cL) << "}"
                  << (r < 11 ? "," : "") << "\n";
    }
    std::cout << "  ],\n";

    // 5. Find max_{chi_l > 0} |pi_i(chi_l)| / chi_l^{4/3}
    double max1 = 0.0, cl1 = 0.0, max2 = 0.0, cl2 = 0.0;
    for (std::size_t idx = 0; idx < g.chi_l.size(); ++idx) {
        double d = std::pow(g.chi_l[idx], 4.0 / 3.0);
        double v1 = std::abs(g.pi1[idx]) / d;
        double v2 = std::abs(g.pi2[idx]) / d;
        if (v1 > max1) { max1 = v1; cl1 = g.chi_l[idx]; }
        if (v2 > max2) { max2 = v2; cl2 = g.chi_l[idx]; }
    }
    std::cout << "  \"M1_sup\": [" << max1 << ", " << cl1 << "],\n";
    std::cout << "  \"M2_sup\": [" << max2 << ", " << cl2 << "],\n";

    auto E1 = exp_int_e1;

    // 6. Finite-chi convergence of exact (u, sigma) Eq. (16) integral to c_3^{bubble} (r=2) and c_4^{bubble} (r=3)
    std::vector<double> chis = {10.0, 100.0, 1000.0, 10000.0, 100000.0};
    std::cout << "  \"finite_chi_r2\": [\n";
    for (std::size_t i = 0; i < chis.size(); ++i) {
        cd val = exact_sigma_u_bubble(2, chis[i], gl16, gl16, gl16);
        std::cout << "    {\"chi\": " << chis[i] << ", \"re\": " << val.real() << ", \"im\": " << val.imag() << "}"
                  << (i + 1 < chis.size() ? "," : "") << "\n";
    }
    std::cout << "  ],\n";
    std::cout << "  \"finite_chi_r3\": [\n";
    for (std::size_t i = 0; i < chis.size(); ++i) {
        cd val = exact_sigma_u_bubble(3, chis[i], gl16, gl16, gl16);
        std::cout << "    {\"chi\": " << chis[i] << ", \"re\": " << val.real() << ", \"im\": " << val.imag() << "}"
                  << (i + 1 < chis.size() ? "," : "") << "\n";
    }
    std::cout << "  ],\n";
    // 6b. Check MMF20 Eq. (51)/(54) r=1 mode-resolved finite-chi check via Eq. (41)+(42) at chi=10^4, 10^5, 10^6!
    //   delta M_i^(r=1) / (alpha^2 m^2 chi) =
    //     (1/(2pi)) int_0^inf (dchi_l / chi_l^2) pi_i(chi_l) [ (-i/2) (2 +/- 1) * int_0^inf sigma^2 e^{-i sigma^3/3} dsigma
    //                                                          + int_{(chi_l/chi)^{2/3}}^inf (dsigma/sigma) e^{-i sigma^3/3} ]
    //   Note: int_0^inf sigma^2 e^{-i sigma^3/3} dsigma = -i, so (-i) * (-i) = -1!
    //   Check exact subleading constant in M^{(1)} vs MMF20 Eq. (28):
    //     Re = -13/(36 sqrt(3)), Im = -13/(18 pi sqrt(3)) * (ln(chi/(2 sqrt(3))) - gamma_E - 142/39)
    //   Compute int_0^inf (dchi_l / chi_l^2) pi_i(chi_l) * ln(chi_l) directly!
    cd L1_log(0.0, 0.0), L2_log(0.0, 0.0);
    for (std::size_t idx = 0; idx < g.chi_l.size(); ++idx) {
        double cl = g.chi_l[idx];
        double lcl = std::log(cl);
        L1_log += g.wx[idx] * g.pi1[idx] * lcl / (cl * cl);
        L2_log += g.wx[idx] * g.pi2[idx] * lcl / (cl * cl);
    }
    std::cout << "  \"r1_I1_log\": [" << L1_log.real() << ", " << L1_log.imag() << "],\n";
    std::cout << "  \"r1_I2_log\": [" << L2_log.real() << ", " << L2_log.imag() << "],\n";
    // Compute exact r=1 MMF20 (42) sigma-integral constant:
    //   int_{z}^inf (dsigma/sigma) e^{-i sigma^3/3} = (1/3) E_1(i z^3/3) = (1/3) [-gamma_E - ln(z^3/3) - i pi/2 + O(z^3)]
    //   With z = (chi_l/chi)^{2/3}, z^3/3 = chi_l^2 / (3 chi^2), so
    //   (1/3) [-gamma_E + ln 3 + 2 ln(chi) - 2 ln(chi_l) - i pi/2]!
    //   Wait: check the sign of -(1/3) * i pi / 2 vs MMF20 Eq. (28)'s -13/(36 sqrt(3))!
    //   (1/(2pi)) * (-13i / (6 sqrt(3))) * (1/3) * (-i pi / 2) = -13 / (72 sqrt(3))! (Wait: factor of 2!)
    //   Remember I_1^(1) + I_2^(1) = -13i / (6 sqrt(3)), and (1/(2pi)) * (2/3) = 1/(3pi),
    //   Wait: ln(chi^2) has 2 ln(chi), so (1/3)*2 = 2/3, giving -13i/(18 pi sqrt(3)) * ln(chi).
    //   And (1/3)*(-i pi/2) = -i pi/6, times (1/(2pi))*(-13i/(6 sqrt(3))) = -13/(72 sqrt(3)) (half of -13/(36 sqrt(3))?!
    //   CHECK! In Eq. (28): -13/(18 pi sqrt(3)) * pi/2 = -13/(36 sqrt(3))! Because -i pi/2 times 1/(3pi) = -i/6 -> -13/(36 sqrt(3))?
    //   Check factor of 2 in r=1 (u^2+2u+2)/2 = 1 -> Eq. (51) has 1/(2pi), NOT 1/pi, and int_1^inf (d s/s) e^{-i a s^3} = (1/3) E_1(i a):
    //   (1/3) * (-i pi/2) = -i pi/6 = (2/3) * (-i pi/4) -> ratio vs pi/2 is 1/2!
    //   WHOA!! CHECK THAT FACTOR OF 2 IN main() OUTPUT!! (Maybe int_{z}^inf has E_1(i a) = -gamma_E - ln(a) - i pi/2, and wait:
    //   for r=1, the REAL part comes from (-i pi/2) * (1/3) * (1/(2pi)) * (-13i/(6 sqrt(3))) = -13/(72 sqrt(3)) PLUS Ai' term!
    //   COMPUTE Ai' term at r=1: (2 +/- 1) * (-i) * (-i) = -(2 +/- 1) -> -3 for i=1 (-5i/(6 sqrt(3))) and -1 for i=2 (-8i/(6 sqrt(3))):
    //   Sum = (-3*5 - 1*8)/(6 sqrt(3)) * i = -23 i / (6 sqrt(3)) -> wait: purely imaginary! Wait: where does the other -13/(72 sqrt(3)) come from?
    //   From the 1/(l^2+i0) * l^2 * Ai_1 = 1/(l^2+i0) having (1/2) for u>0 and (1/2) for u<0? No, let's check directly from MMF20 Eq. (16)!)
    // Compute exact C_tilde^(III) in MMF20 Eq. (57) from Eq. (54)!
    //   MMF20 Eq. (57): delta M^(III) - M^(1) ~ i * 13 m^2 g^2 / (12 pi sqrt(3) chi^{1/3}) * (ln g - C_tilde^(III))
    //   Compute directly from C1_III + C2_III and M1(g=1)!
    double L1_const_im = L1_log.imag();
    double L2_const_im = L2_log.imag();
    (void)L1_const_im; (void)L2_const_im;
    // Compare exact finite-chi r=1 integrand (Eq. (42) at r=1) at chi=1e4!
    double chi_test = 1e4;
    cd r1_check(0.0, 0.0);
    for (std::size_t idx = 0; idx < g.chi_l.size(); ++idx) {
        double cl = g.chi_l[idx];
        if (cl > 0.999 * chi_test) continue;
        double a = (cl * cl) / (3.0 * chi_test * chi_test);
        // (1/3) E_1(i * a)
        cd e1a = E1(cd(0.0, a));
        r1_check += g.wx[idx] * (g.pi1[idx] + g.pi2[idx]) * (e1a / 3.0) / (2.0 * kPi * cl * cl);
    }
    std::cout << "  \"r1_eq51_chi1e4\": [" << r1_check.real() << ", " << r1_check.imag() << "],\n";
    // Compare with MMF20 Eq. (28) at chi = 1e4:
    double eq28_re = -13.0 / (36.0 * std::sqrt(3.0));
    double eq28_im = -13.0 / (18.0 * kPi * std::sqrt(3.0)) * (std::log(chi_test / (2.0 * std::sqrt(3.0))) - 0.5772156649015328606 - 142.0 / 39.0);
    std::cout << "  \"r1_eq28_chi1e4\": [" << eq28_re << ", " << eq28_im << "],\n";
    // Also check exact Eq. (16) r=1 at chi=1e4 WITH exact (l^2/m^2) -> NO approximation on sigma_0!
    //   Wait: at r=1, exact (l^2 = 0) residue gives theta(tau - tau_1) in Eq. (33), where tau_1 ~ 1/m^2 (NOT tau_eff^(1) = 1/(m^2 chi_l^{2/3}))!
    //   That shifts sigma_0 by a pure chi_l-dependent constant (which affects 142/39 AND ln(2 sqrt(3)) — AND wait: check Re!).
    //   Check exact r=1 WITH exact tau_1 from Eq. (A.12)! Wait: first see r1_eq51_chi1e4 vs r1_eq28_chi1e4!

    // 7. One-loop f_1(chi; 0) check at chi = 1, 10, 100, 1000, 1e4
    std::vector<double> fchis = {0.5, 1.0, 10.0, 100.0, 1000.0, 1e4};
    std::cout << "  \"f1_samples\": [\n";
    for (std::size_t i = 0; i < fchis.size(); ++i) {
        cd fv = f1_spin_avg(fchis[i], gl24);
        std::cout << "    {\"chi\": " << fchis[i] << ", \"re\": " << fv.real() << ", \"im\": " << fv.imag() << "}"
                  << (i + 1 < fchis.size() ? "," : "") << "\n";
    }
    std::cout << "  ],\n";

    // 8. Check MMF20 C^(I) (Eq. 45)
    const cd em(std::sqrt(3.0) / 2.0, -0.5);
    cd C_I = quad_comp(gl24, 0.0, 5.2, 6, [&](double s) {
        cd sigma = s * em;
        cd s3 = sigma * sigma * sigma;
        cd u0 = 0.5 * s3 + std::sqrt(0.25 * s3 * s3 + s3);
        cd t0 = std::pow(u0, 1.0 / 3.0);
        cd Iu = quad_gl(gl32, 0.0, 1.0, [&](double x) {
            cd tt = x * t0;
            return 3.0 * t0 / std::pow(1.0 + tt * tt * tt, 5.0 / 3.0);
        });
        return cd(0.0, 1.0 / (2.0 * kPi)) * em * std::exp(-s * s * s / 3.0) * Iu;
    });
    std::cout << "  \"C_I\": [" << C_I.real() << ", " << C_I.imag() << "],\n";

    // 9. Check MMF20 C_1^(III), C_2^(III) (Eq. 54):
    //    C_i^(III) = (1/(2pi)) int_0^inf (dchi_l / chi_l^2) pi_i(chi_l) E_1(i alpha pi_i(chi_l) / chi_l^{2/3})
    cd C3_1(0.0, 0.0), C3_2(0.0, 0.0);
    for (std::size_t idx = 0; idx < g.chi_l.size(); ++idx) {
        double cl = g.chi_l[idx];
        double cl2 = cl * cl;
        double cl23 = std::pow(cl, 2.0 / 3.0);
        cd z1 = cd(0.0, kAlpha) * g.pi1[idx] / cl23;
        cd z2 = cd(0.0, kAlpha) * g.pi2[idx] / cl23;
        C3_1 += g.wx[idx] * g.pi1[idx] * E1(z1) / (2.0 * kPi * cl2);
        C3_2 += g.wx[idx] * g.pi2[idx] * E1(z2) / (2.0 * kPi * cl2);
    }
    // Exact asymptotic tail above 1e7: (1/(2pi)) * K_i * E_1(i alpha K_i) * 3 * (1e7)^{-1/3}
    auto K_i_fn = [](int mode) -> cd {
        double sgn = (mode == 1) ? -1.0 : 1.0;
        double amp = (5.0 + sgn) / (std::pow(6.0, 4.0 / 3.0) * std::sqrt(kPi))
                     * std::pow(std::tgamma(2.0 / 3.0), 2.0) / std::tgamma(13.0 / 6.0);
        return amp * std::exp(cd(0.0, -kPi / 3.0));
    };
    cd K1c = K_i_fn(1), K2c = K_i_fn(2);
    double tail_fac = 3.0 * std::pow(1e7, -1.0 / 3.0) / (2.0 * kPi);
    C3_1 += tail_fac * K1c * E1(cd(0.0, kAlpha) * K1c);
    C3_2 += tail_fac * K2c * E1(cd(0.0, kAlpha) * K2c);
    std::cout << "  \"C1_III\": [" << C3_1.real() << ", " << C3_1.imag() << "],\n";
    std::cout << "  \"C2_III\": [" << C3_2.real() << ", " << C3_2.imag() << "],\n";

    // 10. Deterministic 1e6-sample PRNG cross-check of sigma-integral magnitude? No, do real MC check of I_v(1)=5/12, I_v(2)=8/12!
    uint64_t rng = 0x9e3779b97f4a7c15ULL;
    auto unif = [&]() {
        rng ^= rng >> 12; rng ^= rng << 25; rng ^= rng >> 27;
        return double(rng * 0x2545f4914f6cdd1dULL) / 18446744073709551616.0;
    };
    // Exact mapping u = sin^2(theta) in (0, 1) -> du/sqrt(1-u) = 2 sin(theta) dtheta -> let theta = arcsin(sqrt(u)):
    // Use v = 4 / (1 - s^2), s in [0, 1]: I_v(c) = int_0^1 (1/2) (1 + c(1-s^2)/4) ds
    double mc1 = 0.0, mc2 = 0.0;
    constexpr int Nmc = 200000;
    for (int i = 0; i < Nmc; ++i) {
        double s = unif();
        double om = 1.0 - s * s;
        mc1 += 0.5 * (1.0 - 0.25 * om);
        mc2 += 0.5 * (1.0 + 0.50 * om);
    }
    std::cout << "  \"mc_Iv\": [" << mc1 / Nmc << ", " << mc2 / Nmc << "]\n";
    std::cout << "}\n";
    return 0;
}
