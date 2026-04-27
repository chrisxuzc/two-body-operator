#pragma once
#ifndef LIBNUCLEUS_HARMONIC_OSCILLATOR_HPP
#define LIBNUCLEUS_HARMONIC_OSCILLATOR_HPP

#include "basis.hpp"
#include "constant.hpp"
#include "orbit.hpp"
#include "util.hpp"
#include <eigen3/Eigen/Core>
#include <eigen3/Eigen/Dense>
#include <eigen3/Eigen/Eigen>

namespace nucleus
{

class HarmonicOscillator
{
  public:
    static constexpr double epsilon = 1e-12;

    HarmonicOscillator(double hbar_omega) : m_hbar_omega(hbar_omega) {}
    double hbar_omega() const { return m_hbar_omega; }
    double get_hw() const { return m_hbar_omega; }
    double get_alpha() const { return std::sqrt(mac2 * m_hbar_omega) / hbarc; }
    // 特征长度 b = 1/\alpha
    double characteristic_length() const { return 1. / get_alpha(); }
    // alias of `characteristic_length`
    double get_b() const { return characteristic_length(); }
    void set_hw(double hw) { m_hbar_omega = hw; }
    void set_empirical_hw(int A) { m_hbar_omega = 41 / std::cbrt(A); }
    void set_Blomqvist_Molinari_hw(int A)
    {
        double inv_cbrt_A = 1. / std::cbrt(A);
        m_hbar_omega = inv_cbrt_A * (45 - 25 * inv_cbrt_A);
    }

    template <typename T>
    T wavefunction(int n, int l, T r) const
    {
        const double alpha = get_alpha();
        const T x = alpha * r;
        return NormHO(n, l) * std::pow(alpha, 1.5) * std::pow(x, l) * std::exp(-0.5 * x * x) *
               laguerre(n, l + 0.5, x * x);
    }

    template <typename T>
    T k_wavefunction(int n, int l, T k) const
    {
        const double b = characteristic_length();
        const T x = k * b;
        return iphase(n) * NormHO(n, l) * std::pow(b, 1.5) * std::pow(x, l) * std::exp(-0.5 * x * x) *
               laguerre(n, l + 0.5, x * x);
    }

    // kinetic energy in Harmonic Oscillator basis (without hbar omega)
    static double numEk(int na, int nb, int l)
    {
        if (na == nb)
            return (2 * na + l + 1.5) / 2;
        if (na == nb + 1)
            return std::sqrt(na * (na + l + 0.5)) / 2;
        if (nb == na + 1)
            return std::sqrt(nb * (nb + l + 0.5)) / 2;
        return 0;
    }

    // HarmonicOscillator potential (without hbar omega)
    static double numVho(int na, int nb, int l)
    {
        if (na == nb)
            return (2 * na + l + 1.5) / 2;
        if (na == nb + 1)
            return -std::sqrt(na * (na + l + 0.5)) / 2;
        if (nb == na + 1)
            return -std::sqrt(nb * (nb + l + 0.5)) / 2;
        return 0;
    }

    void prepare_moshinsky(int Nmax);
    double get_moshinsky(int N, int L, int n, int l, int n1, int l1, int n2, int l2, int lambda);

    bool k1k2_is_zero(const Orbit &ob1, const Orbit &ob2, const Orbit &ob3, const Orbit &ob4)
    {
        const int f12 = 2 * ob1.n + ob1.l + 2 * ob2.n + ob2.l;
        const int f34 = 2 * ob3.n + ob3.l + 2 * ob4.n + ob4.l;
        const int delta_f = std::abs(f12 - f34);
        if (delta_f == 0 || delta_f == 2)
            return false;
        else
            return true;
    }

    // 非归一化的，没有 hbar omega 的 r1r2
    double num_r1r2(const Orbit &ob1, const Orbit &ob2, const Orbit &ob3, const Orbit &ob4, int J);
    // 非归一化的，没有 hbar omega 的 p1p2
    double num_k1k2(const Orbit &ob1, const Orbit &ob2, const Orbit &ob3, const Orbit &ob4, int J);

    // 循环都是一样的，其实完全可以一起算，注意也是非归一化的
    std::tuple<double, double> num_k1k2_r1r2( //
        const Orbit &ob1, const Orbit &ob2, const Orbit &ob3, const Orbit &ob4, int J);

    // 对应 Oslo 文件格式的后三列，注意也是非归一化的
    std::tuple<double, double, double> num_Oslo( //
        const Orbit &ob1, const Orbit &ob2, const Orbit &ob3, const Orbit &ob4, int J);

    // generate harmonic oscillator basis with 2n+l <= Nmax
    // order = "Oslo" or "me2j", other arguments equals to "Oslo"
    JBasisSet make_ho_basis(int Emax, const std::string &order = "Oslo") const;

    static double NormHO(int n, int l)
    {
        return (1 << (n + l + 1)) / std::sqrt(sqrt_pi * u64_binomial(2 * n + 2 * l + 1, l + 1) *
                                              u64_binomial(2 * n + l, n) * factorial(l + 1));
    }

    // NormHOInt(na, nb, l) = NormHO(na, l) * NormHO(nb, l) / 2
    // for radius integral
    static double NormHOInt(int na, int nb, int l)
    {
        return (1 << (na + nb + 2 * l + 1)) /
               std::sqrt(pi * u64_binomial(2 * na + 2 * l + 1, l + 1) * u64_binomial(2 * na + l, na) *
                         u64_binomial(2 * nb + 2 * l + 1, l + 1) * u64_binomial(2 * nb + l, nb)) /
               factorial(l + 1);
    }

    // gauss-laguerre quadrature for alpha = l + 0.5
    // 最好保持 n <= 50，更大的情况下，算法可能会失效
    // n <= 50 对于大部分情况已经够用了
    static void gauss_laguerre(std::vector<double> &x, std::vector<double> &w, int n, int l)
    {
        Eigen::VectorXd diag(n);
        Eigen::VectorXd sub_diag(n - 1);
        for (int k = 0; k < n; ++k)
        {
            diag(k) = 2 * k + l + 1.5;
            if (k != n - 1)
                sub_diag(k) = std::sqrt((k + 1) * (k + l + 1.5));
        }
        Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> solver;
        solver.computeFromTridiagonal(diag, sub_diag);
        x.resize(n);
        w.resize(n);
        auto vals = solver.eigenvalues();
        auto vecs = solver.eigenvectors().row(0);
        for (int k = 0; k < n; ++k)
        {
            x[k] = vals[k];
            w[k] = std::tgamma(l + 1.5) * vecs(k) * vecs(k);
        }
    }

    double integral(int na, int nb, int l, std::function<double(double)> V)
    {
        double alpha = std::sqrt(mac2 * m_hbar_omega) / hbarc;
        std::vector<double> x, w;
        gauss_laguerre(x, w, 50, l);
        double sum = 0;
        double norm = NormHOInt(na, nb, l);
        for (std::size_t i = 0; i < x.size(); ++i)
        {
            double fx = norm * laguerre(na, l + 0.5, x[i]) * laguerre(nb, l + 0.5, x[i]) * V(std::sqrt(x[i]) / alpha);
            sum += fx * w[i];
        }
        return sum;
    }

    // It only works for la + lb + lambda = even
    // But luckily that's what we need for electric and magnetic operator
    // see Suhonen, eq (6.32), (6.41)
    double fast_radial_integral(int na, int la, int nb, int lb, int lambda)
    {
        if (isodd(la + lb + lambda))
            return std::nan("");
        int ta = std::max((lb - la + lambda) / 2, 0);
        int tb = std::max((la - lb + lambda) / 2, 0);
        int s_min = std::max(0, std::max(na - ta, nb - tb));
        int s_max = std::min(na, nb);
        double pre_sum =
            iphase(na + nb) * factorial(ta) * factorial(tb) *
            std::sqrt(factorial(na) * factorial(nb) / (std::tgamma(na + la + 1.5) * std::tgamma(nb + lb + 1.5)));
        double sum = 0;
        for (int s = s_min; s <= s_max; ++s)
        {
            sum += std::tgamma((la + lb + lambda) / 2 + s + 1.5) / //
                   (factorial(s) * factorial(na - s) * factorial(nb - s) * factorial(s + ta - na) *
                    factorial(s + tb - nb));
        }
        return pre_sum * sum;
    }

  private:
    double m_hbar_omega;
    static int cached_emax;
    static parallel_map<uint64_t, double> moshinsky_cache;

    static uint64_t mosh_hash(int N, int L, int n, int l, int n1, int l1, int n2, int l2, int lambda)
    {
        return (uint64_t(N) << 56) | (uint64_t(L) << 49) | (uint64_t(n) << 42) | (uint64_t(l) << 35) |
               (uint64_t(n1) << 28) | (uint64_t(l1) << 21) | (uint64_t(n2) << 14) | (uint64_t(l2) << 7) |
               (uint64_t(lambda));
    }
    static uint64_t mosh_unhash(uint64_t key, int &N, int &L, int &n, int &l, int &n1, int &l1, int &n2, int &l2,
                                int &lambda)
    {
        N = (key >> 56) & 0x7F;
        L = (key >> 49) & 0x7F;
        n = (key >> 42) & 0x7F;
        l = (key >> 35) & 0x7F;
        n1 = (key >> 28) & 0x7F;
        l1 = (key >> 21) & 0x7F;
        n2 = (key >> 14) & 0x7F;
        l2 = (key >> 7) & 0x7F;
        lambda = key & 0x7F;
        return key;
    }
};

} // end namespace nucleus

#endif // LIBNUCLEUS_HARMONIC_OSCILLATOR_HPP