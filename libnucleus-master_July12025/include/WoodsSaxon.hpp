#pragma once
#ifndef LIBNUCLEUS_WOODS_SAXON_HPP
#define LIBNUCLEUS_WOODS_SAXON_HPP

#include "HarmonicOscillator.hpp"
#include "util.hpp"

namespace nucleus
{

class WoodsSaxon
{
  public:
    WoodsSaxon(Isotope iso)
    {
        m_iso = iso;
        int A = m_iso.getA();
        m_V0 = 51;
        m_VLS0 = 0.44 * m_V0 * 1.27 * 1.27;
        m_R = 1.27 * std::cbrt(A);
        m_a = 0.67;
    }

    double Vws(double r) const { return -m_V0 / (1 + std::exp((r - m_R) / m_a)); }
    double Vc(double r) const
    {
        if (r <= m_R)
            return 1.44 * m_iso.getZ() * (3 - std::pow(r / m_R, 2)) / (2 * m_R);
        else
            return 1.44 * m_iso.getZ() / r;
    }

    double Vls(double r) const
    {
        double t = std::exp((r - m_R) / m_a);
        return -m_VLS0 / (r * m_a) * t / (1 + t) / (1 + t);
    }

    double Vp(int l, int j, double r) const
    {
        return Vws(r) + Vc(r) + 0.5 * (j * (j + 2) / 4. - l * (l + 1) - 0.75) * Vls(r);
    }

    double Vn(int l, int j, double r) const { return Vws(r) + 0.5 * (j * (j + 2) / 4. - l * (l + 1) - 0.75) * Vls(r); }

    void solve_with_HO(HarmonicOscillator &ho)
    {
        Eigen::MatrixXd H(10, 10);
        int l = 0;
        int j = 1;
        double alpha = ho.get_alpha();
        for (int na = 0; na < 10; ++na)
        {
            for (int nb = 0; nb < 10; ++nb)
            {
                H(na, nb) = ho.get_hw() * ho.numEk(na, nb, l) +
                            ho.integral(na, nb, l, [l, j, this](double r) { return Vp(l, j, r); });
            }
        }
        std::cout << H << '\n';
        Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> solver(H);
        auto vals = solver.eigenvalues();
        auto vecs = solver.eigenvectors();
        std::cout << vals.transpose() << '\n';
        std::cout << vecs << '\n';
    }

    void solve_in_coordinate()
    {
        int N = 300;
        double delta_r = 0.05;
        Eigen::MatrixXd H(N, N);
        int l = 0;
        int j = 1;
        double efactor = hbarc * hbarc / (2 * mac2);
        Eigen::VectorXd dv(N);
        Eigen::VectorXd ev = Eigen::VectorXd::Constant(N - 1, efactor / (delta_r * delta_r));
        for (int i = 0; i < N; ++i)
        {
            double r = (i + 1) * delta_r;
            dv[i] = 2 * efactor / (delta_r * delta_r) + Vp(l, j, r) + efactor * l * (l + 1) / (r * r);
        }
        Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> solver;
        solver.computeFromTridiagonal(dv, ev);
        std::cout << solver.eigenvalues().head(10) << '\n';
    }

  private:
    double m_R;
    double m_a;
    double m_V0;
    double m_VLS0;
    Isotope m_iso;
};

} // end namespace nucleus

#endif // LIBNUCLEUS_WOODS_SAXON_HPP