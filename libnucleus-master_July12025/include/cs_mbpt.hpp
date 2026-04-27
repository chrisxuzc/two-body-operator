#pragma once
#ifndef CLOSED_SHELL_MBPT_HPP
#define CLOSED_SHELL_MBPT_HPP

#include "Hamiltonian.hpp"

namespace nucleus
{

class CSMBPT
{
  public:
    static constexpr std::size_t NE = 16;

    CSMBPT(const Hamiltonian *h, const std::vector<Orbit> &filled_orbits);

    double mp0() const
    {
        double E0 = 0;
        for (int h : holes)
        {
            E0 += e[h] * (dj[h] + 1);
        }
        return E0;
    }
    double mp1() const;

    double canonical_mp2() const { return canonical_2p2h(); }
    double canonical_mp3() const { return canonical_4p2h() + canonical_2p4h() + canonical_3p3h(); }

    double canonical_2p2h() const;
    double canonical_2p4h() const;
    double canonical_4p2h() const;
    double canonical_3p3h() const;

    double bw_mp2();
    double bw_mp3();

    void bw_mp2_diag(std::array<double, NE> &f, std::array<double, NE> &df) const;
    void bw_mp3_diag(std::array<double, NE> &f, std::array<double, NE> &df) const;

    double v_cp0(int a, int b, int c, int d, int J) const { return H->get_jvmat_unnorm(a, b, c, d, J); }

    // NNPC, 5.1
    double t_cp0(int a, int b, int c, int d, int J) const { return -H->get_recouple_jvmat(b, a, d, c, J); }

  private:
    const Hamiltonian *H;
    std::array<double, NE> w;
    std::vector<int> holes;
    std::vector<int> particles;
    std::vector<int> dj;
    std::vector<double> e;
    std::vector<int> ch_J;
    std::vector<Eigen::MatrixXd> Vpppp, Vpphh, Vhhhh;
    std::vector<Eigen::MatrixXd> Epphh;

    std::vector<std::vector<std::tuple<int, int>>> ch_ph_ket, ch_hp_ket;
    std::vector<Eigen::MatrixXd> Thphp, Tphhp;
    std::vector<Eigen::MatrixXd> Ephhp;
};

} // end namespace nucleus

#endif // CLOSED_SHELL_MBPT_HPP