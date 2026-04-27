#pragma once
#ifndef LIBNUCLEUS_OPERATOR_HPP
#define LIBNUCLEUS_OPERATOR_HPP

#include "basis.hpp"
#include "util.hpp"
#include <boost/math/special_functions/bessel.hpp>
#include <boost/math/special_functions/factorials.hpp>
#include <boost/math/special_functions/gamma.hpp>
#include <cmath>
#include <eigen3/Eigen/Core>
#include <eigen3/Eigen/Eigen>
#include <gsl/gsl_integration.h>
#include <gsl/gsl_sf_bessel.h>
#include <gsl/gsl_sf_laguerre.h>

namespace nucleus
{

// there are different reduced matrix element convention
enum class WignerEckartConvention
{
    Edmonds = 0,      // see《量子力学》（曾谨言）
    Kuo = 1,          // Annals of Physics, 132(2):237 – 276, 1981.
    Normal = Edmonds, // Edmonds' convention is the most common convention
    MortenMBPT = Kuo, // Morten's code use Kuo's convention, and this code follow the convention.
};

class Operator
{
  public:
    friend class MBPT;
    friend class HartreeFock;
    friend class GamowHartreeFock;
    struct OperatorType
    {
        int rankJ, rankT, parity;
    };

    Operator() = default;
    Operator(JBasisSet basis) : jbasis(std::move(basis)) { this->reserve_1b(); }

    const JBasisSet &get_jbasis() const { return jbasis; }

    // reserve space for one-body matrix elements
    void reserve_1b() { m_op1b.setZero(jbasis.orbit_number(), jbasis.orbit_number()); }
    // reserve space for two-body matrix elements
    void reserve_2b();

    // setup_HO 系列函数必须先初始化 jbasis

    // setup Operator in Harmonic oscillator basis, with name
    void setup_HO(std::string name);

    // calculate E(lambda) transision in HO basis
    void setup_HO_El(int lambda);
    void setup_HO_EXl(int lambda);
    // calculate M(lambda) transision in HO basis
    void setup_HO_Ml(int lambda);
    // calculate Fermi transition in HO basis
    void setup_HO_Fermi();
    // calculate Gamow-Teller transition in HO basis
    void setup_HO_GamowTeller();
    // calculate E Form Factor in HO basis
    void setup_HO_EFF(int lambda, double q);
    void setup_HO_ERR(int lambda, double r);
    void setup_HO_RR(double r);
    void setup_HO_RN(double r);

    void load_GHF(const std::string &fname, const std::string &op_name);

    // note: this function will overwrite previous jbasis
    // if there is no two-body file, set op2b == ""
    void load_IMSRG(const std::string &op1b, const std::string &op2b);

    void save_IMSRG(const std::string &op1b, const std::string &op2b) const;
    void save_IMSRG_bare(const std::string &op1b, const std::string &op2b) const;

    // node: this function will overwrite previous jbasis
    // load data from `save_snt`
    void load_snt(const std::string &fname);

    // save data one file, the fromat is similar to kshell `.snt` file
    void save_snt(const std::string &fname) const;

    const std::string &name() const { return m_name; }
    int rankJ() const { return m_rankJ; }
    int rankT() const { return m_rankT; }
    int parity() const { return m_parity; }
    bool has_twobody() const { return !m_op2b.empty(); }
    const Orbit &orbit(int a) const { return jbasis.orbit(a); }
    WignerEckartConvention convention() const { return rme_convention; }
    bool is_scalar() const { return m_rankJ == 0 && m_rankT == 0 && m_parity == 1; }

    static OperatorType parse_type(std::string name);

    double get_1b(int a, int b) const
    {
        if (!check_symmetry_1b(a, b))
            return 0;
        return m_op1b(a, b);
    }
    double get_2b(int a, int b, int c, int d, int Jab, int Jcd) const
    {
        if (!check_symmetry_2b(a, b, c, d, Jab, Jcd))
            return 0;
        int phase = 1;
        if (a > b)
        {
            std::swap(a, b);
            phase *= iphase((orbit(a).j + orbit(b).j) / 2 - Jab + 1);
        }
        if (c > d)
        {
            std::swap(c, d);
            phase *= iphase((orbit(c).j + orbit(d).j) / 2 - Jcd + 1);
        }
        auto bra = jbasis.j2b_channel_label(a, b, Jab);
        auto ket = jbasis.j2b_channel_label(c, d, Jcd);
        uint32_t tag = (uint32_t(bra.index) << 16) | uint32_t(ket.index);
        auto pos = m_op2b.find(tag);
        if (pos == m_op2b.cend())
        {
            log_error_stop("cannot find the matrix element in operator");
        }
        return phase * (pos->second)(bra.position, ket.position);
    }

    void change_convention(WignerEckartConvention conv);

    bool check_symmetry_1b(int a, int b) const
    {
        bool j_symmetry = can_couple(orbit(a).j, orbit(b).j, 2 * m_rankJ);
        bool tz_symmetry = std::abs(orbit(a).tz - orbit(b).tz) == 2 * m_rankT;
        bool parity_symmetry = iphase(orbit(a).l + orbit(b).l) == m_parity;
        return j_symmetry & tz_symmetry & parity_symmetry;
    }
    bool check_symmetry_2b(int a, int b, int c, int d, int Jab, int Jcd) const
    {
        bool j_symmetry = can_couple(2 * Jab, 2 * Jcd, 2 * m_rankJ);
        bool tz_symmetry = std::abs(orbit(a).tz + orbit(b).tz - orbit(c).tz - orbit(d).tz) == 2 * m_rankT;
        bool parity_symmetry = iphase(orbit(a).l + orbit(b).l + orbit(c).l + orbit(d).l) == m_parity;
        return j_symmetry & tz_symmetry & parity_symmetry;
    }

    bool check_symmetry_2b_channel(int bra, int ker) const
    {
        const auto &ch_bra = jbasis.j2b_channel(bra);
        const auto &ch_ket = jbasis.j2b_channel(ker);
        bool j_symmetry = can_couple(2 * ch_bra.J, 2 * ch_ket.J, 2 * m_rankJ);
        bool tz_symmetry = std::abs(ch_bra.Tz - ch_ket.Tz) == 2 * m_rankT;
        bool parity_symmetry = iphase(ch_bra.Parity + ch_ket.Parity) == m_parity;
        return j_symmetry & tz_symmetry & parity_symmetry;
    }

    // 打印前`num`条轨道之间的矩阵元
    void print_1b(int num) { std::cout << m_op1b.block(0, 0, num, num) << '\n'; }

  private:
    std::string m_name;
    JBasisSet jbasis;
    int m_rankJ;
    int m_rankT;
    int m_parity;
    WignerEckartConvention rme_convention; // reduced matrix element convention

    double m_op0b;
    Eigen::MatrixXd m_op1b;
    // key = bra << 16 | ket
    std::unordered_map<uint32_t, Eigen::MatrixXd> m_op2b;
};

} // end namespace nucleus

#endif // LIBNUCLEUS_OPERATOR_HPP