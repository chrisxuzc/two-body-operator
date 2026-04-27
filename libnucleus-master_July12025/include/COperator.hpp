#pragma once
#ifndef LIBNUCLEUS_COPERATOR_HPP
#define LIBNUCLEUS_COPERATOR_HPP

#include "Operator.hpp"

namespace nucleus
{

class COperator
{
  public:
    friend class GMBPT;
    friend class GamowHartreeFock;
    struct OperatorType
    {
        int rankJ, rankT, parity;
    };

    COperator() = default;

    COperator(JBasisSet basis) : jbasis(std::move(basis)) { this->reserve_1b(); }

    // reserve space for one-body matrix elements
    void reserve_1b() { m_op1b.setZero(jbasis.orbit_number(), jbasis.orbit_number()); }
    // reserve space for two-body matrix elements
    void reserve_2b();

    void load_GHF(const std::string &fname, const std::string &op_name);

    // note: this function will overwrite previous jbasis
    // if there is no two-body file, set op2b == ""
    void load_IMSRG(const std::string &op1b, const std::string &op2b);

    void save_IMSRG(const std::string &op1b, const std::string &op2b) const;

    // node: this function will overwrite previous jbasis
    // load data from `save_snt`
    void load_snt(const std::string &fname);

    // save data one file, the fromat is similar to ksell `.snt` file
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

    z64 get_1b(int a, int b) const
    {
        if (!check_symmetry_1b(a, b))
            return 0;
        return m_op1b(a, b);
    }
    z64 get_2b(int a, int b, int c, int d, int Jab, int Jcd) const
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
    COperator transform(const JBasisSet &new_basis, const std::vector<Eigen::MatrixXcd> &ch_Coeff) const
    {
        COperator op = *this;
        op.transform_in_place(new_basis, ch_Coeff);
        return op;
    }
    void transform_in_place(const JBasisSet &new_basis, const std::vector<Eigen::MatrixXcd> &ch_Coeff);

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

    // 打印前`num`条轨道之间的矩阵元
    void print_1b(int num) { std::cout << m_op1b.block(0, 0, num, num) << '\n'; }

  private:
    std::string m_name;
    JBasisSet jbasis;
    int m_rankJ;
    int m_rankT;
    int m_parity;
    WignerEckartConvention rme_convention; // reduced matrix element convention

    z64 m_op0b;
    Eigen::MatrixXcd m_op1b;
    // key = bra << 16 | ket
    std::unordered_map<uint32_t, Eigen::MatrixXcd> m_op2b;
};

} // end namespace nucleus

#endif // LIBNUCLEUS_COPERATOR_HPP