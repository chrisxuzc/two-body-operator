#pragma once
#ifndef LIBNUCLEUS_CHAMILTONIAN_HPP
#define LIBNUCLEUS_CHAMILTONIAN_HPP

#include "HamiltonianReader.hpp"
#include "basis.hpp"
#include "orbit.hpp"
#include "util.hpp"
#include <eigen3/Eigen/Core>
#include <eigen3/Eigen/Dense>

namespace nucleus
{

// 按说复数的哈密顿量都不是直接得到的，一般通过GHF或者求解Woods-Saxon势得到的
// 所以比较合适的构造是先读取 `Hamiltonian`，然后通过某种方式得到 `CHamiltonian`
// 所以这个类的文件读写函数并不多
class CHamiltonian
{
  private:
    // must call this function after `jbasis` is set
    void allocate_j2b(bool has_onebody);

    void set_jvmat(int a, int b, int c, int d, int J, z64 v);
    z64 calc_mvmat(int a, int b, int c, int d) const;

  public:
    friend class GamowHartreeFock;
    CHamiltonian() {}
    // only real part, imaginary part is zero
    void setup(InteractionReader &reader);
    // real and imaginary part
    void setup(CplxInteractionReader &reader);

    void write_snt(const std::string &fname) const;

    // GSM code input format, see https://github.com/GSMUTNSR/book_codes
    void write_GSM(std::string gsm_dir) const;

    CHamiltonian reroder_to(const std::vector<Orbit> &orbits) const;

    // dump to binary
    void dump(const std::string &fname) const;
    // load binary from `dump`
    void load(const std::string &fname);

    const JBasisSet &get_jbasis() const { return jbasis; }
    const MBasisSet &get_mbasis() const { return mbasis; }
    bool empty() const { return jbasis.empty(); }
    bool has_mscheme() const { return !mbasis.empty(); }
    bool has_onebody() const { return !ch_j1b_vmat.empty(); }

    void init_mscheme();
    z64 get_m1b(int a, int b) const;
    z64 get_mvmat(int a, int b, int c, int d) const;

    z64 get_j1b(int a, int b) const;
    z64 get_jvmat(int a, int b, int c, int d, int J) const;
    z64 get_jvmat_unnorm(int a, int b, int c, int d, int J) const;

    void build_recouple_matrix();
    z64 get_recouple_jvmat(int a, int b, int c, int d, int J) const;

    z64 get_2bmonopole(int a, int b, int c, int d) const;

    std::size_t j1b_vmat_number() const
    {
        std::size_t sum = 0;
        for (auto i = 0; i < jbasis.j1b_channel_number(); ++i)
        {
            const auto &ch = jbasis.j1b_channel(i);
            if (ch.empty())
                continue;
            sum += (ch.size() * (ch.size() + 1)) / 2;
        }
        return sum;
    }
    std::size_t j2b_vmat_number() const
    {
        std::size_t sum = 0;
        for (auto i = 0; i < jbasis.j2b_channel_number(); ++i)
        {
            const auto &ch = jbasis.j2b_channel(i);
            if (ch.empty())
                continue;
            sum += (ch.size() * (ch.size() + 1)) / 2;
        }
        return sum;
    }



    //xuzc 
    void single_hole_to_PP(bool is_p);//转换m-scheme下的矩阵元 单体的
    void convert_m_to_j_scheme(bool use_JJ_pn);// 将单体从m转为j 两体部分见suhon （9.24）只转换PN

  private:
    // core under the basis set
    // it is Isotope(0, 0) for no-core calculation
    Isotope core;

    // j-scheme basis set
    JBasisSet jbasis;
    // m-scheme basis set
    MBasisSet mbasis;

    z64 zero_body = 0;
    // j-scheme interaction one-body matrix element, split with one-body channels
    std::vector<Eigen::MatrixXcd> ch_j1b_vmat;
    // j-scheme interaction two-body matrix element, split with two-body channels
    std::vector<Eigen::MatrixXcd> ch_j2b_vmat;

    TwoBodyStates_J rmat_bra; // a <= b
    TwoBodyStates_J rmat_ket; // c can be larger than d
    std::vector<Channel_label> rmat_bra_label;
    std::vector<Channel_label> rmat_ket_label;
    // recouple two-body matrix element, split with two-body channels
    std::vector<Eigen::MatrixXcd> ch_j2b_rmat;

    // m-scheme interaction two-bpdy matrix element, split with one-body channels
    std::vector<Eigen::MatrixXcd> ch_m1b_vmat;
    // m-scheme interaction two-body matrix element, split with two-body channels
    std::vector<Eigen::MatrixXcd> ch_m2b_vmat;

    // get j-scheme two-body matrix element without check
    z64 find_j2b_vmat(int a, int b, int c, int d, int J) const
    {
        auto [index, bra, ket] = jbasis.jvmat_index(a, b, c, d, J);
        return ch_j2b_vmat[index](bra, ket);
    }

    z64 find_j2b_rmat(int a, int b, int c, int d, int J) const
    {
        auto label = rmat_bra_label[jbasis.twobody_index(a, b, J)];
        int index = label.index;
        int bra = label.position;
        int ket = rmat_ket_label[jbasis.twobody_index(c, d, J)].position;
        return ch_j2b_rmat[index](bra, ket);
    }

    z64 find_m2b_vmat(int a, int b, int c, int d) const
    {
        const auto [index, bra, ket] = mbasis.mvmat_index(a, b, c, d);
        return ch_m2b_vmat[index](bra, ket);
    }

    
};

} // end namespace nucleus

#endif // LIBNUCLEUS_CHAMILTONIAN_HPP