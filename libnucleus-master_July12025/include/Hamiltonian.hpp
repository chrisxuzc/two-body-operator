#pragma once
#ifndef LIBNUCLEUS_HAMILTONIAN_HPP
#define LIBNUCLEUS_HAMILTONIAN_HPP

#include "HamiltonianReader.hpp"
#include "basis.hpp"
#include "orbit.hpp"
#include "threebody.hpp"
#include <eigen3/Eigen/Core>
#include <eigen3/Eigen/Dense>

namespace nucleus
{

/* 现在使用的哈密顿量中，有的有单体非对角元，有的没有
 * 对于没有单体非对角元的哪些哈密顿量，单粒子能加上两体相互作用就是完整的哈密顿量
 * 对于有单体非对角元的哈密顿量，单体加上两体是完整的哈密顿
 * 此时单粒子能就可以用来做一些额外的事情
 * 例如 HartreeFock 基中，单粒子能就不等于单体部分的对角元
 * 代码的设计思路也是这样的，所以在某些地方需要根据是否有单体部分而做不同的处理
 * [1] S. L. Jin, notes_of_nuclear_physics_calculation
 */

class Hamiltonian
{
  private:
    // must call this function after `jbasis` is set
    void allocate_j2b(bool has_onebody);

    void set_jvmat(int a, int b, int c, int d, int J, double v);
    double calc_mvmat(int a, int b, int c, int d) const;
    //xuzc cal the j-scheme 2b mat from m-shceme (1.34) in [1]
    double calc_jvmat(int a, int b, int c, int d, int J) const;

  public:
    friend class HartreeFock;
    friend class GamowHartreeFock;
    Hamiltonian() {}

    void setup(InteractionReader &reader);
    void read_me2j(const std::string &fname, double hw, int Emax);
    void read_minipack(const std::string &fname, int A, double beta);

    // 读取三体矩阵元
    // E3max: 截断参数
    // only1b: 是否只读取单体部分，使用于 Hartree-Fock 且只需要单粒子能的情况
    // fmt: 文件格式，目前支持 `me3j`, `me3j_no2b`, `boost`
    // fname: 文件名
    // fEmax: 文件中的 Emax 参数
    // fE3max: 文件中的 E3max 参数
    void read_no2b(int E3max, bool only1b, const std::string &fmt, const std::string &fname, int fEmax, int fE3max);

    void dump_no2b(const std::string &fname) const { no2bme->dump_packno2b(fname); }

    // add Trel related terms to interaction, use JbasisSet's hbar_omega
    // this function is only for bare interaction in HO basis
    // it will rewrite the one-body terms with calculated values in HO basis
    void add_Trel(int A, double beta);

    // just add beta(Hcom - 3/2hw), using empirical hw = 41A^-1/3
    // `add_Trel`: one-body = bare (T + Hcom-term) in HO basis
    // this      : one-body = old one-body + Hcom-term
    // this is for shell-model with core, `vA` is the valence nucleon number
    // 这个目前有问题，不知道出在哪里
    void add_empirical_Hcom(int vA, double beta);

    // 这个函数只负责 jbasis, ch_j1b_vmat, ch_j2b_vmat 的截断
    // 并且只处理 oslo 排列的谐振子基，其他情况的行为是不确定的
    // 三体力，m-scheme，recouple 等都不做处理，对这些的操作应该在截断之后进行
    void truncate(int Emax);

    // 将矩阵元写入到文件中
    // 这些函数以及后面的 write_Oslo 系列函数都只会把矩阵元原封不动地写入到文件中
    // 你需要自己注意当前的矩阵元是否包含 Trel 项

    // write to me2j format
    void write_me2j(const std::string &fname) const;
    // 写成 kshell 的 `.snt` 格式文件
    void write_snt(const std::string &fname) const;
    // xuzc write m-scheme snt file for check
    void write_snt_m(const std::string &fname) const;

    // 写成 Oslo系列 的格式
    // 它们会计算 Trel 相关的项

    // 原始的 Oslo 格式
    void write_Oslo(const std::string &sp_file, const std::string &int_file) const;
    // 完整信息的 Oslopack 格式
    void write_Oslopack(const std::string &int_file) const;
    // 精简信息的 Oslopack 格式
    void write_minipack(const std::string &int_file) const;
    // nicolas GSM 格式，也许需要实空间相互作用去跑 GSM
    void write_GSM(std::string gsm_dir) const;

    // dump to binary
    void dump(const std::string &fname) const;
    // load binary from `dump`
    void load(const std::string &fname);

    const JBasisSet &get_jbasis() const { return jbasis; }
    const MBasisSet &get_mbasis() const { return mbasis; }

    Hamiltonian reroder_to(const std::vector<Orbit> &orbits) const;

    bool empty() const { return jbasis.empty(); }
    bool has_mscheme() const { return !mbasis.empty(); }
    bool has_onebody() const { return !ch_j1b_vmat.empty(); }

    void init_mscheme();
    // xuzc convert_m_to_j_scheme
    void convert_m_to_j_scheme(bool use_JJ_pn);
    // xuzc trans proton_hole_to_PP in m-scheme
    void single_hole_to_PP(bool is_p);
    double get_m1b(int a, int b) const;
    double get_mvmat(int a, int b, int c, int d) const;

    Isotope get_core() const { return core; }
    double get_zero_body() const { return zero_body; }
    double get_j1b(int a, int b) const;
    double get_jvmat(int a, int b, int c, int d, int J) const;
    double get_jvmat_unnorm(int a, int b, int c, int d, int J) const;

    void build_recouple_matrix();
    double get_recouple_jvmat(int a, int b, int c, int d, int J) const;

    double get_2bmonopole(int a, int b, int c, int d) const;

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

    const Eigen::MatrixXd &get_j1b_vmat_of_channel(int ch_idx) const { return ch_j1b_vmat[ch_idx]; }

    const Eigen::MatrixXd &get_j2b_vmat_of_channel(int ch_idx) const { return ch_j2b_vmat[ch_idx]; }
    const Eigen::MatrixXd &get_j2b_vmat_of_channel(int P, int Tz, int J)
    {
        int index = TwoBodyStates_J::channel_index(P, Tz, J);
        return ch_j2b_vmat[index];
    }

    // a struct to store diagonal and single-excitation matrix elements
    // for each condition, there are some difference
    // see the comments of `diag_mvmat` and `sgex_mvmat`
    struct mVItem
    {
        double v_1b;
        std::vector<double> v_2b;
    };

    // get diagonal matrix elements
    const mVItem &get_mvmat_diag(int a) const { return diag_mvmat[a]; };
    // get single-excitation matrix elements
    const mVItem &get_mvmat_sgex(int a, int b) const
    {
        auto lba = mbasis.m1b_channel_label(a);
        auto lbb = mbasis.m1b_channel_label(b);
        std::size_t ab_index = lba.position * mbasis.m1b_channel(lba.index).size() + lbb.position;
        return sgex_mvmat[lba.index][ab_index];
    }

  private:
    // core under the basis set
    // it is Isotope(0, 0) for no-core calculation
    Isotope core;

    // j-scheme basis set
    JBasisSet jbasis;
    // m-scheme basis set
    MBasisSet mbasis;

    double zero_body = 0;
    // j-scheme interaction one-body matrix element, split with one-body channels
    std::vector<Eigen::MatrixXd> ch_j1b_vmat;
    // j-scheme interaction two-body matrix element, split with two-body channels
    std::vector<Eigen::MatrixXd> ch_j2b_vmat;

    TwoBodyStates_J rmat_bra; // a <= b
    TwoBodyStates_J rmat_ket; // arbitrary order of c, d
    std::vector<Channel_label> rmat_bra_label;
    std::vector<Channel_label> rmat_ket_label;
    // recouple two-body matrix element, split with two-body channels
    std::vector<Eigen::MatrixXd> ch_j2b_rmat;

    // the one-body matrix elements of hamiltonian can be split into two parts
    // 1. diagonal matrix elements, V_{aa}
    // 2. single-excitation matrix elements, V_{ab}
    // the two-body matrix elements of hamiltonian can be split into three kinds
    // 1. diagonal matrix elements, V_{abab}
    // 2. single-excitation matrix elements, V_{akbk}
    // 3. double-excitation matrix elements, V_{abcd}

    // diagonal matrix elements
    // stroe the diagonal matrix elements of hamiltonian
    // v_1b: V_{aa}
    // v_2b: V_{abab}
    std::vector<mVItem> diag_mvmat;
    // single-excitation matrix elements
    // stroe the single-excitation matrix elements of hamiltonian
    // v_1b: V_{ab}
    // v_2b: V_{akbk}
    std::vector<std::vector<mVItem>> sgex_mvmat;

    // m-scheme interaction two-bpdy matrix element, split with one-body channels
    std::vector<Eigen::MatrixXd> ch_m1b_vmat;
    // m-scheme interaction two-body matrix element, split with two-body channels
    std::vector<Eigen::MatrixXd> ch_m2b_vmat;

    // three-body matrix elements
    std::unique_ptr<NO2BME> no2bme;

    // get j-scheme two-body matrix element without check
    double find_j2b_vmat(int a, int b, int c, int d, int J) const
    {
        auto [index, bra, ket] = jbasis.jvmat_index(a, b, c, d, J);
        return ch_j2b_vmat[index](bra, ket);
    }

    double find_j2b_rmat(int a, int b, int c, int d, int J) const
    {
        auto label = rmat_bra_label[jbasis.twobody_index(a, b, J)];
        int index = label.index;
        int bra = label.position;
        int ket = rmat_ket_label[jbasis.twobody_index(c, d, J)].position;
        return ch_j2b_rmat[index](bra, ket);
    }

    double find_m2b_vmat(int a, int b, int c, int d) const
    {
        const auto [index, bra, ket] = mbasis.mvmat_index(a, b, c, d);
        return ch_m2b_vmat[index](bra, ket);
    }
};

} // end namespace nucleus

#endif // LIBNUCLEUS_HAMILTONIAN_HPP