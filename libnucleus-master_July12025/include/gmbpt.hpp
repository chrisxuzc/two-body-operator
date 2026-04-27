#pragma once
#ifndef LIBNUCLEUS_GAMOW_GMBPT_HPP
#define LIBNUCLEUS_GAMOW_GMBPT_HPP

#include "CHamiltonian.hpp"
#include "COperator.hpp"
#include "HamiltonianReader.hpp"
#include "gmbpt.hpp"

namespace nucleus
{

// 能量分母离散点的个数
constexpr std::size_t GMBPT_Energy_points = 16;
static_assert(GMBPT_Energy_points % 2 == 0);
static_assert(GMBPT_Energy_points >= 9);

enum GmbptOrder
{
    Mixed = 1,
    Second = 2,
    Third = 3
};

struct GMBPT_configs
{
    z64 shift_1b;
    z64 shift_2b;
    GmbptOrder sbox_order;
    GmbptOrder qbox_order;
    bool use_pade = false;
    std::vector<Orbit> valence_orbits;
    std::vector<Orbit> core_orbits;
    std::vector<Orbit> pole_orbits;
    void set_order(const std::string &order)
    {
        auto pos = order.find_first_of("-,;/\\|");
        if (pos == std::string::npos)
        {
            sbox_order = parse_order(order);
            qbox_order = sbox_order;
        }
        else
        {
            sbox_order = parse_order(order.substr(0, pos));
            qbox_order = parse_order(order.substr(pos + 1));
        }
    }
    static GmbptOrder parse_order(std::string order)
    {
        order = lowercase(order);
        if (order == "mixed")
            return Mixed;
        else if (order == "2" || order == "2nd" || order == "second")
            return Second;
        else if (order == "3" || order == "3rd" || order == "third")
            return Third;
        log_error_stop("unrecognized mbpt order: ", order);
        return Second;
    }
    // 使得 valence_orbits 中的轨道顺序与 basis 中的顺序一致
    // 实际上这没什么意义，只是为了和老程序保持一致
    void follow_order(const JBasisSet &basis);
};

class GMBPT
{
  public:
    static constexpr std::size_t NE = GMBPT_Energy_points;
    using MatEle_t = std::array<z64, NE>;
    using ChMatEle_t = std::array<Eigen::MatrixXcd, NE>;
    GMBPT(const CHamiltonian *h, const GMBPT_configs &config);

    void add_operator(COperator op)
    {
        // op.save_IMSRG("bare_before_" + op.name() + "_1b.dat", "");
        // bare_ops1.emplace_back(std::move(op));
        op.change_convention(WignerEckartConvention::Kuo);
        bare_ops.emplace_back(std::move(op));
        // bare_ops1.emplace_back(std::move(op));
        // op.save_IMSRG("bare_after_" + op.name() + "_1b.dat", "");
        // log_info("WignerEckartConvention::Kuo");
    }

    z64 op_1b(int a, int c) const { return current_op->get_1b(a, c); }
    z64 op_2b(int a, int b, int c, int d, int Jab, int Jcd) const { return current_op->get_2b(a, b, c, d, Jab, Jcd); }

    const Orbit &jorbit(int a) const { return H->get_jbasis().orbit(a); }

    class OrbitType
    {
      public:
        OrbitType() : m_particle(false), m_valence(false), m_pole(false) {}
        bool is_hole() const { return m_particle == false; }
        bool is_particle() const { return m_particle == true; }
        bool is_outside() const { return m_valence == false; }
        bool is_valence() const { return m_valence == true; }
        bool is_pole() const { return m_pole == true; }

        void set_hole() { m_particle = false; }
        void set_particle() { m_particle = true; }
        void set_outside() { m_valence = false; }
        void set_valence() { m_valence = true; }
        void set_pole() { m_pole = true; }

      private:
        bool m_particle : 1;
        bool m_valence : 1;
        bool m_pole : 1;
    };

    bool is_hole(int a) const { return orbit_type_map[a].is_hole(); }
    bool is_particle(int a) const { return orbit_type_map[a].is_particle(); }
    bool is_outside(int a) const { return orbit_type_map[a].is_outside(); }
    bool is_valence(int a) const { return orbit_type_map[a].is_valence(); }
    bool is_pole(int a) const { return orbit_type_map[a].is_pole(); }

    void diag_2bpp_first(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void diag_2bpp_second(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void diag_2bpp_third(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void diag_2bhp_first(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void diag_2bhp_second(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void diag_2bhp_third(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void diag_2bhh_first(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void diag_2bhh_second(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void diag_2bhh_third(int a, int b, int c, int d, int J, MatEle_t &ans) const;

    void get1bp_second(int a, int c, MatEle_t &ans);
    void get1bp_third(int a, int c, MatEle_t &ans);
    void get1bh_second(int a, int c, MatEle_t &ans);
    void get1bh_third(int a, int c, MatEle_t &ans);

    void get1B_diagrams(int tz, int parity, int j, ChMatEle_t &sbox);
    void get1B_diagrams_split(int tz, int parity, int j, ChMatEle_t &sbox2, ChMatEle_t &sbox3, bool has_third);

    void precalculate_1B_to_2B();
    void get1B_diagrams_to_2B(int tz, int parity, int J, ChMatEle_t &sbox);
    void get2B_diagrams(int tz, int parity, int J, ChMatEle_t &qbox);
    void get2B_diagrams_all(int tz, int parity, int J, ChMatEle_t &sbox, ChMatEle_t &qbox);

    void solve1b_EKK();
    void solve2b_EKK();
    static void fold(const std::array<Eigen::MatrixXcd, NE / 2> &qbox, const Eigen::MatrixXcd &h0,
                     const std::array<z64, NE / 2> &mesh, Eigen::MatrixXcd &qfold);

    // calculate current operator
    void eff_operator_1b();
    void fold_eff_op_1b();

    // calculate all operator
    void eff_operators(const std::string &out_dir);

    static void derivate_3x3_grid(std::array<z64, 9> grid, z64 &d00, z64 &d01, z64 &d02, z64 &d11);

    CHamiltonian get_valence_space_Hamiltonian() const
    {
        mbptReader reader(this);
        CHamiltonian msH;
        msH.setup(reader);
        return msH;
    }
    std::vector<COperator> bare_ops1;

  private:
    const CHamiltonian *H;
    std::vector<COperator> bare_ops;
    std::vector<COperator> eff_ops;
    int lambda;
    const COperator *current_op;

    Isotope core;
    GmbptOrder sbox_order;
    GmbptOrder qbox_order;
    bool use_pade;
    JBasisSet vs_basis;               // valance space basis
    std::vector<int> map_vs_to_total; // map valence space orbit index to total sapce
    std::vector<int> map_total_to_vs; // map total space orbit index to valence space
    std::vector<int> l;               // j-orbit l quantum number
    std::vector<int> dj;              // j-orbit j quantum number
    std::vector<int> tz;              // j-orbit tz quantum number
    std::vector<z64> e;               // j-orbit energy
    std::vector<z64> ev;              // j-orbit energy, hole energy is opposite
    static constexpr z64 dw = 0.001;
    std::array<z64, NE / 2> mesh1b;
    std::array<z64, NE / 2> mesh2b;
    MatEle_t e1b;
    MatEle_t e2b;
    MatEle_t e1b_t1;
    MatEle_t e1b_t2;
    std::vector<int> particles;
    std::vector<int> holes;
    std::vector<int> pole_orbits;
    std::vector<OrbitType> orbit_type_map;

    std::vector<MatEle_t> NE_sbox;
    std::vector<ChMatEle_t> NE_qbox;
    std::vector<ChMatEle_t> NE_qsbox;
    Eigen::MatrixXcd sbox0, sbox1, sbox2;
    Eigen::MatrixXcd thetaPP, teff;
    Eigen::MatrixXcd theta0, theta1, theta2;
    Eigen::MatrixXcd theta00, theta01, theta02, theta11;

    bool sbox_calculated = false;
    bool qbox_calculated = false;

    // 第一个指标：另一个粒子的轨道编号
    // 第二个指标：当前粒子的轨道编号
    std::vector<std::vector<std::tuple<ChMatEle_t, ChMatEle_t>>> diag1b_to_2b_map;

    // to store result
    // 由于价空间的哈密顿量不会很大，所以就用vector凑合一下
    // 反正这也不是性能攸关的地方
    std::vector<z64> vs_sp_energy;
    std::vector<CplxInteractionReader::V1bItem> vs_veff1b;
    std::vector<CplxInteractionReader::V2bItem> vs_veff2b;

    class mbptReader : public CplxInteractionReader
    {
      public:
        mbptReader(const GMBPT *parent) : parent(parent)
        {
            veff1b_iter = parent->vs_veff1b.begin();
            veff2b_iter = parent->vs_veff2b.begin();
        }
        bool has_onebody() override { return true; }
        bool eof1b() override { return veff1b_iter == parent->vs_veff1b.end(); }
        bool eof2b() override { return veff2b_iter == parent->vs_veff2b.end(); }
        V1bItem nextV1b() override
        {
            V1bItem item = *veff1b_iter;
            ++veff1b_iter;
            return item;
        }
        V2bItem nextV2b() override
        {
            V2bItem item = *veff2b_iter;
            ++veff2b_iter;
            return item;
        }
        JBasisSet get_basis() override
        {
            std::vector<Orbit> vs_orbits = parent->vs_basis.get_orbits();
            { // remap n quantum number, for GSM code. (if no other one want to remap it)
                auto t = JBasisSet(vs_orbits);
                for (int ch_idx = 0; ch_idx < t.j1b_channel_number(); ++ch_idx)
                {
                    const auto &ch = t.j1b_channel(ch_idx);
                    if (ch.empty())
                        continue;
                    for (int a_idx = 0; a_idx < ch.size(); ++a_idx)
                    {
                        const int va = ch[a_idx];
                        vs_orbits[va].n = a_idx;
                        const int a = parent->map_vs_to_total[va];
                        if (parent->is_pole(a))
                        {
                            vs_orbits[va].n = 0;
                            vs_orbits[ch[0]].n = a_idx;
                        }
                    }
                }
            }
            for (int va = 0; va < parent->vs_basis.orbit_number(); ++va)
            {
                vs_orbits[va].energy = parent->vs_sp_energy[va].real();
                vs_orbits[va].ienergy = parent->vs_sp_energy[va].imag();
            }
            return JBasisSet(vs_orbits);
        }
        Isotope get_core() override
        {
            int h_p = 0, h_n = 0;
            for (int va = 0; va < parent->vs_basis.orbit_number(); ++va)
            {
                const int a = parent->map_vs_to_total[va];
                const auto &oa = parent->jorbit(a);
                if (parent->is_hole(a))
                {
                    h_p += (oa.tz == -1 ? oa.j + 1 : 0);
                    h_n += (oa.tz == 1 ? oa.j + 1 : 0);
                }
            }
            auto pcore = parent->core;
            return Isotope(pcore.getZ() - h_p, pcore.getN() - h_n);
        }

      private:
        const GMBPT *parent;
        std::vector<CplxInteractionReader::V1bItem>::const_iterator veff1b_iter;
        std::vector<CplxInteractionReader::V2bItem>::const_iterator veff2b_iter;
    };

    // 1234
    z64 v_cp0(int a, int b, int c, int d, int J) const { return H->get_jvmat_unnorm(a, b, c, d, J); }

    // 1324
    z64 v_cp1(int a, int b, int c, int d, int J) const
    {
        return double(iphase((dj[b] + dj[d]) / 2 - J + 1)) * r_cp0(a, c, d, b, J);
    }

    // 1423
    z64 v_cp2(int a, int b, int c, int d, int J) const
    {
        return double(iphase((dj[a] + dj[d]) / 2 - J + 1)) * t_cp0(a, d, c, b, J);
    }

    z64 t_cp0(int a, int b, int c, int d, int J) const { return -r_cp0(b, a, d, c, J); }

    z64 r_cp0(int a, int b, int c, int d, int J) const { return H->get_recouple_jvmat(a, b, c, d, J); }

    using fn_diag_1b = void (GMBPT::*)(int a, int c, MatEle_t &ans) const;
    using fn_diag_2b = void (GMBPT::*)(int a, int b, int c, int d, int J, MatEle_t &ans) const;

    void sum2b_abcd(int a, int b, int c, int d, int J, MatEle_t &ans, fn_diag_2b fn) const;
    void sum2b_ab(int a, int b, int c, int d, int J, MatEle_t &ans, fn_diag_2b fn) const;
    void sum2b_cd(int a, int b, int c, int d, int J, MatEle_t &ans, fn_diag_2b fn) const;

    // ***** one-body particle diagrams *****
    void diag_1bp_1(int a, int c, MatEle_t &ans) const;
    void diag_1bp_2(int a, int c, MatEle_t &ans) const;
    void diag_1bp_3(int a, int c, MatEle_t &ans) const;
    void diag_1bp_4(int a, int c, MatEle_t &ans) const;
    void diag_1bp_5(int a, int c, MatEle_t &ans) const;
    void diag_1bp_6(int a, int c, MatEle_t &ans) const;
    void diag_1bp_7(int a, int c, MatEle_t &ans) const;
    void diag_1bp_8(int a, int c, MatEle_t &ans) const;
    void diag_1bp_9(int a, int c, MatEle_t &ans) const;
    void diag_1bp_10(int a, int c, MatEle_t &ans) const;
    void diag_1bp_11(int a, int c, MatEle_t &ans) const;
    void diag_1bp_12(int a, int c, MatEle_t &ans) const;
    void diag_1bp_13(int a, int c, MatEle_t &ans) const;
    void diag_1bp_14(int a, int c, MatEle_t &ans) const;
    void diag_1bp_15(int a, int c, MatEle_t &ans) const;
    void diag_1bp_16(int a, int c, MatEle_t &ans) const;
    void diag_1bp_17(int a, int c, MatEle_t &ans) const;
    void diag_1bp_18(int a, int c, MatEle_t &ans) const;
    void diag_1bp_19(int a, int c, MatEle_t &ans) const;
    void diag_1bp_20(int a, int c, MatEle_t &ans) const;
    void diag_1bp_21(int a, int c, MatEle_t &ans) const;

    // ***** one-body hole diagrams *****
    void diag_1bh_1(int a, int c, MatEle_t &ans) const;
    void diag_1bh_2(int a, int c, MatEle_t &ans) const;
    void diag_1bh_3(int a, int c, MatEle_t &ans) const;
    void diag_1bh_4(int a, int c, MatEle_t &ans) const;
    void diag_1bh_5(int a, int c, MatEle_t &ans) const;
    void diag_1bh_6(int a, int c, MatEle_t &ans) const;
    void diag_1bh_7(int a, int c, MatEle_t &ans) const;
    void diag_1bh_8(int a, int c, MatEle_t &ans) const;
    void diag_1bh_9(int a, int c, MatEle_t &ans) const;
    void diag_1bh_10(int a, int c, MatEle_t &ans) const;
    void diag_1bh_11(int a, int c, MatEle_t &ans) const;
    void diag_1bh_12(int a, int c, MatEle_t &ans) const;
    void diag_1bh_13(int a, int c, MatEle_t &ans) const;
    void diag_1bh_14(int a, int c, MatEle_t &ans) const;
    void diag_1bh_15(int a, int c, MatEle_t &ans) const;
    void diag_1bh_16(int a, int c, MatEle_t &ans) const;
    void diag_1bh_17(int a, int c, MatEle_t &ans) const;
    void diag_1bh_18(int a, int c, MatEle_t &ans) const;
    void diag_1bh_19(int a, int c, MatEle_t &ans) const;
    void diag_1bh_20(int a, int c, MatEle_t &ans) const;
    void diag_1bh_21(int a, int c, MatEle_t &ans) const;

    // ***** two-body particle-particle diagrams *****
    void diag_2bpp_1(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void diag_2bpp_pp_ladder(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void diag_2bpp_hh_ladder(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void diag_2bpp_core_pol(int a, int b, int c, int d, int J, MatEle_t &ans) const;

    // M.J. diag22
    void diag_2bpp_4p_ladder(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    // M.J. diag10
    void diag_2bpp_4h_ladder(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    // M.J. diag23a, diag11a
    void diag_2bpp_2p2h_ladder_a(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    // M.J. diag23b, diag11b
    void diag_2bpp_2p2h_ladder_b(int a, int b, int c, int d, int J, MatEle_t &ans) const;

    // M.J. number conservation set
    void diag_2bpp_4(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void diag_2bpp_5(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void diag_2bpp_7(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void diag_2bpp_8(int a, int b, int c, int d, int J, MatEle_t &ans) const;

    // M.J. diag15, diag16
    void diag_2bpp_15(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void diag_2bpp_16a(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void diag_2bpp_16b(int a, int b, int c, int d, int J, MatEle_t &ans) const;

    // same as M.J. diag12, 13, 14
    void diag_2bpp_12a(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void diag_2bpp_12b(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void diag_2bpp_13a(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void diag_2bpp_13b(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void diag_2bpp_14a(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void diag_2bpp_14b(int a, int b, int c, int d, int J, MatEle_t &ans) const;

    // M.J. screening third order
    void diag_2bpp_17a(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void diag_2bpp_18a(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void diag_2bpp_19a(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void diag_2bpp_20a(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void diag_2bpp_17b(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void diag_2bpp_18b(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void diag_2bpp_19b(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void diag_2bpp_20b(int a, int b, int c, int d, int J, MatEle_t &ans) const;

    // M.J. onebody insertions
    void diag_2bpp_24a(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void diag_2bpp_25a(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void diag_2bpp_26a(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void diag_2bpp_27a(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void diag_2bpp_6a(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void diag_2bpp_9a(int a, int b, int c, int d, int J, MatEle_t &ans) const;

    void diag_2bpp_24b(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void diag_2bpp_25b(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void diag_2bpp_26b(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void diag_2bpp_27b(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void diag_2bpp_6b(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void diag_2bpp_9b(int a, int b, int c, int d, int J, MatEle_t &ans) const;

    // ***** two-body hole-hole diagrams *****
    void diag_2bhh_1(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void diag_2bhh_pp_ladder(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void diag_2bhh_hh_ladder(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void diag_2bhh_core_pol(int a, int b, int c, int d, int J, MatEle_t &ans) const;

    // M.J. diag22
    void diag_2bhh_4p_ladder(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    // M.J. diag10
    void diag_2bhh_4h_ladder(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    // M.J. diag23a, diag11a
    void diag_2bhh_2p2h_ladder_a(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    // M.J. diag23b, diag11b
    void diag_2bhh_2p2h_ladder_b(int a, int b, int c, int d, int J, MatEle_t &ans) const;

    // M.J. number conservation set
    void diag_2bhh_4(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void diag_2bhh_5(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void diag_2bhh_7(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void diag_2bhh_8(int a, int b, int c, int d, int J, MatEle_t &ans) const;

    // M.J. diag15, diag16
    void diag_2bhh_15(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void diag_2bhh_16a(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void diag_2bhh_16b(int a, int b, int c, int d, int J, MatEle_t &ans) const;

    // same as M.J. diag12, 13, 14
    void diag_2bhh_12a(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void diag_2bhh_12b(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void diag_2bhh_13a(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void diag_2bhh_13b(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void diag_2bhh_14a(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void diag_2bhh_14b(int a, int b, int c, int d, int J, MatEle_t &ans) const;

    // M.J. screening third order
    void diag_2bhh_17a(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void diag_2bhh_18a(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void diag_2bhh_19a(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void diag_2bhh_20a(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void diag_2bhh_17b(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void diag_2bhh_18b(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void diag_2bhh_19b(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void diag_2bhh_20b(int a, int b, int c, int d, int J, MatEle_t &ans) const;

    // M.J. onebody insertions
    void diag_2bhh_24a(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void diag_2bhh_25a(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void diag_2bhh_26a(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void diag_2bhh_27a(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void diag_2bhh_6a(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void diag_2bhh_9a(int a, int b, int c, int d, int J, MatEle_t &ans) const;

    void diag_2bhh_24b(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void diag_2bhh_25b(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void diag_2bhh_26b(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void diag_2bhh_27b(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void diag_2bhh_6b(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void diag_2bhh_9b(int a, int b, int c, int d, int J, MatEle_t &ans) const;

    // ***** two-body hole-particle diagrams *****
    void d2_hp_1(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_pp_ladder(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_hh_ladder(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_core_pol_1(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_core_pol_2(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_core_pol_3(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_core_pol_4(int a, int b, int c, int d, int J, MatEle_t &ans) const;

    void d2_hp_4_1(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_4_2(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_4_3(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_4_4(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_5_1(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_5_2(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_5_3(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_5_4(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_7_1(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_7_2(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_7_3(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_7_4(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_8_1(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_8_2(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_8_3(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_8_4(int a, int b, int c, int d, int J, MatEle_t &ans) const;

    void d2_hp_6a_1(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_6a_2(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_6b_1(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_6b_2(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_9a_1(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_9a_2(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_9b_1(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_9b_2(int a, int b, int c, int d, int J, MatEle_t &ans) const;

    void d2_hp_12a_1(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_12a_2(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_12b_1(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_12b_2(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_13a_1(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_13a_2(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_13b_1(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_13b_2(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_14a_1(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_14a_2(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_14b_1(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_14b_2(int a, int b, int c, int d, int J, MatEle_t &ans) const;

    void d2_hp_10(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_11a(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_11b(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_22(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_23a(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_23b(int a, int b, int c, int d, int J, MatEle_t &ans) const;

    void d2_hp_15_1(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_15_2(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_15_3(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_15_4(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_16a_1(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_16a_2(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_16a_3(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_16a_4(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_16b_1(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_16b_2(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_16b_3(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_16b_4(int a, int b, int c, int d, int J, MatEle_t &ans) const;

    void d2_hp_17a_1(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_17a_2(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_17a_3(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_17a_4(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_17b_1(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_17b_2(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_17b_3(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_17b_4(int a, int b, int c, int d, int J, MatEle_t &ans) const;

    void d2_hp_18a_1(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_18a_2(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_18a_3(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_18a_4(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_18b_1(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_18b_2(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_18b_3(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_18b_4(int a, int b, int c, int d, int J, MatEle_t &ans) const;

    void d2_hp_19a_1(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_19a_2(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_19a_3(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_19a_4(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_19b_1(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_19b_2(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_19b_3(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_19b_4(int a, int b, int c, int d, int J, MatEle_t &ans) const;

    void d2_hp_20a_1(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_20a_2(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_20a_3(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_20a_4(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_20b_1(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_20b_2(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_20b_3(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_20b_4(int a, int b, int c, int d, int J, MatEle_t &ans) const;

    void d2_hp_24a_1(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_24a_2(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_24b_1(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_24b_2(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_25a_1(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_25a_2(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_25b_1(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_25b_2(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_26a_1(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_26a_2(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_26b_1(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_26b_2(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_27a_1(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_27a_2(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_27b_1(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void d2_hp_27b_2(int a, int b, int c, int d, int J, MatEle_t &ans) const;

    // ***** one-body effective operator diagrams *****
    void ef_op_1(int a, int c, MatEle_t &ans) const;
    void ef_op_2(int a, int c, MatEle_t &ans) const;
    void ef_op_3(int a, int c, MatEle_t &ans) const;
    void ef_op_4(int a, int c, MatEle_t &ans) const;
    void ef_op_5(int a, int c, MatEle_t &ans) const;
    void ef_op_6(int a, int c, MatEle_t &ans) const;
    void ef_op_7(int a, int c, MatEle_t &ans) const;
    void ef_op_8(int a, int c, MatEle_t &ans) const;
    void ef_op_9(int a, int c, MatEle_t &ans) const;
    void ef_op_10(int a, int c, MatEle_t &ans) const;
    void ef_op_11(int a, int c, MatEle_t &ans) const;
    void ef_op_12(int a, int c, MatEle_t &ans) const;
    void ef_op_13(int a, int c, MatEle_t &ans) const;
    void ef_op_14(int a, int c, MatEle_t &ans) const;
    void ef_op_15(int a, int c, MatEle_t &ans) const;
    void ef_op_16(int a, int c, MatEle_t &ans) const;
    void ef_op_17(int a, int c, MatEle_t &ans) const;
    void ef_op_18(int a, int c, MatEle_t &ans) const;
    void ef_op_19(int a, int c, MatEle_t &ans) const;
    void ef_op_20(int a, int c, MatEle_t &ans) const;
    void ef_op_21(int a, int c, MatEle_t &ans) const;
    void ef_op_22(int a, int c, MatEle_t &ans) const;
    void ef_op_23(int a, int c, MatEle_t &ans) const;
    void ef_op_24(int a, int c, MatEle_t &ans) const;
    void ef_op_25(int a, int c, MatEle_t &ans) const;
    void ef_op_26(int a, int c, MatEle_t &ans) const;
    void ef_op_27(int a, int c, MatEle_t &ans) const;
    void ef_op_28(int a, int c, MatEle_t &ans) const;
    void ef_op_29(int a, int c, MatEle_t &ans) const;
    void ef_op_30(int a, int c, MatEle_t &ans) const;
    void ef_op_31(int a, int c, MatEle_t &ans) const;
    void ef_op_32(int a, int c, MatEle_t &ans) const;
};

} // end namespace nucleus

#endif // LIBNUCLEUS_GAMOW_GMBPT_HPP