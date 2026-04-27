#pragma once
#ifndef LIBNUCLEUS_MBPT_HPP
#define LIBNUCLEUS_MBPT_HPP

#include "Hamiltonian.hpp"
#include "Operator.hpp"
#include "constant.hpp"
#include "util.hpp"
#include <eigen3/Eigen/Core>
#include <eigen3/Eigen/Dense>

namespace nucleus
{

// 能量分母离散点的个数
constexpr std::size_t MBPT_Energy_points = 16;
static_assert(MBPT_Energy_points % 2 == 0);
static_assert(MBPT_Energy_points >= 9);

struct MBPT_configs
{
    double shift_1b;
    double shift_2b;
    int sbox_order;
    int qbox_order;
    bool use_pade;
    std::vector<Orbit> valence_orbits;
    std::vector<Orbit> core_orbits;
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
    static int parse_order(std::string order)
    {
        order = lowercase(order);
        if (order == "2" || order == "2nd" || order == "second")
            return 2;
        if (order == "3" || order == "3rd" || order == "third")
            return 3;
        log_error_stop("invalid order: ", order);
        return 0;
    }
};

class MBPT
{
  public:
    static constexpr std::size_t NE = MBPT_Energy_points;
    using MatEle_t = std::array<double, NE>;
    MBPT(const Hamiltonian *h, const MBPT_configs &config);

    void add_operator(Operator op)
    {
        op.change_convention(WignerEckartConvention::Kuo);
        bare_ops.emplace_back(std::move(op));
        bare_ops1.emplace_back(std::move(op));
    }

    double op_1b(int a, int c) const { return current_op->get_1b(a, c); }
    double op_2b(int a, int b, int c, int d, int Jab, int Jcd) const
    {
        return current_op->get_2b(a, b, c, d, Jab, Jcd);
    }

    const Orbit &jorbit(int a) const { return H->get_jbasis().orbit(a); }

    class OrbitType
    {
      public:
        OrbitType() : m_particle(false), m_valence(false) {}
        bool is_hole() const { return m_particle == false; }
        bool is_particle() const { return m_particle == true; }
        bool is_outside() const { return m_valence == false; }
        bool is_valence() const { return m_valence == true; }

        void set_hole() { m_particle = false; }
        void set_particle() { m_particle = true; }
        void set_outside() { m_valence = false; }
        void set_valence() { m_valence = true; }

      private:
        bool m_particle : 1;
        bool m_valence : 1;
    };

    bool is_hole(int a) const { return orbit_type_map[a].is_hole(); }
    bool is_particle(int a) const { return orbit_type_map[a].is_particle(); }
    bool is_outside(int a) const { return orbit_type_map[a].is_outside(); }
    bool is_valence(int a) const { return orbit_type_map[a].is_valence(); }

    void diag_2bpp_first(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void diag_2bpp_second(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void diag_2bpp_third(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void diag_2bhp_first(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void diag_2bhp_second(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void diag_2bhp_third(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void diag_2bhh_first(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void diag_2bhh_second(int a, int b, int c, int d, int J, MatEle_t &ans) const;
    void diag_2bhh_third(int a, int b, int c, int d, int J, MatEle_t &ans) const;

    // 在本代码中，对于实空间的有效单粒子能计算，
    // 是假定同一个channel（[l,j,tz]相同的轨道）中只有一个轨道
    // 因此直接处理数字而不是矩阵
    // 这在绝大多数计算中是适用的，即使是 sdpf 这么大的空间，也满足这个条件
    // 如果要写到复空间，这个条件并不满足，需要稍微改一下

    // 这个假定同样也在 `get1B_diagrams_to_2B` 中使用

    void get1bp_diag(int a, MatEle_t &ans);
    void get1bp_diag_split(int a, MatEle_t &s2, MatEle_t &s3);
    void get1bh_diag(int a, MatEle_t &ans);
    void get1bh_diag_split(int a, MatEle_t &s2, MatEle_t &s3);
    void precalculate_1B_to_2B();
    void get1B_diagrams_to_2B(int tz, int parity, int J, std::array<Eigen::MatrixXd, NE> &sbox);
    void get2B_diagrams(int tz, int parity, int J, std::array<Eigen::MatrixXd, NE> &qbox);
    void get2B_diagrams_all(int tz, int parity, int J, std::array<Eigen::MatrixXd, NE> &sbox,
                            std::array<Eigen::MatrixXd, NE> &qbox);

    void solve1b_Z_vertex();
    void solve2b_Z_vertex();
    void make_Z_vertex(const std::array<Eigen::MatrixXd, NE> &qbox, const Eigen::MatrixXd &h0,
                       const std::array<double, NE / 2> &mesh, std::array<Eigen::MatrixXd, NE / 2> &zmesh);
    void interpolate_Z(const std::array<double, NE / 2> &mesh, const std::array<Eigen::MatrixXd, NE / 2> &zmesh,
                       const Eigen::VectorXd &w, std::vector<Eigen::MatrixXd> &z);

    void solve1b_EKK();
    void solve2b_EKK();
    void fold(const std::array<Eigen::MatrixXd, NE / 2> &qbox, const Eigen::MatrixXd &h0, Eigen::MatrixXd &qfold) const;

    // calculate current operator
    void eff_operator_1b();
    void fold_eff_op_1b();

    // calculate all operator
    void eff_operators(const std::string &out_dir);

    static void derivate_3x3_grid(std::array<double, 9> grid, double &d00, double &d01, double &d02, double &d11);

    Hamiltonian get_valence_space_Hamiltonian() const
    {
        mbptReader reader(this);
        Hamiltonian msH;
        msH.setup(reader);
        return msH;
    }
    std::vector<Operator> bare_ops1;

  private:
    const Hamiltonian *H;
    std::vector<Operator> bare_ops;
    std::vector<Operator> eff_ops;
    int lambda;
    const Operator *current_op;

    Isotope core;
    int sbox_order;
    int qbox_order;
    bool use_pade;
    JBasisSet vs_basis;               // valance space basis
    std::vector<int> map_vs_to_total; // map valence space orbit index to total sapce
    std::vector<int> map_total_to_vs; // map total space orbit index to valence space
    std::vector<int> l;               // j-orbit l quantum number
    std::vector<int> dj;              // j-orbit j quantum number
    std::vector<int> tz;              // j-orbit tz quantum number
    std::vector<double> e;            // j-orbit energy
    std::vector<double> ev;           // j-orbit energy, hole energy is opposite
    static constexpr double dw = 0.001;
    std::array<double, NE / 2> mesh1b;
    std::array<double, NE / 2> mesh2b;
    MatEle_t e1b;
    MatEle_t e2b;
    MatEle_t e1b_t1;
    MatEle_t e1b_t2;
    std::vector<int> particles;
    std::vector<int> holes;
    std::vector<OrbitType> orbit_type_map;

    std::vector<MatEle_t> NE_sbox;
    std::vector<std::array<Eigen::MatrixXd, NE>> NE_qbox;
    std::vector<std::array<Eigen::MatrixXd, NE>> NE_qsbox;
    Eigen::VectorXd sbox0, sbox1, sbox2;
    Eigen::MatrixXd thetaPP, teff;
    Eigen::MatrixXd theta0, theta1, theta2;
    Eigen::MatrixXd theta00, theta01, theta02, theta11;

    bool sbox_calculated = false;
    bool qbox_calculated = false;

    // 第一个指标：另一个粒子的轨道编号
    // 第二个指标：当前粒子的轨道编号
    std::vector<std::vector<std::tuple<MatEle_t, MatEle_t>>> diag1b_to_2b_map;

    // to store result
    // 由于价空间的哈密顿量不会很大，所以就用vector凑合一下
    // 反正这也不是性能攸关的地方
    std::vector<double> vs_sp_energy;
    std::vector<InteractionReader::V2bItem> vs_veff;

    class mbptReader : public InteractionReader
    {
      public:
        mbptReader(const MBPT *parent) : parent(parent) { veff_iter = parent->vs_veff.begin(); }
        bool eof2b() override { return veff_iter == parent->vs_veff.end(); }
        V2bItem nextV2b() override
        {
            V2bItem item = *veff_iter;
            ++veff_iter;
            return item;
        }
        JBasisSet get_basis() override
        {
            std::vector<Orbit> vs_orbits = parent->vs_basis.get_orbits();
            for (int va = 0; va < parent->vs_basis.orbit_number(); ++va)
            {
                vs_orbits[va].energy = parent->vs_sp_energy[va];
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
        const MBPT *parent;
        std::vector<InteractionReader::V2bItem>::const_iterator veff_iter;
    };

    // 1234
    double v_cp0(int a, int b, int c, int d, int J) const { return H->get_jvmat_unnorm(a, b, c, d, J); }

    // 1324
    double v_cp1(int a, int b, int c, int d, int J) const
    {
        return iphase((dj[b] + dj[d]) / 2 - J + 1) * r_cp0(a, c, d, b, J);
    }

    // 1423
    double v_cp2(int a, int b, int c, int d, int J) const
    {
        return iphase((dj[a] + dj[d]) / 2 - J + 1) * t_cp0(a, d, c, b, J);
    }

    double t_cp0(int a, int b, int c, int d, int J) const { return -r_cp0(b, a, d, c, J); }

    double r_cp0(int a, int b, int c, int d, int J) const { return H->get_recouple_jvmat(a, b, c, d, J); }
    /*
        double r_cp0(int a, int b, int c, int d, int J) const
        {
            const auto &jbasis = H->get_jbasis();
            const auto &oa = jbasis.orbit(a);
            const auto &ob = jbasis.orbit(b);
            const auto &oc = jbasis.orbit(c);
            const auto &od = jbasis.orbit(d);
            if (!check_symmetry_2b_ptz(od, oa, ob, oc))
                return 0;

            double ans = 0.0;
            const int jt_min = std::max(dj[a] - dj[d], dj[b] - dj[c]) / 2;
            const int jt_max = std::min(dj[a] + dj[d], dj[b] + dj[c]) / 2;
            for (int jt = jt_min; jt <= jt_max; ++jt)
            {
                const double sixj = wigner_6j(dj[a], dj[b], 2 * J, dj[c], dj[d], 2 * jt);
                ans -= sixj * (2 * jt + 1) * v_cp0(d, a, b, c, jt);
            }
            return ans;
        }
    */
    using fn_diag_1b = void (MBPT::*)(int a, int c, MatEle_t &ans) const;
    using fn_diag_2b = void (MBPT::*)(int a, int b, int c, int d, int J, MatEle_t &ans) const;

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

#endif // LIBNUCLEUS_MBPT_HPP