#include "gmbpt.hpp"
#include "matrixfunc.hpp"
#include "util.hpp"
#include <eigen3/Eigen/Eigen>

namespace nucleus
{

void GMBPT_configs::follow_order(const JBasisSet &basis)
{
    std::vector<Orbit> obs;
    for (const auto &ob : basis.get_orbits())
    {
        const int idx = find_j_orbit(valence_orbits, ob);
        if (idx == -1)
            continue;
        obs.push_back(ob);
    }

    valence_orbits = obs;
    for (int i = 0; i < valence_orbits.size(); ++i)
    {
        valence_orbits[i].index = i;
    }
}

GMBPT::GMBPT(const CHamiltonian *h, const GMBPT_configs &config)
{
    H = h;
    const auto &jorbits = H->get_jbasis().get_orbits();
    sbox_order = config.sbox_order;
    qbox_order = config.qbox_order;
    use_pade = config.use_pade;
    if (use_pade)
    {
        log_error_stop("Pade is not implemented yet!");
    }
    // 初始化轨道类型，初始化核芯
    int core_proton = 0, core_neutron = 0;
    for (const auto &ob : config.core_orbits)
    {
        const int idx = find_j_orbit(jorbits, ob);
        if (idx == -1)
        {
            log_error_stop("core orbit ", orbit_tz_name(ob), " not found in basis");
        }
        holes.push_back(idx);
        if (is_proton(ob))
            core_proton += ob.j + 1;
        else
            core_neutron += ob.j + 1;
    }
    std::sort(holes.begin(), holes.end());
    core = Isotope(core_proton, core_neutron);
    // 初始化 particle
    for (int idx = 0; idx < jorbits.size(); ++idx)
    {
        if (std::find(holes.begin(), holes.end(), idx) == holes.end()) // not in holes
        {
            particles.push_back(idx);
        }
    }
    // 初始化 pole 轨道
    for (const auto &ob : config.pole_orbits)
    {
        const int idx = find_j_orbit(jorbits, ob);
        if (idx == -1)
        {
            log_error_stop("pole orbit ", orbit_tz_name(ob), " not found in basis");
        }
        pole_orbits.push_back(idx);
    }
    // 初始化价空间轨道
    for (const auto &ob : config.valence_orbits)
    {
        const int idx = find_j_orbit(jorbits, ob);
        if (idx == -1)
        {
            log_error_stop("valence orbit ", orbit_tz_name(ob), " not found in basis");
        }
        map_vs_to_total.push_back(idx);
    }
    holes.shrink_to_fit();
    particles.shrink_to_fit();
    pole_orbits.shrink_to_fit();
    map_vs_to_total.shrink_to_fit();
    // 初始化反向映射
    map_total_to_vs.resize(jorbits.size(), -1);
    for (int i = 0; i < map_vs_to_total.size(); ++i)
    {
        map_total_to_vs[map_vs_to_total[i]] = i;
    }
    // 初始化 orbit_type_map
    orbit_type_map.resize(jorbits.size());
    for (const int h : holes)
    {
        orbit_type_map[h].set_hole();
    }
    for (const int p : particles)
    {
        orbit_type_map[p].set_particle();
    }
    for (const int po : pole_orbits)
    {
        orbit_type_map[po].set_pole();
    }
    for (const int v : map_vs_to_total)
    {
        orbit_type_map[v].set_valence();
    }
    // 缓存友好地获取轨道类型
    l.resize(jorbits.size());
    dj.resize(jorbits.size());
    tz.resize(jorbits.size());
    e.resize(jorbits.size());
    ev.resize(jorbits.size());
    for (int a = 0; a < jorbits.size(); ++a)
    {
        l[a] = jorbits[a].l;
        dj[a] = jorbits[a].j;
        tz[a] = jorbits[a].tz;
        e[a] = z64(jorbits[a].energy, jorbits[a].ienergy);
        ev[a] = is_hole(a) ? -e[a] : e[a];
    }
    // 初始能量网格
    for (int i = 0; i < NE / 2; ++i)
    {
        mesh1b[i] = config.shift_1b + (i - NE / 4.0);
        mesh2b[i] = config.shift_2b + (i - NE / 4.0);
        e1b[2 * i] = mesh1b[i];
        e1b[2 * i + 1] = e1b[2 * i] + dw;
        e2b[2 * i] = mesh2b[i];
        e2b[2 * i + 1] = e2b[2 * i] + dw;
    }
    // 初始化价空间基
    std::vector<Orbit> vs_j_orbits;
    for (int va = 0; va < map_vs_to_total.size(); ++va)
    {
        const int a = map_vs_to_total[va];
        Orbit ob = jorbits[a];
        ob.index = va;
        vs_j_orbits.push_back(ob);
    }
    vs_basis = JBasisSet(vs_j_orbits);
    // 原来的代码的顺序
    // check vs_basis
    for (int ch_idx = 0; ch_idx < vs_basis.j2b_channel_number(); ++ch_idx)
    {
        const auto &ch = vs_basis.j2b_channel(ch_idx);
        if (ch.empty())
            continue;
        for (const auto [va, vb] : ch)
        {
            int a = map_vs_to_total[va];
            int b = map_vs_to_total[vb];
            if (ch.Tz != 0 && is_particle(a) != is_particle(b))
            {
                log_error_stop("particle-hole configuration of same isospin is not supported");
            }
        }
    }
}

void GMBPT::fold(const std::array<Eigen::MatrixXcd, NE / 2> &qbox, const Eigen::MatrixXcd &h0,
                 const std::array<z64, NE / 2> &mesh, Eigen::MatrixXcd &qfold)
{
    std::array<std::array<Eigen::MatrixXcd, NE / 2>, NE / 2> dnQmesh;
    const int N = h0.rows();
    dnQmesh.fill(qbox);
    std::vector<z64> mesh_vec(NE / 2, 0.);
    for (int i = 0; i < NE / 2; ++i)
    {
        mesh_vec[i] = mesh[i];
    }
    for (int dtimes = 0; dtimes < NE / 2 - 1; ++dtimes)
    {
        for (int i = 0; i < N; ++i)
        {
            for (int j = 0; j < N; ++j)
            {
                std::vector<z64> qij;
                for (int k = 0; k < mesh_vec.size(); ++k)
                {
                    qij.push_back(dnQmesh[dtimes][k](i, j));
                }
                for (int k = 0; k < mesh_vec.size(); ++k)
                {
                    dnQmesh[dtimes + 1][k](i, j) = Lagrange_derivate(mesh_vec, qij, k);
                }
            }
        }
    }
    std::array<Eigen::MatrixXcd, NE / 2> dnQ;
    for (int i = 0; i < NE / 2; ++i)
    {
        dnQ[i] = dnQmesh[i][NE / 4] / factorial(i);
    }
    dnQ[0] = dnQ[0] + h0 - mesh[NE / 4] * Eigen::MatrixXcd::Identity(N, N);
    qfold = dnQ[0];
    for (int iter_times = 0; iter_times < NE / 2 - 1; ++iter_times)
    {
        Eigen::MatrixXcd Vm = Eigen::MatrixXcd::Identity(N, N);
        Eigen::MatrixXcd q_new = Eigen::MatrixXcd::Zero(N, N);
        for (int m = 0; m < NE / 2 - 1; ++m)
        {
            q_new += dnQ[m] * Vm;
            Vm = Vm * qfold;
        }
        qfold = q_new;
    }
    qfold = qfold + mesh[NE / 4] * Eigen::MatrixXcd::Identity(N, N);
}

void GMBPT::solve1b_EKK()
{
    vs_sp_energy.resize(vs_basis.orbit_number(), 0.0);
    sbox0.setZero(vs_basis.orbit_number(), vs_basis.orbit_number());
    sbox1.setZero(vs_basis.orbit_number(), vs_basis.orbit_number());
    sbox2.setZero(vs_basis.orbit_number(), vs_basis.orbit_number());
    int block_offset = 0;
#pragma omp parallel for schedule(dynamic)
    for (int ch_idx = 0; ch_idx < vs_basis.j1b_channel_number(); ++ch_idx)
    {
        const auto &channel = vs_basis.j1b_channel(ch_idx);
        if (channel.empty())
            continue;
        const int N = channel.size();
        const int j = channel.j;
        const int tz = channel.tz;
        const int parity = channel.parity;
        log_info("calculating channel: ", channel_name(j, parity, tz));
        ChMatEle_t Sbox;
        get1B_diagrams(tz, parity, j, Sbox);
        Eigen::MatrixXcd h0 = Eigen::MatrixXcd::Zero(N, N);
        for (int a_idx = 0; a_idx < N; ++a_idx)
        {
            const int va = channel[a_idx];
            const int a = map_vs_to_total[va];
            h0(a_idx, a_idx) = ev[a];
            log_info(a,"   pH0p", ev[a], "   ", mesh1b[NE / 4], "   ", l[a], "   ", dj[a]);
        }
        // fold
        std::array<Eigen::MatrixXcd, NE / 2> sbox;
        for (int i = 0; i < NE / 2; ++i)
        {
            sbox[i] = Sbox[2 * i];
            // std::cout << "sbox = \n" << sbox[i] << std::endl;
        }
        Eigen::MatrixXcd sfold;
        // fold(sbox, h0, mesh1b, sfold);
        std::array<std::array<Eigen::MatrixXcd, NE / 2>, NE / 2> dnSmesh;
        dnSmesh.fill(sbox);
        // log_info("dnSmesh#############\n",dnSmesh);
        std::vector<z64> mesh_vec(NE / 2, 0.);
        for (int i = 0; i < NE / 2; ++i)
        {
            mesh_vec[i] = mesh1b[i];
        }
        for (int dtimes = 0; dtimes < NE / 2 - 1; ++dtimes)
        {
            for (int i = 0; i < N; ++i)
            {
                for (int j = 0; j < N; ++j)
                {
                    std::vector<z64> qij;
                    for (int k = 0; k < mesh_vec.size(); ++k)
                    {
                        qij.push_back(dnSmesh[dtimes][k](i, j));
                    }
                    for (int k = 0; k < mesh_vec.size(); ++k)
                    {
                        dnSmesh[dtimes + 1][k](i, j) = Lagrange_derivate(mesh_vec, qij, k);
                    }
                }
            }
        }
        
        std::array<Eigen::MatrixXcd, NE / 2> dnS;
        for (int i = 0; i < NE / 2; ++i)
        {
            dnS[i] = dnSmesh[i][NE / 4] / factorial(i);
        }

        /// 19Mar2025 xuzc  修改原因：sbox0、1、2的顺序和算符顺序没对上，有问题

        for (int i = 0; i < N; ++i)
        {
            int va = channel[i];
            for (int j = 0; j < N; ++j)
            {
                int vc = channel[j];
                sbox0(va, vc) = dnS[0](i, j);
                sbox1(va, vc) = dnS[1](i, j);
                sbox2(va, vc) = dnS[2](i, j);

            }
        }
        // sbox1.block(block_offset, block_offset, N, N) = dnS[1];
        // sbox2.block(block_offset, block_offset, N, N) = dnS[2];
        // log_info(dnS[0], "   before");

        dnS[0] = dnS[0] + h0 - mesh1b[NE / 4] * Eigen::MatrixXcd::Identity(N, N);
        // log_info(dnS[0], "   after");
        // sbox0.block(block_offset, block_offset, N, N) = dnS[0];
        // for (int i = 0; i < N; ++i)
        // {
        //     int va = channel[i];
        //     for (int j = 0; j < N; ++j)
        //     {
        //         int vc = channel[j];
        //         sbox0(va, vc) = dnS[0](i, j);
        //         // sbox1(va, vc) = dnS[1](i, j);
        //         // sbox2(va, vc) = dnS[2](i, j);

        //     }
        // }

        /// 19Mar2025 xuzc 
        block_offset += N;
        //xuzc 20250305 孟子颜发现的问题， 在非简并情况下这里的sbox0需要使用EKK的哈密顿量，这里的sbox0对应于Q0，需要修改下
        // log_info(dnS[0], "   pH0p", h0, "   ", mesh1b[NE / 4]);
        sfold = dnS[0];

        for (int iter_times = 0; iter_times < NE / 2 - 1; ++iter_times)
        {
            Eigen::MatrixXcd Vm = Eigen::MatrixXcd::Identity(N, N);
            Eigen::MatrixXcd s_new = Eigen::MatrixXcd::Zero(N, N);
            for (int m = 0; m < NE / 2 - 1; ++m)
            {
                s_new += dnS[m] * Vm;
                Vm = Vm * sfold;
            }
            sfold = s_new;
        }
        sfold = sfold + mesh1b[NE / 4] * Eigen::MatrixXcd::Identity(N, N);

        sfold = make_symmetry(sfold);
#pragma omp critical
        {
            for (int a_idx = 0; a_idx < N; ++a_idx)
            {
                const int va = channel[a_idx];
                vs_sp_energy[va] = sfold(a_idx, a_idx);
                log_info("e[", orbit_tz_name(vs_basis.orbit(va)), "] = ", vs_sp_energy[va]);
                for (int c_idx = a_idx; c_idx < N; ++c_idx)
                {
                    const int vc = channel[c_idx];
                    const z64 v = sfold(a_idx, c_idx);
                    vs_veff1b.emplace_back(CplxInteractionReader::V1bItem{va, vc, v.real(), v.imag()});
                }
            }
        }
    }
}

void GMBPT::solve2b_EKK()
{
    precalculate_1B_to_2B();
    auto show_P = [](int P) { return P == 0 ? "+" : "-"; };
    auto show_Tz = [](int Tz) { return Tz == 0 ? "pn" : (Tz == -2 ? "pp" : "nn"); };
#pragma omp parallel for schedule(dynamic)
    for (int ch_idx = 0; ch_idx < vs_basis.j2b_channel_number(); ++ch_idx)
    {
        const auto &channel = vs_basis.j2b_channel(ch_idx);
        if (channel.empty())
            continue;
        const int N = channel.size();
        const int J = channel.J;
        const int P = channel.Parity;
        const int Tz = channel.Tz;
        log_info("calculating channel: J = ", J, ", P = ", show_P(P), ", Tz = ", show_Tz(Tz), ", channel size = ", N);
        ChMatEle_t Sbox, Qbox;
        get2B_diagrams_all(Tz, P, J, Sbox, Qbox);
        for (int i = 0; i < NE; ++i)
        {
            Qbox[i] += Sbox[i];
        }
        Eigen::MatrixXcd h0 = Eigen::MatrixXcd::Zero(N, N);
        for (int ab_idx = 0; ab_idx < N; ++ab_idx)
        {
            const auto [va, vb] = channel[ab_idx];
            const int a = map_vs_to_total[va];
            const int b = map_vs_to_total[vb];
            h0(ab_idx, ab_idx) = ev[a] + ev[b];
        }
        // fold
        std::array<Eigen::MatrixXcd, NE / 2> sbox, qbox;
        for (int i = 0; i < NE / 2; ++i)
        {
            sbox[i] = Sbox[2 * i];
            qbox[i] = Qbox[2 * i];
        }
        Eigen::MatrixXcd sfold, qfold;
        fold(sbox, h0, mesh2b, sfold);
        fold(qbox, h0, mesh2b, qfold);
        qfold = qfold - sfold;
        qfold = make_symmetry(qfold);
#pragma omp critical
        {
            for (int ab_idx = 0; ab_idx < N; ++ab_idx)
            {
                auto [va, vb] = channel[ab_idx];
                for (int cd_idx = ab_idx; cd_idx < N; ++cd_idx)
                {
                    auto [vc, vd] = channel[cd_idx];
                    const z64 v = qfold(ab_idx, cd_idx);
                    vs_veff2b.emplace_back(CplxInteractionReader::V2bItem{va, vb, vc, vd, J, v.real(), v.imag()});
                }
            }
        }
    }
}

void GMBPT::precalculate_1B_to_2B()
{
    if (!diag1b_to_2b_map.empty())
        return;
    diag1b_to_2b_map.resize(vs_basis.orbit_number());
    log_info("pre-calculating 1b-to-2b diagrams...");
    for (int va = 0; va < vs_basis.orbit_number(); ++va)
    {
        const int a = map_vs_to_total[va];
        log_info(va, "th contracted orbit: ", orbit_tz_name(vs_basis.orbit(va)));
        diag1b_to_2b_map[va].resize(vs_basis.j1b_channel_number());
        for (int i = 0; i < NE / 2; ++i)
        {
            e1b[2 * i] = mesh2b[i] - ev[a];
            e1b[2 * i + 1] = e1b[2 * i] + dw;
        }
#pragma omp parallel for schedule(dynamic)
        for (int ch_idx = 0; ch_idx < vs_basis.j1b_channel_number(); ++ch_idx)
        {
            const auto &channel = vs_basis.j1b_channel(ch_idx);
            if (channel.empty())
                continue;
            const int j = channel.j;
            const int tz = channel.tz;
            const int parity = channel.parity;
            ChMatEle_t s2, s3;
            get1B_diagrams_split(tz, parity, j, s2, s3, is_pole(a));
            diag1b_to_2b_map[va][ch_idx] = std::make_tuple(s2, s3);
        }
    }
}

void GMBPT::get1B_diagrams(int tz, int parity, int j, ChMatEle_t &sbox)
{
    const auto &channel = vs_basis.get_1b_channel(parity, tz, j);
    if (channel.empty())
        return;
    const int N = channel.size();
    ChMatEle_t s2, s3;
    sbox.fill(Eigen::MatrixXcd::Zero(N, N));
    s2.fill(Eigen::MatrixXcd::Zero(N, N));
    s3.fill(Eigen::MatrixXcd::Zero(N, N));
    get1B_diagrams_split(tz, parity, j, s2, s3, true);
    for (int i = 0; i < NE; ++i)
    {
        sbox[i] = s2[i] + s3[i];
    }
}

void GMBPT::get1B_diagrams_split(int tz, int parity, int j, ChMatEle_t &sbox2, ChMatEle_t &sbox3, const bool has_third)
{
    const auto &channel = vs_basis.get_1b_channel(parity, tz, j);
    if (channel.empty())
        return;
    const int N = channel.size();
    sbox2.fill(Eigen::MatrixXcd::Zero(N, N));
    sbox3.fill(Eigen::MatrixXcd::Zero(N, N));
    for (int a_idx = 0; a_idx < N; ++a_idx)
    {
        const int va = channel[a_idx];
        const int a = map_vs_to_total[va];
        for (int c_idx = a_idx; c_idx < N; ++c_idx)
        {
            const int vc = channel[c_idx];
            const int c = map_vs_to_total[vc];
            if (is_particle(a) != is_particle(c))
            {
                log_warn("particle and hole in same one-body channel");
            }
            MatEle_t s2, s3;
            s2.fill(0.0);
            s3.fill(0.0);
            const bool t_has_third =
                has_third && (sbox_order == Third || (sbox_order == Mixed && is_pole(a) && is_pole(c)));
            if (is_particle(a))
            {
                get1bp_second(a, c, s2);
                if (t_has_third)
                    get1bp_third(a, c, s3);
            }
            else
            {
                get1bh_second(a, c, s2);
                if (t_has_third)
                    get1bh_third(a, c, s3);
            }
            for (int i = 0; i < NE; ++i)
            {
                sbox2[i](a_idx, c_idx) = s2[i];
                sbox2[i](c_idx, a_idx) = s2[i];
                sbox3[i](a_idx, c_idx) = s3[i];
                sbox3[i](c_idx, a_idx) = s3[i];
            }
        }
    }
}

void GMBPT::get1bp_second(int a, int c, MatEle_t &ans)
{
    ans.fill(0.0);
    MatEle_t t2, t3;
    diag_1bp_2(a, c, t2);
    diag_1bp_3(a, c, t3);
    for (int i = 0; i < NE; ++i)
    {
        ans[i] = t2[i] + t3[i];
    }
}

void GMBPT::get1bp_third(int a, int c, MatEle_t &ans)
{
    ans.fill(0.0);
    MatEle_t t4, t5, t6, t7, t8, t9, t10, t11, t12, t13, t14, t15, t16, t17, t18, t19, t20, t21;
    diag_1bp_4(a, c, t4);
    diag_1bp_5(a, c, t5);
    diag_1bp_6(a, c, t6);
    diag_1bp_7(a, c, t7);
    diag_1bp_8(a, c, t8);
    diag_1bp_9(a, c, t9);
    diag_1bp_10(a, c, t10);
    diag_1bp_11(a, c, t11);
    diag_1bp_12(a, c, t12);
    diag_1bp_13(a, c, t13);
    diag_1bp_14(a, c, t14);
    diag_1bp_15(a, c, t15);
    diag_1bp_16(a, c, t16);
    diag_1bp_17(a, c, t17);
    diag_1bp_18(a, c, t18);
    diag_1bp_19(a, c, t19);
    diag_1bp_20(a, c, t20);
    diag_1bp_21(a, c, t21);
    for (int i = 0; i < NE; ++i)
    {
        ans[i] = t4[i] + t5[i] + t6[i] + t7[i] + t8[i] + t9[i] + t10[i] + t11[i] + t12[i] + t13[i] + t14[i] + t15[i] +
                 t16[i] + t17[i] + t18[i] + t19[i] + t20[i] + t21[i];
    }
}

void GMBPT::get1bh_second(int a, int c, MatEle_t &ans)
{
    ans.fill(0.0);
    MatEle_t t2, t3;
    diag_1bh_2(a, c, t2);
    diag_1bh_3(a, c, t3);
    for (int i = 0; i < NE; ++i)
    {
        ans[i] = t2[i] + t3[i];
        ans[i] = -ans[i];
    }
}

void GMBPT::get1bh_third(int a, int c, MatEle_t &ans)
{
    ans.fill(0.0);
    MatEle_t t4, t5, t6, t7, t8, t9, t10, t11, t12, t13, t14, t15, t16, t17, t18, t19, t20, t21;
    diag_1bh_4(a, c, t4);
    diag_1bh_5(a, c, t5);
    diag_1bh_6(a, c, t6);
    diag_1bh_7(a, c, t7);
    diag_1bh_8(a, c, t8);
    diag_1bh_9(a, c, t9);
    diag_1bh_10(a, c, t10);
    diag_1bh_11(a, c, t11);
    diag_1bh_12(a, c, t12);
    diag_1bh_13(a, c, t13);
    diag_1bh_14(a, c, t14);
    diag_1bh_15(a, c, t15);
    diag_1bh_16(a, c, t16);
    diag_1bh_17(a, c, t17);
    diag_1bh_18(a, c, t18);
    diag_1bh_19(a, c, t19);
    diag_1bh_20(a, c, t20);
    diag_1bh_21(a, c, t21);
    for (int i = 0; i < NE; ++i)
    {
        ans[i] = t4[i] + t5[i] + t6[i] + t7[i] + t8[i] + t9[i] + t10[i] + t11[i] + t12[i] + t13[i] + t14[i] + t15[i] +
                 t16[i] + t17[i] + t18[i] + t19[i] + t20[i] + t21[i];
        ans[i] = -ans[i];
    }
}

void GMBPT::get2B_diagrams_all(int tz, int parity, int J, ChMatEle_t &sbox, ChMatEle_t &qbox)
{
    const auto &channel = vs_basis.get_2b_channel(parity, tz, J);
    if (channel.empty())
        return;
    const int N = channel.size();
    sbox.fill(Eigen::MatrixXcd::Zero(N, N));
    qbox.fill(Eigen::MatrixXcd::Zero(N, N));
    for (int cd_idx = 0; cd_idx < N; ++cd_idx)
    {
        const auto [vc, vd] = channel[cd_idx];
        const int c = map_vs_to_total[vc];
        const int d = map_vs_to_total[vd];
        const auto &oc = vs_basis.orbit(vc);
        const auto &od = vs_basis.orbit(vd);
        // 目前的情况，一个channel里面的particle-hole类型是一样的
        const bool is_particle_channel = is_particle(c) && is_particle(d);
        const bool is_hole_channel = is_hole(c) && is_hole(d);
        for (int ab_idx = 0; ab_idx <= cd_idx; ++ab_idx)
        {
            const auto [va, vb] = channel[ab_idx];
            const int a = map_vs_to_total[va];
            const int b = map_vs_to_total[vb];
            const auto &oa = vs_basis.orbit(va);
            const auto &ob = vs_basis.orbit(vb);
            const double norm = vs_basis.norm(va, vb) * vs_basis.norm(vc, vd);
            MatEle_t s_ac, s_bd, s_ad, s_bc;
            s_ac.fill(0.0);
            s_bd.fill(0.0);
            s_ad.fill(0.0);
            s_bc.fill(0.0);
            if (b == d && check_symmetry_1b_jptz(oa, oc))
            {
                const auto [idx, bra, ket] = vs_basis.h1b_index(va, vc);
                const auto &[ts2, ts3] = diag1b_to_2b_map[vb][idx];
                for (int i = 0; i < NE; ++i)
                {
                    s_ac[i] = ts2[i](bra, ket) + ts3[i](bra, ket);
                }
            }
            if (a == c && check_symmetry_1b_jptz(ob, od))
            {
                const auto [idx, bra, ket] = vs_basis.h1b_index(vb, vd);
                const auto &[ts2, ts3] = diag1b_to_2b_map[va][idx];
                for (int i = 0; i < NE; ++i)
                {
                    s_bd[i] = ts2[i](bra, ket) + ts3[i](bra, ket);
                }
            }
            if (a == d && check_symmetry_1b_jptz(ob, oc))
            {
                const auto [idx, bra, ket] = vs_basis.h1b_index(vb, vc);
                const auto &[ts2, ts3] = diag1b_to_2b_map[va][idx];
                for (int i = 0; i < NE; ++i)
                {
                    s_ad[i] = ts2[i](bra, ket) + ts3[i](bra, ket);
                }
            }
            if (b == c && check_symmetry_1b_jptz(oa, od))
            {
                const auto [idx, bra, ket] = vs_basis.h1b_index(va, vd);
                const auto &[ts2, ts3] = diag1b_to_2b_map[vb][idx];
                for (int i = 0; i < NE; ++i)
                {
                    s_bc[i] = ts2[i](bra, ket) + ts3[i](bra, ket);
                }
            }
            for (int i = 0; i < NE; ++i)
            {
                z64 v = norm * (s_ac[i] + s_bd[i] + iphase((oc.j + od.j) / 2 - J + 1) * (s_ad[i] + s_bc[i]));
                sbox[i](ab_idx, cd_idx) = v;
                sbox[i](cd_idx, ab_idx) = v;
            }

            // Qbox
            MatEle_t first, second, third;
            first.fill(0.0);
            second.fill(0.0);
            third.fill(0.0);
            if (is_particle_channel)
            {
                diag_2bpp_first(a, b, c, d, J, first);
                diag_2bpp_second(a, b, c, d, J, second);
            }
            else if (is_hole_channel)
            {
                diag_2bhh_first(a, b, c, d, J, first);
                diag_2bhh_second(a, b, c, d, J, second);
            }
            else
            {
                diag_2bhp_first(a, b, c, d, J, first);
                diag_2bhp_second(a, b, c, d, J, second);
            }
            // third order
            const bool is_all_pole = is_pole(a) && is_pole(b) && is_pole(c) && is_pole(d);
            if (qbox_order == Third || (qbox_order == Mixed && is_all_pole))
            {
                if (is_particle_channel)
                {
                    diag_2bpp_third(a, b, c, d, J, third);
                }
                else if (is_hole_channel)
                {
                    diag_2bhh_third(a, b, c, d, J, third);
                }
                else
                {
                    diag_2bhp_third(a, b, c, d, J, third);
                }
            }
            for (int i = 0; i < NE; ++i)
            {
                qbox[i](ab_idx, cd_idx) = norm * (first[i] + second[i] + third[i]);
                qbox[i](cd_idx, ab_idx) = norm * (first[i] + second[i] + third[i]);
            }
            log_debug("a = ", a, ", b = ", b, ", c = ", c, ", d = ", d, ", J = ", J);
            log_debug("first = ", first[0], ", second = ", second[0], ", third = ", third[0]);
            log_debug("first = ", first[NE / 2], ", second = ", second[NE / 2], ", third = ", third[NE / 2]);
            // std::cout << std::setprecision(16);
            // std::cout << "a = " << a + 1 << ", b = " << b + 1 << ", c = " << c + 1 << ", d = " << d + 1 << ", J = "
            // << J
            // << std::endl;
            // std::cout << "s_ac = " << s_ac[0] << ", " << s_ac[NE / 2] << std::endl;
            // std::cout << "s_bd = " << s_bd[0] << ", " << s_bd[NE / 2] << std::endl;
            // std::cout << "s_ad = " << s_ad[0] << ", " << s_ad[NE / 2] << std::endl;
            // std::cout << "s_bc = " << s_bc[0] << ", " << s_bc[NE / 2] << std::endl;
            // std::cout << "first = " << first[0] << ", " << first[NE / 2] << std::endl;
            // std::cout << "second = " << second[0] << ", " << second[NE / 2] << std::endl;
            // std::cout << "third = " << third[0] << ", " << third[NE / 2] << std::endl;
        }
    }
}
void GMBPT::derivate_3x3_grid(std::array<z64, 9> grid, z64 &d00, z64 &d01, z64 &d02, z64 &d11)
{
    d00 = grid[4];
    // d01 = (grid[7] - grid[1]) / (2 * dw);
    // d02 = (grid[7] + grid[1] - 2 * grid[4]) / (2 * dw * dw); // 其中 2 是 2!
    // d11 = (grid[8] + grid[0] - grid[6] - grid[2]) / (4 * dw * dw);
    d01 = (grid[6] - grid[0] + grid[7] - grid[1] + grid[8] - grid[2]) / (6 * dw);
    d02 = (grid[8] + grid[2] - 2 * grid[5] + grid[7] + grid[1] - 2 * grid[4] + grid[6] + grid[0] - 2 * grid[3]) /
          (3 * dw * dw);
    d11 = (grid[8] + grid[0] - grid[6] - grid[2]) / (4 * dw * dw);
}

void GMBPT::fold_eff_op_1b()
{
    int orbit_number = vs_basis.orbit_number();
    Eigen::MatrixXcd Left, Right, Imat;
    Left.setZero(orbit_number, orbit_number);
    Right.setZero(orbit_number, orbit_number);
    Imat.setIdentity(orbit_number, orbit_number);
    teff.setZero(orbit_number, orbit_number);
    log_info("sbox0###########\n",sbox0);//xu
    log_info("sbox1###########\n",sbox1);//xu
    log_info("sbox2###########\n",sbox2);//xu
    log_info("thetaPP###########\n",thetaPP);//xu
    log_info("theta0###########\n",theta0);//xu
    log_info("theta1###########\n",theta1);//xu
    log_info("theta2###########\n",theta2);//xu
    log_info("theta00###########\n",theta00);//xu
    log_info("theta01###########\n",theta01);//xu
    log_info("theta02###########\n",theta02);//xu

    Left = Imat + sbox1 + sbox1 * sbox1 + sbox2 * sbox0 + sbox0 * sbox2;
    auto exchange_phase = [this](int a, int c) { return iphase((dj[a] - dj[c]) / 2); };
    for (int va = 0; va < vs_basis.orbit_number(); ++va)
    {
        int a = map_vs_to_total[va];
        for (int vc = 0; vc < vs_basis.orbit_number(); ++vc)
        {
            int c = map_vs_to_total[vc];
            int phase = exchange_phase(a, c);
            Right(va, vc) = thetaPP(va, vc) + theta0(va, vc) + theta0(vc, va) * phase + theta00(va, vc);
            for (int i = 0; i < orbit_number; ++i)
            {
                Right(va, vc) += theta1(va, vc) * sbox0(i, vc) + theta1(vc, i) * sbox0(i, va) * phase +
                                 theta01(va, i) * sbox0(i, vc) + theta01(vc, i) * sbox0(i, va) * phase;
                for (int j = 0; j < orbit_number; ++j)
                {
                    Right(va, vc) +=
                        theta1(va, i) * sbox1(i, j) * sbox0(j, vc) + theta1(vc, i) * sbox1(i, j) * sbox0(j, va) * phase;
                    Right(va, vc) +=
                        theta2(va, i) * sbox0(i, j) * sbox0(j, vc) + theta2(vc, i) * sbox0(i, j) * sbox0(j, va) * phase;
                    Right(va, vc) += theta02(va, i) * sbox0(i, j) * sbox0(j, vc) +
                                     theta02(vc, i) * sbox0(i, j) * sbox0(j, va) * phase;
                    Right(va, vc) += sbox0(va, i) * theta11(i, j) * sbox0(j, vc);
                }
            }
        }
    }
    teff = Left * Right;
    log_info("left###########\n",Left);//xu
    log_info("Right###########\n",Right);//xu
    log_info("teff###########\n",teff);//xu
    COperator chi(vs_basis);
    chi.m_op0b = 0.0;
    chi.m_op1b = teff;
    chi.m_rankJ = current_op->rankJ();
    chi.m_rankT = current_op->rankT();
    chi.m_parity = current_op->parity();
    chi.m_name = current_op->name();
    chi.rme_convention = current_op->convention();
    eff_ops.push_back(std::move(chi));
}

void GMBPT::eff_operator_1b()
{
    int orbit_number = vs_basis.orbit_number();
    thetaPP.setZero(orbit_number, orbit_number);
    theta0.setZero(orbit_number, orbit_number);
    theta1.setZero(orbit_number, orbit_number);
    theta2.setZero(orbit_number, orbit_number);
    theta00.setZero(orbit_number, orbit_number);
    theta01.setZero(orbit_number, orbit_number);
    theta02.setZero(orbit_number, orbit_number);
    theta11.setZero(orbit_number, orbit_number);

    std::array<Eigen::MatrixXcd, NE> thetaPQ, thetaQQ;
    thetaPQ.fill(Eigen::MatrixXcd::Zero(orbit_number, orbit_number));
    thetaQQ.fill(Eigen::MatrixXcd::Zero(orbit_number, orbit_number));
    for (int i = 0; i < NE / 2; ++i)
    {
        e1b[2 * i] = mesh1b[i];
        e1b[2 * i + 1] = e1b[2 * i] + dw;
    }
    const z64 shift1b = mesh1b[NE / 4];
    e1b_t1.fill(shift1b);
    e1b_t2.fill(shift1b);
    for (int i : {0, 1, 2})
    {
        for (int j : {0, 1, 2})
        {
            e1b_t1[i * 3 + j] = shift1b + (i - 1) * dw;
            e1b_t2[i * 3 + j] = shift1b + (j - 1) * dw;
        }
    }
    for (int va = 0; va < orbit_number; ++va)
    {
        int a = map_vs_to_total[va];
        for (int vc = 0; vc < orbit_number; ++vc)
        {
            int c = map_vs_to_total[vc];
            // if (!current_op->check_symmetry_1b(a, c))
            //     continue;
            // if (op_1b(a, c) == 0.)
            //     continue;
            const double phase = iphase((dj[c] - dj[a]) / 2 + lambda) * std::sqrt(2 * lambda + 1);
            // thetaPQ
            MatEle_t eff1, eff3, eff8, eff13, eff15, eff17, eff19, eff26, eff27, eff29, eff31;
            ef_op_1(a, c, eff1);
            ef_op_3(a, c, eff3);
            ef_op_8(a, c, eff8);
            ef_op_13(a, c, eff13);
            ef_op_15(a, c, eff15);
            ef_op_17(a, c, eff17);
            ef_op_19(a, c, eff19);
            ef_op_26(a, c, eff26);
            ef_op_27(a, c, eff27);
            ef_op_29(a, c, eff29);
            ef_op_31(a, c, eff31);

            // thetaQQ
            MatEle_t eff5, eff6, eff9, eff10, eff11, eff12, eff21, eff22, eff23, eff24;
            ef_op_5(a, c, eff5);
            ef_op_6(a, c, eff6);
            ef_op_9(a, c, eff9);
            ef_op_10(a, c, eff10);
            ef_op_11(a, c, eff11);
            ef_op_12(a, c, eff12);
            ef_op_21(a, c, eff21);
            ef_op_22(a, c, eff22);
            ef_op_23(a, c, eff23);
            ef_op_24(a, c, eff24);
            for (int i = 0; i < NE; ++i)
            {
                thetaPP(va, vc) = phase * op_1b(a, c);
                thetaPQ[i](va, vc) = phase * (eff1[i] + eff3[i] + eff8[i] + eff13[i] + eff15[i] + eff17[i] + eff19[i] +
                                              eff26[i] + eff27[i] + eff29[i] + eff31[i]);
                thetaQQ[i](va, vc) = phase * (eff5[i] + eff6[i] + eff9[i] + eff10[i] + eff11[i] + eff12[i] + eff21[i] +
                                              eff22[i] + eff23[i] + eff24[i]);
            }
        }
    }
    // derivate
    std::array<Eigen::MatrixXcd, NE / 2> tPQ;
    tPQ.fill(Eigen::MatrixXcd ::Zero(orbit_number, orbit_number));
    for (int va = 0; va < orbit_number; ++va)
    {
        for (int vc = 0; vc < orbit_number; ++vc)
        {
            for (int i = 0; i < NE / 2; ++i)
            {
                tPQ[i](va, vc) = thetaPQ[2 * i](va, vc);
            }
        }
    }
    theta0 = thetaPQ[NE / 2];
    std::vector<z64> mesh_vec(mesh1b.begin(), mesh1b.end());
    for (int va = 0; va < orbit_number; ++va)
    {
        for (int vc = 0; vc < orbit_number; ++vc)
        {
            std::vector<z64> tac;
            for (int k = 0; k < tPQ.size(); ++k)
            {
                tac.push_back(tPQ[k](va, vc));
            }
            for (int k = 0; k < tPQ.size(); ++k)
            {
                tPQ[k](va, vc) = Lagrange_derivate(mesh_vec, tac, k);
            }
        }
    }
    theta1 = tPQ[NE / 4];
    for (int va = 0; va < orbit_number; ++va)
    {
        for (int vc = 0; vc < orbit_number; ++vc)
        {
            std::vector<z64> tac;
            for (int k = 0; k < tPQ.size(); ++k)
            {
                tac.push_back(tPQ[k](va, vc));
            }
            for (int k = 0; k < tPQ.size(); ++k)
            {
                tPQ[k](va, vc) = Lagrange_derivate(mesh_vec, tac, k);
            }
        }
    }
    theta2 = tPQ[NE / 4] / 2;
    for (int va = 0; va < orbit_number; ++va)
    {
        for (int vc = 0; vc < orbit_number; ++vc)
        {
            std::array<z64, 9> grid;
            for (int i = 0; i < 9; ++i)
            {
                grid[i] = thetaQQ[i](va, vc);
            }
            z64 d00, d01, d02, d11;
            derivate_3x3_grid(grid, d00, d01, d02, d11);
            theta00(va, vc) = d00;
            theta01(va, vc) = d01;
            theta02(va, vc) = d02;
            theta11(va, vc) = d11;
        }
    }
    fold_eff_op_1b();
}

void GMBPT::eff_operators(const std::string &out_dir)
{
    for (const auto &op : bare_ops)
    {
        current_op = &op;
        log_info("calculate operator: ", op.name());
        lambda = op.rankJ();
        if (!op.has_twobody())
        {
            eff_operator_1b();
        }
        else
        {
            log_error_stop("two-body effective operator not support yet.");
        }
    }
    for (const auto &op : bare_ops)
    {
        op.save_IMSRG(out_dir + "bare_in_Kuo_" + op.name() + "_1b.dat", "");
    }
    for (const auto &op : eff_ops)
    {
        op.save_IMSRG(out_dir + "eff_" + op.name() + "_1b.dat", "");
    }
}

} // end namespace nucleus