#include "mbpt.hpp"
#include "matrixfunc.hpp"
#include <eigen3/Eigen/Eigen>

namespace nucleus
{

MBPT::MBPT(const Hamiltonian *h, const MBPT_configs &config)
{
    H = h;
    const auto &jorbits = H->get_jbasis().get_orbits();
    sbox_order = config.sbox_order;
    qbox_order = config.qbox_order;
    use_pade = config.use_pade;
    if (use_pade)
    {
        log_info("this calculation use pade approximation.");
        if (sbox_order != 3)
        {
            sbox_order = 3;
            log_warn("WARN: becase use pade, the sbox_order is force set to third");
        }
        if (qbox_order != 3)
        {
            qbox_order = 3;
            log_warn("WARN: becase use pade, the qbox_order is force set to third");
        }
    }
    // 初始化轨道类型，初始化核芯
    int core_proton = 0, core_neutron = 0;
    for (const auto &ob : config.core_orbits)
    {
        const int idx = find_j_orbit(jorbits, ob);
        if (idx == -1)
            log_error_stop("core orbit ", orbit_tz_name(ob), " not in basis");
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
        if (std::find(holes.begin(), holes.end(), idx) == holes.end()) // 不在hole中
            particles.push_back(idx);
    }
    // 初始化价空间轨道类型
    for (const auto &ob : config.valence_orbits)
    {
        const int idx = find_j_orbit(jorbits, ob);
        if (idx == -1)
            log_error_stop("orbit ", orbit_tz_name(ob), " not in basis");
        map_vs_to_total.push_back(idx);
    }
    holes.shrink_to_fit();
    particles.shrink_to_fit();
    map_vs_to_total.shrink_to_fit();
    // 初始化反向映射
    map_total_to_vs.resize(jorbits.size(), -1); // 其余的设为 -1
    for (int va = 0; va < map_vs_to_total.size(); ++va)
    {
        const int a = map_vs_to_total[va];
        map_total_to_vs[a] = va;
    }
    // 初始化 orbit_type_map
    orbit_type_map.resize(jorbits.size());
    for (int h : holes)
    {
        orbit_type_map[h].set_hole();
    }
    for (int p : particles)
    {
        orbit_type_map[p].set_particle();
    }
    for (int v : map_vs_to_total)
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
        e[a] = jorbits[a].energy;
        ev[a] = is_hole(a) ? -e[a] : e[a];
    }
    // 初始能量网格
    for (int i = 0; i < NE / 2; ++i)
    {
        mesh1b[i] = config.shift_1b + i - NE / 4.0;
        mesh2b[i] = config.shift_2b + i - NE / 4.0;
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

void MBPT::make_Z_vertex(const std::array<Eigen::MatrixXd, NE> &qbox, const Eigen::MatrixXd &h0,
                         const std::array<double, NE / 2> &mesh, std::array<Eigen::MatrixXd, NE / 2> &zmesh)
{
    const int N = qbox.front().rows();
    zmesh.fill(Eigen::MatrixXd::Zero(N, N));
    Eigen::MatrixXd I = Eigen::MatrixXd::Identity(N, N);
    for (int i = 0; i < NE / 2; ++i)
    {
        Eigen::MatrixXd dq = (qbox[2 * i + 1] - qbox[2 * i]) / dw;
        Eigen::MatrixXd t = (I - dq).inverse();
        zmesh[i] = t * (qbox[2 * i] - dq * (I * mesh[i] - h0));
    }
}

void MBPT::interpolate_Z(const std::array<double, NE / 2> &mesh, const std::array<Eigen::MatrixXd, NE / 2> &zmesh,
                         const Eigen::VectorXd &w, std::vector<Eigen::MatrixXd> &z)
{
    const int N = zmesh.front().rows();
    const int data_length = w.size();
    z.resize(data_length, Eigen::MatrixXd::Zero(N, N));
    for (int ab = 0; ab < N; ++ab)
    {
        for (int cd = 0; cd < N; ++cd)
        {
            std::vector<double> zdata(NE / 2);
            for (int i = 0; i < NE / 2; ++i)
            {
                zdata[i] = zmesh[i](ab, cd);
            }
            for (int idx = 0; idx < data_length; ++idx)
            {
                z[idx](ab, cd) = interpolation<double>(w[idx], mesh.data(), zdata.data(), NE / 2);
            }

            // auto c = polynomial_interpolation(zdata.data(), zdata.size());
            // auto [nu, de] = pade(c, NE / 4, NE / 4 - 1);
            // for (int idx = 0; idx < data_length; ++idx)
            // {
            //     double x = w[idx] - mesh[NE / 4];
            //     z[idx](ab, cd) = eval_poly(nu, x) / eval_poly(de, x);
            // }

            // double s1 = 0, s2 = 0;
            // for (int i = 0; i < NE / 4 - 1; ++i)
            // {
            //     s1 += zmesh[NE / 4 - i](ab, cd);
            //     s2 += zmesh[NE / 4 + i](ab, cd);
            // }
            // double k = (s2 - s1) / 12;
            // for (int idx = 0; idx < data_length; ++idx)
            // {
            //     double x = w[idx] - mesh[NE / 4];
            //     z[idx](ab, cd) = zmesh[NE / 4](ab, cd) + k * x;
            // }
        }
    }

    // std::array<Eigen::MatrixXd, NE / 2> a;
    // int N = zmesh.front().rows();
    // int data_length = w.size();
    // a.fill(Eigen::MatrixXd::Zero(N, N));
    // for (int i = 0; i < NE / 2; ++i)
    // {
    //     double M = 1;
    //     a[i] = zmesh[i];
    //     for (int j = 0; j < i; ++j)
    //     {
    //         a[i] = a[i] - M * a[j];
    //         M = M * (mesh[i] - mesh[j]);
    //     }
    //     a[i] = a[i] / M;
    // }
    // z.resize(data_length, Eigen::MatrixXd::Zero(N, N));
    // for (int idx = 0; idx < data_length; ++idx)
    // {
    //     z[idx].setZero();
    //     double nt = 1;
    //     for (int i = 0; i < NE / 2; ++i)
    //     {
    //         z[idx] += a[i] * nt;
    //         nt *= (w(idx) - mesh[i]);
    //     }
    // }
}

void MBPT::solve1b_Z_vertex()
{
    vs_sp_energy.resize(vs_basis.orbit_number(), 0.);
    for (int va = 0; va < vs_basis.orbit_number(); ++va)
    {
        int a = map_vs_to_total[va];
        for (int i = 0; i < NE / 2; ++i)
        {
            e1b[2 * i] = mesh1b[i] - e[a];
            e1b[2 * i + 1] = e1b[2 * i] + dw;
        }

        MatEle_t sbox;
        get1bp_diag(a, sbox);
        std::array<double, NE / 2> ds, zmesh;
        for (int i = 0; i < NE / 2; ++i)
        {
            ds[i] = (sbox[2 * i + 1] - sbox[2 * i]) / dw;
            zmesh[i] = (sbox[2 * i] - ds[i] * (mesh1b[i] - e[a])) / (1 - ds[i]);
        }
        double w = e[a];
        double delta = 100;
        while (delta > 1e-6)
        {
            double w_old = w;
            double z = interpolation<double>(w, mesh1b.data(), zmesh.data(), NE / 2);
            w = z + e[a];
            delta = std::abs(w - w_old);
        }
        vs_sp_energy[va] = w;
        log_info("e[", orbit_tz_name(vs_basis.orbit(va)), "] = ", w);
    }
}

void MBPT::solve2b_Z_vertex()
{
    for (int J = 0; J <= vs_basis.max_j(); ++J)
    {
        for (int P : {0, 1})
        {
            for (int Tz : {-2, 0, 2})
            {
                const int channel_index = TwoBodyStates_J::channel_index(P, Tz, J);
                const auto &channel = vs_basis.j2b_channel(channel_index);
                if (channel.empty())
                    continue;
                const int N = channel.size();
                log_info("calculating channel: J = ", J, ", P = ", P, ", Tz = ", Tz, ", channel size = ", N);
                std::array<Eigen::MatrixXd, NE> sbox, qbox;
                get1B_diagrams_to_2B(Tz, P, J, sbox);
                get2B_diagrams(Tz, P, J, qbox);
                for (int i = 0; i < NE; ++i)
                {
                    qbox[i] += sbox[i];
                }
                Eigen::MatrixXd h0 = Eigen::MatrixXd::Zero(N, N);
                Eigen::MatrixXd Heff1b = Eigen::MatrixXd::Zero(N, N);
                std::vector<double> w_vec(N);
                for (int ab_idx = 0; ab_idx < N; ++ab_idx)
                {
                    auto [va, vb] = channel[ab_idx];
                    int a = map_vs_to_total[va];
                    int b = map_vs_to_total[vb];
                    h0(ab_idx, ab_idx) = e[a] + e[b];
                    w_vec[ab_idx] = e[a] + e[b];
                    Heff1b(ab_idx, ab_idx) = vs_sp_energy[va] + vs_sp_energy[vb];
                }

                std::sort(w_vec.begin(), w_vec.end());
                Eigen::VectorXd w = Eigen::VectorXd::Zero(N);
                Eigen::VectorXd old_w = w;
                for (int ab_idx = 0; ab_idx < N; ++ab_idx)
                {
                    w(ab_idx) = w_vec[ab_idx];
                }

                std::array<Eigen::MatrixXd, NE / 2> zmesh;
                std::vector<Eigen::MatrixXd> z;
                make_Z_vertex(qbox, h0, mesh2b, zmesh);
                double delta = 100;
                Eigen::MatrixXd vecs = Eigen::MatrixXd::Identity(N, N);
                Eigen::MatrixXd inv_vecs = vecs;
                Eigen::MatrixXd Heff = Eigen::MatrixXd::Zero(N, N);
                int times = 0;
                while (delta > 1e-6)
                {
                    Heff.setZero();
                    old_w = w;
                    interpolate_Z(mesh2b, zmesh, w, z);
                    for (int i = 0; i < N; ++i)
                    {
                        Heff += (h0 + z[i]) * vecs.col(i) * inv_vecs.row(i);
                    }

                    std::tie(w, vecs) = sorted_solver(Heff);
                    inv_vecs = vecs.inverse();
                    delta = (w - old_w).norm();
                    log_info("w = ", w.transpose(), "old = ", old_w.transpose());
                    if (++times > 300)
                    {
                        Eigen::VectorXd tw(20);
                        std::iota(tw.data(), tw.data() + 20, -10.);
                        interpolate_Z(mesh2b, zmesh, tw, z);
                        for (int i = 0; i < 20; ++i)
                        {
                            log_info("z[", tw[i], "] = \n", z[i]);
                        }
                        log_error_stop("not converge");
                    }
                }
                Heff = Heff - Heff1b;
                Eigen::MatrixXd realHeff = Heff.real();
                realHeff = make_symmetry(realHeff);
                for (int ab_idx = 0; ab_idx < N; ++ab_idx)
                {
                    auto [va, vb] = channel[ab_idx];
                    for (int cd_idx = ab_idx; cd_idx < N; ++cd_idx)
                    {
                        auto [vc, vd] = channel[cd_idx];
                        vs_veff.emplace_back(InteractionReader::V2bItem{va, vb, vc, vd, J, Heff(ab_idx, cd_idx)});
                    }
                }
            }
        }
    }
}

void MBPT::fold(const std::array<Eigen::MatrixXd, NE / 2> &qbox, const Eigen::MatrixXd &h0,
                Eigen::MatrixXd &qfold) const
{
    std::array<std::array<Eigen::MatrixXd, NE / 2>, NE / 2> dnQmesh;
    const int N = h0.rows();
    dnQmesh.fill(qbox);
    std::vector<double> mesh_vec(NE / 2, 0.);
    for (int i = 0; i < NE / 2; ++i)
    {
        mesh_vec[i] = mesh2b[i];
    }
    for (int dtimes = 0; dtimes < NE / 2 - 1; ++dtimes)
    {
        for (int i = 0; i < N; ++i)
        {
            for (int j = 0; j < N; ++j)
            {
                std::vector<double> qij;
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
    std::array<Eigen::MatrixXd, NE / 2> dnQ;
    for (int i = 0; i < NE / 2; ++i)
    {
        dnQ[i] = dnQmesh[i][NE / 4] / factorial(i);
    }
    dnQ[0] = dnQ[0] + h0 - mesh2b[NE / 4] * Eigen::MatrixXd::Identity(N, N);
    qfold = dnQ[0];
    for (int iter_times = 0; iter_times < NE / 2 - 1; ++iter_times)
    {
        Eigen::MatrixXd Vm = Eigen::MatrixXd::Identity(N, N);
        Eigen::MatrixXd q_new = Eigen::MatrixXd::Zero(N, N);
        log_debug("qflod[", iter_times, "] = \n", qfold);
        for (int m = 0; m < NE / 2 - 1; ++m)
        {
            q_new += dnQ[m] * Vm;
            // log_verbose("q_new[", m, "] = \n", q_new);
            Vm = Vm * qfold;
        }
        qfold = q_new;
    }
    qfold = qfold + mesh2b[NE / 4] * Eigen::MatrixXd::Identity(N, N);
}

void MBPT::solve1b_EKK()
{
    if (!sbox_calculated)
    {
        int orbit_number = vs_basis.orbit_number();
        NE_sbox.resize(orbit_number);
        sbox0.setZero(orbit_number);
        sbox1.setZero(orbit_number);
        sbox2.setZero(orbit_number);
    }
    vs_sp_energy.resize(vs_basis.orbit_number(), 0.);
    for (int i = 0; i < NE / 2; ++i)
    {
        e1b[2 * i] = mesh1b[i];
        e1b[2 * i + 1] = e1b[2 * i] + dw;
    }

    for (int va = 0; va < vs_basis.orbit_number(); ++va)
    {
        const int a = map_vs_to_total[va];
        MatEle_t sbox;
        if (sbox_calculated)
        {
            sbox = NE_sbox[va];
        }
        else
        {
            if (is_particle(a))
            {
                get1bp_diag(a, sbox);
            }
            else
            {
                get1bh_diag(a, sbox);
            }
            NE_sbox[va] = sbox;
        }
        std::array<double, NE / 2> Sbox;
        std::vector<double> mesh_vec(NE / 2, 0.);
        for (int i = 0; i < NE / 2; ++i)
        {
            Sbox[i] = sbox[2 * i];
            mesh_vec[i] = mesh1b[i];
        }
        std::array<std::array<double, NE / 2>, NE / 2> dnSmesh;
        dnSmesh.fill(Sbox);
        for (int dtimes = 0; dtimes < NE / 2 - 1; ++dtimes)
        {
            std::vector<double> s(dnSmesh[dtimes].begin(), dnSmesh[dtimes].end());
            for (int k = 0; k < NE / 2; ++k)
            {
                dnSmesh[dtimes + 1][k] = Lagrange_derivate(mesh_vec, s, k);
            }
        }
        std::array<double, NE / 2> dnS;
        for (int i = 0; i < NE / 2; ++i)
        {
            dnS[i] = dnSmesh[i][NE / 4] / factorial(i);
        }
        if (!sbox_calculated)
        {
            sbox0(va) = dnS[0];
            sbox1(va) = dnS[1];
            sbox2(va) = dnS[2];
        }
        dnS[0] = dnS[0] + ev[a] - mesh1b[NE / 4];
        // sbox0(va)=  dnS[0];
        // log_info(dnS[0], "   pH0p", ev[a], "   ", mesh1b[NE / 4], "   ", l[a], "   ", dj[a],"   ",tz[a]);
        double sfold = dnS[0];
        for (int iter_times = 0; iter_times < NE / 2 - 1; ++iter_times)
        {
            double Vm = 1.;
            double s_new = 0.;
            for (int m = 0; m < NE / 2 - 1; ++m)
            {
                s_new += dnS[m] * Vm;
                Vm = Vm * sfold;
            }
            sfold = s_new;
        }
        sfold = sfold + mesh1b[NE / 4];
        vs_sp_energy[va] = sfold;
        log_info("e[", orbit_tz_name(vs_basis.orbit(va)), "] = ", sfold, ", delta e = ", sfold - ev[a]);
    }
}

void MBPT::solve2b_EKK()
{
    if (!qbox_calculated)
    {
        precalculate_1B_to_2B();
        NE_qbox.resize(vs_basis.j2b_channel_number());
        NE_qsbox.resize(vs_basis.j2b_channel_number());
    }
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
        std::array<Eigen::MatrixXd, NE> Sbox, Qbox;
        if (qbox_calculated)
        {
            Sbox = NE_qsbox[ch_idx];
            Qbox = NE_qbox[ch_idx];
        }
        else
        {
            // get1B_diagrams_to_2B(Tz, P, J, Sbox);
            // get2B_diagrams(Tz, P, J, Qbox);
            get2B_diagrams_all(Tz, P, J, Sbox, Qbox);
            NE_qsbox[ch_idx] = Sbox;
            NE_qbox[ch_idx] = Qbox;
        }
        for (int i = 0; i < NE; ++i)
        {
            Qbox[i] += Sbox[i];
        }
        Eigen::MatrixXd h0 = Eigen::MatrixXd::Zero(N, N);
        Eigen::MatrixXd Heff1b = Eigen::MatrixXd::Zero(N, N);
        for (int ab_idx = 0; ab_idx < N; ++ab_idx)
        {
            auto [va, vb] = channel[ab_idx];
            int a = map_vs_to_total[va];
            int b = map_vs_to_total[vb];
            h0(ab_idx, ab_idx) = ev[a] + ev[b];
            Heff1b(ab_idx, ab_idx) = vs_sp_energy[va] + vs_sp_energy[vb];
        }
        // fold
        std::array<Eigen::MatrixXd, NE / 2> sbox, qbox;
        for (int i = 0; i < NE / 2; ++i)
        {
            sbox[i] = Sbox[2 * i];
            qbox[i] = Qbox[2 * i];
        }
        log_debug("sbox = \n", sbox[NE / 4]);
        // log_info("sbox\n", sbox[NE / 4]);
        log_debug("qbox = \n", qbox[NE / 4]);
        // log_info("qbox = \n", qbox[NE / 4]);
        Eigen::MatrixXd Veff1b, Veff2b;
        fold(sbox, h0, Veff1b);
        fold(qbox, h0, Veff2b);
        log_debug("Veff1b = \n", Veff1b);
        log_debug("Veff2b = \n", Veff2b);
        Veff2b = Veff2b - Veff1b;
        // log_info("Veff1b\n", Veff1b);
        // log_info("Veff2b\n", Veff2b);
        if (std::isnan(Veff2b(0, 0)) || std::isinf(Veff2b(0, 0)))
        {
            log_error_stop("Veff2b is nan or inf");
        }
        Veff2b = make_symmetry(Veff2b);
#pragma omp critical
        {
            for (int ab_idx = 0; ab_idx < N; ++ab_idx)
            {
                auto [va, vb] = channel[ab_idx];
                for (int cd_idx = ab_idx; cd_idx < N; ++cd_idx)
                {
                    auto [vc, vd] = channel[cd_idx];
                    vs_veff.emplace_back(InteractionReader::V2bItem{va, vb, vc, vd, J, Veff2b(ab_idx, cd_idx)});
                }
            }
        }
    }
}

void MBPT::derivate_3x3_grid(std::array<double, 9> grid, double &d00, double &d01, double &d02, double &d11)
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

void MBPT::eff_operator_1b()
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

    std::array<Eigen::MatrixXd, NE> thetaPQ, thetaQQ;
    thetaPQ.fill(Eigen::MatrixXd::Zero(orbit_number, orbit_number));
    thetaQQ.fill(Eigen::MatrixXd::Zero(orbit_number, orbit_number));

    for (int i = 0; i < NE / 2; ++i)
    {
        e1b[2 * i] = mesh1b[i];
        e1b[2 * i + 1] = e1b[2 * i] + dw;
    }
    const double shift1b = mesh1b[NE / 4];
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
    for (int va = 0; va < vs_basis.orbit_number(); ++va)
    {
        int a = map_vs_to_total[va];
        for (int vc = 0; vc < vs_basis.orbit_number(); ++vc)
        {
            int c = map_vs_to_total[vc];
            if (!current_op->check_symmetry_1b(a, c))
                continue;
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
    std::array<Eigen::MatrixXd, NE / 2> tPQ;
    tPQ.fill(Eigen::MatrixXd::Zero(orbit_number, orbit_number));
    for (int va = 0; va < vs_basis.orbit_number(); ++va)
    {
        for (int vc = 0; vc < vs_basis.orbit_number(); ++vc)
        {
            for (int i = 0; i < NE / 2; ++i)
            {
                tPQ[i](va, vc) = thetaPQ[2 * i](va, vc);
            }
        }
    }
    theta0 = thetaPQ[NE / 2];
    std::vector<double> mesh_vec(mesh1b.begin(), mesh1b.end());
    for (int va = 0; va < orbit_number; ++va)
    {
        for (int vc = 0; vc < orbit_number; ++vc)
        {
            std::vector<double> tac;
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
            std::vector<double> tac;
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
            std::array<double, 9> grid;
            for (int i = 0; i < 9; ++i)
            {
                grid[i] = thetaQQ[i](va, vc);
            }
            double d00, d01, d02, d11;
            derivate_3x3_grid(grid, d00, d01, d02, d11);
            theta00(va, vc) = d00;
            theta01(va, vc) = d01;
            theta02(va, vc) = d02;
            theta11(va, vc) = d11;
        }
    }
    fold_eff_op_1b();
}

void MBPT::fold_eff_op_1b()
{
    int orbit_number = vs_basis.orbit_number();
    Eigen::MatrixXd Left, Right, Imat;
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

    Eigen::VectorXd temp_vec =
        sbox1 + sbox1.cwiseProduct(sbox1) + sbox2.cwiseProduct(sbox0) + sbox0.cwiseProduct(sbox2);
    Left = Imat + temp_vec.asDiagonal().toDenseMatrix();

    auto exchange_phase = [this](int a, int c) { return iphase((dj[a] - dj[c]) / 2); };
    for (int va = 0; va < vs_basis.orbit_number(); ++va)
    {
        int a = map_vs_to_total[va];
        for (int vc = 0; vc < vs_basis.orbit_number(); ++vc)
        {
            int c = map_vs_to_total[vc];
            int phase = exchange_phase(a, c);
            Right(va, vc) = thetaPP(va, vc) + theta0(va, vc) + theta0(vc, va) * phase + theta00(va, vc);
            Right(va, vc) += theta1(va, vc) * sbox0(vc) + theta1(vc, va) * sbox0(va) * phase;
            Right(va, vc) += theta01(va, vc) * sbox0(vc) + theta01(vc, va) * sbox0(va) * phase;
            Right(va, vc) += theta1(va, vc) * sbox1(vc) * sbox0(vc) + theta1(vc, va) * sbox1(va) * sbox0(va) * phase;
            Right(va, vc) += theta2(va, vc) * sbox0(vc) * sbox0(vc) + theta2(vc, va) * sbox0(va) * sbox0(va) * phase;
            Right(va, vc) += theta02(va, vc) * sbox0(vc) * sbox0(vc) + theta02(vc, va) * sbox0(va) * sbox0(va) * phase;
            Right(va, vc) += sbox0(va) * theta11(va, vc) * sbox0(vc);
        }
    }
    teff = Left * Right;
    log_info("left###########\n",Left);//xu
    log_info("Right###########\n",Right);//xu
    log_info("teff###########\n",teff);//xu

    Operator chi(vs_basis);
    chi.m_op0b = 0.0;
    chi.m_op1b = teff;
    chi.m_rankJ = current_op->rankJ();
    chi.m_rankT = current_op->rankT();
    chi.m_parity = current_op->parity();
    chi.m_name = current_op->name();
    chi.rme_convention = current_op->convention();
    eff_ops.push_back(std::move(chi));
}

void MBPT::eff_operators(const std::string &out_dir)
{
    for (const auto &op : bare_ops)
    {
        current_op = &op;
        log_info("claculate operator: ", op.name());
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
        op.save_IMSRG_bare(out_dir + "bare_" + op.name() + "_1b.dat", "");
    }
    for (const auto &op : eff_ops)
    {
        op.save_IMSRG(out_dir + "eff_" + op.name() + "_1b.dat", "");
    }
}

} // end namespace nucleus