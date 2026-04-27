#include "cs_mbpt.hpp"

namespace nucleus
{

CSMBPT::CSMBPT(const Hamiltonian *h, const std::vector<Orbit> &filled_orbits) : H(h)
{
    const JBasisSet &jbasis = h->get_jbasis();
    for (const auto &ob : filled_orbits)
    {
        int idx = find_j_orbit(jbasis.get_orbits(), ob);
        if (idx == -1)
        {
            log_error_stop("orbit", orbit_tz_name(ob), "not found in jbasis");
        }
        holes.push_back(idx);
    }
    for (int idx = 0; idx < jbasis.orbit_number(); ++idx)
    {
        if (std::find(holes.begin(), holes.end(), idx) == holes.end())
        {
            particles.push_back(idx);
        }
    }
    std::sort(holes.begin(), holes.end());
    std::sort(particles.begin(), particles.end());
    for (int i = 0; i < jbasis.orbit_number(); ++i)
    {
        dj.push_back(jbasis.orbit(i).j);
        e.push_back(jbasis.orbit(i).energy);
    }

    ch_J.resize(jbasis.j2b_channel_number());
    for (int ch_idx = 0; ch_idx < jbasis.j2b_channel_number(); ++ch_idx)
    {
        const auto &ch = jbasis.j2b_channel(ch_idx);
        ch_J[ch_idx] = ch.J;
        if (ch.empty())
        {
            Vpppp.emplace_back(Eigen::MatrixXd::Zero(0, 0));
            Vpphh.emplace_back(Eigen::MatrixXd::Zero(0, 0));
            Vhhhh.emplace_back(Eigen::MatrixXd::Zero(0, 0));
            Epphh.emplace_back(Eigen::MatrixXd::Zero(0, 0));
            continue;
        }
        std::vector<int> pp, ph, hh;
        for (int ab_idx = 0; ab_idx < ch.size(); ++ab_idx)
        {
            const auto [a, b] = ch[ab_idx];
            int pnum = std::count(particles.cbegin(), particles.cend(), a) +
                       std::count(particles.cbegin(), particles.cend(), b);
            if (pnum == 0)
            {
                hh.push_back(ab_idx);
            }
            else if (pnum == 1)
            {
                ph.push_back(ab_idx);
            }
            else if (pnum == 2)
            {
                pp.push_back(ab_idx);
            }
            else
            {
                log_error_stop("invalid orbit pair", a, b);
            }
        }
        Eigen::MatrixXd ch_Vpppp = Eigen::MatrixXd::Zero(pp.size(), pp.size());
        Eigen::MatrixXd ch_Vpphh = Eigen::MatrixXd::Zero(pp.size(), hh.size());
        Eigen::MatrixXd ch_Vhhhh = Eigen::MatrixXd::Zero(hh.size(), hh.size());
        Eigen::MatrixXd ch_Epphh = Eigen::MatrixXd::Zero(pp.size(), hh.size());

        const auto &ch_Vmat = H->get_j2b_vmat_of_channel(ch_idx);
        for (int i = 0; i < pp.size(); ++i)
        {
            for (int j = 0; j < pp.size(); ++j)
            {
                ch_Vpppp(i, j) = ch_Vmat(pp[i], pp[j]);
            }
            for (int j = 0; j < hh.size(); ++j)
            {
                ch_Vpphh(i, j) = ch_Vmat(pp[i], hh[j]);
                const auto [p1, p2] = ch[pp[i]];
                const auto [h1, h2] = ch[hh[j]];
                const double de = e[h1] + e[h2] - e[p1] - e[p2];
                ch_Epphh(i, j) = de;
            }
        }
        for (int i = 0; i < hh.size(); ++i)
        {
            for (int j = 0; j < hh.size(); ++j)
            {
                ch_Vhhhh(i, j) = ch_Vmat(hh[i], hh[j]);
            }
        }
        Vpppp.push_back(ch_Vpppp);
        Vpphh.push_back(ch_Vpphh);
        Vhhhh.push_back(ch_Vhhhh);
        Epphh.push_back(ch_Epphh);
    }

    ch_hp_ket.resize(jbasis.j2b_channel_number());
    ch_ph_ket.resize(jbasis.j2b_channel_number());
    for (int p : particles)
    {
        for (int h : holes)
        {
            const int parity = isodd(jbasis.orbit(p).l + jbasis.orbit(h).l);
            const int Xtz_ph = jbasis.orbit(p).tz - jbasis.orbit(h).tz;
            const int Xtz_hp = jbasis.orbit(h).tz - jbasis.orbit(p).tz;
            const int j_max = (dj[p] + dj[h]) / 2;
            const int j_min = std::abs(dj[p] - dj[h]) / 2;
            for (int J = j_min; J <= j_max; ++J)
            {
                const int ph_ch_idx = TwoBodyStates_J::channel_index(parity, Xtz_ph, J);
                const int hp_ch_idx = TwoBodyStates_J::channel_index(parity, Xtz_hp, J);
                ch_ph_ket[ph_ch_idx].push_back(std::make_pair(p, h));
                ch_hp_ket[hp_ch_idx].push_back(std::make_pair(h, p));
            }
        }
    }
    for (int ch_idx = 0; ch_idx < jbasis.j2b_channel_number(); ++ch_idx)
    {
        std::sort(ch_ph_ket[ch_idx].begin(), ch_ph_ket[ch_idx].end());
        std::sort(ch_hp_ket[ch_idx].begin(), ch_hp_ket[ch_idx].end());
        const auto ph_size = ch_ph_ket[ch_idx].size();
        const auto hp_size = ch_hp_ket[ch_idx].size();
        if (hp_size == 0)
        {
            Thphp.emplace_back(Eigen::MatrixXd::Zero(0, 0));
            Tphhp.emplace_back(Eigen::MatrixXd::Zero(ph_size, 0));
            Ephhp.emplace_back(Eigen::MatrixXd::Zero(ph_size, 0));
            continue;
        }

        Eigen::MatrixXd ch_Thphp = Eigen::MatrixXd::Zero(hp_size, hp_size);
        Eigen::MatrixXd ch_Tphhp = Eigen::MatrixXd::Zero(ph_size, hp_size);
        Eigen::MatrixXd ch_Ephhp = Eigen::MatrixXd::Zero(ph_size, hp_size);

        const int J = ch_J[ch_idx];

        for (int hp1_idx = 0; hp1_idx < hp_size; ++hp1_idx)
        {
            const auto [h1, p1] = ch_hp_ket[ch_idx][hp1_idx];
            for (int hp2_idx = 0; hp2_idx < hp_size; ++hp2_idx)
            {
                const auto [h2, p2] = ch_hp_ket[ch_idx][hp2_idx];
                ch_Thphp(hp1_idx, hp2_idx) = t_cp0(h1, p1, h2, p2, J);
            }
            for (int ph2_idx = 0; ph2_idx < ph_size; ++ph2_idx)
            {
                const auto [p2, h2] = ch_ph_ket[ch_idx][ph2_idx];
                const double de = e[h1] + e[h2] - e[p1] - e[p2];
                ch_Ephhp(ph2_idx, hp1_idx) = de;
                ch_Tphhp(ph2_idx, hp1_idx) = t_cp0(p2, h2, h1, p1, J);
            }
        }
        Thphp.emplace_back(ch_Thphp);
        Tphhp.emplace_back(ch_Tphhp);
        Ephhp.emplace_back(ch_Ephhp);
    }
}

double CSMBPT::mp1() const
{
    double sum = 0.0;
    const auto &jbasis = H->get_jbasis();
    if (H->has_onebody())
    {
        for (int h : holes)
        {
            sum += (dj[h] + 1) * (H->get_j1b(h, h) - e[h]);
        }
    }
    for (int ch_idx = 0; ch_idx < jbasis.j2b_channel_number(); ++ch_idx)
    {
        const auto &ch = jbasis.j2b_channel(ch_idx);
        if (ch.empty())
        {
            continue;
        }
        sum += (2 * ch_J[ch_idx] + 1) * Vhhhh[ch_idx].trace();
    }
    return sum;
}

double CSMBPT::canonical_2p2h() const
{
    double sum = 0.0;
    const auto &jbasis = H->get_jbasis();
    for (int ch_idx = 0; ch_idx < jbasis.j2b_channel_number(); ++ch_idx)
    {
        const auto &ch = jbasis.j2b_channel(ch_idx);
        if (ch.empty())
        {
            continue;
        }
        Eigen::MatrixXd ch_VEpphh = Vpphh[ch_idx].cwiseQuotient(Epphh[ch_idx]);
        sum += (2 * ch_J[ch_idx] + 1) * (ch_VEpphh * Vpphh[ch_idx].transpose()).trace();
    }
    return sum;
}

double CSMBPT::canonical_2p4h() const
{
    double sum = 0.0;
    const auto &jbasis = H->get_jbasis();
    for (int ch_idx = 0; ch_idx < jbasis.j2b_channel_number(); ++ch_idx)
    {
        const auto &ch = jbasis.j2b_channel(ch_idx);
        if (ch.empty())
        {
            continue;
        }
        Eigen::MatrixXd ch_VEpphh = Vpphh[ch_idx].cwiseQuotient(Epphh[ch_idx]);
        sum += (2 * ch_J[ch_idx] + 1) * (ch_VEpphh * Vhhhh[ch_idx] * ch_VEpphh.transpose()).trace();
    }
    return sum;
}

double CSMBPT::canonical_4p2h() const
{
    double sum = 0.0;
    const auto &jbasis = H->get_jbasis();
    for (int ch_idx = 0; ch_idx < jbasis.j2b_channel_number(); ++ch_idx)
    {
        const auto &ch = jbasis.j2b_channel(ch_idx);
        if (ch.empty())
        {
            continue;
        }
        Eigen::MatrixXd ch_VEpphh = Vpphh[ch_idx].cwiseQuotient(Epphh[ch_idx]);
        sum += (2 * ch_J[ch_idx] + 1) * (ch_VEpphh.transpose() * Vpppp[ch_idx] * ch_VEpphh).trace();
    }
    return sum;
}

double CSMBPT::canonical_3p3h() const
{
    double sum = 0.0;
    const auto &jbasis = H->get_jbasis();
    for (int ch_idx = 0; ch_idx < jbasis.j2b_channel_number(); ++ch_idx)
    {
        const auto &ch = ch_hp_ket[ch_idx];
        if (ch.empty())
        {
            continue;
        }
        Eigen::MatrixXd ch_TEphhp = Tphhp[ch_idx].cwiseQuotient(Ephhp[ch_idx]);
        sum += (2 * ch_J[ch_idx] + 1) * (ch_TEphhp * Thphp[ch_idx] * ch_TEphhp.transpose()).trace();
    }
    return -sum;
}

void CSMBPT::bw_mp2_diag(std::array<double, NE> &f, std::array<double, NE> &df) const
{
    f.fill(0.0);
    df.fill(0.0);
    const auto &jbasis = H->get_jbasis();
    for (int ch_idx = 0; ch_idx < jbasis.j2b_channel_number(); ++ch_idx)
    {
        const auto &ch = jbasis.j2b_channel(ch_idx);
        if (ch.empty())
        {
            continue;
        }
        Eigen::MatrixXd ch_VEpphh = Vpphh[ch_idx];
        const auto rows = ch_VEpphh.rows();
        const auto cols = ch_VEpphh.cols();
        for (int i = 0; i < NE; ++i)
        {
            const auto mw = Eigen::MatrixXd::Constant(rows, cols, w[i]);
            ch_VEpphh = Vpphh[ch_idx].cwiseQuotient(mw + Epphh[ch_idx]);
            f[i] += (2 * ch_J[ch_idx] + 1) * (ch_VEpphh * Vpphh[ch_idx].transpose()).trace();
            ch_VEpphh = ch_VEpphh.cwiseQuotient(mw + Epphh[ch_idx]);
            df[i] -= (2 * ch_J[ch_idx] + 1) * (ch_VEpphh * Vpphh[ch_idx].transpose()).trace();
        }
    }
}

void CSMBPT::bw_mp3_diag(std::array<double, NE> &f, std::array<double, NE> &df) const
{
    f.fill(0.0);
    df.fill(0.0);
    const auto &jbasis = H->get_jbasis();
    for (int ch_idx = 0; ch_idx < jbasis.j2b_channel_number(); ++ch_idx)
    {
        const int J = ch_J[ch_idx];
        const auto &ch = jbasis.j2b_channel(ch_idx);
        if (!ch.empty())
        {
            Eigen::MatrixXd ch_VEpphh = Vpphh[ch_idx];
            const auto rows = ch_VEpphh.rows();
            const auto cols = ch_VEpphh.cols();
            for (int i = 0; i < NE; ++i)
            {
                const auto mw = Eigen::MatrixXd::Constant(rows, cols, w[i]);
                ch_VEpphh = Vpphh[ch_idx].cwiseQuotient(mw + Epphh[ch_idx]);
                double local_f = 0, local_df = 0;
                // 2p4h
                local_f += (ch_VEpphh * Vhhhh[ch_idx] * ch_VEpphh.transpose()).trace();
                // 4p2h
                local_f += (ch_VEpphh.transpose() * Vpppp[ch_idx] * ch_VEpphh).trace();

                Eigen::MatrixXd ch_VEEpphh = ch_VEpphh.cwiseQuotient(mw + Epphh[ch_idx]);
                local_df += (ch_VEEpphh * Vhhhh[ch_idx] * ch_VEpphh.transpose()).trace() +
                            (ch_VEpphh * Vhhhh[ch_idx] * ch_VEEpphh.transpose()).trace();
                local_df += (ch_VEEpphh.transpose() * Vpppp[ch_idx] * ch_VEpphh).trace() +
                            (ch_VEpphh.transpose() * Vpppp[ch_idx] * ch_VEEpphh).trace();

                f[i] += (2 * J + 1) * local_f;
                df[i] -= (2 * J + 1) * local_df;
            }
        }
        const auto &ch_ph = ch_hp_ket[ch_idx];
        if (!ch_ph.empty())
        {
            Eigen::MatrixXd ch_TEphhp = Tphhp[ch_idx];
            const auto rows = ch_TEphhp.rows();
            const auto cols = ch_TEphhp.cols();
            for (int i = 0; i < NE; ++i)
            {
                const auto mw = Eigen::MatrixXd::Constant(rows, cols, w[i]);
                ch_TEphhp = Tphhp[ch_idx].cwiseQuotient(mw + Ephhp[ch_idx]);
                // 3p3h
                double local_f = (ch_TEphhp * Thphp[ch_idx] * ch_TEphhp.transpose()).trace();

                Eigen::MatrixXd ch_TEEphhp = ch_TEphhp.cwiseQuotient(mw + Ephhp[ch_idx]);
                double local_df = (ch_TEEphhp * Thphp[ch_idx] * ch_TEphhp.transpose()).trace() +
                                  (ch_TEphhp * Thphp[ch_idx] * ch_TEEphhp.transpose()).trace();

                f[i] -= (2 * J + 1) * local_f;
                df[i] += (2 * J + 1) * local_df;
            }
        }
    }
}

double CSMBPT::bw_mp2()
{
    // double mp0 = this->mp0();
    // double mp1 = this->mp1();
    double mp2 = this->canonical_mp2();
    // double e0 = mp0 + mp1;
    for (int i = 0; i < NE; ++i)
    {
        w[i] = mp2 + (i - NE / 2.0) * 0.5 + 25;
    }

    std::array<double, NE> f, df, z;
    bw_mp2_diag(f, df);
    for (int i = 0; i < NE; ++i)
    {
        z[i] = (f[i] - df[i] * (w[i])) / (1.0 - df[i]);
        log_info("i = ", i, ", w = ", w[i], ", f = ", f[i], ", df = ", df[i], ", z = ", z[i]);
    }
    double e = mp2 + 25;
    double delta = 100;
    while (delta > 1e-6)
    {
        double e_old = e;
        double ze = interpolation<double>(e, w.data(), z.data(), NE);
        e = ze;
        delta = std::abs(e - e_old);
    }
    log_info("e2 = ", e);
    return e;
}

double CSMBPT::bw_mp3()
{
    // double mp0 = this->mp0();
    // double mp1 = this->mp1();
    double mp2 = this->canonical_mp2();
    // double e0 = mp0 + mp1;
    for (int i = 0; i < NE; ++i)
    {
        w[i] = mp2 + (i - NE / 2.0) * 0.5 + 25;
    }

    std::array<double, NE> f, df, z, f3, df3;
    bw_mp2_diag(f, df);
    bw_mp3_diag(f3, df3);
    for (int i = 0; i < NE; ++i)
    {
        f[i] += f3[i];
        df[i] += df3[i];
        z[i] = (f[i] - df[i] * (w[i])) / (1.0 - df[i]);
        log_info("i = ", i, ", w = ", w[i], ", f = ", f[i], ", df = ", df[i], ", z = ", z[i], ", f3 = ", f3[i],
                 ", df3 = ", df3[i]);
    }
    double e = mp2 + 25;
    double delta = 100;
    while (delta > 1e-6)
    {
        double e_old = e;
        double ze = interpolation<double>(e, w.data(), z.data(), NE);
        e = ze;
        delta = std::abs(e - e_old);
    }
    log_info("e3 = ", e);
    return e;
}

} // end namespace nucleus