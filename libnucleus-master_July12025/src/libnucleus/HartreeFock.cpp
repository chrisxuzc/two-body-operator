#include "HartreeFock.hpp"

namespace nucleus
{

HartreeFock::HartreeFock(const Hamiltonian *h, const std::vector<Orbit> &filled_orbits) : H(h)
{
    const auto &basis = H->get_jbasis();
    channel_number = basis.j1b_channel_number();
    ch_filled.resize(channel_number, 0.);
    for (const auto &ob : filled_orbits)
    {
        int ch_index = OneBodyStates_J::channel_index(isodd(ob.l), ob.tz, ob.j);
        if (ch_index >= channel_number || basis.j1b_channel(ch_index).empty())
        {
            log_error_stop("orbit is not in basis: ", orbit_tz_name(ob));
        }
        ch_filled[ch_index] += 1.0;
    }
    ch_energy.resize(channel_number);
    ch_h0.resize(channel_number);
    ch_Ueff.resize(channel_number);
    ch_no1b.resize(channel_number);
    ch_density.resize(channel_number);
    ch_Coeff.resize(channel_number);
    ch_Vmono.resize(channel_number);
    for (int ch_idx = 0; ch_idx < channel_number; ++ch_idx)
    {
        const auto &ch = basis.j1b_channel(ch_idx);
        if (ch.empty())
            continue;
        const int N = ch.size();
        if (ch_filled[ch_idx] > N)
        {
            log_error_stop("filled orbits is larger than channel size in ", ch_idx, "th channel");
        }
        ch_energy[ch_idx] = Eigen::VectorXd::Zero(N);
        ch_h0[ch_idx] = Eigen::MatrixXd::Zero(N, N);

        if (H->has_onebody())
        {
            ch_h0[ch_idx] = H->get_j1b_vmat_of_channel(ch_idx);
        }

        for (int ia = 0; ia < N; ++ia)
        {
            const int a = ch[ia];
            ch_energy[ch_idx](ia) = basis.orbit(a).energy;
            if (!H->has_onebody())
                ch_h0[ch_idx](ia, ia) = basis.orbit(a).energy;
        }
        ch_Ueff[ch_idx] = Eigen::MatrixXd::Zero(N, N);
        ch_no1b[ch_idx] = Eigen::MatrixXd::Zero(N, N);
        ch_density[ch_idx] = Eigen::MatrixXd::Zero(N, N);
        ch_Coeff[ch_idx] = Eigen::MatrixXd::Identity(N, N);

        ch_Vmono[ch_idx].resize(channel_number);
        for (int other_idx = 0; other_idx < channel_number; ++other_idx)
        {
            const auto &other_ch = basis.j1b_channel(other_idx);
            if (other_ch.empty())
                continue;
            const int M = other_ch.size();
            ch_Vmono[ch_idx][other_idx] = Eigen::MatrixXd::Zero(N * N, M * M);
        }
    }
}

HartreeFock::HartreeFock(const Hamiltonian *h, const std::vector<std::pair<Orbit, int>> &filled_orbits) : H(h)
{
    const auto &basis = H->get_jbasis();
    channel_number = basis.j1b_channel_number();
    ch_filled.resize(channel_number, 0.);
    for (std::size_t i = 0; i < filled_orbits.size(); ++i)
    {
        const auto [ob, filled_number] = filled_orbits[i];
        int ch_index = OneBodyStates_J::channel_index(isodd(ob.l), ob.tz, ob.j);
        if (ch_index >= channel_number || basis.j1b_channel(ch_index).empty())
        {
            log_error_stop("orbit is not in basis: ", orbit_tz_name(ob));
        }
        ch_filled[ch_index] += filled_number / double(ob.j + 1);
    }
    ch_energy.resize(channel_number);
    ch_h0.resize(channel_number);
    ch_Ueff.resize(channel_number);
    ch_no1b.resize(channel_number);
    ch_density.resize(channel_number);
    ch_Coeff.resize(channel_number);
    ch_Vmono.resize(channel_number);
    for (int ch_idx = 0; ch_idx < channel_number; ++ch_idx)
    {
        const auto &ch = basis.j1b_channel(ch_idx);
        if (ch.empty())
            continue;
        const int N = ch.size();
        if (ch_filled[ch_idx] > N)
        {
            log_error_stop("filled orbits is larger than channel size in ", ch_idx, "th channel");
        }
        ch_energy[ch_idx] = Eigen::VectorXd::Zero(N);
        ch_h0[ch_idx] = Eigen::MatrixXd::Zero(N, N);

        if (H->has_onebody())
        {
            ch_h0[ch_idx] = H->get_j1b_vmat_of_channel(ch_idx);
        }

        for (int ia = 0; ia < N; ++ia)
        {
            const int a = ch[ia];
            ch_energy[ch_idx](ia) = basis.orbit(a).energy;
            if (!H->has_onebody())
                ch_h0[ch_idx](ia, ia) = basis.orbit(a).energy;
        }
        ch_Ueff[ch_idx] = Eigen::MatrixXd::Zero(N, N);
        ch_no1b[ch_idx] = Eigen::MatrixXd::Zero(N, N);
        ch_density[ch_idx] = Eigen::MatrixXd::Zero(N, N);
        ch_Coeff[ch_idx] = Eigen::MatrixXd::Identity(N, N);

        ch_Vmono[ch_idx].resize(channel_number);
        for (int other_idx = 0; other_idx < channel_number; ++other_idx)
        {
            const auto &other_ch = basis.j1b_channel(other_idx);
            if (other_ch.empty())
                continue;
            const int M = other_ch.size();
            ch_Vmono[ch_idx][other_idx] = Eigen::MatrixXd::Zero(N * N, M * M);
        }
    }
}

JBasisSet HartreeFock::get_hf_basis() const
{
    const auto basis = H->get_jbasis();
    std::vector<Orbit> j_orbits = basis.get_orbits();
    for (int ch_idx = 0; ch_idx < channel_number; ++ch_idx)
    {
        const auto &ch = basis.j1b_channel(ch_idx);
        if (ch.empty())
            continue;

        for (int ia = 0; ia < ch.size(); ++ia)
        {
            int a = ch[ia];
            j_orbits[a].energy = ch_energy[ch_idx](ia);
        }
    }
    return JBasisSet(j_orbits, basis.get_hbar_omega());
}

void HartreeFock::BuildVmono()
{
    const auto &basis = H->get_jbasis();
    for (int ac_idx = 0; ac_idx < channel_number; ++ac_idx)
    {
        const auto &ac_channel = basis.j1b_channel(ac_idx);
        if (ac_channel.empty())
            continue;
        const int N = ac_channel.size();
        for (int bd_idx = 0; bd_idx < channel_number; ++bd_idx)
        {
            const auto &bd_channel = basis.j1b_channel(bd_idx);
            if (bd_channel.empty())
                continue;
            const int M = bd_channel.size();
            Eigen::MatrixXd &Vmono = ch_Vmono[ac_idx][bd_idx];
            for (int ia = 0; ia < N; ++ia)
            {
                int a = ac_channel[ia];
                for (int ic = 0; ic < N; ++ic)
                {
                    int c = ac_channel[ic];
                    int ac_pos = ia * N + ic;
                    for (int ib = 0; ib < M; ++ib)
                    {
                        int b = bd_channel[ib];
                        for (int id = 0; id < M; ++id)
                        {
                            int d = bd_channel[id];
                            int bd_pos = ib * M + id;
                            Vmono(ac_pos, bd_pos) = H->get_2bmonopole(a, b, c, d);
                        }
                    }
                }
            }
        }
    }
}

void HartreeFock::updateDensity()
{
    const auto &basis = H->get_jbasis();
    for (int ch_idx = 0; ch_idx < channel_number; ++ch_idx)
    {
        const auto &channel = basis.j1b_channel(ch_idx);
        if (channel.empty())
            continue;
        const int N = channel.size();
        const double filled_number = ch_filled[ch_idx];
        Eigen::MatrixXd &rho = ch_density[ch_idx];
        const Eigen::MatrixXd &C = ch_Coeff[ch_idx];
        rho.setZero(N, N);
        for (int j = 0; j < filled_number; ++j)
        {
            double pecent = std::min(filled_number - j, 1.0);
            rho += pecent * C.col(j) * C.transpose().row(j);
        }
    }
}

void HartreeFock::updateFock()
{
    const auto &basis = H->get_jbasis();
    for (int ad_idx = 0; ad_idx < channel_number; ++ad_idx)
    {
        const auto &chad = basis.j1b_channel(ad_idx);
        if (chad.empty())
            continue;
        const auto Na = chad.size();
        const int ja = chad.j;
        const int pa = chad.parity;
        const int tza = chad.tz;
        ch_Ueff[ad_idx].setZero(Na, Na);
        ch_no1b[ad_idx].setZero(Na, Na);
        Eigen::MatrixXd &Ueff = ch_Ueff[ad_idx];
        Eigen::MatrixXd &Uno1b = ch_no1b[ad_idx];
        for (int be_idx = 0; be_idx < channel_number; ++be_idx)
        {
            const auto &chbe = basis.j1b_channel(be_idx);
            if (chbe.empty())
                continue;
            Eigen::MatrixXd &rho_be = ch_density[be_idx];
            if (rho_be.isZero())
                continue;
            const int jb = chbe.j;
            const int pb = chbe.parity;
            const int tzb = chbe.tz;
            const auto p_be = Eigen::Map<Eigen::VectorXd>(rho_be.data(), rho_be.size());
            Eigen::VectorXd temp = ch_Vmono[ad_idx][be_idx] * p_be;
            Ueff += Eigen::Map<Eigen::MatrixXd>(temp.data(), Na, Na);
            if (H->no2bme && !H->no2bme->ch_no1b.empty())
            {
                for (int cf_idx = 0; cf_idx < channel_number; ++cf_idx)
                {
                    const auto &chcf = basis.j1b_channel(cf_idx);
                    if (chcf.empty())
                        continue;
                    const int jc = chcf.j;
                    const int pc = chcf.parity;
                    const int tzc = chcf.tz;
                    Eigen::MatrixXd &rho_cf = ch_density[cf_idx];
                    if (rho_cf.isZero())
                        continue;
                    const auto &no1b = H->no2bme->get_no1b_at_channel(pa, ja, pb, jb, pc, jc);
                    for (const auto &ele : no1b)
                    {
                        uint32_t tag = ele.tag;
                        std::array<float, 5> value = ele.value;
                        // no2bme中的轨道和channel没有 tz 量子数
                        // 但是 tz 表象下，轨道和 channel 都是有 tz 量子数的
                        // 所以似乎索引反而是一样的
                        int ia, ib, ic, id, ie, _if;
                        NO2BME::unpack_1b(tag, ia, ib, ic, id, ie, _if);
                        double v = 0;
                        for (int i = 0; i < 5; ++i)
                        {
                            const auto [tab, tde, T] = NO2BME::T_cases[i];
                            const double C1 = CG3spin(tza, tzb, tzc, tab, T);
                            const double C2 = CG3spin(tza, tzb, tzc, tde, T);
                            v += C1 * C2 * value[i];
                        }
                        double t = v * rho_be(ib, ie) * rho_cf(ic, _if);
                        Uno1b(ia, id) += t;
                        if (ia != id)
                        {
                            Uno1b(id, ia) += t;
                        }
                    }
                }
            }
        }
        Ueff /= (ja + 1.);
        Uno1b /= (ja + 1.);
    }
}

void HartreeFock::diagonalize()
{
    const auto &basis = H->get_jbasis();
    delta_energy = 0;
    for (int ch_idx = 0; ch_idx < channel_number; ++ch_idx)
    {
        const auto &ch = basis.j1b_channel(ch_idx);
        if (ch.empty())
            continue;
        const int N = ch.size();
        Eigen::MatrixXd F = ch_h0[ch_idx] + ch_Ueff[ch_idx] + 0.5 * ch_no1b[ch_idx];
        Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> solver(F);
        Eigen::MatrixXd vals = solver.eigenvalues();
        delta_energy += (ch_energy[ch_idx] - vals).norm();
        ch_energy[ch_idx] = vals;
        ch_Coeff[ch_idx] = solver.eigenvectors();
        auto &C = ch_Coeff[ch_idx];
        for (int i = 0; i < N; ++i)
        {
            // 使得转换系数的主对角元大于零
            if (C(i, i) < 0)
            {
                C.col(i) = -C.col(i);
            }
        }
    }
}

double HartreeFock::eHF() const
{
    const auto &basis = H->get_jbasis();
    double total_energy = 0;
    for (int ch_idx = 0; ch_idx < channel_number; ++ch_idx)
    {
        const auto &ch = basis.j1b_channel(ch_idx);
        if (ch.empty())
            continue;

        const int ja = ch.j;
        const Eigen::MatrixXd &rho = ch_density[ch_idx];
        const double E1 = ch_h0[ch_idx].cwiseProduct(rho).sum();
        const double E2 = 0.5 * ch_Ueff[ch_idx].cwiseProduct(rho).sum();
        const double E3 = (1. / 6.) * ch_no1b[ch_idx].cwiseProduct(rho).sum();
        total_energy += (ja + 1.) * (E1 + E2 + E3);
    }
    return total_energy;
}

void HartreeFock::print() const
{
    const auto &basis = H->get_jbasis();
    for (int ch_idx = 0; ch_idx < channel_number; ++ch_idx)
    {
        const auto &ch = basis.j1b_channel(ch_idx);
        if (ch.empty())
            continue;
        int a = ch.front();
        log_info("orbit: ", orbit_tz_name(basis.orbit(a)));
        // std::cout << "F = \n" << ch_h0[ch_idx] + ch_Ueff[ch_idx] << '\n';
        // std::cout << "C = \n" << ch_Coeff[ch_idx] << '\n';
        // std::cout << "rho = \n" << ch_density[ch_idx] << '\n';
        // std::cout << "h0 = \n" << ch_h0[ch_idx] << '\n';
        std::cout << "e = \n" << ch_energy[ch_idx].transpose() << '\n';
    }
}

void HartreeFock::print_orbits(int num) const
{
    const auto &basis = H->get_jbasis();
    std::vector<double> energies(basis.orbit_number(), 0.);
    for (int ch_idx = 0; ch_idx < channel_number; ++ch_idx)
    {
        const auto &ch = basis.j1b_channel(ch_idx);
        if (ch.empty())
            continue;
        for (int ia = 0; ia < ch.size(); ++ia)
        {
            const int a = ch[ia];
            energies[a] = ch_energy[ch_idx](ia);
        }
    }
    std::vector<int> energy_order(basis.orbit_number(), 0.);
    std::iota(energy_order.begin(), energy_order.end(), 0);
    std::stable_sort(energy_order.begin(), energy_order.end(),
                     [&energies](int a, int b) { return energies[a] < energies[b]; });
    log_info("Hartree-Fock orbits:");
    for (int i = 0; i < std::min(int(basis.orbit_number()), num); ++i)
    {
        const int a = energy_order[i];
        log_info("e[", orbit_tz_name(basis.orbit(a)), "] = ", energies[a]);
    }
}

void HartreeFock::clear()
{
    ch_energy.clear();
    ch_h0.clear();
    ch_Ueff.clear();
    ch_density.clear();
    ch_Coeff.clear();
    ch_filled.clear();
    ch_Vmono.clear();

    ch_energy.shrink_to_fit();
    ch_h0.shrink_to_fit();
    ch_Ueff.shrink_to_fit();
    ch_density.shrink_to_fit();
    ch_Coeff.shrink_to_fit();
    ch_filled.shrink_to_fit();
    ch_Vmono.shrink_to_fit();
}

Hamiltonian HartreeFock::transformed_Hamiltonian() const
{
    Hamiltonian Ht;
    Ht.jbasis = this->get_hf_basis();
    Ht.core = H->core;
    Ht.zero_body = this->eHF();
    Ht.ch_j1b_vmat.resize(Ht.jbasis.j1b_channel_number());
    // 转换单体
    const auto &jbasis = H->get_jbasis();
#pragma omp parallel for
    for (int ch_idx = 0; ch_idx < jbasis.j1b_channel_number(); ++ch_idx)
    {
        const auto &ch = jbasis.j1b_channel(ch_idx);
        if (ch.empty())
            continue;
        const Eigen::MatrixXd &C = ch_Coeff[ch_idx];
        const Eigen::MatrixXd &h0 = ch_h0[ch_idx];
        const Eigen::MatrixXd &Uno1b = ch_no1b[ch_idx];
        Ht.ch_j1b_vmat[ch_idx] = C.transpose() * (h0 - 0.5 * Uno1b) * C;
    }
    // 转换两体
    if (H->no2bme && H->no2bme->ch_no2b.empty() && !H->no2bme->ch_no1b.empty())
    {
        log_error_stop("transform not work when no2b interaction is empty");
    }
#pragma omp parallel for
    for (int ch_idx = 0; ch_idx < jbasis.j2b_channel_number(); ++ch_idx)
    {
        const auto &ch = jbasis.j2b_channel(ch_idx);
        if (ch.empty())
            continue;
        const auto ch_size = ch.size();
        const int J12 = ch.J;
        const int P12 = ch.Parity;
        const int Tz12 = ch.Tz;
        // 两体转换系数
        Eigen::MatrixXd D = Eigen::MatrixXd::Zero(ch_size, ch_size);
        for (int bra = 0; bra < ch_size; ++bra)
        {
            const auto [a, b] = ch[bra];
            const auto lb_a = jbasis.j1b_channel_label(a);
            const auto lb_b = jbasis.j1b_channel_label(b);
            for (int ket = 0; ket < ch_size; ++ket)
            {
                const auto [c, d] = ch[ket];
                const auto lb_c = jbasis.j1b_channel_label(c);
                const auto lb_d = jbasis.j1b_channel_label(d);
                if (lb_a.index == lb_c.index && lb_b.index == lb_d.index)
                {
                    D(bra, ket) += ch_Coeff[lb_a.index](lb_a.position, lb_c.position) *
                                   ch_Coeff[lb_b.index](lb_b.position, lb_d.position);
                }
                if (lb_a.index == lb_d.index && lb_b.index == lb_c.index)
                {
                    D(bra, ket) += ch_Coeff[lb_a.index](lb_a.position, lb_d.position) *
                                   ch_Coeff[lb_b.index](lb_b.position, lb_c.position) *
                                   iphase((jbasis.orbit(a).j + jbasis.orbit(b).j) / 2 - J12 + 1);
                }
                D(bra, ket) = D(bra, ket) * jbasis.norm(a, b) * jbasis.norm(c, d);
            }
        }
        const Eigen::MatrixXd &V2b = H->ch_j2b_vmat[ch_idx];
        Eigen::MatrixXd Vno2b = Eigen::MatrixXd::Zero(ch_size, ch_size);
        if (H->no2bme && !H->no2bme->ch_no2b.empty())
        {
            const auto &no2b_channel = H->no2bme->two_body_states.get_channel(P12, J12);
            for (int icf = 0; icf < jbasis.j1b_channel_number(); ++icf)
            {
                const auto &ch_cf = jbasis.j1b_channel(icf);
                if (ch_cf.empty())
                    continue;
                const int j3 = ch_cf.j;
                const int p3 = ch_cf.parity;
                const int tz3 = ch_cf.tz;
                const Eigen::MatrixXd &rho = ch_density[icf];
                const auto &no2b = H->no2bme->get_no2b_at_channel(P12, J12, p3, j3);
                for (const auto [tag, value] : no2b)
                {
                    int iab, ide, ic, _if;
                    H->no2bme->unpack_2b(tag, iab, ide, ic, _if);

                    auto set_vno2b = [&](int a, int b, int d, int e, int tza, int tzb, int tzd, int tze)
                    {
                        const auto [idx, bra, ket] = jbasis.jvmat_index(a, b, d, e, J12);
                        double v = 0;
                        for (int i = 0; i < 5; ++i)
                        {
                            const auto [tab, tde, T] = NO2BME::T_cases[i];
                            const double C1 = CG3spin(tza, tzb, tz3, tab, T);
                            const double C2 = CG3spin(tzd, tze, tz3, tde, T);
                            v += C1 * C2 * value[i];
                        }
                        const double t = v * rho(ic, _if) * jbasis.norm(a, b) * jbasis.norm(d, e);
                        Vno2b(bra, ket) += t;
                        if (bra != ket)
                        {
                            Vno2b(ket, bra) += t;
                        }
                    };

                    const auto [ta, tb] = no2b_channel[iab];
                    const auto [td, te] = no2b_channel[ide];
                    const int a = 2 * ta;
                    const int b = 2 * tb;
                    const int d = 2 * td;
                    const int e = 2 * te;
                    if (Tz12 == -2)
                    {
                        if (a == b && isodd(J12))
                            continue;
                        if (d == e && isodd(J12))
                            continue;
                        set_vno2b(a, b, d, e, -1, -1, -1, -1);
                    }
                    else if (Tz12 == 2)
                    {
                        if (a == b && isodd(J12))
                            continue;
                        if (d == e && isodd(J12))
                            continue;
                        set_vno2b(a + 1, b + 1, d + 1, e + 1, 1, 1, 1, 1);
                    }
                    else
                    {
                        set_vno2b(a, b + 1, d, e + 1, -1, 1, -1, 1);
                        if (d != e)
                            set_vno2b(a, b + 1, d + 1, e, -1, 1, 1, -1);
                        if (a != b && (a != d || b != e))
                            set_vno2b(a + 1, b, d, e + 1, 1, -1, -1, 1);
                        if (a != b && d != e)
                            set_vno2b(a + 1, b, d + 1, e, 1, -1, 1, -1);
                    }
                }
            }
        }
        Vno2b /= (2 * J12 + 1);
        Ht.ch_j2b_vmat[ch_idx] = D.transpose() * (V2b + Vno2b) * D;
    }
    return Ht;
}

void HartreeFock::transform(Hamiltonian &Ht) const
{
    if (this->H != &Ht)
    {
        log_error_stop("transform Hamiltonian must be the same as the original Hamiltonian");
    }
    // 转换单体
    const auto &jbasis = Ht.get_jbasis();
    const bool has_1b = Ht.has_onebody();
    if (!has_1b)
    {
        Ht.ch_j1b_vmat.resize(jbasis.j1b_channel_number());
    }
#pragma omp parallel for
    for (int ch_idx = 0; ch_idx < jbasis.j1b_channel_number(); ++ch_idx)
    {
        const auto &ch = jbasis.j1b_channel(ch_idx);
        if (ch.empty())
            continue;
        const Eigen::MatrixXd &C = ch_Coeff[ch_idx];
        const Eigen::MatrixXd &h0 = ch_h0[ch_idx];
        const Eigen::MatrixXd &Uno1b = ch_no1b[ch_idx];
        Ht.ch_j1b_vmat[ch_idx] = C.transpose() * (h0 - 0.5 * Uno1b) * C;
    }
    // 转换两体
    if (Ht.no2bme && Ht.no2bme->ch_no2b.empty() && !Ht.no2bme->ch_no1b.empty())
    {
        log_error_stop("transform not work when no2b interaction is empty");
    }
#pragma omp parallel for
    for (int ch_idx = 0; ch_idx < jbasis.j2b_channel_number(); ++ch_idx)
    {
        const auto &ch = jbasis.j2b_channel(ch_idx);
        if (ch.empty())
            continue;
        const auto ch_size = ch.size();
        const int J12 = ch.J;
        const int P12 = ch.Parity;
        const int Tz12 = ch.Tz;
        // 两体转换系数
        Eigen::MatrixXd D = Eigen::MatrixXd::Zero(ch_size, ch_size);
        for (int bra = 0; bra < ch_size; ++bra)
        {
            const auto [a, b] = ch[bra];
            const auto lb_a = jbasis.j1b_channel_label(a);
            const auto lb_b = jbasis.j1b_channel_label(b);
            for (int ket = 0; ket < ch_size; ++ket)
            {
                const auto [c, d] = ch[ket];
                const auto lb_c = jbasis.j1b_channel_label(c);
                const auto lb_d = jbasis.j1b_channel_label(d);
                if (lb_a.index == lb_c.index && lb_b.index == lb_d.index)
                {
                    D(bra, ket) += ch_Coeff[lb_a.index](lb_a.position, lb_c.position) *
                                   ch_Coeff[lb_b.index](lb_b.position, lb_d.position);
                }
                if (lb_a.index == lb_d.index && lb_b.index == lb_c.index)
                {
                    D(bra, ket) += ch_Coeff[lb_a.index](lb_a.position, lb_d.position) *
                                   ch_Coeff[lb_b.index](lb_b.position, lb_c.position) *
                                   iphase((jbasis.orbit(a).j + jbasis.orbit(b).j) / 2 - J12 + 1);
                }
                D(bra, ket) = D(bra, ket) * jbasis.norm(a, b) * jbasis.norm(c, d);
            }
        }
        const Eigen::MatrixXd &V2b = Ht.ch_j2b_vmat[ch_idx];
        Eigen::MatrixXd Vno2b = Eigen::MatrixXd::Zero(ch_size, ch_size);
        if (Ht.no2bme && !Ht.no2bme->ch_no2b.empty())
        {
            const auto &no2b_channel = Ht.no2bme->two_body_states.get_channel(P12, J12);
            for (int icf = 0; icf < jbasis.j1b_channel_number(); ++icf)
            {
                const auto &ch_cf = jbasis.j1b_channel(icf);
                if (ch_cf.empty())
                    continue;
                const int j3 = ch_cf.j;
                const int p3 = ch_cf.parity;
                const int tz3 = ch_cf.tz;
                const Eigen::MatrixXd &rho = ch_density[icf];
                const auto &no2b = Ht.no2bme->get_no2b_at_channel(P12, J12, p3, j3);
                for (const auto [tag, value] : no2b)
                {
                    int iab, ide, ic, _if;
                    NO2BME::unpack_2b(tag, iab, ide, ic, _if);

                    auto set_vno2b = [&](int a, int b, int d, int e, int tza, int tzb, int tzd, int tze)
                    {
                        const auto [idx, bra, ket] = jbasis.jvmat_index(a, b, d, e, J12);
                        double v = 0;
                        for (int i = 0; i < 5; ++i)
                        {
                            const auto [tab, tde, T] = NO2BME::T_cases[i];
                            const double C1 = CG3spin(tza, tzb, tz3, tab, T);
                            const double C2 = CG3spin(tzd, tze, tz3, tde, T);
                            v += C1 * C2 * value[i];
                        }
                        const double t = v * rho(ic, _if) * jbasis.norm(a, b) * jbasis.norm(d, e);
                        Vno2b(bra, ket) += t;
                        if (bra != ket)
                        {
                            Vno2b(ket, bra) += t;
                        }
                    };

                    const auto [ta, tb] = no2b_channel[iab];
                    const auto [td, te] = no2b_channel[ide];
                    const int a = 2 * ta;
                    const int b = 2 * tb;
                    const int d = 2 * td;
                    const int e = 2 * te;
                    if (Tz12 == -2)
                    {
                        if (a == b && isodd(J12))
                            continue;
                        if (d == e && isodd(J12))
                            continue;
                        set_vno2b(a, b, d, e, -1, -1, -1, -1);
                    }
                    else if (Tz12 == 2)
                    {
                        if (a == b && isodd(J12))
                            continue;
                        if (d == e && isodd(J12))
                            continue;
                        set_vno2b(a + 1, b + 1, d + 1, e + 1, 1, 1, 1, 1);
                    }
                    else
                    {
                        set_vno2b(a, b + 1, d, e + 1, -1, 1, -1, 1);
                        if (d != e)
                            set_vno2b(a, b + 1, d + 1, e, -1, 1, 1, -1);
                        if (a != b && (a != d || b != e))
                            set_vno2b(a + 1, b, d, e + 1, 1, -1, -1, 1);
                        if (a != b && d != e)
                            set_vno2b(a + 1, b, d + 1, e, 1, -1, 1, -1);
                    }
                }
            }
        }
        Vno2b /= (2 * J12 + 1);
        Ht.ch_j2b_vmat[ch_idx] = D.transpose() * (V2b + Vno2b) * D;
    }
    Ht.jbasis = this->get_hf_basis();
    Ht.no2bme.reset();
}

void HartreeFock::transform(Operator &op) const
{
    // 转换单体
    const auto &jbasis = H->get_jbasis();
    const int orbit_number = jbasis.orbit_number();
    Eigen::MatrixXd C = Eigen::MatrixXd::Zero(orbit_number, orbit_number);
    for (int ch_idx = 0; ch_idx < jbasis.j1b_channel_number(); ++ch_idx)
    {
        const auto &ch = jbasis.j1b_channel(ch_idx);
        if (ch.empty())
            continue;
        const auto N = ch.size();
        for (int ia = 0; ia < N; ++ia)
        {
            const int a = ch[ia];
            for (int ic = 0; ic < N; ++ic)
            {
                const int c = ch[ic];
                C(a, c) = ch_Coeff[ch_idx](ia, ic);
            }
        }
    }
    op.jbasis = this->get_hf_basis();
    op.m_op1b = C.transpose() * op.m_op1b * C;
    if (!op.has_twobody())
        return;

    // 转换两体
    std::vector<Eigen::MatrixXd> ch_D;
    ch_D.resize(jbasis.j2b_channel_number());
#pragma omp parallel for
    for (int ch_idx = 0; ch_idx < jbasis.j2b_channel_number(); ++ch_idx)
    {
        const auto &ch = jbasis.j2b_channel(ch_idx);
        if (ch.empty())
            continue;
        const auto ch_size = ch.size();
        const int J = ch.J;
        // 两体转换系数
        ch_D[ch_idx] = Eigen::MatrixXd::Zero(ch_size, ch_size);
        Eigen::MatrixXd &D = ch_D[ch_idx];
        for (int bra = 0; bra < ch_size; ++bra)
        {
            const auto [a, b] = ch[bra];
            const auto lb_a = jbasis.j1b_channel_label(a);
            const auto lb_b = jbasis.j1b_channel_label(b);
            for (int ket = 0; ket < ch_size; ++ket)
            {
                const auto [c, d] = ch[ket];
                const auto lb_c = jbasis.j1b_channel_label(c);
                const auto lb_d = jbasis.j1b_channel_label(d);
                if (lb_a.index == lb_c.index && lb_b.index == lb_d.index)
                {
                    D(bra, ket) += ch_Coeff[lb_a.index](lb_a.position, lb_c.position) *
                                   ch_Coeff[lb_b.index](lb_b.position, lb_d.position);
                }
                if (lb_a.index == lb_d.index && lb_b.index == lb_c.index)
                {
                    D(bra, ket) += ch_Coeff[lb_a.index](lb_a.position, lb_d.position) *
                                   ch_Coeff[lb_b.index](lb_b.position, lb_c.position) *
                                   iphase((jbasis.orbit(a).j + jbasis.orbit(b).j) / 2 - J + 1);
                }
                D(bra, ket) = D(bra, ket) * jbasis.norm(a, b) * jbasis.norm(c, d);
            }
        }
    }

    for (int bra_idx = 0; bra_idx < jbasis.j2b_channel_number(); ++bra_idx)
    {
        const auto &bra_ch = jbasis.j2b_channel(bra_idx);
        if (bra_ch.empty())
            continue;
        const auto bra_size = bra_ch.size();
        for (int ket_idx = 0; ket_idx < jbasis.j2b_channel_number(); ++ket_idx)
        {
            const auto &ket_ch = jbasis.j2b_channel(ket_idx);
            if (ket_ch.empty())
                continue;
            const auto ket_size = ket_ch.size();
            if (!op.check_symmetry_2b_channel(bra_idx, ket_idx))
                continue;
            const uint32_t tag = uint32_t(bra_idx) << 16 | uint32_t(ket_idx);
            auto pos = op.m_op2b.find(tag);
            if (pos == op.m_op2b.end())
            {
                log_error_stop("cannot find the matrix element in operator");
            }
            Eigen::MatrixXd V = pos->second;
            pos->second = ch_D[bra_idx].transpose() * V * ch_D[ket_idx];
        }
    }
}

} // end namespace nucleus