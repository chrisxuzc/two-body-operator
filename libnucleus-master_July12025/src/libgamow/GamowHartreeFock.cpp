#include "GamowHartreeFock.hpp"
#include "matrixfunc.hpp"
#include <unordered_set>

namespace nucleus
{

void GamowHartreeFock::build_pipjno1b()
{
    const auto jbasis = hf->H->get_jbasis();
    const double hbar_omega = jbasis.get_hbar_omega();
    HarmonicOscillator ho(hbar_omega);
    const auto channel_number = jbasis.j1b_channel_number();
    ch_Upipj.resize(channel_number);
    for (int ac_idx = 0; ac_idx < channel_number; ++ac_idx)
    {
        const auto &ac_channel = jbasis.j1b_channel(ac_idx);
        if (ac_channel.empty())
            continue;
        const int N = ac_channel.size();
        const int ja = ac_channel.j;
        ch_Upipj[ac_idx] = Eigen::MatrixXd::Zero(N, N);
        for (int bd_idx = 0; bd_idx < channel_number; ++bd_idx)
        {
            const auto &bd_channel = jbasis.j1b_channel(bd_idx);
            if (bd_channel.empty())
                continue;
            const int M = bd_channel.size();
            const Eigen::MatrixXd &rho_bd = hf->ch_density[bd_idx];
            if (rho_bd.isZero())
                continue;
            const auto p_bd = Eigen::Map<const Eigen::VectorXd>(rho_bd.data(), M * M);
            Eigen::MatrixXd pipj = Eigen::MatrixXd::Zero(N * N, M * M);
            for (int ia = 0; ia < N; ++ia)
            {
                const int a = ac_channel[ia];
                const auto &oa = jbasis.orbit(a);
                for (int ic = 0; ic < N; ++ic)
                {
                    const int c = ac_channel[ic];
                    const auto &oc = jbasis.orbit(c);
                    const int ac_pos = ia * N + ic;
                    for (int ib = 0; ib < M; ++ib)
                    {
                        const int b = bd_channel[ib];
                        const auto &ob = jbasis.orbit(b);
                        for (int id = 0; id < M; ++id)
                        {
                            const int d = bd_channel[id];
                            const auto &od = jbasis.orbit(d);
                            const int bd_pos = ib * M + id;
                            const int j_min = std::max(std::abs(oa.j - ob.j), std::abs(oc.j - od.j)) / 2;
                            const int j_max = std::min(oa.j + ob.j, oc.j + od.j) / 2;
                            double sum = 0.0;
                            for (int J = j_min; J <= j_max; ++J)
                            {
                                sum += (2 * J + 1) * hbar_omega * ho.num_k1k2(oa, ob, oc, od, J);
                            }
                            pipj(ac_pos, bd_pos) = sum;
                        }
                    }
                }
            }
            const Eigen::VectorXd tmp = (pipj * p_bd) / (ja + 1);
            ch_Upipj[ac_idx] += Eigen::Map<const Eigen::MatrixXd>(tmp.data(), N, N);
        }
    }
}

z64 GamowHartreeFock::k1k2_no1b(z64 k1, z64 k2, int ch_idx)
{
    const auto jbasis = hf->H->get_jbasis();
    const double hbar_omega = jbasis.get_hbar_omega();
    HarmonicOscillator ho(hbar_omega);
    const auto &channel = jbasis.j1b_channel(ch_idx);
    const int jk = channel.j;
    const int parity_k = channel.parity;
    const int tz_k = channel.tz;

    z64 sum = 0.0;
    for (int fill_idx = 0; fill_idx < jbasis.j1b_channel_number(); ++fill_idx)
    {
        const auto &fill_channel = jbasis.j1b_channel(fill_idx);
        if (fill_channel.empty())
            continue;
        const int jh = fill_channel.j;
        const int parity_h = fill_channel.parity;
        const int tz_h = fill_channel.tz;
        if ((tz_h != tz_k) || (parity_h == parity_k))
            continue;
        const double c3j = wigner_3j(jk, 2, jh, 1, 0, -1);
        if (c3j == 0)
            continue;
        const double filled_number = hf->ch_filled[fill_idx];
        for (int ih = 0; ih < filled_number; ++ih)
        {
            const double percent = std::min(filled_number - ih, 1.0);
            z64 hf_k1 = 0.0, hf_k2 = 0.0;
            for (int ia = 0; ia < fill_channel.size(); ++ia)
            {
                const int a = fill_channel[ia];
                const auto &oa = jbasis.orbit(a);
                const z64 wf1 = ho.k_wavefunction<z64>(oa.n, oa.l, k1);
                const z64 wf2 = ho.k_wavefunction<z64>(oa.n, oa.l, k2);
                hf_k1 += wf1 * hf->ch_Coeff[fill_idx](ia, ih);
                hf_k2 += wf2 * hf->ch_Coeff[fill_idx](ia, ih);
            }
            const int Jmin = std::abs(jk - jh) / 2;
            const int Jmax = (jk + jh) / 2;
            // 公式不会推，测试过是正确的
            for (int J = Jmin; J <= Jmax; ++J)
            {
                const double c6j = wigner_6j(jk, jh, 2 * J, jk, jh, 2);
                sum -= percent * (2 * J + 1) * (jh + 1) * k1 * k2 * c3j * c3j * c6j * hf_k1 * hf_k2;
            }
        }
    }
    return sum;
}

std::vector<int> GamowHartreeFock::find_peaks(const Eigen::VectorXcd &energies)
{
    static constexpr double threshold = 0.5;
    const auto N = energies.size();
    std::vector<int> peaks;
    for (int i = 1; i < N - 1; ++i)
    {
        double am = std::arg(energies[i - 1]) * 180.0 / pi;
        if (std::abs(std::abs(am) - 180) < threshold)
            continue;
        double a0 = std::arg(energies[i]) * 180.0 / pi;
        double ap = std::arg(energies[i + 1]) * 180.0 / pi;
        if ((a0 - am) > threshold && (a0 - ap) > threshold)
        {
            peaks.push_back(i);
        }
    }
    return peaks;
}

void GamowHartreeFock::solve()
{
    const auto &jbasis = hf->H->get_jbasis();
    HarmonicOscillator ho(jbasis.get_hbar_omega());
    std::vector<Orbit> orbits;
    for (const auto &contour : contours)
    {
        const int l = contour.l;
        const int j = contour.j;
        const int tz = contour.tz;
        const int ch_idx = OneBodyStates_J::channel_index(isodd(l), tz, j);
        const auto &channel = jbasis.j1b_channel(ch_idx);
        if (channel.empty())
        {
            log_warn("empty channel in GamowHartreeFock: ", channel_name(j, isodd(l), tz));
            continue;
        }
        log_info("GamowHartreeFock at channel: ", channel_name(j, isodd(l), tz));
        contour_indices.insert(ch_idx);
        std::vector<z64> k, w;
        z64 P0(0.0, 0.0);
        for (int i = 0; i < 3; ++i)
        {
            const auto P = contour.points[i];
            std::vector<double> px, pw;
            gausslegendre(contour.number[i], px, pw);
            for (int j = 0; j < contour.number[i]; ++j)
            {
                k.push_back(P0 + (P - P0) * (px[j] + 1.0) / 2.0);
                w.push_back(pw[j] * (P - P0) / 2.0);
            }
            P0 = P;
        }
        const auto N = k.size();
        Eigen::MatrixXcd F = Eigen::MatrixXcd::Zero(N, N);
        for (std::size_t i = 0; i < N; ++i)
        {
            const z64 ki = k[i];
            const z64 t = (1 - 1. / A) * hbarc * hbarc * ki * ki / (2 * mac2);
            F(i, i) = t;
        }
        contour_h0[ch_idx] = F;

        Eigen::MatrixXcd Chok = Eigen::MatrixXcd::Zero(channel.size(), N);
        for (int i = 0; i < N; ++i)
        {
            const z64 ki = k[i];
            const z64 wi = w[i];
            for (int a = 0; a < channel.size(); ++a)
            {
                const int na = jbasis.orbit(channel[a]).n;
                const z64 wfi = ho.k_wavefunction<z64>(na, l, ki);
                Chok(a, i) = wfi * ki * std::sqrt(wi);
            }
        }

        contour_Ueff[ch_idx] = Chok.transpose() * hf->ch_Ueff[ch_idx] * Chok;
        contour_no1b[ch_idx] = Chok.transpose() * hf->ch_no1b[ch_idx] * Chok;
        F += contour_Ueff[ch_idx] + 0.5 * contour_no1b[ch_idx];
        auto [eigenvalues, eigenvectors] = solve_complex_symmetry(F);
        contour_wf[ch_idx] = eigenvectors;
        contour_Coeff[ch_idx] = Chok * eigenvectors;
        const auto peaks = find_peaks(eigenvalues);
        log_info("                er         ei         kr         ki       angle");
        for (int i = 0; i < N; ++i)
        {
            Orbit ob;
            ob.index = 0;
            ob.n = i;
            ob.l = l;
            ob.j = j;
            ob.tz = tz;
            ob.m = 0;
            ob.energy = eigenvalues(i).real();
            ob.ienergy = eigenvalues(i).imag();
            orbits.push_back(ob);
            const z64 ei = eigenvalues(i);
            const z64 ki = std::sqrt(2 * mac2 * ei / (hbarc * hbarc));
            double angle = std::arg(ki) * 180.0 / pi;
            char buffer[128];
            std::sprintf(buffer, "%10.3f %10.3f %10.3f %10.3f %10.3f", ei.real(), ei.imag(), ki.real(), ki.imag(),
                         angle);
            std::string draft = orbit_tz_name(ob) + (i < 10 ? " " : "") + buffer;
            if (std::find(peaks.begin(), peaks.end(), i) != peaks.end())
            {
                draft += " <-- possible peak";
            }
            log_info(draft);
        }
    }

    for (int ch_idx = 0; ch_idx < jbasis.j1b_channel_number(); ++ch_idx)
    {
        if (contour_indices.count(ch_idx))
            continue;
        const auto &channel = jbasis.j1b_channel(ch_idx);
        if (channel.empty())
            continue;
        for (int ia = 0; ia < channel.size(); ++ia)
        {
            const int a = channel[ia];
            Orbit oa = jbasis.orbit(a);
            oa.energy = hf->ch_energy[ch_idx](ia);
            orbits.push_back(oa);
        }
    }
    std::stable_sort(orbits.begin(), orbits.end(), [](const Orbit &a, const Orbit &b) { return a.energy < b.energy; });
    for (int i = 0; i < orbits.size(); ++i)
    {
        orbits[i].index = i;
    }
    gbasis = JBasisSet(orbits, jbasis.get_hbar_omega());
}

z64 GamowHartreeFock::eGHF() const
{
    z64 total_energy = 0.0;
    for (int ch_idx = 0; ch_idx < gbasis.j1b_channel_number(); ++ch_idx)
    {
        if (contour_indices.count(ch_idx))
        {
            const auto &channel = gbasis.j1b_channel(ch_idx);
            const auto N = channel.size();
            const Eigen::MatrixXcd &wf = contour_wf.at(ch_idx);
            Eigen::MatrixXcd rho = Eigen::MatrixXcd::Zero(N, N);
            const double filled_number = hf->ch_filled[ch_idx];
            for (int j = 0; j < filled_number; ++j)
            {
                double pecent = std::min(filled_number - j, 1.0);
                rho += pecent * wf.col(j) * wf.transpose().row(j);
            }
            const int ja = channel.j;
            const z64 E1 = contour_h0.at(ch_idx).cwiseProduct(rho).sum();
            const z64 E2 = 0.5 * contour_Ueff.at(ch_idx).cwiseProduct(rho).sum();
            const z64 E3 = (1. / 6.) * contour_no1b.at(ch_idx).cwiseProduct(rho).sum();
            total_energy += (ja + 1.) * (E1 + E2 + E3);
        }
        else
        {
            const auto &channel = gbasis.j1b_channel(ch_idx);
            if (channel.empty())
                continue;
            const int ja = channel.j;
            const auto &rho = hf->ch_density[ch_idx];
            const double E1 = hf->ch_h0[ch_idx].cwiseProduct(rho).sum();
            const double E2 = 0.5 * hf->ch_Ueff[ch_idx].cwiseProduct(rho).sum();
            const double E3 = (1. / 6.) * hf->ch_no1b[ch_idx].cwiseProduct(rho).sum();
            total_energy += (ja + 1.) * (E1 + E2 + E3);
        }
    }
    return total_energy;
}

CHamiltonian GamowHartreeFock::transformed_Hamiltonian() const
{
    CHamiltonian Ht;
    Ht.jbasis = gbasis;
    Ht.core = hf->H->core;
    Ht.zero_body = this->eGHF();
    Ht.ch_j1b_vmat.resize(gbasis.j1b_channel_number());
    // 转换单体
    std::vector<Eigen::MatrixXcd> ch_Coeff;
    ch_Coeff.resize(gbasis.j1b_channel_number());
#pragma omp parallel for
    for (int ch_idx = 0; ch_idx < gbasis.j1b_channel_number(); ++ch_idx)
    {
        if (contour_indices.count(ch_idx))
        {
            Ht.ch_j1b_vmat[ch_idx] = contour_h0.at(ch_idx) - 0.5 * contour_no1b.at(ch_idx);
            ch_Coeff[ch_idx] = contour_Coeff.at(ch_idx);
        }
        else if (gbasis.j1b_channel(ch_idx).empty())
        {
            continue;
        }
        else
        {
            const Eigen::MatrixXd &C = hf->ch_Coeff[ch_idx];
            const Eigen::MatrixXd &h0 = hf->ch_h0[ch_idx];
            const Eigen::MatrixXd &Uno1b = hf->ch_no1b[ch_idx];
            Ht.ch_j1b_vmat[ch_idx] = C.transpose() * (h0 - 0.5 * Uno1b) * C;
            ch_Coeff[ch_idx] = C;
        }
    }
    // 转换两体
    if (hf->H->no2bme && hf->H->no2bme->ch_no2b.empty() && !hf->H->no2bme->ch_no1b.empty())
    {
        log_error_stop("transform not work when no2b interaction is empty");
    }
    Ht.ch_j2b_vmat.resize(gbasis.j2b_channel_number());
    const auto &ho_basis = hf->H->get_jbasis();
#pragma omp parallel for
    for (int ch_idx = 0; ch_idx < gbasis.j2b_channel_number(); ++ch_idx)
    {
        const auto &ghf_channel = gbasis.j2b_channel(ch_idx);
        const auto &ho_channel = ho_basis.j2b_channel(ch_idx);
        if (ghf_channel.empty())
            continue;
        const auto ghf_size = ghf_channel.size();
        const auto ho_size = ho_channel.size();
        const int J12 = ghf_channel.J;
        const int P12 = ghf_channel.Parity;
        const int Tz12 = ghf_channel.Tz;
        // 两体转换系数
        Eigen::MatrixXcd D = Eigen::MatrixXcd::Zero(ho_size, ghf_size);
        for (int bra = 0; bra < ho_size; ++bra)
        {
            const auto [a, b] = ho_channel[bra];
            const auto lb_a = ho_basis.j1b_channel_label(a);
            const auto lb_b = ho_basis.j1b_channel_label(b);
            for (int ket = 0; ket < ghf_size; ++ket)
            {
                const auto [c, d] = ghf_channel[ket];
                const auto lb_c = gbasis.j1b_channel_label(c);
                const auto lb_d = gbasis.j1b_channel_label(d);
                if (lb_a.index == lb_c.index && lb_b.index == lb_d.index)
                {
                    D(bra, ket) += ch_Coeff[lb_a.index](lb_a.position, lb_c.position) *
                                   ch_Coeff[lb_b.index](lb_b.position, lb_d.position);
                }
                if (lb_a.index == lb_d.index && lb_b.index == lb_c.index)
                {
                    D(bra, ket) += ch_Coeff[lb_a.index](lb_a.position, lb_d.position) *
                                   ch_Coeff[lb_b.index](lb_b.position, lb_c.position) *
                                   iphase((ho_basis.orbit(a).j + ho_basis.orbit(b).j) / 2 - J12 + 1);
                }
                D(bra, ket) = D(bra, ket) * ho_basis.norm(a, b) * gbasis.norm(c, d);
            }
        }
        const Eigen::MatrixXd &V2b = hf->H->ch_j2b_vmat[ch_idx];
        Eigen::MatrixXcd Vno2b = Eigen::MatrixXcd::Zero(ho_size, ho_size);
        if (hf->H->no2bme && !hf->H->no2bme->ch_no2b.empty())
        {
            const auto &no2b_channel = hf->H->no2bme->two_body_states.get_channel(P12, J12);
            for (int icf = 0; icf < ho_basis.j1b_channel_number(); ++icf)
            {
                const auto &ch_cf = ho_basis.j1b_channel(icf);
                if (ch_cf.empty())
                    continue;
                const int j3 = ch_cf.j;
                const int p3 = ch_cf.parity;
                const int tz3 = ch_cf.tz;
                // 这里用的还是Hartree-Fock的密度矩阵，第三个指标不管GHF
                const Eigen::MatrixXd &rho = hf->ch_density[icf];
                const auto &no2b = hf->H->no2bme->get_no2b_at_channel(P12, J12, p3, j3);
                for (const auto [tag, value] : no2b)
                {
                    int iab, ide, ic, _if;
                    hf->H->no2bme->unpack_2b(tag, iab, ide, ic, _if);

                    auto set_vno2b = [&](int a, int b, int d, int e, int tza, int tzb, int tzd, int tze)
                    {
                        const auto [idx, bra, ket] = ho_basis.jvmat_index(a, b, d, e, J12);
                        double v = 0;
                        for (int i = 0; i < 5; ++i)
                        {
                            const auto [tab, tde, T] = NO2BME::T_cases[i];
                            const double C1 = CG3spin(tza, tzb, tz3, tab, T);
                            const double C2 = CG3spin(tzd, tze, tz3, tde, T);
                            v += C1 * C2 * value[i];
                        }
                        const double t = v * rho(ic, _if) * ho_basis.norm(a, b) * ho_basis.norm(d, e);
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

COperator GamowHartreeFock::transformed_Operator(Operator &op) const
{
    log_info("transformed Operator : ", op.m_name);
    COperator cop;
    cop.m_name = op.name();
    cop.jbasis = gbasis;
    cop.m_rankJ = op.m_rankJ;
    cop.m_parity = op.m_parity;
    cop.m_rankT = op.m_rankT;
    cop.rme_convention = WignerEckartConvention::Edmonds;
    int orbit_number = op.jbasis.orbit_number();
    // C is a jbasis.orbit_number() rows and gbasis.orbit_number() cols matrix
    Eigen::MatrixXcd C = Eigen::MatrixXcd::Zero(orbit_number, gbasis.orbit_number());
    std::vector<Eigen::MatrixXcd> ch_Coeff;
    ch_Coeff.resize(gbasis.j1b_channel_number());
    int row_offset = 0;
    int col_offset = 0;
    for (int ch_idx = 0; ch_idx < gbasis.j1b_channel_number(); ++ch_idx)
    {
        if (contour_indices.count(ch_idx))
        {
            ch_Coeff[ch_idx] = contour_Coeff.at(ch_idx);
        }
        else if (gbasis.j1b_channel(ch_idx).empty())
        {
            continue;
        }
        else
        {
            ch_Coeff[ch_idx] = hf->ch_Coeff[ch_idx];
        }
        auto &ho_channel = op.jbasis.j1b_channel(ch_idx);
        for (int ia = 0; ia < ho_channel.size(); ++ia)
        {
            int a = ho_channel[ia];
            auto &g_channel = gbasis.j1b_channel(ch_idx);
            for (int ic = 0; ic < g_channel.size(); ++ic)
            {
                int c = g_channel[ic];
                C(a, c) = ch_Coeff[ch_idx](ia, ic);
            }
        }
    }
    cop.m_op1b = C.transpose() * op.m_op1b * C;
    // for (int ii = 0; ii < size(cop.m_op1b); ii++)
    //     for (int jj = 0; jj < size(cop.m_op1b); jj++)
    //     {
    //         log_info(cop.m_op1b);
    //     }

    // 转换两体。J=0
    if (!op.m_op2b.empty())
    {
        const auto &ho_basis = op.jbasis;
        if (op.m_rankJ == 0)
        {
            cop.m_rankJ = op.m_rankJ;
            cop.m_parity = op.m_parity;
            cop.m_name = op.m_name;
            cop.m_rankT = op.m_rankT;
            cop.reserve_2b();
            for (int ch_idx = 0; ch_idx < gbasis.j2b_channel_number(); ++ch_idx)
            {
                const auto &ghf_channel = gbasis.j2b_channel(ch_idx);
                const auto &ho_channel = ho_basis.j2b_channel(ch_idx);
                if (ghf_channel.empty())
                    continue;
                const auto ghf_size = ghf_channel.size();
                const auto ho_size = ho_channel.size();
                const int J = ghf_channel.J;
                Eigen::MatrixXcd D = Eigen::MatrixXcd::Zero(ho_size, ghf_size);
                uint32_t tag = ch_idx << 16 | ch_idx;
                for (int bra = 0; bra < ho_size; ++bra)
                {
                    const auto [a, b] = ho_channel[bra];
                    const auto lb_a = ho_basis.j1b_channel_label(a);
                    const auto lb_b = ho_basis.j1b_channel_label(b);
                    for (int ket = 0; ket < ghf_size; ++ket)
                    {
                        const auto [c, d] = ghf_channel[ket];
                        const auto lb_c = gbasis.j1b_channel_label(c);
                        const auto lb_d = gbasis.j1b_channel_label(d);
                        if (lb_a.index == lb_c.index && lb_b.index == lb_d.index)
                        {
                            D(bra, ket) += ch_Coeff[lb_a.index](lb_a.position, lb_c.position) *
                                           ch_Coeff[lb_b.index](lb_b.position, lb_d.position);
                        }
                        if (lb_a.index == lb_d.index && lb_b.index == lb_c.index)
                        {
                            D(bra, ket) += ch_Coeff[lb_a.index](lb_a.position, lb_d.position) *
                                           ch_Coeff[lb_b.index](lb_b.position, lb_c.position) *
                                           iphase((ho_basis.orbit(a).j + ho_basis.orbit(b).j) / 2 - J + 1);
                        }
                        D(bra, ket) = D(bra, ket) * ho_basis.norm(a, b) * gbasis.norm(c, d);
                    }
                }
                if (op.m_op2b.find(tag) == op.m_op2b.end())
                {
                    log_error_stop("ch_idx = ", ch_idx, " not find");
                }
                else
                {
                    cop.m_op2b[tag] = D.transpose() * op.m_op2b[tag] * D;
                }
            }
        }
    }
    return cop;
}

} // end namespace nucleus