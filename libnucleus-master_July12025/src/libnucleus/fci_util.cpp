#include "fci_util.hpp"

namespace nucleus
{

std::vector<std::vector<int>> partition(int n, const std::vector<int> &capacities)
{
    std::vector<std::vector<int>> result;
    std::function<void(int, int, std::vector<int>)> next;
    next = [&](int n, int pos, std::vector<int> line)
    {
        if (pos + 1 == capacities.size())
        {
            if (n <= capacities.back())
            {
                line.back() = n;
                result.push_back(line);
            }
        }
        else
        {
            for (int i = 0; i <= std::min<int>(n, capacities[pos]); ++i)
            {
                line[pos] = i;
                next(n - i, pos + 1, line);
            }
        }
    };
    std::vector<int> line(capacities.size(), 0);
    next(n, 0, line);
    return result;
}

OccupationPTNs make_occ_ptns(const JBasisSet &basis, int np, int nn)
{
    OccupationPTNs occ_ptns;
    std::vector<int> p_caps, n_caps;
    for (int i = 0; i < basis.orbit_number(); ++i)
    {
        const auto &ob = basis.orbit(i);
        const int msize = ob.j + 1;
        if (is_proton(ob))
        {
            occ_ptns.proton_indices.push_back(i);
            p_caps.push_back(msize);
        }
        else
        {
            occ_ptns.neutron_indices.push_back(i);
            n_caps.push_back(msize);
        }
    }
    std::vector<std::vector<int>> proton_ptns = partition(np, p_caps);
    std::vector<std::vector<int>> neutron_ptns = partition(nn, n_caps);
    for (const auto &ptn : proton_ptns)
    {
        int lsum = 0;
        for (int i = 0; i < p_caps.size(); ++i)
        {
            const auto &ob = basis.orbit(occ_ptns.proton_indices[i]);
            lsum += ob.l * ptn[i];
        }
        if (iseven(lsum))
            occ_ptns.proton_p_ptns.push_back(ptn);
        else
            occ_ptns.proton_n_ptns.push_back(ptn);
    }
    for (const auto &ptn : neutron_ptns)
    {
        int lsum = 0;
        for (int i = 0; i < n_caps.size(); ++i)
        {
            const auto &ob = basis.orbit(occ_ptns.neutron_indices[i]);
            lsum += ob.l * ptn[i];
        }
        if (iseven(lsum))
            occ_ptns.neutron_p_ptns.push_back(ptn);
        else
            occ_ptns.neutron_n_ptns.push_back(ptn);
    }
    return occ_ptns;
}

std::vector<std::vector<int>> merge_ptns(const JBasisSet &basis, const OccupationPTNs &occ_ptns,
                                         const std::vector<std::vector<int>> &p_ptns,
                                         const std::vector<std::vector<int>> &n_ptns, const CI_truncation &trunc)
{
    std::vector<std::vector<int>> ptns;
    const auto orbit_number = basis.orbit_number();
    const int np = std::accumulate(p_ptns[0].begin(), p_ptns[0].end(), 0);
    const int nn = std::accumulate(n_ptns[0].begin(), n_ptns[0].end(), 0);
    const int min_nhw = basis.min_2n_l(np, nn);
    for (const auto &p_ptn : p_ptns)
    {
        for (const auto &n_ptn : n_ptns)
        {
            std::vector<int> ptn(orbit_number, 0);
            for (int i = 0; i < occ_ptns.proton_indices.size(); ++i)
            {
                ptn[occ_ptns.proton_indices[i]] = p_ptn[i];
            }
            for (int i = 0; i < occ_ptns.neutron_indices.size(); ++i)
            {
                ptn[occ_ptns.neutron_indices[i]] = n_ptn[i];
            }
            if (trunc.ph_truncs.empty() && trunc.hw_trunc.hw == std::numeric_limits<int>::max())
            {
                ptns.push_back(ptn);
                continue;
            }
            bool is_valid = true;
            for (const auto &ph_trunc : trunc.ph_truncs)
            {
                int num = 0;
                for (int idx : ph_trunc.j_indeces)
                {
                    num += ptn[idx];
                }
                if (num < ph_trunc.min_num || num > ph_trunc.max_num)
                {
                    is_valid = false;
                    break;
                }
            }
            if (!is_valid)
            {
                continue;
            }
            int hw = 0;
            for (int i = 0; i < orbit_number; ++i)
            {
                const auto &ob = basis.orbit(i);
                hw += (2 * ob.n + ob.l) * ptn[i];
            }
            if (hw > trunc.hw_trunc.hw - min_nhw)
            {
                continue;
            }
            ptns.push_back(ptn);
        }
    }
    return ptns;
}

std::vector<std::vector<int>> merge_ptns(const JBasisSet &basis, const OccupationPTNs &occ_ptns,
                                         const CI_truncation &trunc)
{
    std::vector<std::vector<int>> ptns;
    if (trunc.parity_trunc.parity == 0)
    {
        bool is_empty = true;
        if (!occ_ptns.proton_p_ptns.empty() && !occ_ptns.neutron_p_ptns.empty())
        {
            is_empty = false;
            ptns = merge_ptns(basis, occ_ptns, occ_ptns.proton_p_ptns, occ_ptns.neutron_p_ptns, trunc);
        }
        if (!occ_ptns.proton_n_ptns.empty() && !occ_ptns.neutron_n_ptns.empty())
        {
            is_empty = false;
            auto temp = merge_ptns(basis, occ_ptns, occ_ptns.proton_n_ptns, occ_ptns.neutron_n_ptns, trunc);
            ptns.insert(ptns.end(), temp.begin(), temp.end());
        }
        if (is_empty)
        {
            log_error_stop("no valid positive parity configurations");
        }
    }
    else if (trunc.parity_trunc.parity == 1)
    {
        bool is_empty = true;
        if (!occ_ptns.proton_p_ptns.empty() && !occ_ptns.neutron_n_ptns.empty())
        {
            is_empty = false;
            ptns = merge_ptns(basis, occ_ptns, occ_ptns.proton_p_ptns, occ_ptns.neutron_n_ptns, trunc);
        }
        if (!occ_ptns.proton_n_ptns.empty() && !occ_ptns.neutron_p_ptns.empty())
        {
            is_empty = false;
            auto temp = merge_ptns(basis, occ_ptns, occ_ptns.proton_n_ptns, occ_ptns.neutron_p_ptns, trunc);
            ptns.insert(ptns.end(), temp.begin(), temp.end());
        }
        if (is_empty)
        {
            log_error_stop("no valid negative parity configurations");
        }
    }
    else if (trunc.parity_trunc.parity == -1)
    {
        bool is_empty = true;
        if (!occ_ptns.proton_p_ptns.empty() && !occ_ptns.neutron_p_ptns.empty())
        {
            is_empty = false;
            ptns = merge_ptns(basis, occ_ptns, occ_ptns.proton_p_ptns, occ_ptns.neutron_p_ptns, trunc);
        }
        if (!occ_ptns.proton_p_ptns.empty() && !occ_ptns.neutron_n_ptns.empty())
        {
            is_empty = false;
            auto temp = merge_ptns(basis, occ_ptns, occ_ptns.proton_p_ptns, occ_ptns.neutron_n_ptns, trunc);
            ptns.insert(ptns.end(), temp.begin(), temp.end());
        }
        if (!occ_ptns.proton_n_ptns.empty() && !occ_ptns.neutron_p_ptns.empty())
        {
            is_empty = false;
            auto temp = merge_ptns(basis, occ_ptns, occ_ptns.proton_n_ptns, occ_ptns.neutron_p_ptns, trunc);
            ptns.insert(ptns.end(), temp.begin(), temp.end());
        }
        if (!occ_ptns.proton_n_ptns.empty() && !occ_ptns.neutron_n_ptns.empty())
        {
            is_empty = false;
            auto temp = merge_ptns(basis, occ_ptns, occ_ptns.proton_n_ptns, occ_ptns.neutron_n_ptns, trunc);
            ptns.insert(ptns.end(), temp.begin(), temp.end());
        }
        if (is_empty)
        {
            log_error_stop("no valid configurations");
        }
    }
    else
    {
        log_error_stop("invalid parity truncation: ", trunc.parity_trunc.parity);
    }
    return ptns;
}

std::vector<std::vector<std::vector<uint32_t>>> possible_dets(int jmax)
{
    std::vector<std::vector<std::vector<uint32_t>>> dets;
    dets.resize((jmax + 1) / 2);
    for (int j = 1; j <= jmax; j += 2)
    {
        const int n = j + 1;
        auto &j_dets = dets[j / 2];
        j_dets.resize(n + 1);
        for (uint32_t d = 0; d < (uint32_t(1) << n); ++d)
        {
            j_dets[popcount(d)].push_back(d);
        }
    }
    return dets;
}

int CIspace::M(const Det &D) const
{
    int MM = 0;
    for (int i = 0; i < m_orbit_number(); ++i)
    {
        if (D[i])
        {
            MM += morbit(i).m;
        }
    }
    return MM;
}

int CIspace::Tz(const Det &D) const
{
    int tz = 0;
    for (int i = 0; i < m_orbit_number(); ++i)
    {
        if (D[i])
            tz += morbit(i).tz;
    }
    return tz;
}

int CIspace::parity(const Det &D) const
{
    int l = 0;
    for (int i = 0; i < m_orbit_number(); ++i)
    {
        if (D[i])
            l += morbit(i).l;
    }
    return iphase(l);
}

std::tuple<int, int> CIspace::pn_count(const Det &D) const
{
    int np = 0, nn = 0;
    for (int i = 0; i < m_orbit_number(); ++i)
    {
        if (D[i])
        {
            if (morbit(i).tz == -1)
                ++np;
            else if (morbit(i).tz == 1)
                ++nn;
        }
    }
    return std::make_tuple(np, nn);
}

std::vector<int> CIspace::orbit_indices(const Det &D) const
{
    std::vector<int> result;
    for (int i = 0; i < m_orbit_number(); ++i)
    {
        if (D[i])
            result.push_back(i);
    }
    return result;
}

Det CIspace::find_minimum_det() const
{
    // split the j_orbits into proton orbits and neutron orbits
    std::vector<Orbit> p_orbits, n_orbits;
    for (int i = 0; i < mbasis.j_orbit_number(); ++i)
    {
        if (mbasis.jorbit(i).tz == -1)
            p_orbits.push_back(mbasis.jorbit(i));
        else
            n_orbits.push_back(mbasis.jorbit(i));
    }
    // sort with energy
    std::sort(p_orbits.begin(), p_orbits.end(), [](Orbit &ob1, Orbit &ob2) { return ob1.energy < ob2.energy; });
    std::sort(n_orbits.begin(), n_orbits.end(), [](Orbit &ob1, Orbit &ob2) { return ob1.energy < ob2.energy; });
    // the filled orbits
    std::vector<Orbit> filled_orbits;
    int pidx = 0, nidx = 0;
    int np = num_proton, nn = num_neutron;
    while (np >= p_orbits[pidx].j + 1)
    {
        filled_orbits.push_back(p_orbits[pidx]);
        np -= p_orbits[pidx].j + 1;
        ++pidx;
        if (pidx >= p_orbits.size())
            log_error_stop("proton number is too large");
    }
    while (nn >= n_orbits[nidx].j + 1)
    {
        filled_orbits.push_back(n_orbits[nidx]);
        nn -= n_orbits[nidx].j + 1;
        ++nidx;
        if (nidx >= n_orbits.size())
            log_error_stop("neutron number is too large");
    }
    Det D0;
    for (const Orbit &ob : filled_orbits)
    {
        for (int m = -ob.j; m <= ob.j; m += 2)
        {
            Orbit mob = ob;
            mob.m = m;
            D0.set(find_m_orbit(mob));
        }
    }

    bool odd_p = isodd(np);
    bool odd_n = isodd(nn);
    np = odd_p ? np + 1 : np;
    nn = odd_n ? nn + 1 : nn;
    for (int m = 1; (m <= p_orbits[pidx].j) && (np >= 2); m += 2)
    {
        Orbit ob = p_orbits[pidx];
        ob.m = m;
        D0.set(find_m_orbit(ob));
        ob.m = -m;
        D0.set(find_m_orbit(ob));
        np = np - 2;
    }
    for (int m = 1; (m <= n_orbits[nidx].j) && (nn >= 2); m += 2)
    {
        Orbit ob = n_orbits[nidx];
        ob.m = m;
        D0.set(find_m_orbit(ob));
        ob.m = -m;
        D0.set(find_m_orbit(ob));
        nn = nn - 2;
    }
    if (odd_p && odd_n)
    {
        Orbit ob = p_orbits[pidx];
        ob.m = -1;
        D0.reset(find_m_orbit(ob));
        ob = n_orbits[nidx];
        ob.m = 1;
        D0.reset(find_m_orbit(ob));
    }
    else if (odd_p && !odd_n)
    {
        Orbit ob = p_orbits[pidx];
        ob.m = -1;
        D0.reset(find_m_orbit(ob));
    }
    else if (!odd_p && odd_n)
    {
        Orbit ob = n_orbits[nidx];
        ob.m = -1;
        D0.reset(find_m_orbit(ob));
    }
    return D0;
}

std::vector<Det> CIspace::minimum_determinants() const
{
    // split the j_orbits into proton orbits and neutron orbits
    std::vector<Orbit> p_orbits, n_orbits;
    for (int i = 0; i < mbasis.j_orbit_number(); ++i)
    {
        if (mbasis.jorbit(i).tz == -1)
            p_orbits.push_back(mbasis.jorbit(i));
        else
            n_orbits.push_back(mbasis.jorbit(i));
    }
    // sort with energy
    std::sort(p_orbits.begin(), p_orbits.end(), [](Orbit &ob1, Orbit &ob2) { return ob1.energy < ob2.energy; });
    std::sort(n_orbits.begin(), n_orbits.end(), [](Orbit &ob1, Orbit &ob2) { return ob1.energy < ob2.energy; });
    // the filled orbits
    std::vector<Orbit> filled_orbits;
    int pidx = 0, nidx = 0;
    int np = num_proton, nn = num_neutron;
    while (np >= p_orbits[pidx].j + 1)
    {
        filled_orbits.push_back(p_orbits[pidx]);
        np -= p_orbits[pidx].j + 1;
        ++pidx;
        if (pidx >= p_orbits.size())
            log_error_stop("proton number is too large");
    }
    while (nn >= n_orbits[nidx].j + 1)
    {
        filled_orbits.push_back(n_orbits[nidx]);
        nn -= n_orbits[nidx].j + 1;
        ++nidx;
        if (nidx >= n_orbits.size())
            log_error_stop("neutron number is too large");
    }

    // all cases of selecting `np` m-orbits from `p_orbits[pidx]`
    std::vector<std::vector<Orbit>> p_selected = {std::vector<Orbit>()};
    for (int i = 0; i < np; ++i)
    {
        std::vector<std::vector<Orbit>> temp;
        for (const auto &D : p_selected)
        {
            int m_prev = 0;
            if (D.empty())
                m_prev = p_orbits[pidx].j + 1;
            else
                m_prev = D.front().m;
            for (int m = -p_orbits[pidx].j; m < m_prev; m += 2)
            {
                std::vector<Orbit> Dnew = D;
                Orbit ob = p_orbits[pidx];
                ob.m = m;
                Dnew.push_back(ob);
                temp.push_back(Dnew);
            }
        }
        p_selected = std::move(temp);
    }
    // all cases of selecting `nn` m-orbits from `n_orbits[nidx]`
    std::vector<std::vector<Orbit>> n_selected = {std::vector<Orbit>()};
    for (int i = 0; i < nn; ++i)
    {
        std::vector<std::vector<Orbit>> temp;
        for (const auto &D : n_selected)
        {
            int m_prev = 0;
            if (D.empty())
                m_prev = n_orbits[nidx].j + 1;
            else
                m_prev = D.front().m;
            for (int m = -n_orbits[nidx].j; m < m_prev; m += 2)
            {
                std::vector<Orbit> Dnew = D;
                Orbit ob = n_orbits[nidx];
                ob.m = m;
                Dnew.push_back(ob);
                temp.push_back(Dnew);
            }
        }
        n_selected = std::move(temp);
    }

    std::vector<Det> dets;
    Det D0;
    for (const Orbit &ob : filled_orbits)
    {
        for (int m = -ob.j; m <= ob.j; m += 2)
        {
            Orbit mob = ob;
            mob.m = m;
            D0.set(find_m_orbit(mob));
        }
    }
    // choose the sutable `M` states
    int target_M = isodd(np + nn);
    for (const auto &pD : p_selected)
    {
        for (const auto &nD : n_selected)
        {
            int M = 0;
            for (const Orbit &ob : pD)
                M += ob.m;
            for (const Orbit &ob : nD)
                M += ob.m;
            if (M == target_M)
            {
                Det D = D0;
                for (const Orbit &ob : pD)
                    D.set(find_m_orbit(ob));
                for (const Orbit &ob : nD)
                    D.set(find_m_orbit(ob));
                dets.push_back(D);
            }
        }
    }
    dets.shrink_to_fit();
    return dets;
}

std::vector<Det> CIspace::build_configurations() const
{
    const auto dets = possible_dets(jbasis.max_j());
    std::vector<int> offsets(jbasis.orbit_number(), 0);
    for (int i = 1; i < jbasis.orbit_number(); ++i)
    {
        const auto &pre_ob = jbasis.orbit(i - 1);
        offsets[i] = offsets[i - 1] + pre_ob.j + 1;
    }
    std::vector<Det> configs;
    const int Mtarget = isodd(num_proton + num_neutron);
    for (const auto &ptn : ptns)
    {
        std::vector<Det> ptn_configs = {Det()};
        for (int i = 0; i < ptn.size(); ++i)
        {
            if (ptn[i] == 0)
                continue;
            const auto &ob = jbasis.orbit(i);
            std::vector<Det> temp;
            for (const auto &D : ptn_configs)
            {
                for (const auto &iD : dets[ob.j / 2][ptn[i]])
                {
                    temp.push_back(D | Det(uint64_t(iD) << offsets[i]));
                }
            }
            ptn_configs = std::move(temp);
        }
        auto pos = std::remove_if(ptn_configs.begin(), ptn_configs.end(),
                                  [this, Mtarget](const Det &D) { return M(D) != Mtarget; });
        ptn_configs.erase(pos, ptn_configs.end());
        configs.insert(configs.end(), ptn_configs.begin(), ptn_configs.end());
    }
    return configs;
}

double CIspace::Hmat(const Det &Df, const Det &Di) const
{
    Det D = Di ^ Df;
    int diff = D.count();
    if (diff == 4)
    {
        auto [i1, i2] = get_two(D & Di);
        auto [f1, f2] = get_two(D & Df);
        if (!check_symmetry_2b_mptz(morbit(i1), morbit(i2), morbit(f1), morbit(f2)))
            return 0.;
        return Hmat2(Di & Df, i1, i2, f1, f2);
    }
    if (diff == 2)
    {
        int ai = get_one(D & Di);
        int af = get_one(D & Df);
        if (!check_symmetry_1b_mptz(morbit(ai), morbit(af)))
            return 0.;
        return Hmat1(Di & Df, ai, af);
    }
    if (diff == 0)
    {
        return Hmat0(Di);
    }
    return 0;
}

double CIspace::Hmat0(const Det &D) const
{
    double Vsum = H->get_zero_body();
    for (int k = 0; k < mbasis.m_orbit_number(); ++k)
    {
        if (D[k])
        {
            const auto &diag_mvmat = H->get_mvmat_diag(k);
            Vsum += diag_mvmat.v_1b;
            for (int l = k + 1; l < mbasis.m_orbit_number(); ++l)
            {
                if (D[l])
                {
                    Vsum += diag_mvmat.v_2b[l];
                }
            }
        }
    }
    return Vsum;
}

double CIspace::Hmat1(const Det &D, int a, int b) const
{
    int minif = std::min(a, b);
    int maxif = std::max(a, b);
    int permute = ((D >> (minif + 1)) << (D.size() - maxif + minif + 1)).count();
    const auto &sgex_mvmat = H->get_mvmat_sgex(b, a);
    double result = sgex_mvmat.v_1b;
    for (int k = 0; k < mbasis.m_orbit_number(); ++k)
    {
        if (D[k])
        {
            result += sgex_mvmat.v_2b[k];
        }
    }
    return iphase(permute) * result;
}

double CIspace::Hmat2(const Det &D, int a, int b, int c, int d) const
{
    int permute = ((D >> (a + 1)) << (D.size() - b + a + 1)).count() + //
                  ((D >> (c + 1)) << (D.size() - d + c + 1)).count();
    if (std::make_tuple(a, b) > std::make_tuple(c, d))
    {
        std::swap(a, c);
        std::swap(b, d);
    }
    return iphase(permute) * H->get_mvmat(a, b, c, d);
}

double CIspace::J2(const Det &Df, const Det &Di) const
{
    Det D = Di ^ Df;
    int diff = D.count();
    if (diff == 4)
    {
        auto [a, b] = get_two(D & Di);
        auto [c, d] = get_two(D & Df);
        // trick: int this code, j+ a -> a + 1
        // another trick: if a = |j,m=j> then, \sqrt((ja-ma) * (ja + ma + 1)) = 0
        if ((c == a - 1) && (d == b + 1))
        {
            int64_t ja = mbasis.morbit(a).j;
            int64_t ma = mbasis.morbit(a).m;
            int64_t jb = mbasis.morbit(b).j;
            int64_t mb = mbasis.morbit(b).m;
            return std::sqrt(((ja + ma) * (ja - ma + 2) * (jb - mb) * (jb + mb + 2)) / 16);
        }
        if ((c == a + 1) && (d == b - 1))
        {
            int64_t ja = mbasis.morbit(a).j;
            int64_t ma = mbasis.morbit(a).m;
            int64_t jb = mbasis.morbit(b).j;
            int64_t mb = mbasis.morbit(b).m;
            return std::sqrt(((ja - ma) * (ja + ma + 2) * (jb + mb) * (jb - mb + 2)) / 16);
        }
        return 0;
    }
    if (diff == 0)
    {
        int t1 = 0;
        for (int i = 0; i < mbasis.m_orbit_number() - 1; ++i)
        {
            if (Di[i] && !(Di[i + 1]))
            {
                int j = mbasis.morbit(i).j;
                int m = mbasis.morbit(i).m;
                t1 += (j - m) * (j + m + 2);
            }
        }
        int M2 = M(Di);
        int t2 = M2 * (M2 + 2);
        return 0.25 * (t1 + t2);
    }
    return 0;
}

double CIspace::J2mat0(const Det &D) const
{
    int t1 = 0;
    for (int i = 0; i < mbasis.m_orbit_number() - 1; ++i)
    {
        if (D[i] && !(D[i + 1]))
        {
            int j = mbasis.morbit(i).j;
            int m = mbasis.morbit(i).m;
            t1 += (j - m) * (j + m + 2);
        }
    }
    int M2 = M(D);
    int t2 = M2 * (M2 + 2);
    return 0.25 * (t1 + t2);
}

double CIspace::J2mat2(const Det &Df, const Det &Di) const
{
    Det D = Di ^ Df;
    if (D.count() != 4)
        return 0;
    auto [a, b] = get_two(D & Di);
    auto [c, d] = get_two(D & Df);
    if ((c == a - 1) && (d == b + 1))
    {
        int64_t ja = mbasis.morbit(a).j;
        int64_t ma = mbasis.morbit(a).m;
        int64_t jb = mbasis.morbit(b).j;
        int64_t mb = mbasis.morbit(b).m;
        return std::sqrt(((ja + ma) * (ja - ma + 2) * (jb - mb) * (jb + mb + 2)) / 16);
    }
    if ((c == a + 1) && (d == b - 1))
    {
        int64_t ja = mbasis.morbit(a).j;
        int64_t ma = mbasis.morbit(a).m;
        int64_t jb = mbasis.morbit(b).j;
        int64_t mb = mbasis.morbit(b).m;
        return std::sqrt(((ja - ma) * (ja + ma + 2) * (jb + mb) * (jb - mb + 2)) / 16);
    }
    return 0;
}

} // end namespace nucleus