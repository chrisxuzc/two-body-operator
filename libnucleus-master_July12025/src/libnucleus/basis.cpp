#include "basis.hpp"

namespace nucleus
{

void JBasisSet::build_channels()
{
    const int jmax = max_j();
    // build one-body j-shceme channels
    j1b_states.init_with_jmax(jmax);
    for (int a = 0; a < orbit_number(); ++a)
    {
        const auto &oba = orbit(a);
        j1b_states.get_channel(isodd(oba.l), oba.tz, oba.j).emplace_back(a);
    }
    j1b_labels.resize(orbit_number());
    for (int ch_idx = 0; ch_idx < j1b_channel_number(); ++ch_idx)
    {
        const auto &ch = j1b_states.channels[ch_idx];
        for (int pos = 0; pos < ch.size(); ++pos)
        {
            j1b_labels[ch[pos]] = Channel_label{ch_idx, pos};
        }
    }

    // build two-body j-scheme channels
    j2b_states.init_with_jmax(jmax);
    for (int a = 0; a < orbit_number(); ++a)
    {
        const auto &oba = orbit(a);
        const int ja = oba.j;
        for (int b = a; b < orbit_number(); ++b)
        {
            const auto &obb = orbit(b);
            const int jb = obb.j;
            const int Tz = oba.tz + obb.tz;
            const int P = isodd(oba.l + obb.l);
            for (int J = std::abs(ja - jb) / 2; J <= (ja + jb) / 2; ++J)
            {
                if (a == b && isodd(J))
                    continue;
                j2b_states.get_channel(P, Tz, J).emplace_back(a, b);
            }
        }
    }
    j2b_labels.resize(orbit_number() * orbit_number() * (jmax + 1));
    for (int ch_idx = 0; ch_idx < j2b_channel_number(); ++ch_idx)
    {
        const auto &ch = j2b_states.channels[ch_idx];
        const int J = ch.J;
        for (int pos = 0; pos < ch.size(); ++pos)
        {
            const auto [a, b] = ch[pos];
            j2b_labels[twobody_index(a, b, J)] = Channel_label{ch_idx, pos};
        }
    }
}

JBasisSet JBasisSet::truncated(const int Emax)
{
    const int old_Emax = max_2n_l();
    if (Emax == old_Emax)
        return *this;
    if (Emax > old_Emax)
        log_error_stop("JBasisSet::truncate Emax > old_Emax");
    std::vector<Orbit> new_orbits;
    for (int i = 0; i < orbit_number(); ++i)
    {
        const auto &ob = orbit(i);
        if (2 * ob.n + ob.l <= Emax)
            new_orbits.push_back(ob);
    }
    return JBasisSet(new_orbits, hbar_omega);
}

int JBasisSet::min_2n_l(int proton_number, int neutron_number) const
{
    std::vector<std::pair<int, int>> nhw_idx;
    for (int i = 0; i < orbit_number(); ++i)
    {
        const auto &ob = orbit(i);
        nhw_idx.emplace_back(2 * ob.n + ob.l, i);
    }
    std::sort(nhw_idx.begin(), nhw_idx.end(), [](const auto &a, const auto &b) { return a.first < b.first; });
    int min_2n_l = 0;
    for (int i = 0; i < nhw_idx.size(); ++i)
    {
        const auto [nhw, idx] = nhw_idx[i];
        const auto &ob = orbit(idx);
        const int num = ob.j + 1;
        if (is_proton(ob))
        {
            if (proton_number >= num)
            {
                proton_number -= num;
                min_2n_l += nhw * num;
            }
            else if (proton_number > 0)
            {
                min_2n_l += nhw * proton_number;
                proton_number = 0;
            }
        }
        else
        {
            if (neutron_number >= num)
            {
                neutron_number -= num;
                min_2n_l += nhw * num;
            }
            else if (neutron_number > 0)
            {
                min_2n_l += nhw * neutron_number;
                neutron_number = 0;
            }
        }
    }
    return min_2n_l;
}

MBasisSet::MBasisSet(std::vector<Orbit> jorbits) : j_orbits(std::move(jorbits))
{
    for (const Orbit &ob : j_orbits)
    {
        for (int m = -ob.j; m <= ob.j; m += 2)
        {
            Orbit mob = ob;
            mob.m = m;
            m_orbits.push_back(mob);
        }
    }
    m_orbits.shrink_to_fit();
    build_channels();
}

void MBasisSet::build_channels()
{
    const int jmax = max_j();

    // build m-scheme one-body channels
    m1b_states.init_with_jmax(jmax);
    for (int a = 0; a < m_orbit_number(); ++a)
    {
        const Orbit &oba = morbit(a);
        m1b_states.get_channel(isodd(oba.l), oba.tz, oba.m).emplace_back(a);
    }
    m1b_labels.resize(m_orbit_number());
    for (int ch_idx = 0; ch_idx < m1b_channel_number(); ++ch_idx)
    {
        const auto &ch = m1b_states.channels[ch_idx];
        for (int pos = 0; pos < ch.size(); ++pos)
        {
            m1b_labels[ch[pos]] = Channel_label{ch_idx, pos};
        }
    }

    // build j-scheme one-body channels
    j1b_states.init_with_jmax(jmax);
    for (int a = 0; a < j_orbit_number(); ++a)
    {
        const auto &oba = jorbit(a);
        j1b_states.get_channel(isodd(oba.l), oba.tz, oba.j).emplace_back(a);
    }
    j1b_labels.resize(j_orbit_number());
    for (int ch_idx = 0; ch_idx < j1b_channel_number(); ++ch_idx)
    {
        const auto &ch = j1b_states.channels[ch_idx];
        for (int pos = 0; pos < ch.size(); ++pos)
        {
            j1b_labels[ch[pos]] = Channel_label{ch_idx, pos};
        }
    }

    // build two-body channels
    m2b_states.init_with_jmax(jmax);
    for (int a = 0; a < m_orbit_number(); ++a)
    {
        const Orbit &oba = morbit(a);
        for (int b = a + 1; b < m_orbit_number(); ++b)
        {
            const Orbit &obb = morbit(b);
            int M = oba.m + obb.m;
            int P = isodd(oba.l + obb.l);
            int Tz = oba.tz + obb.tz;
            m2b_states.get_channel(P, Tz, M).emplace_back(a, b);
        }
    }
    m2b_labels.resize(m_orbit_number() * m_orbit_number());
    for (int ch_idx = 0; ch_idx < m2b_channel_number(); ++ch_idx)
    {
        const auto &ch = m2b_states.channels[ch_idx];
        for (int pos = 0; pos < ch.size(); ++pos)
        {
            const auto [a, b] = ch[pos];
            m2b_labels[twobody_index_M(a, b)] = Channel_label{ch_idx, pos};
        }
    }

    // build j-scheme two-body channels
    j2b_states.init_with_jmax(jmax);
    for (int a = 0; a < j_orbit_number(); ++a)
    {
        const Orbit &oba = j_orbits[a];
        const int ja = oba.j;
        for (int b = a; b < j_orbit_number(); ++b)
        {
            const Orbit &obb = j_orbits[b];
            const int jb = obb.j;
            const int Tz = oba.tz + obb.tz;
            const int P = isodd(oba.l + obb.l);
            for (int J = std::abs(ja - jb) / 2; J <= (ja + jb) / 2; ++J)
            {
                if (a == b && isodd(J))
                    continue;
                j2b_states.get_channel(P, Tz, J).emplace_back(a, b);
            }
        }
    }
    j2b_labels.resize(j_orbit_number() * j_orbit_number() * (jmax + 1));
    for (int ch_idx = 0; ch_idx < j2b_channel_number(); ++ch_idx)
    {
        const auto &ch = j2b_states.channels[ch_idx];
        const int J = ch.J;
        for (int pos = 0; pos < ch.size(); ++pos)
        {
            const auto [a, b] = ch[pos];
            j2b_labels[twobody_index_J(a, b, J)] = Channel_label{ch_idx, pos};
        }
    }
}

} // end namespace nucleus