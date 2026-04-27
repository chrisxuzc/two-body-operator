#include "mbpt.hpp"

namespace nucleus
{

void MBPT::sum2b_ab(int a, int b, int c, int d, int J, MatEle_t &ans, MBPT::fn_diag_2b fn) const
{
    MatEle_t tab, tba;
    const int phase_ab = iphase((dj[a] + dj[b]) / 2 - J + 1);
    (this->*fn)(a, b, c, d, J, tab);
    if (a != b)
    {
        (this->*fn)(b, a, c, d, J, tba);
    }
    else
    {
        tba = tab;
    }
    for (std::size_t i = 0; i < NE; ++i)
    {
        ans[i] = tab[i] + phase_ab * tba[i];
    }
}

void MBPT::sum2b_cd(int a, int b, int c, int d, int J, MatEle_t &ans, MBPT::fn_diag_2b fn) const
{
    MatEle_t tcd, tdc;
    const int phase_cd = iphase((dj[c] + dj[d]) / 2 - J + 1);
    (this->*fn)(a, b, c, d, J, tcd);
    if (c != d)
    {
        (this->*fn)(a, b, d, c, J, tdc);
    }
    else
    {
        tdc = tcd;
    }
    for (std::size_t i = 0; i < NE; ++i)
    {
        ans[i] = tcd[i] + phase_cd * tdc[i];
    }
}

void MBPT::sum2b_abcd(int a, int b, int c, int d, int J, MatEle_t &ans, MBPT::fn_diag_2b fn) const
{
    ans.fill(0.0);
    const int phase_ab = iphase((dj[a] + dj[b]) / 2 - J + 1);
    const int phase_cd = iphase((dj[c] + dj[d]) / 2 - J + 1);
    MatEle_t t1, t2, t3, t4;
    (this->*fn)(a, b, c, d, J, t1);
    if (c != d)
        (this->*fn)(a, b, d, c, J, t2);
    if (a != b)
        (this->*fn)(b, a, c, d, J, t3);
    if (a != b && c != d)
        (this->*fn)(b, a, d, c, J, t4);

    if (a == b && c == d)
    {
        const int phase = 1 + phase_ab + phase_cd + phase_ab * phase_cd;
        for (int i = 0; i < NE; ++i)
        {
            ans[i] = phase * t1[i];
        }
        return;
    }
    if (a == b)
    {
        const int phase = 1 + phase_ab;
        for (int i = 0; i < NE; ++i)
        {
            ans[i] = phase * (t1[i] + phase_cd * t2[i]);
        }
        return;
    }
    if (c == d)
    {
        const int phase = 1 + phase_cd;
        for (int i = 0; i < NE; ++i)
        {
            ans[i] = phase * (t1[i] + phase_ab * t3[i]);
        }
        return;
    }
    for (int i = 0; i < NE; ++i)
    {
        ans[i] = t1[i] + phase_cd * t2[i] + phase_ab * t3[i] + phase_ab * phase_cd * t4[i];
    }
}

void MBPT::diag_2bpp_first(int a, int b, int c, int d, int J, MatEle_t &ans) const { diag_2bpp_1(a, b, c, d, J, ans); }

void MBPT::diag_2bpp_second(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    MatEle_t diag2, diag3, diag4;
    diag_2bpp_pp_ladder(a, b, c, d, J, diag2);
    diag_2bpp_hh_ladder(a, b, c, d, J, diag3);
    sum2b_abcd(a, b, c, d, J, diag4, &MBPT::diag_2bpp_core_pol);

    for (std::size_t i = 0; i < NE; ++i)
    {
        ans[i] = diag2[i] + diag3[i] + diag4[i];
    }
}

void MBPT::diag_2bpp_third(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    MatEle_t third_ladders, number_conserving, core_pol_ladders, ob_inserts, tda_rpa, screening, diag69;

    // 3rd ladders
    MatEle_t p4, h4, p2h2a, p2h2b;
    diag_2bpp_4p_ladder(a, b, c, d, J, p4);
    diag_2bpp_4h_ladder(a, b, c, d, J, h4);
    diag_2bpp_2p2h_ladder_a(a, b, c, d, J, p2h2a);
    diag_2bpp_2p2h_ladder_b(a, b, c, d, J, p2h2b);
    for (std::size_t i = 0; i < NE; ++i)
    {
        third_ladders[i] = p4[i] + h4[i] + p2h2a[i] + p2h2b[i];
    }

    // number conserving
    MatEle_t d4, d5, d7, d8;
    sum2b_abcd(a, b, c, d, J, d4, &MBPT::diag_2bpp_4);
    sum2b_abcd(a, b, c, d, J, d5, &MBPT::diag_2bpp_5);
    sum2b_abcd(a, b, c, d, J, d7, &MBPT::diag_2bpp_7);
    sum2b_abcd(a, b, c, d, J, d8, &MBPT::diag_2bpp_8);
    for (std::size_t i = 0; i < NE; ++i)
    {
        number_conserving[i] = d4[i] + d5[i] + d7[i] + d8[i];
    }

    MatEle_t d6a, d6b, d9a, d9b;
    sum2b_cd(a, b, c, d, J, d6a, &MBPT::diag_2bpp_6a);
    sum2b_cd(a, b, c, d, J, d9a, &MBPT::diag_2bpp_9a);
    sum2b_ab(a, b, c, d, J, d6b, &MBPT::diag_2bpp_6b);
    sum2b_ab(a, b, c, d, J, d9b, &MBPT::diag_2bpp_9b);
    for (std::size_t i = 0; i < NE; ++i)
    {
        diag69[i] = d6a[i] + d6b[i] + d9a[i] + d9b[i];
    }

    // core polarization ladders
    MatEle_t d12a, d12b, d13a, d13b, d14a, d14b;
    sum2b_cd(a, b, c, d, J, d12a, &MBPT::diag_2bpp_12a);
    sum2b_cd(a, b, c, d, J, d13a, &MBPT::diag_2bpp_13a);
    sum2b_cd(a, b, c, d, J, d14a, &MBPT::diag_2bpp_14a);
    sum2b_ab(a, b, c, d, J, d12b, &MBPT::diag_2bpp_12b);
    sum2b_ab(a, b, c, d, J, d13b, &MBPT::diag_2bpp_13b);
    sum2b_ab(a, b, c, d, J, d14b, &MBPT::diag_2bpp_14b);
    for (std::size_t i = 0; i < NE; ++i)
    {
        core_pol_ladders[i] = d12a[i] + d13a[i] + d14a[i] + d12b[i] + d13b[i] + d14b[i];
    }

    // tda rpa
    MatEle_t d15, d16a, d16b;
    sum2b_abcd(a, b, c, d, J, d15, &MBPT::diag_2bpp_15);
    sum2b_abcd(a, b, c, d, J, d16a, &MBPT::diag_2bpp_16a);
    sum2b_abcd(a, b, c, d, J, d16b, &MBPT::diag_2bpp_16b);
    for (std::size_t i = 0; i < NE; ++i)
    {
        tda_rpa[i] = d15[i] + d16a[i] + d16b[i];
    }

    // screening
    MatEle_t d17a, d17b, d18a, d18b, d19a, d19b, d20a, d20b;
    sum2b_abcd(a, b, c, d, J, d17a, &MBPT::diag_2bpp_17a);
    sum2b_abcd(a, b, c, d, J, d17b, &MBPT::diag_2bpp_17b);
    sum2b_abcd(a, b, c, d, J, d18a, &MBPT::diag_2bpp_18a);
    sum2b_abcd(a, b, c, d, J, d18b, &MBPT::diag_2bpp_18b);
    sum2b_abcd(a, b, c, d, J, d19a, &MBPT::diag_2bpp_19a);
    sum2b_abcd(a, b, c, d, J, d19b, &MBPT::diag_2bpp_19b);
    sum2b_abcd(a, b, c, d, J, d20a, &MBPT::diag_2bpp_20a);
    sum2b_abcd(a, b, c, d, J, d20b, &MBPT::diag_2bpp_20b);
    for (std::size_t i = 0; i < NE; ++i)
    {
        screening[i] = d17a[i] + d17b[i] + d18a[i] + d18b[i] + d19a[i] + d19b[i] + d20a[i] + d20b[i];
    }

    // one-body inserts
    MatEle_t d24a, d25a, d26a, d27a, d24b, d25b, d26b, d27b;
    sum2b_cd(a, b, c, d, J, d24a, &MBPT::diag_2bpp_24a);
    sum2b_cd(a, b, c, d, J, d25a, &MBPT::diag_2bpp_25a);
    sum2b_cd(a, b, c, d, J, d26a, &MBPT::diag_2bpp_26a);
    sum2b_cd(a, b, c, d, J, d27a, &MBPT::diag_2bpp_27a);
    sum2b_ab(a, b, c, d, J, d24b, &MBPT::diag_2bpp_24b);
    sum2b_ab(a, b, c, d, J, d25b, &MBPT::diag_2bpp_25b);
    sum2b_ab(a, b, c, d, J, d26b, &MBPT::diag_2bpp_26b);
    sum2b_ab(a, b, c, d, J, d27b, &MBPT::diag_2bpp_27b);
    for (std::size_t i = 0; i < NE; ++i)
    {
        ob_inserts[i] = d24a[i] + d25a[i] + d26a[i] + d27a[i] + d24b[i] + d25b[i] + d26b[i] + d27b[i];
    }

    for (std::size_t i = 0; i < NE; ++i)
    {
        ans[i] = third_ladders[i] + number_conserving[i] + core_pol_ladders[i] + ob_inserts[i] + tda_rpa[i] +
                 screening[i] + diag69[i];
    }
}

void MBPT::diag_2bpp_1(int a, int b, int c, int d, int J, MatEle_t &ans) const { ans.fill(v_cp0(a, b, c, d, J)); }

void MBPT::diag_2bpp_pp_ladder(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.);
    for (int p1 : particles)
    {
        for (int p2 : particles)
        {
            if (is_valence(p1) && is_valence(p2))
                continue;
            const double v1 = v_cp0(a, b, p1, p2, J);
            if (v1 == 0.0)
                continue;
            const double v2 = v_cp0(p1, p2, c, d, J);
            if (v2 == 0.0)
                continue;
            const double de = -e[p1] - e[p2];
            for (int i = 0; i < NE; ++i)
            {
                ans[i] += 0.5 * v1 * v2 / (e2b[i] + de);
            }
        }
    }
}

void MBPT::diag_2bpp_hh_ladder(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.);
    for (int h1 : holes)
    {
        for (int h2 : holes)
        {
            const double v2 = v_cp0(a, b, h1, h2, J);
            if (v2 == 0.0)
                continue;
            const double v1 = v_cp0(h1, h2, c, d, J);
            if (v1 == 0.0)
                continue;
            const double de = e[h1] + e[h2] - e[a] - e[b] - e[c] - e[d];
            for (int i = 0; i < NE; ++i)
            {
                ans[i] += 0.5 * v1 * v2 / (e2b[i] + de);
            }
        }
    }
}

void MBPT::diag_2bpp_core_pol(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.);
    const int phase = iphase((dj[a] + dj[b]) / 2 - J);
    const int j_min = std::max(std::abs(dj[a] - dj[c]), std::abs(dj[b] - dj[d])) / 2;
    const int j_max = std::min(dj[a] + dj[c], dj[b] + dj[d]);
    for (int jph = j_min; jph <= j_max; ++jph)
    {
        const double sixj = wigner.f6j(dj[c], dj[d], 2 * J, dj[b], dj[a], 2 * jph);
        const double factor = phase * (2 * jph + 1) * sixj;
        for (int h : holes)
        {
            for (int p : particles)
            {
                if (!can_couple(dj[p], dj[h], 2 * jph))
                    continue;
                const double v1 = r_cp0(a, c, p, h, jph);
                if (v1 == 0.0)
                    continue;
                const double v2 = r_cp0(p, h, d, b, jph);
                if (v2 == 0.0)
                    continue;
                const double de = e[h] - e[p] - e[b] - e[c];
                for (int i = 0; i < NE; ++i)
                {
                    ans[i] += factor * v1 * v2 / (e2b[i] + de);
                }
            }
        }
    }
}

void MBPT::diag_2bpp_4p_ladder(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.);
    for (int p1 : particles)
    {
        for (int p2 : particles)
        {
            if (is_valence(p1) && is_valence(p2))
                continue;
            const double v1 = v_cp0(a, b, p1, p2, J);
            if (v1 == 0.0)
                continue;
            const double de2 = -e[p1] - e[p2];
            for (int p3 : particles)
            {
                for (int p4 : particles)
                {
                    if (is_valence(p3) && is_valence(p4))
                        continue;
                    const double v2 = v_cp0(p1, p2, p3, p4, J);
                    if (v2 == 0.0)
                        continue;
                    const double v3 = v_cp0(p3, p4, c, d, J);
                    if (v3 == 0.0)
                        continue;
                    const double de1 = -e[p3] - e[p4];
                    for (int i = 0; i < NE; ++i)
                    {
                        ans[i] += 0.25 * v1 * v2 * v3 / ((e2b[i] + de1) * (e2b[i] + de2));
                    }
                }
            }
        }
    }
}

void MBPT::diag_2bpp_4h_ladder(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.);
    for (int h1 : holes)
    {
        for (int h2 : holes)
        {
            const double v3 = v_cp0(a, b, h1, h2, J);
            if (v3 == 0.0)
                continue;
            const double de2 = e[h1] + e[h2] - e[a] - e[b] - e[c] - e[d];
            for (int h3 : holes)
            {
                for (int h4 : holes)
                {
                    const double v1 = v_cp0(h3, h4, c, d, J);
                    if (v1 == 0.0)
                        continue;
                    const double v2 = v_cp0(h1, h2, h3, h4, J);
                    if (v2 == 0.0)
                        continue;
                    const double de1 = e[h3] + e[h4] - e[a] - e[b] - e[c] - e[d];
                    for (int i = 0; i < NE; ++i)
                    {
                        ans[i] += 0.25 * v1 * v2 * v3 / ((e2b[i] + de1) * (e2b[i] + de2));
                    }
                }
            }
        }
    }
}

void MBPT::diag_2bpp_2p2h_ladder_a(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.);
    for (int p1 : particles)
    {
        for (int p2 : particles)
        {
            const double v1_23 = v_cp0(a, b, p1, p2, J);
            if (v1_23 == 0.0)
                continue;
            const double v1_11 = (is_valence(p1) && is_valence(p2)) ? 0.0 : v1_23;
            const double de1_11 = -e[p1] - e[p2];
            for (int h1 : holes)
            {
                for (int h2 : holes)
                {
                    const double v2 = v_cp0(p1, p2, h1, h2, J);
                    if (v2 == 0.0)
                        continue;
                    const double v3 = v_cp0(h1, h2, c, d, J);
                    if (v3 == 0.0)
                        continue;
                    const double de1_23 = e[h1] + e[h2] - e[a] - e[b] - e[c] - e[d];
                    const double de2 = e[h1] + e[h2] - e[p1] - e[p2] - e[c] - e[d];
                    for (int i = 0; i < NE; ++i)
                    {
                        const double t11 = 0.25 * v1_11 * v2 * v3 / ((e2b[i] + de1_11) * (e2b[i] + de2));
                        const double t23 = 0.25 * v1_23 * v2 * v3 / ((e2b[i] + de1_23) * (e2b[i] + de2));
                        ans[i] += t11 + t23;
                    }
                }
            }
        }
    }
}

void MBPT::diag_2bpp_2p2h_ladder_b(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.);
    for (int p1 : particles)
    {
        for (int p2 : particles)
        {
            const double v1_23 = v_cp0(p1, p2, c, d, J);
            if (v1_23 == 0.0)
                continue;
            const double v1_11 = (is_valence(p1) && is_valence(p2)) ? 0.0 : v1_23;
            const double de1_11 = -e[p1] - e[p2];
            for (int h1 : holes)
            {
                for (int h2 : holes)
                {
                    const double v2 = v_cp0(a, b, h1, h2, J);
                    if (v2 == 0.0)
                        continue;
                    const double v3 = v_cp0(h1, h2, p1, p2, J);
                    if (v3 == 0.0)
                        continue;
                    const double de1_23 = e[h1] + e[h2] - e[a] - e[b] - e[c] - e[d];
                    const double de2 = e[h1] + e[h2] - e[p1] - e[p2] - e[a] - e[b];
                    for (int i = 0; i < NE; ++i)
                    {
                        const double t11 = 0.25 * v1_11 * v2 * v3 / ((e2b[i] + de1_11) * (e2b[i] + de2));
                        const double t23 = 0.25 * v1_23 * v2 * v3 / ((e2b[i] + de1_23) * (e2b[i] + de2));
                        ans[i] += t11 + t23;
                    }
                }
            }
        }
    }
}

void MBPT::diag_2bpp_4(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.);
    const int j1_min = std::max(std::abs(dj[a] - dj[c]), std::abs(dj[b] - dj[d])) / 2;
    const int j1_max = std::min(dj[a] + dj[c], dj[b] + dj[d]);
    for (int J1 = j1_min; J1 <= j1_max; ++J1)
    {
        const double sixj1 = iphase(J + J1) * (2 * J1 + 1) * wigner_6j(dj[b], dj[a], 2 * J, dj[c], dj[d], 2 * J1);
        if (sixj1 == 0)
            continue;
        for (int p2 : particles)
        {
            for (int p3 : particles)
            {
                if (!can_couple(dj[p2], dj[p3], 2 * J1))
                    continue;
                const double v1 = r_cp0(p3, p2, d, b, J1);
                if (v1 == 0.0)
                    continue;
                const int j2_min = std::max(std::abs(dj[a] - dj[p3]), std::abs(dj[c] - dj[p2])) / 2;
                const int j2_max = std::min(dj[a] + dj[p3], dj[c] + dj[p2]) / 2;
                for (int J2 = j2_min; J2 <= j2_max; ++J2)
                {
                    const double sixj2 = iphase((dj[b] - dj[p2]) / 2 + J2) * (2 * J2 + 1) *
                                         wigner_6j(dj[a], dj[c], 2 * J1, dj[p2], dj[p3], 2 * J2);
                    if (sixj2 == 0)
                        continue;
                    for (int p1 : particles)
                    {
                        for (int h : holes)
                        {
                            if (!can_couple(dj[p1], dj[h], 2 * J2))
                                continue;
                            const double v2 = t_cp0(a, p3, p1, h, J2);
                            if (v2 == 0.0)
                                continue;
                            const double v3 = t_cp0(p1, h, c, p2, J2);
                            if (v3 == 0.0)
                                continue;
                            const double de1 = e[h] - e[p1] - e[p2] - e[d];
                            const double de2 = e[h] - e[p1] - e[p3] - e[b];
                            for (int i = 0; i < NE; ++i)
                            {
                                ans[i] += sixj1 * sixj2 * v1 * v2 * v3 / ((e2b[i] + de1) * (e2b[i] + de2));
                            }
                        }
                    }
                }
            }
        }
    }
}

void MBPT::diag_2bpp_5(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    const int j1_min = std::max(std::abs(dj[a] - dj[c]), std::abs(dj[b] - dj[d])) / 2;
    const int j1_max = std::min(dj[a] + dj[c], dj[b] + dj[d]);
    for (int J1 = j1_min; J1 <= j1_max; ++J1)
    {
        const double sixj1 = 0.5 * iphase(J) * (2 * J1 + 1) * wigner_6j(dj[b], dj[a], 2 * J, dj[c], dj[d], 2 * J1);
        if (sixj1 == 0)
            continue;
        for (int h1 : holes)
        {
            for (int h2 : holes)
            {
                if (!can_couple(dj[h1], dj[h2], 2 * J1))
                    continue;
                const double v1 = r_cp0(h1, h2, d, b, J1);
                if (v1 == 0.0)
                    continue;
                const int j2_min = std::max(std::abs(dj[a] - dj[h2]), std::abs(dj[c] - dj[h1])) / 2;
                const int j2_max = std::min(dj[a] + dj[h2], dj[c] + dj[h1]) / 2;
                for (int J2 = j2_min; J2 <= j2_max; ++J2)
                {
                    const double sixj2 = iphase((dj[b] + dj[h2]) / 2 + J2) * (2 * J2 + 1) *
                                         wigner_6j(dj[a], dj[c], 2 * J1, dj[h1], dj[h2], 2 * J2);
                    if (sixj2 == 0)
                        continue;
                    for (int p1 : particles)
                    {
                        for (int p2 : particles)
                        {
                            if (!can_couple(dj[p1], dj[p2], 2 * J2))
                                continue;
                            const double v2 = v_cp0(a, h2, p1, p2, J2);
                            if (v2 == 0.0)
                                continue;
                            const double v3 = v_cp0(p1, p2, c, h1, J2);
                            if (v3 == 0.0)
                                continue;
                            const double de1 = e[h1] - e[p1] - e[p2] - e[d];
                            const double de2 = e[h2] - e[p1] - e[p2] - e[b];
                            for (int i = 0; i < NE; ++i)
                            {
                                ans[i] += sixj1 * sixj2 * v1 * v2 * v3 / ((e2b[i] + de1) * (e2b[i] + de2));
                            }
                        }
                    }
                }
            }
        }
    }
}

void MBPT::diag_2bpp_7(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.);
    const int j1_min = std::max(std::abs(dj[a] - dj[c]), std::abs(dj[b] - dj[d])) / 2;
    const int j1_max = std::min(dj[a] + dj[c], dj[b] + dj[d]);
    for (int J1 = j1_min; J1 <= j1_max; ++J1)
    {
        const double sixj1 = 0.5 * iphase(J) * (2 * J1 + 1) * wigner_6j(dj[b], dj[a], 2 * J, dj[c], dj[d], 2 * J1);
        if (sixj1 == 0)
            continue;
        for (int p1 : particles)
        {
            for (int p2 : particles)
            {
                if (!can_couple(dj[p1], dj[p2], 2 * J1))
                    continue;
                const double v1 = r_cp0(p1, p2, d, b, J1);
                if (v1 == 0.0)
                    continue;
                const int j2_min = std::max(std::abs(dj[a] - dj[p2]), std::abs(dj[c] - dj[p1])) / 2;
                const int j2_max = std::min(dj[a] + dj[p2], dj[c] + dj[p1]) / 2;
                for (int J2 = j2_min; J2 <= j2_max; ++J2)
                {
                    const double sixj2 = iphase((dj[b] + dj[p2]) / 2 + J2) * (2 * J2 + 1) *
                                         wigner_6j(dj[a], dj[c], 2 * J1, dj[p1], dj[p2], 2 * J2);
                    if (sixj2 == 0)
                        continue;
                    for (int h1 : holes)
                    {
                        for (int h2 : holes)
                        {
                            if (!can_couple(dj[h1], dj[h2], 2 * J2))
                                continue;
                            const double v2 = v_cp0(a, p2, h1, h2, J2);
                            if (v2 == 0.0)
                                continue;
                            const double v3 = v_cp0(h1, h2, c, p1, J2);
                            if (v3 == 0.0)
                                continue;
                            const double de1 = e[h1] + e[h2] - e[a] - e[c] - e[p1] - e[b];
                            const double de2 = e[h1] + e[h2] - e[a] - e[c] - e[p2] - e[d];
                            for (int i = 0; i < NE; ++i)
                            {
                                ans[i] += sixj1 * sixj2 * v1 * v2 * v3 / ((e2b[i] + de1) * (e2b[i] + de2));
                            }
                        }
                    }
                }
            }
        }
    }
}

void MBPT::diag_2bpp_8(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    const int j1_min = std::max(std::abs(dj[a] - dj[c]), std::abs(dj[b] - dj[d])) / 2;
    const int j1_max = std::min(dj[a] + dj[c], dj[b] + dj[d]);
    for (int J1 = j1_min; J1 <= j1_max; ++J1)
    {
        const double sixj1 = iphase(J + J1) * (2 * J1 + 1) * wigner_6j(dj[b], dj[a], 2 * J, dj[c], dj[d], 2 * J1);
        if (sixj1 == 0)
            continue;
        for (int h2 : holes)
        {
            for (int h3 : holes)
            {
                if (!can_couple(dj[h2], dj[h3], 2 * J1))
                    continue;
                const double v1 = r_cp0(h3, h2, d, b, J1);
                if (v1 == 0.0)
                    continue;
                const int j2_min = std::max(std::abs(dj[a] - dj[h3]), std::abs(dj[c] - dj[h2])) / 2;
                const int j2_max = std::min(dj[a] + dj[h3], dj[c] + dj[h2]) / 2;
                for (int J2 = j2_min; J2 <= j2_max; ++J2)
                {
                    const double sixj2 = iphase((dj[b] - dj[h2]) / 2 + J2) * (2 * J2 + 1) *
                                         wigner_6j(dj[a], dj[c], 2 * J1, dj[h2], dj[h3], 2 * J2);
                    if (sixj2 == 0)
                        continue;
                    for (int h1 : holes)
                    {
                        for (int p : particles)
                        {
                            if (!can_couple(dj[h1], dj[p], 2 * J2))
                                continue;
                            const double v2 = t_cp0(h1, p, c, h2, J2);
                            if (v2 == 0.0)
                                continue;
                            const double v3 = t_cp0(a, h3, h1, p, J2);
                            if (v3 == 0.0)
                                continue;
                            const double de1 = e[h1] + e[h2] - e[b] - e[a] - e[c] - e[p];
                            const double de2 = e[h1] + e[h3] - e[d] - e[a] - e[c] - e[p];
                            for (int i = 0; i < NE; ++i)
                            {
                                ans[i] += sixj1 * sixj2 * v1 * v2 * v3 / ((e2b[i] + de1) * (e2b[i] + de2));
                            }
                        }
                    }
                }
            }
        }
    }
}

void MBPT::diag_2bpp_6a(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    for (int h2 : holes)
    {
        if (!check_symmetry_1b_jptz(jorbit(h2), jorbit(c)))
            continue;
        const double v1 = v_cp0(a, b, h2, d, J);
        if (v1 == 0.0)
            continue;
        for (int h1 : holes)
        {
            const int j_min = std::max(std::abs(dj[h1] - dj[h2]), std::abs(dj[h1] - dj[c])) / 2;
            const int j_max = std::min(dj[h1] + dj[h2], dj[h1] + dj[c]) / 2;
            for (int jpp = j_min; jpp <= j_max; ++jpp)
            {
                const double factor = -0.5 * double(2 * jpp + 1) / double(dj[c] + 1);
                for (int p1 : particles)
                {
                    for (int p2 : particles)
                    {
                        const double v2 = v_cp0(h1, h2, p1, p2, jpp);
                        if (v2 == 0.0)
                            continue;
                        const double v3 = v_cp0(p1, p2, h1, c, jpp);
                        if (v3 == 0.0)
                            continue;
                        const double de1 = e[h1] - e[p1] - e[p2] - e[d];
                        const double de2 = e[h1] + e[h2] - e[p1] - e[p2] - e[a] - e[b];
                        for (int i = 0; i < NE; ++i)
                        {
                            ans[i] += factor * v1 * v2 * v3 / ((e2b[i] + de1) * (e2b[i] + de2));
                        }
                    }
                }
            }
        }
    }
}

void MBPT::diag_2bpp_6b(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    for (int h2 : holes)
    {
        if (!check_symmetry_1b_jptz(jorbit(h2), jorbit(a)))
            continue;
        const double v1 = v_cp0(h2, b, c, d, J);
        if (v1 == 0.0)
            continue;
        for (int h1 : holes)
        {
            const int j_min = std::max(std::abs(dj[h1] - dj[h2]), std::abs(dj[h1] - dj[a])) / 2;
            const int j_max = std::min(dj[h1] + dj[h2], dj[h1] + dj[a]) / 2;
            for (int jpp = j_min; jpp <= j_max; ++jpp)
            {
                const double factor = -0.5 * double(2 * jpp + 1) / double(dj[a] + 1);
                for (int p1 : particles)
                {
                    for (int p2 : particles)
                    {
                        const double v2 = v_cp0(p1, p2, h1, h2, jpp);
                        if (v2 == 0.0)
                            continue;
                        const double v3 = v_cp0(h1, a, p1, p2, jpp);
                        if (v3 == 0.0)
                            continue;
                        const double de1 = e[h1] - e[p1] - e[p2] - e[b];
                        const double de2 = e[h1] + e[h2] - e[p1] - e[p2] - e[c] - e[d];
                        for (int i = 0; i < NE; ++i)
                        {
                            ans[i] += factor * v1 * v2 * v3 / ((e2b[i] + de1) * (e2b[i] + de2));
                        }
                    }
                }
            }
        }
    }
}

void MBPT::diag_2bpp_9a(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.);
    for (int p2 : particles)
    {
        if (!check_symmetry_1b_jptz(jorbit(p2), jorbit(c)))
            continue;
        const double v1 = v_cp0(a, b, p2, d, J);
        if (v1 == 0.0)
            continue;
        for (int p1 : particles)
        {
            const int j_min = std::max(std::abs(dj[p1] - dj[p2]), std::abs(dj[p1] - dj[c])) / 2;
            const int j_max = std::min(dj[p1] + dj[p2], dj[p1] + dj[c]) / 2;
            for (int jhh = j_min; jhh <= j_max; ++jhh)
            {
                const double factor = -0.5 * double(2 * jhh + 1) / double(dj[c] + 1);
                for (int h1 : holes)
                {
                    for (int h2 : holes)
                    {
                        const double v2 = v_cp0(p1, p2, h1, h2, jhh);
                        if (v2 == 0.0)
                            continue;
                        const double v3 = v_cp0(h1, h2, p1, c, jhh);
                        if (v3 == 0.0)
                            continue;
                        const double de1 = e[h1] + e[h2] - e[p1] - e[p2] - e[c] - e[d];
                        const double de2 = e[h1] + e[h2] - e[p1] - e[a] - e[b] - e[c];
                        for (int i = 0; i < NE; ++i)
                        {
                            ans[i] += factor * v1 * v2 * v3 / ((e2b[i] + de1) * (e2b[i] + de2));
                        }
                    }
                }
            }
        }
    }
}

void MBPT::diag_2bpp_9b(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.);
    for (int p2 : particles)
    {
        if (!check_symmetry_1b_jptz(jorbit(p2), jorbit(a)))
            continue;
        const double v1 = v_cp0(p2, b, c, d, J);
        if (v1 == 0.0)
            continue;
        for (int p1 : particles)
        {
            const int j_min = std::max(std::abs(dj[p1] - dj[p2]), std::abs(dj[p1] - dj[a])) / 2;
            const int j_max = std::min(dj[p1] + dj[p2], dj[p1] + dj[a]) / 2;
            for (int jhh = j_min; jhh <= j_max; ++jhh)
            {
                const double factor = -0.5 * double(2 * jhh + 1) / double(dj[a] + 1);
                for (int h1 : holes)
                {
                    for (int h2 : holes)
                    {
                        const double v2 = v_cp0(p1, a, h1, h2, jhh);
                        if (v2 == 0.0)
                            continue;
                        const double v3 = v_cp0(h1, h2, p1, p2, jhh);
                        if (v3 == 0.0)
                            continue;
                        const double de1 = e[h1] + e[h2] - e[p1] - e[a] - e[c] - e[d];
                        const double de2 = e[h1] + e[h2] - e[p1] - e[p2] - e[a] - e[b];
                        for (int i = 0; i < NE; ++i)
                        {
                            ans[i] += factor * v1 * v2 * v3 / ((e2b[i] + de1) * (e2b[i] + de2));
                        }
                    }
                }
            }
        }
    }
}

void MBPT::diag_2bpp_12a(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.);
    for (int p1 : particles)
    {
        for (int p2 : particles)
        {
            if (is_valence(p1) && is_valence(p2))
                continue;
            const double v1 = v_cp0(a, b, p1, p2, J);
            if (v1 == 0.0)
                continue;
            const double de1 = -e[p1] - e[p2];
            const int j_min = std::max(std::abs(dj[p1] - dj[c]), std::abs(dj[p2] - dj[d])) / 2;
            const int j_max = std::min(dj[p1] + dj[c], dj[p2] + dj[d]) / 2;
            for (int jph = j_min; jph <= j_max; ++jph)
            {
                const double sixj = iphase((dj[p1] + dj[p2]) / 2 - J) * (2 * jph + 1) *
                                    wigner_6j(dj[p2], dj[p1], 2 * J, dj[c], dj[d], 2 * jph);
                if (sixj == 0)
                    continue;
                for (int p3 : particles)
                {
                    for (int h1 : holes)
                    {
                        const double v2 = r_cp0(p1, c, h1, p3, jph);
                        if (v2 == 0.0)
                            continue;
                        const double v3 = r_cp0(h1, p3, d, p2, jph);
                        if (v3 == 0.0)
                            continue;
                        const double de2 = e[h1] - e[p1] - e[p3] - e[d];
                        for (int i = 0; i < NE; ++i)
                        {
                            ans[i] += sixj * v1 * v2 * v3 / ((e2b[i] + de1) * (e2b[i] + de2));
                        }
                    }
                }
            }
        }
    }
}

void MBPT::diag_2bpp_12b(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.);
    const int phase = iphase((dj[a] + dj[b]) / 2 - J);
    for (int p1 : particles)
    {
        for (int p2 : particles)
        {
            if (is_valence(p1) && is_valence(p2))
                continue;
            const double v1 = v_cp0(p1, p2, c, d, J);
            if (v1 == 0.0)
                continue;
            const double de1 = -e[p1] - e[p2];
            const int j_min = std::max(std::abs(dj[p1] - dj[a]), std::abs(dj[p2] - dj[b])) / 2;
            const int j_max = std::min(dj[p1] + dj[a], dj[p2] + dj[b]) / 2;
            for (int jph = j_min; jph <= j_max; ++jph)
            {
                const double sixj = phase * (2 * jph + 1) * wigner_6j(dj[b], dj[a], 2 * J, dj[p1], dj[p2], 2 * jph);
                if (sixj == 0)
                    continue;
                for (int p3 : particles)
                {
                    for (int h1 : holes)
                    {
                        const double v2 = r_cp0(a, p1, p3, h1, jph);
                        if (v2 == 0.0)
                            continue;
                        const double v3 = r_cp0(p3, h1, p2, b, jph);
                        if (v3 == 0.0)
                            continue;
                        const double de2 = e[h1] - e[p1] - e[p3] - e[b];
                        for (int i = 0; i < NE; ++i)
                        {
                            ans[i] += sixj * v1 * v2 * v3 / ((e2b[i] + de1) * (e2b[i] + de2));
                        }
                    }
                }
            }
        }
    }
}

void MBPT::diag_2bpp_13a(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.);
    for (int p1 : particles)
    {
        for (int h1 : holes)
        {
            const double v1 = v_cp0(a, b, h1, p1, J);
            if (v1 == 0.0)
                continue;
            const int j_min = std::max(std::abs(dj[h1] - dj[c]), std::abs(dj[p1] - dj[d])) / 2;
            const int j_max = std::max(dj[h1] + dj[c], dj[p1] + dj[d]) / 2;
            for (int jph = j_min; jph <= j_max; ++jph)
            {
                const double sixj = iphase((dj[h1] - dj[p1]) / 2 + J) * (2 * jph + 1) *
                                    wigner_6j(dj[p1], dj[h1], 2 * J, dj[c], dj[d], 2 * jph);
                if (sixj == 0)
                    continue;
                for (int p2 : particles)
                {
                    for (int h2 : holes)
                    {
                        const double v2 = r_cp0(h1, c, p2, h2, jph);
                        if (v2 == 0.0)
                            continue;
                        const double v3 = r_cp0(p2, h2, d, p1, jph);
                        if (v3 == 0.0)
                            continue;
                        const double de1 = e[h1] + e[h2] - e[a] - e[b] - e[c] - e[p2];
                        const double de2 = e[h2] - e[p1] - e[p2] - e[c];
                        for (int i = 0; i < NE; ++i)
                        {
                            ans[i] += sixj * v1 * v2 * v3 / ((e2b[i] + de1) * (e2b[i] + de2));
                        }
                    }
                }
            }
        }
    }
}

void MBPT::diag_2bpp_13b(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    const int phase = iphase((dj[a] - dj[b]) / 2 + J);
    for (int p1 : particles)
    {
        for (int h1 : holes)
        {
            const double v1 = v_cp0(h1, p1, c, d, J);
            if (v1 == 0.0)
                continue;
            const int j_min = std::max(std::abs(dj[h1] - dj[a]), std::abs(dj[p1] - dj[b])) / 2;
            const int j_max = std::max(dj[h1] + dj[a], dj[p1] + dj[b]) / 2;
            for (int jph = j_min; jph <= j_max; ++jph)
            {
                const double sixj = phase * (2 * jph + 1) * wigner.f6j(dj[h1], dj[p1], 2 * J, dj[b], dj[a], 2 * jph);
                if (sixj == 0)
                    continue;
                for (int p2 : particles)
                {
                    for (int h2 : holes)
                    {
                        const double v2 = r_cp0(a, h1, h2, p2, jph);
                        if (v2 == 0.0)
                            continue;
                        const double v3 = r_cp0(h2, p2, p1, b, jph);
                        if (v3 == 0.0)
                            continue;
                        const double de1 = e[h2] - e[a] - e[p1] - e[p2];
                        const double de2 = e[h1] + e[h2] - e[a] - e[c] - e[d] - e[p2];
                        for (int i = 0; i < NE; ++i)
                        {
                            ans[i] += sixj * v1 * v2 * v3 / ((e2b[i] + de1) * (e2b[i] + de2));
                        }
                    }
                }
            }
        }
    }
}

void MBPT::diag_2bpp_14a(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    for (int h2 : holes)
    {
        for (int h3 : holes)
        {
            const double v1 = v_cp0(a, b, h2, h3, J);
            if (v1 == 0.0)
                continue;
            const double de1 = e[h2] + e[h3] - e[a] - e[b] - e[c] - e[d];
            const int j_min = std::max(std::abs(dj[h3] - dj[c]), std::abs(dj[h2] - dj[d])) / 2;
            const int j_max = std::min(dj[h3] + dj[c], dj[h2] + dj[d]) / 2;
            for (int jph = j_min; jph <= j_max; ++jph)
            {
                const double sixj = (2 * jph + 1) * wigner_6j(dj[c], dj[d], 2 * J, dj[h2], dj[h3], 2 * jph);
                if (sixj == 0)
                    continue;
                for (int h1 : holes)
                {
                    for (int p1 : particles)
                    {
                        const double v2 = r_cp0(h3, c, h1, p1, jph);
                        if (v2 == 0.0)
                            continue;
                        const double v3 = r_cp0(h1, p1, d, h2, jph);
                        if (v3 == 0.0)
                            continue;
                        const double de2 = e[h1] + e[h2] - e[a] - e[b] - e[d] - e[p1];
                        for (int i = 0; i < NE; ++i)
                        {
                            ans[i] += sixj * v1 * v2 * v3 / ((e2b[i] + de1) * (e2b[i] + de2));
                        }
                    }
                }
            }
        }
    }
}

void MBPT::diag_2bpp_14b(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    for (int h2 : holes)
    {
        for (int h3 : holes)
        {
            const double v1 = v_cp0(h2, h3, c, d, J);
            if (v1 == 0.0)
                continue;
            const double de1 = e[h2] + e[h3] - e[a] - e[b] - e[c] - e[d];
            const int j_min = std::max(std::abs(dj[h3] - dj[a]), std::abs(dj[h2] - dj[b])) / 2;
            const int j_max = std::min(dj[h3] + dj[a], dj[h2] + dj[b]) / 2;
            for (int jph = j_min; jph <= j_max; ++jph)
            {
                const double sixj = (2 * jph + 1) * wigner_6j(dj[a], dj[b], 2 * J, dj[h2], dj[h3], 2 * jph);
                if (sixj == 0)
                    continue;
                for (int h1 : holes)
                {
                    for (int p1 : particles)
                    {
                        const double v2 = r_cp0(h3, a, p1, h1, jph);
                        if (v2 == 0.0)
                            continue;
                        const double v3 = r_cp0(p1, h1, b, h2, jph);
                        if (v3 == 0.0)
                            continue;
                        const double de2 = e[h1] + e[h3] - e[p1] - e[a] - e[c] - e[d];
                        for (int i = 0; i < NE; ++i)
                        {
                            ans[i] += sixj * v1 * v2 * v3 / ((e2b[i] + de1) * (e2b[i] + de2));
                        }
                    }
                }
            }
        }
    }
}

void MBPT::diag_2bpp_15(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.);
    const int phase = iphase((dj[a] + dj[b]) / 2 - J);
    const int j_min = std::max(std::abs(dj[a] - dj[c]), std::abs(dj[b] - dj[d])) / 2;
    const int j_max = std::min(dj[a] + dj[c], dj[b] + dj[d]) / 2;
    for (int jph = j_min; jph <= j_max; ++jph)
    {
        const double sixj = phase * (2 * jph + 1) * wigner_6j(dj[b], dj[a], 2 * J, dj[c], dj[d], 2 * jph);
        if (sixj == 0)
            continue;
        for (int p1 : particles)
        {
            for (int h1 : holes)
            {
                const double v1 = r_cp0(a, c, p1, h1, jph);
                if (v1 == 0.0)
                    continue;
                const double de1 = e[h1] - e[p1] - e[b] - e[c];
                for (int p2 : particles)
                {
                    for (int h2 : holes)
                    {
                        const double v2 = r_cp0(p1, h1, p2, h2, jph);
                        if (v2 == 0.0)
                            continue;
                        const double v3 = r_cp0(p2, h2, d, b, jph);
                        if (v3 == 0.0)
                            continue;
                        const double de2 = e[h2] - e[p2] - e[b] - e[c];
                        for (int i = 0; i < NE; ++i)
                        {
                            ans[i] += sixj * v1 * v2 * v3 / ((e2b[i] + de1) * (e2b[i] + de2));
                        }
                    }
                }
            }
        }
    }
}

void MBPT::diag_2bpp_16a(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.);
    const int phase = iphase((dj[a] + dj[b]) / 2 - J);
    const int j_min = std::max(std::abs(dj[a] - dj[c]), std::abs(dj[b] - dj[d])) / 2;
    const int j_max = std::min(dj[a] + dj[c], dj[b] + dj[d]) / 2;
    for (int jph = j_min; jph <= j_max; ++jph)
    {
        const double sixj = phase * (2 * jph + 1) * wigner_6j(dj[b], dj[a], 2 * J, dj[c], dj[d], 2 * jph);
        if (sixj == 0)
            continue;
        for (int h1 : holes)
        {
            for (int p1 : particles)
            {
                const double v1 = r_cp0(a, c, p1, h1, jph);
                if (v1 == 0.0)
                    continue;
                const double de1 = e[h1] - e[p1] - e[b] - e[c];
                for (int h2 : holes)
                {
                    for (int p2 : particles)
                    {
                        const double v2 = r_cp0(p1, h1, h2, p2, jph);
                        if (v2 == 0.0)
                            continue;
                        const double v3 = r_cp0(h2, p2, d, b, jph);
                        if (v3 == 0.0)
                            continue;
                        const double de2 = e[h1] + e[h2] - e[p1] - e[p2] - e[c] - e[d];
                        for (int i = 0; i < NE; ++i)
                        {
                            ans[i] += sixj * v1 * v2 * v3 / ((e2b[i] + de1) * (e2b[i] + de2));
                        }
                    }
                }
            }
        }
    }
}

void MBPT::diag_2bpp_16b(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.);
    const int phase = iphase((dj[a] + dj[b]) / 2 - J);
    const int j_min = std::max(std::abs(dj[a] - dj[c]), std::abs(dj[b] - dj[d])) / 2;
    const int j_max = std::min(dj[a] + dj[c], dj[b] + dj[d]) / 2;
    for (int jph = j_min; jph <= j_max; ++jph)
    {
        const double sixj = phase * (2 * jph + 1) * wigner_6j(dj[b], dj[a], 2 * J, dj[c], dj[d], 2 * jph);
        if (sixj == 0)
            continue;
        for (int h1 : holes)
        {
            for (int p1 : particles)
            {
                const double v1 = r_cp0(a, c, h1, p1, jph);
                if (v1 == 0.0)
                    continue;
                const double de1 = e[h1] - e[p1] - e[a] - e[d];
                for (int h2 : holes)
                {
                    for (int p2 : particles)
                    {
                        const double v2 = r_cp0(h1, p1, p2, h2, jph);
                        if (v2 == 0.0)
                            continue;
                        const double v3 = r_cp0(p2, h2, d, b, jph);
                        if (v3 == 0.0)
                            continue;
                        const double de2 = e[h1] + e[h2] - e[p1] - e[p2] - e[a] - e[b];
                        for (int i = 0; i < NE; ++i)
                        {
                            ans[i] += sixj * v1 * v2 * v3 / ((e2b[i] + de1) * (e2b[i] + de2));
                        }
                    }
                }
            }
        }
    }
}

void MBPT::diag_2bpp_17a(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    const int j1_min = std::max(std::abs(dj[a] - dj[c]), std::abs(dj[b] - dj[d])) / 2;
    const int j1_max = std::min(dj[a] + dj[c], dj[b] + dj[d]) / 2;
    for (int J1 = j1_min; J1 <= j1_max; ++J1)
    {
        const double sixj1 = iphase(J + J1) * (2 * J1 + 1) * wigner_6j(dj[b], dj[a], 2 * J, dj[c], dj[d], 2 * J1);
        if (sixj1 == 0)
            continue;
        for (int h1 : holes)
        {
            for (int p1 : particles)
            {
                const double v1 = r_cp0(h1, p1, d, b, J1);
                if (v1 == 0.0)
                    continue;
                const double de1 = e[h1] - e[p1] - e[a] - e[d];
                const int j2_min = std::max(std::abs(dj[a] - dj[h1]), std::abs(dj[c] - dj[p1])) / 2;
                const int j2_max = std::min(dj[a] + dj[h1], dj[c] + dj[p1]) / 2;
                for (int J2 = j2_min; J2 <= j2_max; ++J2)
                {
                    const double sixj2 = iphase((dj[b] + dj[p1]) / 2 + J2) * (2 * J2 + 1) *
                                         wigner_6j(dj[a], dj[c], 2 * J1, dj[p1], dj[h1], 2 * J2);
                    if (sixj2 == 0)
                        continue;
                    for (int h2 : holes)
                    {
                        for (int p2 : particles)
                        {
                            const double v2 = t_cp0(a, h1, p2, h2, J2);
                            if (v2 == 0.0)
                                continue;
                            const double v3 = t_cp0(p2, h2, c, p1, J2);
                            if (v3 == 0.0)
                                continue;
                            const double de2 = e[h2] - e[p1] - e[p2] - e[d];
                            for (int i = 0; i < NE; ++i)
                            {
                                ans[i] += sixj1 * sixj2 * v1 * v2 * v3 / ((e2b[i] + de1) * (e2b[i] + de2));
                            }
                        }
                    }
                }
            }
        }
    }
}

void MBPT::diag_2bpp_17b(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    const int j1_min = std::max(std::abs(dj[a] - dj[c]), std::abs(dj[b] - dj[d])) / 2;
    const int j1_max = std::min(dj[a] + dj[c], dj[b] + dj[d]) / 2;
    for (int J1 = j1_min; J1 <= j1_max; ++J1)
    {
        const double sixj1 = iphase(J + J1) * (2 * J1 + 1) * wigner_6j(dj[b], dj[a], 2 * J, dj[c], dj[d], 2 * J1);
        if (sixj1 == 0)
            continue;
        for (int h1 : holes)
        {
            for (int p1 : particles)
            {
                const double v1 = r_cp0(p1, h1, d, b, J1);
                if (v1 == 0.0)
                    continue;
                const double de1 = e[h1] - e[p1] - e[c] - e[b];
                const int j2_min = std::max(std::abs(dj[a] - dj[p1]), std::abs(dj[c] - dj[h1])) / 2;
                const int j2_max = std::min(dj[a] + dj[p1], dj[c] + dj[h1]) / 2;
                for (int J2 = j2_min; J2 <= j2_max; ++J2)
                {
                    const double sixj2 = iphase((dj[b] + dj[h1]) / 2 + J2) * (2 * J2 + 1) *
                                         wigner_6j(dj[a], dj[c], 2 * J1, dj[h1], dj[p1], 2 * J2);
                    if (sixj2 == 0)
                        continue;
                    for (int h2 : holes)
                    {
                        for (int p2 : particles)
                        {
                            const double v2 = t_cp0(a, p1, p2, h2, J2);
                            if (v2 == 0.0)
                                continue;
                            const double v3 = t_cp0(p2, h2, c, h1, J2);
                            if (v3 == 0.0)
                                continue;
                            const double de2 = e[h2] - e[p1] - e[p2] - e[b];
                            for (int i = 0; i < NE; ++i)
                            {
                                ans[i] += sixj1 * sixj2 * v1 * v2 * v3 / ((e2b[i] + de1) * (e2b[i] + de2));
                            }
                        }
                    }
                }
            }
        }
    }
}

void MBPT::diag_2bpp_18a(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    const int j1_min = std::max(std::abs(dj[a] - dj[c]), std::abs(dj[b] - dj[d])) / 2;
    const int j1_max = std::min(dj[a] + dj[c], dj[b] + dj[d]) / 2;
    for (int J1 = j1_min; J1 <= j1_max; ++J1)
    {
        const double sixj1 = iphase(J + J1) * (2 * J1 + 1) * wigner_6j(dj[b], dj[a], 2 * J, dj[c], dj[d], 2 * J1);
        if (sixj1 == 0)
            continue;
        for (int h1 : holes)
        {
            for (int p1 : particles)
            {
                const double v1 = r_cp0(h1, p1, d, b, J1);
                if (v1 == 0.0)
                    continue;
                const double de1 = e[h1] - e[p1] - e[a] - e[d];
                const int j2_min = std::max(std::abs(dj[a] - dj[h1]), std::abs(dj[c] - dj[p1])) / 2;
                const int j2_max = std::min(dj[a] + dj[h1], dj[c] + dj[p1]) / 2;
                for (int J2 = j2_min; J2 <= j2_max; ++J2)
                {
                    const double sixj2 = iphase((dj[b] + dj[p1]) / 2 + J2) * (2 * J2 + 1) *
                                         wigner_6j(dj[a], dj[c], 2 * J1, dj[p1], dj[h1], 2 * J2);
                    if (sixj2 == 0)
                        continue;
                    for (int h2 : holes)
                    {
                        for (int p2 : particles)
                        {
                            const double v2 = t_cp0(a, h1, h2, p2, J2);
                            if (v2 == 0.0)
                                continue;
                            const double v3 = t_cp0(h2, p2, c, p1, J2);
                            if (v3 == 0.0)
                                continue;
                            const double de2 = e[h1] + e[h2] - e[p2] - e[a] - e[c] - e[d];
                            for (int i = 0; i < NE; ++i)
                            {
                                ans[i] += sixj1 * sixj2 * v1 * v2 * v3 / ((e2b[i] + de1) * (e2b[i] + de2));
                            }
                        }
                    }
                }
            }
        }
    }
}

void MBPT::diag_2bpp_18b(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    const int j1_min = std::max(std::abs(dj[a] - dj[c]), std::abs(dj[b] - dj[d])) / 2;
    const int j1_max = std::min(dj[a] + dj[c], dj[b] + dj[d]) / 2;
    for (int J1 = j1_min; J1 <= j1_max; ++J1)
    {
        const double sixj1 = iphase(J + J1) * (2 * J1 + 1) * wigner_6j(dj[b], dj[a], 2 * J, dj[c], dj[d], 2 * J1);
        if (sixj1 == 0)
            continue;
        for (int h1 : holes)
        {
            for (int p1 : particles)
            {
                const double v1 = r_cp0(p1, h1, d, b, J1);
                if (v1 == 0.0)
                    continue;
                const double de1 = e[h1] - e[p1] - e[b] - e[c];
                const int j2_min = std::max(std::abs(dj[a] - dj[p1]), std::abs(dj[c] - dj[h1])) / 2;
                const int j2_max = std::min(dj[a] + dj[p1], dj[c] + dj[h1]) / 2;
                for (int J2 = j2_min; J2 <= j2_max; ++J2)
                {
                    const double sixj2 = iphase((dj[b] + dj[h1]) / 2 + J2) * (2 * J2 + 1) *
                                         wigner_6j(dj[a], dj[c], 2 * J1, dj[h1], dj[p1], 2 * J2);
                    if (sixj2 == 0)
                        continue;
                    for (int h2 : holes)
                    {
                        for (int p2 : particles)
                        {
                            const double v2 = t_cp0(a, p1, h2, p2, J2);
                            if (v2 == 0.0)
                                continue;
                            const double v3 = t_cp0(h2, p2, c, h1, J2);
                            if (v3 == 0.0)
                                continue;
                            const double de2 = e[h1] + e[h2] - e[p2] - e[a] - e[b] - e[c];
                            for (int i = 0; i < NE; ++i)
                            {
                                ans[i] += sixj1 * sixj2 * v1 * v2 * v3 / ((e2b[i] + de1) * (e2b[i] + de2));
                            }
                        }
                    }
                }
            }
        }
    }
}

void MBPT::diag_2bpp_19a(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    const int j1_min = std::max(std::abs(dj[a] - dj[c]), std::abs(dj[b] - dj[d])) / 2;
    const int j1_max = std::min(dj[a] + dj[c], dj[b] + dj[d]) / 2;
    for (int J1 = j1_min; J1 <= j1_max; ++J1)
    {
        const double sixj1 = 0.5 * iphase(J) * (2 * J1 + 1) * wigner_6j(dj[b], dj[a], 2 * J, dj[c], dj[d], 2 * J1);
        if (sixj1 == 0)
            continue;
        for (int h1 : holes)
        {
            for (int p1 : particles)
            {
                const double v1 = r_cp0(h1, p1, d, b, J1);
                if (v1 == 0.0)
                    continue;
                const double de1 = e[h1] - e[p1] - e[a] - e[d];
                const int j2_min = std::max(std::abs(dj[a] - dj[p1]), std::abs(dj[c] - dj[h1])) / 2;
                const int j2_max = std::min(dj[a] + dj[p1], dj[c] + dj[h1]) / 2;
                for (int J2 = j2_min; J2 <= j2_max; ++J2)
                {
                    const double sixj2 = iphase((dj[b] - dj[p1]) / 2 + J2) * (2 * J2 + 1) *
                                         wigner_6j(dj[a], dj[c], 2 * J1, dj[h1], dj[p1], 2 * J2);
                    if (sixj2 == 0)
                        continue;
                    for (int h2 : holes)
                    {
                        for (int h3 : holes)
                        {
                            const double v2 = v_cp0(a, p1, h2, h3, J2);
                            if (v2 == 0.0)
                                continue;
                            const double v3 = v_cp0(h2, h3, c, h1, J2);
                            if (v3 == 0.0)
                                continue;
                            const double de2 = e[h2] + e[h3] - e[p1] - e[a] - e[c] - e[d];
                            for (int i = 0; i < NE; ++i)
                            {
                                ans[i] += sixj1 * sixj2 * v1 * v2 * v3 / ((e2b[i] + de1) * (e2b[i] + de2));
                            }
                        }
                    }
                }
            }
        }
    }
}

void MBPT::diag_2bpp_19b(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    const int j1_min = std::max(std::abs(dj[a] - dj[c]), std::abs(dj[b] - dj[d])) / 2;
    const int j1_max = std::min(dj[a] + dj[c], dj[b] + dj[d]) / 2;
    for (int J1 = j1_min; J1 <= j1_max; ++J1)
    {
        const double sixj1 = 0.5 * iphase(J) * (2 * J1 + 1) * wigner_6j(dj[b], dj[a], 2 * J, dj[c], dj[d], 2 * J1);
        if (sixj1 == 0)
            continue;
        for (int h1 : holes)
        {
            for (int p1 : particles)
            {
                const double v1 = r_cp0(p1, h1, d, b, J1);
                if (v1 == 0.0)
                    continue;
                const double de1 = e[h1] - e[p1] - e[b] - e[c];
                const int j2_min = std::max(std::abs(dj[a] - dj[h1]), std::abs(dj[c] - dj[p1])) / 2;
                const int j2_max = std::min(dj[a] + dj[h1], dj[c] + dj[p1]) / 2;
                for (int J2 = j2_min; J2 <= j2_max; ++J2)
                {
                    const double sixj2 = iphase((dj[b] - dj[h1]) / 2 + J2) * (2 * J2 + 1) *
                                         wigner_6j(dj[a], dj[c], 2 * J1, dj[p1], dj[h1], 2 * J2);
                    if (sixj2 == 0)
                        continue;
                    for (int h2 : holes)
                    {
                        for (int h3 : holes)
                        {
                            const double v2 = v_cp0(a, h1, h2, h3, J2);
                            if (v2 == 0.0)
                                continue;
                            const double v3 = v_cp0(h2, h3, c, p1, J2);
                            if (v3 == 0.0)
                                continue;
                            const double de2 = e[h2] + e[h3] - e[p1] - e[a] - e[b] - e[c];
                            for (int i = 0; i < NE; ++i)
                            {
                                ans[i] += sixj1 * sixj2 * v1 * v2 * v3 / ((e2b[i] + de1) * (e2b[i] + de2));
                            }
                        }
                    }
                }
            }
        }
    }
}

void MBPT::diag_2bpp_20a(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    const int j1_min = std::max(std::abs(dj[a] - dj[c]), std::abs(dj[b] - dj[d])) / 2;
    const int j1_max = std::min(dj[a] + dj[c], dj[b] + dj[d]) / 2;
    for (int J1 = j1_min; J1 <= j1_max; ++J1)
    {
        const double sixj1 = 0.5 * iphase(J) * (2 * J1 + 1) * wigner_6j(dj[b], dj[a], 2 * J, dj[c], dj[d], 2 * J1);
        if (sixj1 == 0)
            continue;
        for (int h1 : holes)
        {
            for (int p1 : particles)
            {
                const double v1 = r_cp0(h1, p1, d, b, J1);
                if (v1 == 0.0)
                    continue;
                const double de1 = e[h1] - e[p1] - e[a] - e[d];
                const int j2_min = std::max(std::abs(dj[a] - dj[p1]), std::abs(dj[c] - dj[h1])) / 2;
                const int j2_max = std::min(dj[a] + dj[p1], dj[c] + dj[h1]) / 2;
                for (int J2 = j2_min; J2 <= j2_max; ++J2)
                {
                    const double sixj2 = iphase((dj[b] - dj[p1]) / 2 + J2) * (2 * J2 + 1) *
                                         wigner_6j(dj[a], dj[c], 2 * J1, dj[h1], dj[p1], 2 * J2);
                    if (sixj2 == 0)
                        continue;
                    for (int p2 : particles)
                    {
                        for (int p3 : particles)
                        {
                            const double v2 = v_cp0(a, p1, p2, p3, J2);
                            if (v2 == 0.0)
                                continue;
                            const double v3 = v_cp0(p2, p3, c, h1, J2);
                            if (v3 == 0.0)
                                continue;
                            const double de2 = e[h1] - e[p2] - e[p3] - e[d];
                            for (int i = 0; i < NE; ++i)
                            {
                                ans[i] += sixj1 * sixj2 * v1 * v2 * v3 / ((e2b[i] + de1) * (e2b[i] + de2));
                            }
                        }
                    }
                }
            }
        }
    }
}

void MBPT::diag_2bpp_20b(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    const int j1_min = std::max(std::abs(dj[a] - dj[c]), std::abs(dj[b] - dj[d])) / 2;
    const int j1_max = std::min(dj[a] + dj[c], dj[b] + dj[d]) / 2;
    for (int J1 = j1_min; J1 <= j1_max; ++J1)
    {
        const double sixj1 = 0.5 * iphase(J) * (2 * J1 + 1) * wigner_6j(dj[b], dj[a], 2 * J, dj[c], dj[d], 2 * J1);
        if (sixj1 == 0)
            continue;
        for (int h1 : holes)
        {
            for (int p1 : particles)
            {
                const double v1 = r_cp0(p1, h1, d, b, J1);
                if (v1 == 0.0)
                    continue;
                const double de1 = e[h1] - e[p1] - e[b] - e[c];
                const int j2_min = std::max(std::abs(dj[a] - dj[h1]), std::abs(dj[c] - dj[p1])) / 2;
                const int j2_max = std::min(dj[a] + dj[h1], dj[c] + dj[p1]) / 2;
                for (int J2 = j2_min; J2 <= j2_max; ++J2)
                {
                    const double sixj2 = iphase((dj[b] - dj[h1]) / 2 + J2) * (2 * J2 + 1) *
                                         wigner_6j(dj[a], dj[c], 2 * J1, dj[p1], dj[h1], 2 * J2);
                    if (sixj2 == 0)
                        continue;
                    for (int p2 : particles)
                    {
                        for (int p3 : particles)
                        {
                            const double v2 = v_cp0(a, h1, p2, p3, J2);
                            if (v2 == 0.0)
                                continue;
                            const double v3 = v_cp0(p2, p3, c, p1, J2);
                            if (v3 == 0.0)
                                continue;
                            const double de2 = e[h1] - e[p2] - e[p3] - e[b];
                            for (int i = 0; i < NE; ++i)
                            {
                                ans[i] += sixj1 * sixj2 * v1 * v2 * v3 / ((e2b[i] + de1) * (e2b[i] + de2));
                            }
                        }
                    }
                }
            }
        }
    }
}

void MBPT::diag_2bpp_24a(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    for (int p3 : particles)
    {
        if (is_valence(p3))
            continue;
        if (!check_symmetry_1b_jptz(jorbit(c), jorbit(p3)))
            continue;
        const double v1 = v_cp0(a, b, p3, d, J);
        if (v1 == 0.0)
            continue;
        const double de1 = -e[p3] - e[d];
        for (int h : holes)
        {
            const int j_min = std::max(std::abs(dj[h] - dj[c]), std::abs(dj[h] - dj[p3])) / 2;
            const int j_max = std::min(dj[h] + dj[c], dj[h] + dj[p3]) / 2;
            for (int jpp = j_min; jpp <= j_max; ++jpp)
            {
                const double factor = 0.5 * double(2 * jpp + 1) / double(dj[c] + 1);
                for (int p1 : particles)
                {
                    for (int p2 : particles)
                    {
                        const double v2 = v_cp0(p3, h, p1, p2, jpp);
                        if (v2 == 0.0)
                            continue;
                        const double v3 = v_cp0(p1, p2, c, h, jpp);
                        if (v3 == 0.0)
                            continue;
                        const double de2 = e[h] - e[p1] - e[p2] - e[d];
                        for (int i = 0; i < NE; ++i)
                        {
                            ans[i] += factor * v1 * v2 * v3 / ((e2b[i] + de1) * (e2b[i] + de2));
                        }
                    }
                }
            }
        }
    }
}

void MBPT::diag_2bpp_24b(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.);
    for (int p3 : particles)
    {
        if (is_valence(p3))
            continue;
        if (!check_symmetry_1b_jptz(jorbit(a), jorbit(p3)))
            continue;
        const double v1 = v_cp0(p3, b, c, d, J);
        if (v1 == 0.0)
            continue;
        const double de1 = -e[p3] - e[b];
        for (int h : holes)
        {
            const int j_min = std::max(std::abs(dj[h] - dj[a]), std::abs(dj[h] - dj[p3])) / 2;
            const int j_max = std::min(dj[h] + dj[a], dj[h] + dj[p3]) / 2;
            for (int jpp = j_min; jpp <= j_max; ++jpp)
            {
                const double factor = 0.5 * double(2 * jpp + 1) / double(dj[a] + 1);
                for (int p1 : particles)
                {
                    for (int p2 : particles)
                    {
                        const double v2 = v_cp0(a, h, p1, p2, jpp);
                        if (v2 == 0.0)
                            continue;
                        const double v3 = v_cp0(p1, p2, p3, h, jpp);
                        if (v3 == 0.0)
                            continue;
                        const double de2 = e[h] - e[p1] - e[p2] - e[b];
                        for (int i = 0; i < NE; ++i)
                        {
                            ans[i] += factor * v1 * v2 * v3 / ((e2b[i] + de1) * (e2b[i] + de2));
                        }
                    }
                }
            }
        }
    }
}

void MBPT::diag_2bpp_25a(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.);
    for (int p1 : particles)
    {
        if (is_valence(p1))
            continue;
        if (!check_symmetry_1b_jptz(jorbit(p1), jorbit(c)))
            continue;
        const double v1 = v_cp0(a, b, p1, d, J);
        if (v1 == 0.0)
            continue;
        const double de1 = -e[p1] - e[d];
        for (int p2 : particles)
        {
            const int j_min = std::max(std::abs(dj[c] - dj[p2]), std::abs(dj[p1] - dj[p2])) / 2;
            const int j_max = std::min(dj[c] + dj[p2], dj[p1] + dj[p2]) / 2;
            for (int jpp = j_min; jpp <= j_max; ++jpp)
            {
                const double factor = -0.5 * double(2 * jpp + 1) / double(dj[c] + 1);
                for (int h1 : holes)
                {
                    for (int h2 : holes)
                    {
                        const double v2 = v_cp0(p1, p2, h1, h2, jpp);
                        if (v2 == 0.0)
                            continue;
                        const double v3 = v_cp0(h1, h2, c, p2, jpp);
                        if (v3 == 0.0)
                            continue;
                        const double de2 = e[h1] + e[h2] - e[p1] - e[p2] - e[c] - e[d];
                        for (int i = 0; i < NE; ++i)
                        {
                            ans[i] += factor * v1 * v2 * v3 / ((e2b[i] + de1) * (e2b[i] + de2));
                        }
                    }
                }
            }
        }
    }
}

void MBPT::diag_2bpp_25b(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.);
    for (int p1 : particles)
    {
        if (is_valence(p1))
            continue;
        if (!check_symmetry_1b_jptz(jorbit(p1), jorbit(a)))
            continue;
        const double v1 = v_cp0(p1, b, c, d, J);
        if (v1 == 0.0)
            continue;
        const double de1 = -e[p1] - e[b];
        for (int p2 : particles)
        {
            const int j_min = std::max(std::abs(dj[a] - dj[p2]), std::abs(dj[p1] - dj[p2])) / 2;
            const int j_max = std::min(dj[a] + dj[p2], dj[p1] + dj[p2]) / 2;
            for (int jpp = j_min; jpp <= j_max; ++jpp)
            {
                const double factor = -0.5 * double(2 * jpp + 1) / double(dj[a] + 1);
                for (int h1 : holes)
                {
                    for (int h2 : holes)
                    {
                        const double v2 = v_cp0(a, p2, h1, h2, jpp);
                        if (v2 == 0.0)
                            continue;
                        const double v3 = v_cp0(h1, h2, p1, p2, jpp);
                        if (v3 == 0.0)
                            continue;
                        const double de2 = e[h1] + e[h2] - e[p1] - e[p2] - e[a] - e[b];
                        for (int i = 0; i < NE; ++i)
                        {
                            ans[i] += factor * v1 * v2 * v3 / ((e2b[i] + de1) * (e2b[i] + de2));
                        }
                    }
                }
            }
        }
    }
}

void MBPT::diag_2bpp_26a(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.);
    for (int h3 : holes)
    {
        if (!check_symmetry_1b_jptz(jorbit(h3), jorbit(c)))
            continue;
        const double v1 = v_cp0(a, b, h3, d, J);
        if (v1 == 0.0)
            continue;
        const double de1 = e[h3] - e[a] - e[b] - e[c];
        for (int p : particles)
        {
            const int j_min = std::max(std::abs(dj[p] - dj[h3]), std::abs(dj[p] - dj[c])) / 2;
            const int j_max = std::min(dj[p] + dj[h3], dj[p] + dj[c]) / 2;
            for (int jhh = j_min; jhh <= j_max; ++jhh)
            {
                const double factor = 0.5 * double(2 * jhh + 1) / double(dj[c] + 1);
                for (int h1 : holes)
                {
                    for (int h2 : holes)
                    {
                        const double v2 = v_cp0(h3, p, h1, h2, jhh);
                        if (v2 == 0.0)
                            continue;
                        const double v3 = v_cp0(h1, h2, c, p, jhh);
                        if (v3 == 0.0)
                            continue;
                        const double de2 = e[h1] + e[h2] - e[p] - e[a] - e[b] - e[c];
                        for (int i = 0; i < NE; ++i)
                        {
                            ans[i] += factor * v1 * v2 * v3 / ((e2b[i] + de1) * (e2b[i] + de2));
                        }
                    }
                }
            }
        }
    }
}

void MBPT::diag_2bpp_26b(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.);
    for (int h3 : holes)
    {
        if (!check_symmetry_1b_jptz(jorbit(h3), jorbit(a)))
            continue;
        const double v1 = v_cp0(h3, b, c, d, J);
        if (v1 == 0.0)
            continue;
        const double de1 = e[h3] - e[a] - e[c] - e[d];
        for (int p : particles)
        {
            const int j_min = std::max(std::abs(dj[p] - dj[h3]), std::abs(dj[p] - dj[a])) / 2;
            const int j_max = std::min(dj[p] + dj[h3], dj[p] + dj[a]) / 2;
            for (int jhh = j_min; jhh <= j_max; ++jhh)
            {
                const double factor = 0.5 * double(2 * jhh + 1) / double(dj[a] + 1);
                for (int h1 : holes)
                {
                    for (int h2 : holes)
                    {
                        const double v2 = v_cp0(a, p, h1, h2, jhh);
                        if (v2 == 0.0)
                            continue;
                        const double v3 = v_cp0(h1, h2, h3, p, jhh);
                        if (v3 == 0.0)
                            continue;
                        const double de2 = e[h1] + e[h2] - e[p] - e[a] - e[c] - e[d];
                        for (int i = 0; i < NE; ++i)
                        {
                            ans[i] += factor * v1 * v2 * v3 / ((e2b[i] + de1) * (e2b[i] + de2));
                        }
                    }
                }
            }
        }
    }
}

void MBPT::diag_2bpp_27a(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.);
    for (int h1 : holes)
    {
        if (!check_symmetry_1b_jptz(jorbit(h1), jorbit(c)))
            continue;
        const double v1 = v_cp0(a, b, h1, d, J);
        if (v1 == 0.0)
            continue;
        const double de1 = e[h1] - e[a] - e[b] - e[c];
        for (int h2 : holes)
        {
            const int j_min = std::max(std::abs(dj[c] - dj[h2]), std::abs(dj[h1] - dj[h2])) / 2;
            const int j_max = std::min(dj[c] + dj[h2], dj[h1] + dj[h2]) / 2;
            for (int jhh = j_min; jhh <= j_max; ++jhh)
            {
                const double factor = -0.5 * double(2 * jhh + 1) / double(dj[c] + 1);
                for (int p1 : particles)
                {
                    for (int p2 : particles)
                    {
                        const double v2 = v_cp0(h1, h2, p1, p2, jhh);
                        if (v2 == 0.0)
                            continue;
                        const double v3 = v_cp0(p1, p2, c, h2, jhh);
                        if (v3 == 0.0)
                            continue;
                        const double de2 = e[h1] + e[h2] - e[p1] - e[p2] - e[a] - e[b];
                        for (int i = 0; i < NE; ++i)
                        {
                            ans[i] += factor * v1 * v2 * v3 / ((e2b[i] + de1) * (e2b[i] + de2));
                        }
                    }
                }
            }
        }
    }
}

void MBPT::diag_2bpp_27b(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.);
    for (int h1 : holes)
    {
        if (!check_symmetry_1b_jptz(jorbit(h1), jorbit(a)))
            continue;
        const double v1 = v_cp0(h1, b, c, d, J);
        if (v1 == 0.0)
            continue;
        const double de1 = e[h1] - e[a] - e[c] - e[d];
        for (int h2 : holes)
        {
            const int j_min = std::max(std::abs(dj[a] - dj[h2]), std::abs(dj[h1] - dj[h2])) / 2;
            const int j_max = std::min(dj[a] + dj[h2], dj[h1] + dj[h2]) / 2;
            for (int jhh = j_min; jhh <= j_max; ++jhh)
            {
                const double factor = -0.5 * double(2 * jhh + 1) / double(dj[a] + 1);
                for (int p1 : particles)
                {
                    for (int p2 : particles)
                    {
                        const double v2 = v_cp0(a, h2, p1, p2, jhh);
                        if (v2 == 0.0)
                            continue;
                        const double v3 = v_cp0(p1, p2, h1, h2, jhh);
                        if (v3 == 0.0)
                            continue;
                        const double de2 = e[h1] + e[h2] - e[p1] - e[p2] - e[c] - e[d];
                        for (int i = 0; i < NE; ++i)
                        {
                            ans[i] += factor * v1 * v2 * v3 / ((e2b[i] + de1) * (e2b[i] + de2));
                        }
                    }
                }
            }
        }
    }
}

} // end namespace nucleus
