#include "mbpt.hpp"

namespace nucleus
{

void MBPT::diag_2bhh_first(int a, int b, int c, int d, int J, MatEle_t &ans) const { diag_2bhh_1(a, b, c, d, J, ans); }

void MBPT::diag_2bhh_second(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    MatEle_t diag2, diag3, diag4;
    diag_2bhh_pp_ladder(a, b, c, d, J, diag2);
    diag_2bhh_hh_ladder(a, b, c, d, J, diag3);
    sum2b_abcd(a, b, c, d, J, diag4, &MBPT::diag_2bhh_core_pol);

    for (std::size_t i = 0; i < NE; ++i)
    {
        ans[i] = diag2[i] + diag3[i] + diag4[i];
    }
}

void MBPT::diag_2bhh_third(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    MatEle_t third_ladders, number_conserving, core_pol_ladders, ob_inserts, tda_rpa, screening, diag69;

    log_verbose("a = ", a, ", b = ", b, ", c = ", c, ", d = ", d, ", J = ", J);

    // 3rd ladders
    MatEle_t p4, h4, p2h2a, p2h2b;
    diag_2bhh_4p_ladder(a, b, c, d, J, p4);
    diag_2bhh_4h_ladder(a, b, c, d, J, h4);
    diag_2bhh_2p2h_ladder_a(a, b, c, d, J, p2h2a);
    diag_2bhh_2p2h_ladder_b(a, b, c, d, J, p2h2b);
    for (std::size_t i = 0; i < NE; ++i)
    {
        third_ladders[i] = p4[i] + h4[i] + p2h2a[i] + p2h2b[i];
    }
    log_verbose("third_ladders = ", third_ladders[0], ",", third_ladders[NE / 2]);
    log_verbose("p4 = ", p4[0], ",", p4[NE / 2]);
    log_verbose("h4 = ", h4[0], ",", h4[NE / 2]);
    log_verbose("p2h2a = ", p2h2a[0], ",", p2h2a[NE / 2]);
    log_verbose("p2h2b = ", p2h2b[0], ",", p2h2b[NE / 2]);

    // number conserving
    MatEle_t d4, d5, d7, d8;
    sum2b_abcd(a, b, c, d, J, d4, &MBPT::diag_2bhh_4);
    sum2b_abcd(a, b, c, d, J, d5, &MBPT::diag_2bhh_5);
    sum2b_abcd(a, b, c, d, J, d7, &MBPT::diag_2bhh_7);
    sum2b_abcd(a, b, c, d, J, d8, &MBPT::diag_2bhh_8);
    for (std::size_t i = 0; i < NE; ++i)
    {
        number_conserving[i] = d4[i] + d5[i] + d7[i] + d8[i];
    }
    log_verbose("number_conserving = ", number_conserving[0], ",", number_conserving[NE / 2]);
    log_verbose("d4 = ", d4[0], ",", d4[NE / 2]);
    log_verbose("d5 = ", d5[0], ",", d5[NE / 2]);
    log_verbose("d7 = ", d7[0], ",", d7[NE / 2]);
    log_verbose("d8 = ", d8[0], ",", d8[NE / 2]);

    MatEle_t d6a, d6b, d9a, d9b;
    sum2b_cd(a, b, c, d, J, d6a, &MBPT::diag_2bhh_6a);
    sum2b_cd(a, b, c, d, J, d9a, &MBPT::diag_2bhh_9a);
    sum2b_ab(a, b, c, d, J, d6b, &MBPT::diag_2bhh_6b);
    sum2b_ab(a, b, c, d, J, d9b, &MBPT::diag_2bhh_9b);
    for (std::size_t i = 0; i < NE; ++i)
    {
        diag69[i] = d6a[i] + d6b[i] + d9a[i] + d9b[i];
    }
    log_verbose("diag69 = ", diag69[0], ",", diag69[NE / 2]);
    log_verbose("d6a = ", d6a[0], ",", d6a[NE / 2]);
    log_verbose("d6b = ", d6b[0], ",", d6b[NE / 2]);
    log_verbose("d9a = ", d9a[0], ",", d9a[NE / 2]);
    log_verbose("d9b = ", d9b[0], ",", d9b[NE / 2]);

    // core polarization ladders
    MatEle_t d12a, d12b, d13a, d13b, d14a, d14b;
    sum2b_cd(a, b, c, d, J, d12a, &MBPT::diag_2bhh_12a);
    sum2b_cd(a, b, c, d, J, d13a, &MBPT::diag_2bhh_13a);
    sum2b_cd(a, b, c, d, J, d14a, &MBPT::diag_2bhh_14a);
    sum2b_ab(a, b, c, d, J, d12b, &MBPT::diag_2bhh_12b);
    sum2b_ab(a, b, c, d, J, d13b, &MBPT::diag_2bhh_13b);
    sum2b_ab(a, b, c, d, J, d14b, &MBPT::diag_2bhh_14b);
    for (std::size_t i = 0; i < NE; ++i)
    {
        core_pol_ladders[i] = d12a[i] + d13a[i] + d14a[i] + d12b[i] + d13b[i] + d14b[i];
    }
    log_verbose("core_pol_ladders = ", core_pol_ladders[0], ",", core_pol_ladders[NE / 2]);
    log_verbose("d12a = ", d12a[0], ",", d12a[NE / 2]);
    log_verbose("d12b = ", d12b[0], ",", d12b[NE / 2]);
    log_verbose("d13a = ", d13a[0], ",", d13a[NE / 2]);
    log_verbose("d13b = ", d13b[0], ",", d13b[NE / 2]);
    log_verbose("d14a = ", d14a[0], ",", d14a[NE / 2]);
    log_verbose("d14b = ", d14b[0], ",", d14b[NE / 2]);

    // tda rpa
    MatEle_t d15, d16a, d16b;
    sum2b_abcd(a, b, c, d, J, d15, &MBPT::diag_2bhh_15);
    sum2b_abcd(a, b, c, d, J, d16a, &MBPT::diag_2bhh_16a);
    sum2b_abcd(a, b, c, d, J, d16b, &MBPT::diag_2bhh_16b);
    for (std::size_t i = 0; i < NE; ++i)
    {
        tda_rpa[i] = d15[i] + d16a[i] + d16b[i];
    }
    log_verbose("tda_rpa = ", tda_rpa[0], ",", tda_rpa[NE / 2]);
    log_verbose("d15 = ", d15[0], ",", d15[NE / 2]);
    log_verbose("d16a = ", d16a[0], ",", d16a[NE / 2]);
    log_verbose("d16b = ", d16b[0], ",", d16b[NE / 2]);

    // screening
    MatEle_t d17a, d17b, d18a, d18b, d19a, d19b, d20a, d20b;
    sum2b_abcd(a, b, c, d, J, d17a, &MBPT::diag_2bhh_17a);
    sum2b_abcd(a, b, c, d, J, d17b, &MBPT::diag_2bhh_17b);
    sum2b_abcd(a, b, c, d, J, d18a, &MBPT::diag_2bhh_18a);
    sum2b_abcd(a, b, c, d, J, d18b, &MBPT::diag_2bhh_18b);
    sum2b_abcd(a, b, c, d, J, d19a, &MBPT::diag_2bhh_19a);
    sum2b_abcd(a, b, c, d, J, d19b, &MBPT::diag_2bhh_19b);
    sum2b_abcd(a, b, c, d, J, d20a, &MBPT::diag_2bhh_20a);
    sum2b_abcd(a, b, c, d, J, d20b, &MBPT::diag_2bhh_20b);
    for (std::size_t i = 0; i < NE; ++i)
    {
        screening[i] = d17a[i] + d17b[i] + d18a[i] + d18b[i] + d19a[i] + d19b[i] + d20a[i] + d20b[i];
    }
    log_verbose("screening = ", screening[0], ",", screening[NE / 2]);
    log_verbose("d17a = ", d17a[0], ",", d17a[NE / 2]);
    log_verbose("d17b = ", d17b[0], ",", d17b[NE / 2]);
    log_verbose("d18a = ", d18a[0], ",", d18a[NE / 2]);
    log_verbose("d18b = ", d18b[0], ",", d18b[NE / 2]);
    log_verbose("d19a = ", d19a[0], ",", d19a[NE / 2]);
    log_verbose("d19b = ", d19b[0], ",", d19b[NE / 2]);
    log_verbose("d20a = ", d20a[0], ",", d20a[NE / 2]);
    log_verbose("d20b = ", d20b[0], ",", d20b[NE / 2]);

    // one-body inserts
    MatEle_t d24a, d25a, d26a, d27a, d24b, d25b, d26b, d27b;
    sum2b_cd(a, b, c, d, J, d24a, &MBPT::diag_2bhh_24a);
    sum2b_cd(a, b, c, d, J, d25a, &MBPT::diag_2bhh_25a);
    sum2b_cd(a, b, c, d, J, d26a, &MBPT::diag_2bhh_26a);
    sum2b_cd(a, b, c, d, J, d27a, &MBPT::diag_2bhh_27a);
    sum2b_ab(a, b, c, d, J, d24b, &MBPT::diag_2bhh_24b);
    sum2b_ab(a, b, c, d, J, d25b, &MBPT::diag_2bhh_25b);
    sum2b_ab(a, b, c, d, J, d26b, &MBPT::diag_2bhh_26b);
    sum2b_ab(a, b, c, d, J, d27b, &MBPT::diag_2bhh_27b);
    for (std::size_t i = 0; i < NE; ++i)
    {
        ob_inserts[i] = d24a[i] + d25a[i] + d26a[i] + d27a[i] + d24b[i] + d25b[i] + d26b[i] + d27b[i];
    }
    log_verbose("ob_inserts = ", ob_inserts[0], ",", ob_inserts[NE / 2]);
    log_verbose("d24a = ", d24a[0], ",", d24a[NE / 2]);
    log_verbose("d24b = ", d24b[0], ",", d24b[NE / 2]);
    log_verbose("d25a = ", d25a[0], ",", d25a[NE / 2]);
    log_verbose("d25b = ", d25b[0], ",", d25b[NE / 2]);
    log_verbose("d26a = ", d26a[0], ",", d26a[NE / 2]);
    log_verbose("d26b = ", d26b[0], ",", d26b[NE / 2]);
    log_verbose("d27a = ", d27a[0], ",", d27a[NE / 2]);
    log_verbose("d27b = ", d27b[0], ",", d27b[NE / 2]);

    for (std::size_t i = 0; i < NE; ++i)
    {
        ans[i] = third_ladders[i] + number_conserving[i] + core_pol_ladders[i] + ob_inserts[i] + tda_rpa[i] +
                 screening[i] + diag69[i];
    }
}

void MBPT::diag_2bhh_1(int a, int b, int c, int d, int J, MatEle_t &ans) const { ans.fill(v_cp0(a, b, c, d, J)); }

void MBPT::diag_2bhh_hh_ladder(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    for (int h1 : holes)
    {
        for (int h2 : holes)
        {
            if (is_valence(h1) && is_valence(h1))
                continue;
            if (!can_couple(dj[h1], dj[h2], 2 * J))
                continue;
            const double v1 = v_cp0(a, b, h1, h2, J);
            if (v1 == 0.0)
                continue;
            const double v2 = v_cp0(h1, h2, c, d, J);
            if (v2 == 0.0)
                continue;
            const double de = e[h1] + e[h2];
            for (int i = 0; i < NE; ++i)
            {
                ans[i] += 0.5 * v1 * v2 / (e2b[i] + de);
            }
        }
    }
}

void MBPT::diag_2bhh_pp_ladder(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    for (int p1 : particles)
    {
        for (int p2 : particles)
        {
            if (!can_couple(dj[p1], dj[p2], 2 * J))
                continue;
            const double v1 = v_cp0(a, b, p1, p2, J);
            if (v1 == 0.0)
                continue;
            const double v2 = v_cp0(p1, p2, c, d, J);
            if (v2 == 0.0)
                continue;
            const double de = e[a] + e[b] + e[c] + e[d] - e[p1] - e[p2];
            for (int i = 0; i < NE; ++i)
            {
                ans[i] += 0.5 * v1 * v2 / (e2b[i] + de);
            }
        }
    }
}

void MBPT::diag_2bhh_core_pol(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    const int phase = iphase((dj[a] + dj[b]) / 2 - J);
    const int j_min = std::max(std::abs(dj[a] - dj[c]), std::abs(dj[b] - dj[d])) / 2;
    const int j_max = std::min(dj[a] + dj[c], dj[b] + dj[d]);
    for (int jph = j_min; jph <= j_max; ++jph)
    {
        const double sixj = wigner_6j(dj[b], dj[a], 2 * J, dj[c], dj[d], 2 * jph);
        if (sixj == 0)
            continue;
        const double factor = phase * (2 * jph + 1) * sixj;
        for (int h : holes)
        {
            for (int p : particles)
            {
                if (!can_couple(dj[h], dj[p], 2 * jph))
                    continue;
                const double v1 = r_cp0(a, c, h, p, jph);
                if (v1 == 0.0)
                    continue;
                const double v2 = r_cp0(h, p, d, b, jph);
                if (v2 == 0.0)
                    continue;
                const double de = e[b] + e[c] + e[h] - e[p];
                for (int i = 0; i < NE; ++i)
                {
                    ans[i] += factor * v1 * v2 / (e2b[i] + de);
                }
            }
        }
    }
}

void MBPT::diag_2bhh_4h_ladder(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    for (int h1 : holes)
    {
        for (int h2 : holes)
        {
            if (is_valence(h1) && is_valence(h2))
                continue;
            const double v1 = v_cp0(a, b, h1, h2, J);
            if (v1 == 0.0)
                continue;
            const double de1 = e[h1] + e[h2];
            for (int h3 : holes)
            {
                for (int h4 : holes)
                {
                    if (is_valence(h3) && is_valence(h4))
                        continue;
                    const double v2 = v_cp0(h1, h2, h3, h4, J);
                    if (v2 == 0.0)
                        continue;
                    const double v3 = v_cp0(h3, h4, c, d, J);
                    if (v3 == 0.0)
                        continue;
                    const double de2 = e[h3] + e[h4];
                    for (int i = 0; i < NE; ++i)
                    {
                        ans[i] += 0.25 * v1 * v2 * v3 / ((e2b[i] + de1) * (e2b[i] + de2));
                    }
                }
            }
        }
    }
}

void MBPT::diag_2bhh_4p_ladder(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.);
    for (int p1 : particles)
    {
        for (int p2 : particles)
        {
            const double v1 = v_cp0(a, b, p1, p2, J);
            if (v1 == 0.0)
                continue;
            const double de1 = e[a] + e[b] + e[c] + e[d] - e[p1] - e[p2];
            for (int p3 : particles)
            {
                for (int p4 : particles)
                {
                    const double v2 = v_cp0(p1, p2, p3, p4, J);
                    if (v2 == 0.0)
                        continue;
                    const double v3 = v_cp0(p3, p4, c, d, J);
                    if (v3 == 0.0)
                        continue;
                    const double de2 = e[a] + e[b] + e[c] + e[d] - e[p3] - e[p4];
                    for (int i = 0; i < NE; ++i)
                    {
                        ans[i] += 0.25 * v1 * v2 * v3 / ((e2b[i] + de1) * (e2b[i] + de2));
                    }
                }
            }
        }
    }
}

void MBPT::diag_2bhh_2p2h_ladder_a(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.);
    for (int h1 : holes)
    {
        for (int h2 : holes)
        {
            const double v1_23 = v_cp0(a, b, h1, h2, J);
            if (v1_23 == 0.0)
                continue;
            const double v1_11 = (is_valence(h1) && is_valence(h2)) ? 0.0 : v1_23;
            const double de1_11 = e[h1] + e[h2];
            for (int p1 : particles)
            {
                for (int p2 : particles)
                {
                    const double v2 = v_cp0(h1, h2, p1, p2, J);
                    if (v2 == 0.0)
                        continue;
                    const double v3 = v_cp0(p1, p2, c, d, J);
                    if (v3 == 0.0)
                        continue;
                    const double de1_23 = e[a] + e[b] + e[c] + e[d] - e[p1] - e[p2];
                    const double de2 = e[h1] + e[h2] + e[c] + e[d] - e[p1] - e[p2];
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

void MBPT::diag_2bhh_2p2h_ladder_b(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.);
    for (int h1 : holes)
    {
        for (int h2 : holes)
        {
            const double v1_23 = v_cp0(h1, h2, c, d, J);
            if (v1_23 == 0.0)
                continue;
            const double v1_11 = (is_valence(h1) && is_valence(h2)) ? 0.0 : v1_23;
            const double de1_11 = e[h1] + e[h2];
            for (int p1 : particles)
            {
                for (int p2 : particles)
                {
                    const double v2 = v_cp0(a, b, p1, p2, J);
                    if (v2 == 0.0)
                        continue;
                    const double v3 = v_cp0(p1, p2, h1, h2, J);
                    if (v3 == 0.0)
                        continue;
                    const double de1_23 = e[a] + e[b] + e[c] + e[d] - e[p1] - e[p2];
                    const double de2 = e[a] + e[b] + e[h1] + e[h2] - e[p1] - e[p2];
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

void MBPT::diag_2bhh_4(int a, int b, int c, int d, int J, MatEle_t &ans) const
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
                            const double de1 = e[h1] + e[h2] + e[d] - e[p];
                            const double de2 = e[h1] + e[h3] + e[b] - e[p];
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

void MBPT::diag_2bhh_5(int a, int b, int c, int d, int J, MatEle_t &ans) const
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
                            const double de1 = e[h1] + e[h2] + e[d] - e[p1];
                            const double de2 = e[h1] + e[h2] + e[b] - e[p2];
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

void MBPT::diag_2bhh_7(int a, int b, int c, int d, int J, MatEle_t &ans) const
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
                            const double de1 = e[a] + e[c] + e[h1] + e[b] - e[p1] - e[p2];
                            const double de2 = e[a] + e[c] + e[h2] + e[d] - e[p1] - e[p2];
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

void MBPT::diag_2bhh_8(int a, int b, int c, int d, int J, MatEle_t &ans) const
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
                            const double de1 = e[a] + e[c] + e[h] + e[b] - e[p1] - e[p2];
                            const double de2 = e[a] + e[c] + e[h] + e[d] - e[p1] - e[p3];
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

void MBPT::diag_2bhh_6a(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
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
                        const double v2 = v_cp0(h1, h2, p1, p2, jhh);
                        if (v2 == 0.0)
                            continue;
                        const double v3 = v_cp0(p1, c, h1, h2, jhh);
                        if (v3 == 0.0)
                            continue;
                        const double de1 = e[a] + e[b] + e[h1] + e[h2] - e[p1] - e[p2];
                        const double de2 = e[d] + e[h1] + e[h2] - e[p1];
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

void MBPT::diag_2bhh_6b(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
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
                        const double v2 = v_cp0(h1, h2, p1, a, jhh);
                        if (v2 == 0.0)
                            continue;
                        const double v3 = v_cp0(p1, p2, h1, h2, jhh);
                        if (v3 == 0.0)
                            continue;
                        const double de1 = e[b] + e[h1] + e[h2] - e[p1];
                        const double de2 = e[c] + e[d] + e[h1] + e[h2] - e[p1] - e[p2];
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

void MBPT::diag_2bhh_9a(int a, int b, int c, int d, int J, MatEle_t &ans) const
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
                        const double de1 = e[h1] + e[a] + e[b] + e[c] - e[p1] - e[p2];
                        const double de2 = e[h1] + e[h2] + e[c] + e[d] - e[p1] - e[p2];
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

void MBPT::diag_2bhh_9b(int a, int b, int c, int d, int J, MatEle_t &ans) const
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
                        const double de1 = e[h1] + e[a] + e[c] + e[d] - e[p1] - e[p2];
                        const double de2 = e[h1] + e[h2] + e[a] + e[b] - e[p1] - e[p2];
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

void MBPT::diag_2bhh_12a(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    for (int h1 : holes)
    {
        for (int h2 : holes)
        {
            if (is_valence(h1) && is_valence(h2))
                continue;
            const double v1 = v_cp0(a, b, h1, h2, J);
            if (v1 == 0.0)
                continue;
            const double de1 = e[h1] + e[h2];
            const int j_min = std::max(std::abs(dj[c] - dj[h1]), std::abs(dj[d] - dj[h2])) / 2;
            const int j_max = std::min(dj[c] + dj[h1], dj[d] + dj[h2]) / 2;
            for (int jph = j_min; jph <= j_max; ++jph)
            {
                const double sixj = iphase((dj[h1] + dj[h2]) / 2 - J) * (2 * jph + 1) *
                                    wigner_6j(dj[h2], dj[h1], 2 * J, dj[c], dj[d], 2 * jph);
                if (sixj == 0)
                    continue;
                for (int p1 : particles)
                {
                    for (int h3 : holes)
                    {
                        const double v2 = r_cp0(h1, c, p1, h3, jph);
                        if (v2 == 0.0)
                            continue;
                        const double v3 = r_cp0(p1, h3, d, h2, jph);
                        if (v3 == 0.0)
                            continue;
                        const double de2 = e[h1] + e[h3] + e[d] - e[p1];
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

void MBPT::diag_2bhh_12b(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    const int phase = iphase((dj[a] + dj[b]) / 2 - J);
    for (int h1 : holes)
    {
        for (int h2 : holes)
        {
            if (is_valence(h1) && is_valence(h2))
                continue;
            const double v1 = v_cp0(h1, h2, c, d, J);
            if (v1 == 0.0)
                continue;
            const double de1 = e[h1] + e[h2];
            const int j_min = std::max(std::abs(dj[a] - dj[h1]), std::abs(dj[b] - dj[h2])) / 2;
            const int j_max = std::min(dj[a] + dj[h1], dj[b] + dj[h2]) / 2;
            for (int jph = j_min; jph <= j_max; ++jph)
            {
                const double sixj = phase * (2 * jph + 1) * wigner_6j(dj[b], dj[a], 2 * J, dj[h1], dj[h2], 2 * jph);
                if (sixj == 0)
                    continue;
                for (int p1 : particles)
                {
                    for (int h3 : holes)
                    {
                        const double v2 = r_cp0(a, h1, h3, p1, jph);
                        if (v2 == 0.0)
                            continue;
                        const double v3 = r_cp0(h3, p1, h2, b, jph);
                        if (v3 == 0.0)
                            continue;
                        const double de2 = e[h1] + e[h3] + e[b] - e[p1];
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

void MBPT::diag_2bhh_13a(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    for (int h1 : holes)
    {
        for (int p1 : particles)
        {
            const double v1 = v_cp0(a, b, p1, h1, J);
            if (v1 == 0.0)
                continue;
            const int j_min = std::max(std::abs(dj[c] - dj[p1]), std::abs(dj[d] - dj[h1])) / 2;
            const int j_max = std::min(dj[c] + dj[p1], dj[d] + dj[h1]) / 2;
            for (int jph = j_min; jph <= j_max; ++jph)
            {
                const double sixj = iphase((dj[p1] - dj[h1]) / 2 + J) * (2 * jph + 1) *
                                    wigner_6j(dj[h1], dj[p1], 2 * J, dj[c], dj[d], 2 * jph);
                if (sixj == 0)
                    continue;
                for (int h2 : holes)
                {
                    for (int p2 : particles)
                    {
                        const double v2 = r_cp0(p1, c, h2, p2, jph);
                        if (v2 == 0.0)
                            continue;
                        const double v3 = r_cp0(h2, p2, d, h1, jph);
                        if (v3 == 0.0)
                            continue;
                        const double de1 = e[a] + e[b] + e[c] + e[h2] - e[p1] - e[p2];
                        const double de2 = e[c] + e[h1] + e[h2] - e[p2];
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

void MBPT::diag_2bhh_13b(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    const int phase = iphase((dj[a] - dj[b]) / 2 + J);
    for (int h1 : holes)
    {
        for (int p1 : particles)
        {
            const double v1 = v_cp0(p1, h1, c, d, J);
            if (v1 == 0.0)
                continue;
            const int j_min = std::max(std::abs(dj[a] - dj[p1]), std::abs(dj[b] - dj[h1])) / 2;
            const int j_max = std::min(dj[a] + dj[p1], dj[b] + dj[h1]) / 2;
            for (int jph = j_min; jph <= j_max; ++jph)
            {
                const double sixj = phase * (2 * jph + 1) * wigner_6j(dj[b], dj[a], 2 * J, dj[p1], dj[h1], 2 * jph);
                if (sixj == 0)
                    continue;
                for (int h2 : holes)
                {
                    for (int p2 : particles)
                    {
                        const double v2 = r_cp0(a, p1, p2, h2, jph);
                        if (v2 == 0.0)
                            continue;
                        const double v3 = r_cp0(p2, h2, h1, b, jph);
                        if (v3 == 0.0)
                            continue;
                        const double de1 = e[a] + e[c] + e[d] + e[h2] - e[p1] - e[p2];
                        const double de2 = e[a] + e[h1] + e[h2] - e[p2];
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

void MBPT::diag_2bhh_14a(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    for (int p2 : particles)
    {
        for (int p3 : particles)
        {
            const double v1 = v_cp0(a, b, p2, p3, J);
            if (v1 == 0.0)
                continue;
            const double de1 = e[a] + e[b] + e[c] + e[d] - e[p2] - e[p3];
            const int j_min = std::max(std::abs(dj[c] - dj[p3]), std::abs(dj[d] - dj[p2])) / 2;
            const int j_max = std::min(dj[c] + dj[p3], dj[d] + dj[p2]) / 2;
            for (int jph = j_min; jph <= j_max; ++jph)
            {
                const double sixj = (2 * jph + 1) * wigner_6j(dj[p2], dj[p3], 2 * J, dj[c], dj[d], 2 * jph);
                if (sixj == 0)
                    continue;
                for (int h1 : holes)
                {
                    for (int p1 : particles)
                    {
                        const double v2 = r_cp0(p3, c, p1, h1, jph);
                        if (v2 == 0.0)
                            continue;
                        const double v3 = r_cp0(p1, h1, d, p2, jph);
                        if (v3 == 0.0)
                            continue;
                        const double de2 = e[a] + e[b] + e[d] + e[h1] - e[p1] - e[p2];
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

void MBPT::diag_2bhh_14b(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    for (int p2 : particles)
    {
        for (int p3 : particles)
        {
            const double v1 = v_cp0(p2, p3, c, d, J);
            if (v1 == 0.0)
                continue;
            const double de1 = e[a] + e[b] + e[c] + e[d] - e[p2] - e[p3];
            const int j_min = std::max(std::abs(dj[a] - dj[p3]), std::abs(dj[b] - dj[p2])) / 2;
            const int j_max = std::min(dj[a] + dj[p3], dj[b] + dj[p2]) / 2;
            for (int jph = j_min; jph <= j_max; ++jph)
            {
                const double sixj = (2 * jph + 1) * wigner_6j(dj[a], dj[b], 2 * J, dj[p2], dj[p3], 2 * jph);
                if (sixj == 0)
                    continue;
                for (int h1 : holes)
                {
                    for (int p1 : particles)
                    {
                        const double v2 = r_cp0(p3, a, h1, p1, jph);
                        if (v2 == 0.0)
                            continue;
                        const double v3 = r_cp0(h1, p1, b, p2, jph);
                        if (v3 == 0.0)
                            continue;
                        const double de2 = e[a] + e[c] + e[d] + e[h1] - e[p1] - e[p3];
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

void MBPT::diag_2bhh_15(int a, int b, int c, int d, int J, MatEle_t &ans) const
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
                const double de1 = e[b] + e[c] + e[h1] - e[p1];
                for (int h2 : holes)
                {
                    for (int p2 : particles)
                    {
                        const double v2 = r_cp0(h1, p1, h2, p2, jph);
                        if (v2 == 0.0)
                            continue;
                        const double v3 = r_cp0(h2, p2, d, b, jph);
                        if (v3 == 0.0)
                            continue;
                        const double de2 = e[b] + e[c] + e[h2] - e[p2];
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

void MBPT::diag_2bhh_16a(int a, int b, int c, int d, int J, MatEle_t &ans) const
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
                const double de1 = e[b] + e[c] + e[h1] - e[p1];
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
                        const double de2 = e[c] + e[d] + e[h1] + e[h2] - e[p1] - e[p2];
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

void MBPT::diag_2bhh_16b(int a, int b, int c, int d, int J, MatEle_t &ans) const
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
                const double de1 = e[a] + e[d] + e[h1] - e[p1];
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
                        const double de2 = e[a] + e[b] + e[h1] + e[h2] - e[p1] - e[p2];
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

void MBPT::diag_2bhh_17a(int a, int b, int c, int d, int J, MatEle_t &ans) const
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
                const double de1 = e[a] + e[d] + e[h1] - e[p1];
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
                            const double de2 = e[d] + e[h1] + e[h2] - e[p2];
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

void MBPT::diag_2bhh_17b(int a, int b, int c, int d, int J, MatEle_t &ans) const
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
                const double de1 = e[b] + e[c] + e[h1] - e[p1];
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
                            const double de2 = e[b] + e[h1] + e[h2] - e[p2];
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

void MBPT::diag_2bhh_18a(int a, int b, int c, int d, int J, MatEle_t &ans) const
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
                const double de1 = e[a] + e[d] + e[h1] - e[p1];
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
                            const double de2 = e[a] + e[c] + e[d] + e[h2] - e[p1] - e[p2];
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

void MBPT::diag_2bhh_18b(int a, int b, int c, int d, int J, MatEle_t &ans) const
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
                const double de1 = e[b] + e[c] + e[h1] - e[p1];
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
                            const double de2 = e[a] + e[b] + e[c] + e[h2] - e[p1] - e[p2];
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

void MBPT::diag_2bhh_19a(int a, int b, int c, int d, int J, MatEle_t &ans) const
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
                const double de1 = e[a] + e[d] + e[h1] - e[p1];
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
                            const double de2 = e[a] + e[c] + e[d] + e[h1] - e[p2] - e[p3];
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

void MBPT::diag_2bhh_19b(int a, int b, int c, int d, int J, MatEle_t &ans) const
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
                const double de1 = e[b] + e[c] + e[h1] - e[p1];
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
                            const double de2 = e[a] + e[b] + e[c] + e[h1] - e[p2] - e[p3];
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

void MBPT::diag_2bhh_20a(int a, int b, int c, int d, int J, MatEle_t &ans) const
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
                const double de1 = e[a] + e[d] + e[h1] - e[p1];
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
                            const double de2 = e[d] + e[h2] + e[h3] - e[p1];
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

void MBPT::diag_2bhh_20b(int a, int b, int c, int d, int J, MatEle_t &ans) const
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
                const double de1 = e[b] + e[c] + e[h1] - e[p1];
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
                            const double de2 = e[b] + e[h2] + e[h3] - e[p1];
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

void MBPT::diag_2bhh_24a(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.);
    for (int h3 : holes)
    {
        if (is_valence(h3))
            continue;
        if (!check_symmetry_1b_jptz(jorbit(h3), jorbit(c)))
            continue;
        const double v1 = v_cp0(a, b, h3, d, J);
        if (v1 == 0.0)
            continue;
        const double de1 = e[h3] + e[d];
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
                        const double de2 = e[h1] + e[h2] + e[d] - e[p];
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

void MBPT::diag_2bhh_24b(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.);
    for (int h3 : holes)
    {
        if (is_valence(h3))
            continue;
        if (!check_symmetry_1b_jptz(jorbit(h3), jorbit(a)))
            continue;
        const double v1 = v_cp0(h3, b, c, d, J);
        if (v1 == 0.0)
            continue;
        const double de1 = e[h3] + e[b];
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
                        const double de2 = e[h1] + e[h2] + e[b] - e[p];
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

void MBPT::diag_2bhh_25a(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.);
    for (int h1 : holes)
    {
        if (is_valence(h1))
            continue;
        if (!check_symmetry_1b_jptz(jorbit(h1), jorbit(c)))
            continue;
        const double v1 = v_cp0(a, b, h1, d, J);
        if (v1 == 0.0)
            continue;
        const double de1 = e[h1] + e[d];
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
                        const double de2 = e[c] + e[d] + e[h1] + e[h2] - e[p1] - e[p2];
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

void MBPT::diag_2bhh_25b(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.);
    for (int h1 : holes)
    {
        if (is_valence(h1))
            continue;
        if (!check_symmetry_1b_jptz(jorbit(h1), jorbit(a)))
            continue;
        const double v1 = v_cp0(h1, b, c, d, J);
        if (v1 == 0.0)
            continue;
        const double de1 = e[h1] + e[b];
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
                        const double de2 = e[a] + e[b] + e[h1] + e[h2] - e[p1] - e[p2];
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

void MBPT::diag_2bhh_26a(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    for (int p3 : particles)
    {
        if (!check_symmetry_1b_jptz(jorbit(c), jorbit(p3)))
            continue;
        const double v1 = v_cp0(a, b, p3, d, J);
        if (v1 == 0.0)
            continue;
        const double de1 = e[a] + e[b] + e[c] - e[p3];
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
                        const double de2 = e[a] + e[b] + e[c] + e[h] - e[p1] - e[p2];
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

void MBPT::diag_2bhh_26b(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.);
    for (int p3 : particles)
    {
        if (!check_symmetry_1b_jptz(jorbit(a), jorbit(p3)))
            continue;
        const double v1 = v_cp0(p3, b, c, d, J);
        if (v1 == 0.0)
            continue;
        const double de1 = e[a] + e[c] + e[d] - e[p3];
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
                        const double de2 = e[a] + e[c] + e[d] + e[h] - e[p1] - e[p2];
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

void MBPT::diag_2bhh_27a(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.);
    for (int p1 : particles)
    {
        if (!check_symmetry_1b_jptz(jorbit(p1), jorbit(c)))
            continue;
        const double v1 = v_cp0(a, b, p1, d, J);
        if (v1 == 0.0)
            continue;
        const double de1 = e[a] + e[b] + e[c] - e[p1];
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
                        const double de2 = e[a] + e[b] + e[h1] + e[h2] - e[p1] - e[p2];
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

void MBPT::diag_2bhh_27b(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.);
    for (int p1 : particles)
    {
        if (!check_symmetry_1b_jptz(jorbit(p1), jorbit(a)))
            continue;
        const double v1 = v_cp0(p1, b, c, d, J);
        if (v1 == 0.0)
            continue;
        const double de1 = e[a] + e[c] + e[d] - e[p1];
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
                        const double de2 = e[c] + e[d] + e[h1] + e[h2] - e[p1] - e[p2];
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