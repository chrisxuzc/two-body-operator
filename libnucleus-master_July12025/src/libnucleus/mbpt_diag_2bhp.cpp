#include "mbpt.hpp"

namespace nucleus
{

void MBPT::diag_2bhp_first(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    int phase = 1;
    if (is_particle(a) && is_hole(b))
    {
        std::swap(a, b);
        phase *= iphase((dj[a] + dj[b]) / 2 - J + 1);
    }
    if (is_particle(c) && is_hole(d))
    {
        std::swap(c, d);
        phase *= iphase((dj[c] + dj[d]) / 2 - J + 1);
    }
    d2_hp_1(a, b, c, d, J, ans);
    for (int i = 0; i < NE; ++i)
    {
        ans[i] *= phase;
    }
}

void MBPT::diag_2bhp_second(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    log_verbose("a = ", a, ", b = ", b, ", c = ", c, ", d = ", d, ", J = ", J);
    int phase = 1;
    if (is_particle(a) && is_hole(b))
    {
        std::swap(a, b);
        phase *= iphase((dj[a] + dj[b]) / 2 - J + 1);
    }
    if (is_particle(c) && is_hole(d))
    {
        std::swap(c, d);
        phase *= iphase((dj[c] + dj[d]) / 2 - J + 1);
    }
    MatEle_t dp, dh, dcp1, dcp2, dcp3, dcp4;
    d2_hp_pp_ladder(a, b, c, d, J, dp);
    d2_hp_hh_ladder(a, b, c, d, J, dh);
    d2_hp_core_pol_1(a, b, c, d, J, dcp1);
    d2_hp_core_pol_2(a, b, c, d, J, dcp2);
    d2_hp_core_pol_3(a, b, c, d, J, dcp3);
    d2_hp_core_pol_4(a, b, c, d, J, dcp4);
    for (std::size_t i = 0; i < NE; ++i)
    {
        ans[i] = dp[i] + dh[i] + dcp1[i] + dcp2[i] + dcp3[i] + dcp4[i];
        ans[i] *= phase;
    }
    log_verbose("second = ", ans[0], ",", ans[NE / 2]);
}

void MBPT::diag_2bhp_third(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    log_verbose("a = ", a, ", b = ", b, ", c = ", c, ", d = ", d, ", J = ", J);
    int phase = 1;
    if (is_particle(a) && is_hole(b))
    {
        std::swap(a, b);
        phase *= iphase((dj[a] + dj[b]) / 2 - J + 1);
    }
    if (is_particle(c) && is_hole(d))
    {
        std::swap(c, d);
        phase *= iphase((dj[c] + dj[d]) / 2 - J + 1);
    }
    std::vector<fn_diag_2b> third_ladders_diags = {
        &MBPT::d2_hp_10, &MBPT::d2_hp_22, &MBPT::d2_hp_11a, &MBPT::d2_hp_11b, &MBPT::d2_hp_23a, &MBPT::d2_hp_23b,
    };
    std::vector<fn_diag_2b> number_conserving_diags = {
        &MBPT::d2_hp_4_1, &MBPT::d2_hp_4_2, &MBPT::d2_hp_4_3, &MBPT::d2_hp_4_4, &MBPT::d2_hp_5_1, &MBPT::d2_hp_5_2,
        &MBPT::d2_hp_5_3, &MBPT::d2_hp_5_4, &MBPT::d2_hp_7_1, &MBPT::d2_hp_7_2, &MBPT::d2_hp_7_3, &MBPT::d2_hp_7_4,
        &MBPT::d2_hp_8_1, &MBPT::d2_hp_8_2, &MBPT::d2_hp_8_3, &MBPT::d2_hp_8_4,
    };
    std::vector<fn_diag_2b> diag69_diags = {
        &MBPT::d2_hp_6a_1, &MBPT::d2_hp_6a_2, &MBPT::d2_hp_6b_1, &MBPT::d2_hp_6b_2,
        &MBPT::d2_hp_9a_1, &MBPT::d2_hp_9a_2, &MBPT::d2_hp_9b_1, &MBPT::d2_hp_9b_2,
    };
    std::vector<fn_diag_2b> core_pol_ladders_diags = {
        &MBPT::d2_hp_12a_1, &MBPT::d2_hp_12a_2, &MBPT::d2_hp_12b_1, &MBPT::d2_hp_12b_2,
        &MBPT::d2_hp_13a_1, &MBPT::d2_hp_13a_2, &MBPT::d2_hp_13b_1, &MBPT::d2_hp_13b_2,
        &MBPT::d2_hp_14a_1, &MBPT::d2_hp_14a_2, &MBPT::d2_hp_14b_1, &MBPT::d2_hp_14b_2,
    };
    std::vector<fn_diag_2b> ob_inserts_diags = {
        &MBPT::d2_hp_24a_1, &MBPT::d2_hp_24a_2, &MBPT::d2_hp_24b_1, &MBPT::d2_hp_24b_2,
        &MBPT::d2_hp_25a_1, &MBPT::d2_hp_25a_2, &MBPT::d2_hp_25b_1, &MBPT::d2_hp_25b_2,
        &MBPT::d2_hp_26a_1, &MBPT::d2_hp_26a_2, &MBPT::d2_hp_26b_1, &MBPT::d2_hp_26b_2,
        &MBPT::d2_hp_27a_1, &MBPT::d2_hp_27a_2, &MBPT::d2_hp_27b_1, &MBPT::d2_hp_27b_2,
    };
    std::vector<fn_diag_2b> tda_rpa_diags = {
        &MBPT::d2_hp_15_1,  &MBPT::d2_hp_15_2,  &MBPT::d2_hp_15_3,  &MBPT::d2_hp_15_4,
        &MBPT::d2_hp_16a_1, &MBPT::d2_hp_16a_2, &MBPT::d2_hp_16a_3, &MBPT::d2_hp_16a_4,
        &MBPT::d2_hp_16b_1, &MBPT::d2_hp_16b_2, &MBPT::d2_hp_16b_3, &MBPT::d2_hp_16b_4,
    };
    std::vector<fn_diag_2b> screening_diags = {
        &MBPT::d2_hp_17a_1, &MBPT::d2_hp_17a_2, &MBPT::d2_hp_17a_3, &MBPT::d2_hp_17a_4, &MBPT::d2_hp_17b_1,
        &MBPT::d2_hp_17b_2, &MBPT::d2_hp_17b_3, &MBPT::d2_hp_17b_4, &MBPT::d2_hp_18a_1, &MBPT::d2_hp_18a_2,
        &MBPT::d2_hp_18a_3, &MBPT::d2_hp_18a_4, &MBPT::d2_hp_18b_1, &MBPT::d2_hp_18b_2, &MBPT::d2_hp_18b_3,
        &MBPT::d2_hp_18b_4, &MBPT::d2_hp_19a_1, &MBPT::d2_hp_19a_2, &MBPT::d2_hp_19a_3, &MBPT::d2_hp_19a_4,
        &MBPT::d2_hp_19b_1, &MBPT::d2_hp_19b_2, &MBPT::d2_hp_19b_3, &MBPT::d2_hp_19b_4, &MBPT::d2_hp_20a_1,
        &MBPT::d2_hp_20a_2, &MBPT::d2_hp_20a_3, &MBPT::d2_hp_20a_4, &MBPT::d2_hp_20b_1, &MBPT::d2_hp_20b_2,
        &MBPT::d2_hp_20b_3, &MBPT::d2_hp_20b_4,
    };

    auto sum_diagrams = [this, a, b, c, d, J](const std::vector<fn_diag_2b> diags, MatEle_t &ans)
    {
        for (auto &diag : diags)
        {
            MatEle_t temp;
            (this->*diag)(a, b, c, d, J, temp);
            for (std::size_t i = 0; i < NE; ++i)
            {
                ans[i] += temp[i];
            }
        }
    };
    ans.fill(0.0);
    sum_diagrams(third_ladders_diags, ans);
    sum_diagrams(number_conserving_diags, ans);
    sum_diagrams(diag69_diags, ans);
    sum_diagrams(core_pol_ladders_diags, ans);
    sum_diagrams(ob_inserts_diags, ans);
    sum_diagrams(tda_rpa_diags, ans);
    sum_diagrams(screening_diags, ans);
    for (std::size_t i = 0; i < NE; ++i)
    {
        ans[i] *= phase;
    }
    log_verbose("third = ", ans[0], ",", ans[NE / 2]);
}

void MBPT::d2_hp_1(int a, int b, int c, int d, int J, MatEle_t &ans) const { ans.fill(-t_cp0(a, b, c, d, J)); }

void MBPT::d2_hp_pp_ladder(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    const int jmin = std::max(std::abs(dj[a] - dj[d]), std::abs(dj[b] - dj[c])) / 2;
    const int jmax = std::min(dj[a] + dj[d], dj[b] + dj[c]) / 2;
    for (int Jp = jmin; Jp <= jmax; ++Jp)
    {
        const double sixj = wigner_6j(dj[a], dj[b], 2 * J, dj[c], dj[d], 2 * Jp);
        if (sixj == 0)
            continue;
        const double factor = -0.5 * (2 * Jp + 1) * sixj;
        for (int p1 : particles)
        {
            for (int p2 : particles)
            {
                if (!can_couple(dj[p1], dj[p2], 2 * Jp))
                    continue;
                const double v1 = v_cp0(a, d, p1, p2, Jp);
                if (v1 == 0.0)
                    continue;
                const double v2 = v_cp0(p1, p2, c, b, Jp);
                if (v2 == 0.0)
                    continue;
                const double de = e[a] + e[c] - e[p1] - e[p2];
                for (int i = 0; i < NE; ++i)
                {
                    ans[i] += factor * v1 * v2 / (e2b[i] + de);
                }
            }
        }
    }
}

void MBPT::d2_hp_hh_ladder(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    const int jmin = std::max(std::abs(dj[a] - dj[d]), std::abs(dj[b] - dj[c])) / 2;
    const int jmax = std::min(dj[a] + dj[d], dj[b] + dj[c]) / 2;
    for (int Jh = jmin; Jh <= jmax; ++Jh)
    {
        const double sixj = wigner_6j(dj[a], dj[b], 2 * J, dj[c], dj[d], 2 * Jh);
        if (sixj == 0)
            continue;
        const double factor = -0.5 * (2 * Jh + 1) * sixj;
        for (int h1 : holes)
        {
            for (int h2 : holes)
            {
                if (!can_couple(dj[h1], dj[h2], 2 * Jh))
                    continue;
                const double v1 = v_cp0(a, d, h1, h2, Jh);
                if (v1 == 0.0)
                    continue;
                const double v2 = v_cp0(h1, h2, c, b, Jh);
                if (v2 == 0.0)
                    continue;
                const double de = e[h1] + e[h2] - e[b] - e[d];
                for (int i = 0; i < NE; ++i)
                {
                    ans[i] += factor * v1 * v2 / (e2b[i] + de);
                }
            }
        }
    }
}

void MBPT::d2_hp_core_pol_1(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    const int phase = iphase((dj[a] + dj[d]) / 2 + J + 1);
    const int j_min = std::max(std::abs(dj[a] - dj[c]), std::abs(dj[b] - dj[d])) / 2;
    const int j_max = std::min(dj[a] + dj[c], dj[b] + dj[d]);
    for (int jph = j_min; jph <= j_max; ++jph)
    {
        const double sixj = wigner_6j(dj[a], dj[b], 2 * J, dj[d], dj[c], 2 * jph);
        if (sixj == 0)
            continue;
        const double factor = phase * iphase(jph) * (2 * jph + 1) * sixj;
        for (int h : holes)
        {
            for (int p : particles)
            {
                const double v1 = r_cp0(a, c, h, p, jph);
                if (v1 == 0.0)
                    continue;
                const double v2 = r_cp0(h, p, b, d, jph);
                if (v2 == 0.0)
                    continue;
                const double de = e[c] + e[h] - e[p] - e[b];
                for (int i = 0; i < NE; ++i)
                {
                    ans[i] += factor * v1 * v2 / (e2b[i] + de);
                }
            }
        }
    }
}

void MBPT::d2_hp_core_pol_2(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    const int phase = iphase((dj[a] + dj[d]) / 2 + J + 1);
    const int j_min = std::max(std::abs(dj[a] - dj[c]), std::abs(dj[b] - dj[d])) / 2;
    const int j_max = std::min(dj[a] + dj[c], dj[b] + dj[d]);
    for (int jph = j_min; jph <= j_max; ++jph)
    {
        const double sixj = wigner_6j(dj[a], dj[b], 2 * J, dj[d], dj[c], 2 * jph);
        if (sixj == 0)
            continue;
        const double factor = phase * iphase(jph) * (2 * jph + 1) * sixj;
        for (int h : holes)
        {
            for (int p : particles)
            {
                const double v1 = r_cp0(a, c, p, h, jph);
                if (v1 == 0.0)
                    continue;
                const double v2 = r_cp0(p, h, b, d, jph);
                if (v2 == 0.0)
                    continue;
                const double de = e[a] + e[h] - e[p] - e[d];
                for (int i = 0; i < NE; ++i)
                {
                    ans[i] += factor * v1 * v2 / (e2b[i] + de);
                }
            }
        }
    }
}

void MBPT::d2_hp_core_pol_3(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    for (int h : holes)
    {
        for (int p : particles)
        {
            if (is_valence(h) && is_valence(p))
                continue;
            if (!can_couple(dj[h], dj[p], 2 * J))
                continue;
            const double v1 = t_cp0(a, b, h, p, J);
            if (v1 == 0.0)
                continue;
            const double v2 = t_cp0(h, p, c, d, J);
            if (v2 == 0.0)
                continue;
            const double de = e[h] - e[p];
            for (int i = 0; i < NE; ++i)
            {
                ans[i] += v1 * v2 / (e2b[i] + de);
            }
        }
    }
}

void MBPT::d2_hp_core_pol_4(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    for (int h : holes)
    {
        for (int p : particles)
        {
            if (!can_couple(dj[h], dj[p], 2 * J))
                continue;
            const double v1 = t_cp0(a, b, p, h, J);
            if (v1 == 0.0)
                continue;
            const double v2 = t_cp0(p, h, c, d, J);
            if (v2 == 0.0)
                continue;
            const double de = e[a] + e[c] + e[h] - e[p] - e[b] - e[d];
            for (int i = 0; i < NE; ++i)
            {
                ans[i] += v1 * v2 / (e2b[i] + de);
            }
        }
    }
}

void MBPT::d2_hp_4_1(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    const int j1_min = std::max(std::abs(dj[a] - dj[c]), std::abs(dj[b] - dj[d])) / 2;
    const int j1_max = std::min(dj[a] + dj[c], dj[b] + dj[d]) / 2;
    for (int J1 = j1_min; J1 <= j1_max; ++J1)
    {
        const double sixj1 = -iphase(J) * (2 * J1 + 1) * wigner_6j(dj[a], dj[b], 2 * J, dj[d], dj[c], 2 * J1);
        if (sixj1 == 0)
            continue;
        for (int p1 : particles)
        {
            for (int p2 : particles)
            {
                const double v1 = r_cp0(a, c, p2, p1, J1);
                if (v1 == 0.0)
                    continue;
                const int j2_min = std::max(std::abs(dj[p2] - dj[b]), std::abs(dj[p1] - dj[d])) / 2;
                const int j2_max = std::min(dj[p2] + dj[b], dj[p1] + dj[d]) / 2;
                for (int J2 = j2_min; J2 <= j2_max; ++J2)
                {
                    const double sixj2 = iphase((dj[a] - dj[p2]) / 2 + J2) * (2 * J2 + 1) *
                                         wigner_6j(dj[p1], dj[p2], 2 * J1, dj[b], dj[d], 2 * J2);
                    if (sixj2 == 0)
                        continue;
                    for (int h : holes)
                    {
                        for (int p3 : particles)
                        {
                            const double v2 = t_cp0(p2, b, h, p3, J2);
                            if (v2 == 0.0)
                                continue;
                            const double v3 = t_cp0(h, p3, p1, d, J2);
                            if (v3 == 0.0)
                                continue;
                            const double de1 = e[a] + e[h] - e[p2] - e[p3];
                            const double de2 = e[c] + e[h] - e[p1] - e[p3];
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

void MBPT::d2_hp_4_2(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    const int j1_min = std::max(std::abs(dj[a] - dj[c]), std::abs(dj[b] - dj[d])) / 2;
    const int j1_max = std::min(dj[a] + dj[c], dj[b] + dj[d]) / 2;
    for (int J1 = j1_min; J1 <= j1_max; ++J1)
    {
        const double sixj1 = -iphase(J) * (2 * J1 + 1) * wigner_6j(dj[a], dj[b], 2 * J, dj[d], dj[c], 2 * J1);
        if (sixj1 == 0)
            continue;
        for (int p1 : particles)
        {
            for (int p2 : particles)
            {
                const double v1 = r_cp0(p1, p2, b, d, J1);
                if (v1 == 0.0)
                    continue;
                const int j2_min = std::max(std::abs(dj[p1] - dj[a]), std::abs(dj[p2] - dj[c])) / 2;
                const int j2_max = std::min(dj[p1] + dj[a], dj[p2] + dj[c]) / 2;
                for (int J2 = j2_min; J2 <= j2_max; ++J2)
                {
                    const double sixj2 = iphase((dj[d] - dj[p2]) / 2 + J2) * (2 * J2 + 1) *
                                         wigner_6j(dj[a], dj[c], 2 * J1, dj[p2], dj[p1], 2 * J2);
                    if (sixj2 == 0)
                        continue;
                    for (int h : holes)
                    {
                        for (int p3 : particles)
                        {
                            const double v2 = t_cp0(a, p1, p3, h, J2);
                            if (v2 == 0.0)
                                continue;
                            const double v3 = t_cp0(p3, h, c, p2, J2);
                            if (v3 == 0.0)
                                continue;
                            const double de1 = e[a] + e[c] + e[h] - e[p1] - e[p3] - e[d];
                            const double de2 = e[a] + e[c] + e[h] - e[p2] - e[p3] - e[b];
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

void MBPT::d2_hp_4_3(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    for (int p1 : particles)
    {
        for (int p2 : particles)
        {
            const double v1 = t_cp0(a, b, p2, p1, J);
            if (v1 == 0.0)
                continue;
            const int j_min = std::max(std::abs(dj[p2] - dj[c]), std::abs(dj[p1] - dj[d])) / 2;
            const int j_max = std::min(dj[p2] + dj[c], dj[p1] + dj[d]) / 2;
            for (int J1 = j_min; J1 <= j_max; ++J1)
            {
                const double sixj = wigner_6j(dj[p1], dj[p2], 2 * J, dj[c], dj[d], 2 * J1);
                if (sixj == 0)
                    continue;
                const double factor = -iphase((dj[p2] + dj[d]) / 2 + J + J1) * (2 * J1 + 1) * sixj;
                for (int h : holes)
                {
                    for (int p3 : particles)
                    {
                        const double v2 = r_cp0(p2, c, h, p3, J1);
                        if (v2 == 0.0)
                            continue;
                        const double v3 = r_cp0(h, p3, p1, d, J1);
                        if (v3 == 0.0)
                            continue;
                        const double de1 = e[a] + e[c] + e[h] - e[b] - e[p2] - e[p3];
                        const double de2 = e[c] + e[h] - e[p1] - e[p3];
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

void MBPT::d2_hp_4_4(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    for (int p1 : particles)
    {
        for (int p2 : particles)
        {
            const double v1 = t_cp0(p1, p2, c, d, J);
            if (v1 == 0.0)
                continue;
            const int j_min = std::max(std::abs(dj[p1] - dj[a]), std::abs(dj[p2] - dj[b])) / 2;
            const int j_max = std::min(dj[p1] + dj[a], dj[p2] + dj[b]) / 2;
            for (int J1 = j_min; J1 <= j_max; ++J1)
            {
                const double sixj = wigner_6j(dj[a], dj[b], 2 * J, dj[p2], dj[p1], 2 * J1);
                if (sixj == 0.0)
                    continue;
                const double factor = -iphase((dj[a] + dj[p2]) / 2 + J + J1) * (2 * J1 + 1) * sixj;
                for (int h : holes)
                {
                    for (int p3 : particles)
                    {
                        const double v2 = r_cp0(a, p1, p3, h, J1);
                        if (v2 == 0.0)
                            continue;
                        const double v3 = r_cp0(p3, h, b, p2, J1);
                        if (v3 == 0.0)
                            continue;
                        const double de1 = e[a] + e[h] - e[p2] - e[p3];
                        const double de2 = e[a] + e[c] + e[h] - e[p1] - e[p3] - e[d];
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

void MBPT::d2_hp_5_1(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    const int j1_min = std::max(std::abs(dj[a] - dj[c]), std::abs(dj[b] - dj[d])) / 2;
    const int j1_max = std::min(dj[a] + dj[c], dj[b] + dj[d]) / 2;
    for (int J1 = j1_min; J1 <= j1_max; ++J1)
    {
        const double sixj1 = 0.5 * iphase(J + J1) * (2 * J1 + 1) * wigner_6j(dj[a], dj[b], 2 * J, dj[d], dj[c], 2 * J1);
        if (sixj1 == 0)
            continue;
        for (int h1 : holes)
        {
            for (int h2 : holes)
            {
                const double v1 = r_cp0(a, c, h1, h2, J1);
                if (v1 == 0.0)
                    continue;
                const int j2_min = std::max(std::abs(dj[h2] - dj[b]), std::abs(dj[h1] - dj[d])) / 2;
                const int j2_max = std::min(dj[h2] + dj[b], dj[h1] + dj[d]) / 2;
                for (int J2 = j2_min; J2 <= j2_max; ++J2)
                {
                    const double sixj2 = iphase((dj[a] - dj[h1]) / 2 + J2) * (2 * J2 + 1) *
                                         wigner_6j(dj[h1], dj[h2], 2 * J1, dj[b], dj[d], 2 * J2);
                    if (sixj2 == 0)
                        continue;
                    for (int p1 : particles)
                    {
                        for (int p2 : particles)
                        {
                            const double v2 = v_cp0(h2, b, p1, p2, J2);
                            if (v2 == 0.0)
                                continue;
                            const double v3 = v_cp0(p1, p2, h1, d, J2);
                            if (v3 == 0.0)
                                continue;
                            const double de1 = e[a] + e[h2] - e[p1] - e[p2];
                            const double de2 = e[c] + e[h1] - e[p1] - e[p2];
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

void MBPT::d2_hp_5_2(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    ans.fill(0.0);
    const int j1_min = std::max(std::abs(dj[a] - dj[c]), std::abs(dj[b] - dj[d])) / 2;
    const int j1_max = std::min(dj[a] + dj[c], dj[b] + dj[d]) / 2;
    for (int J1 = j1_min; J1 <= j1_max; ++J1)
    {
        const double sixj1 = 0.5 * iphase(J + J1) * (2 * J1 + 1) * wigner_6j(dj[a], dj[b], 2 * J, dj[d], dj[c], 2 * J1);
        if (sixj1 == 0)
            continue;
        for (int h1 : holes)
        {
            for (int h2 : holes)
            {
                const double v1 = r_cp0(h2, h1, b, d, J1);
                if (v1 == 0.0)
                    continue;
                const int j2_min = std::max(std::abs(dj[h1] - dj[a]), std::abs(dj[h2] - dj[c])) / 2;
                const int j2_max = std::min(dj[h1] + dj[a], dj[h2] + dj[c]) / 2;
                for (int J2 = j2_min; J2 <= j2_max; ++J2)
                {
                    const double sixj2 = iphase((dj[d] - dj[h1]) / 2 + J2) * (2 * J2 + 1) *
                                         wigner_6j(dj[a], dj[c], 2 * J1, dj[h2], dj[h1], 2 * J2);
                    if (sixj2 == 0)
                        continue;
                    for (int p1 : particles)
                    {
                        for (int p2 : particles)
                        {
                            const double v2 = v_cp0(a, h1, p1, p2, J2);
                            if (v2 == 0.0)
                                continue;
                            const double v3 = v_cp0(p1, p2, c, h2, J2);
                            if (v3 == 0.0)
                                continue;
                            const double de1 = e[a] + e[c] + e[h1] - e[p1] - e[p2] - e[d];
                            const double de2 = e[a] + e[c] + e[h2] - e[p1] - e[p2] - e[b];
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

void MBPT::d2_hp_5_3(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    for (int h1 : holes)
    {
        for (int h2 : holes)
        {
            const double v1 = t_cp0(a, b, h1, h2, J);
            if (v1 == 0.0)
                continue;
            const int j_min = std::max(std::abs(dj[h1] - dj[d]), std::abs(dj[h2] - dj[c])) / 2;
            const int j_max = std::min(dj[h1] + dj[d], dj[h2] + dj[c]) / 2;
            for (int J1 = j_min; J1 <= j_max; ++J1)
            {
                const double sixj = -0.5 * (2 * J1 + 1) * wigner_6j(dj[h1], dj[h2], 2 * J, dj[c], dj[d], 2 * J1);
                if (sixj == 0)
                    continue;
                for (int p1 : particles)
                {
                    for (int p2 : particles)
                    {
                        const double v2 = v_cp0(h1, d, p1, p2, J1);
                        if (v2 == 0.0)
                            continue;
                        const double v3 = v_cp0(p1, p2, c, h2, J1);
                        if (v3 == 0.0)
                            continue;
                        const double de1 = e[c] + e[h1] - e[p1] - e[p2];
                        const double de2 = e[c] + e[a] + e[h2] - e[p1] - e[p2] - e[b];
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

void MBPT::d2_hp_5_4(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    for (int h1 : holes)
    {
        for (int h2 : holes)
        {
            const double v1 = t_cp0(h2, h1, c, d, J);
            if (v1 == 0.0)
                continue;
            const int j_min = std::max(std::abs(dj[h1] - dj[a]), std::abs(dj[h2] - dj[b])) / 2;
            const int j_max = std::min(dj[h1] + dj[a], dj[h2] + dj[b]) / 2;
            for (int J1 = j_min; J1 <= j_max; ++J1)
            {
                const double sixj = -0.5 * (2 * J1 + 1) * wigner_6j(dj[a], dj[b], 2 * J, dj[h2], dj[h1], 2 * J1);
                if (sixj == 0)
                    continue;
                for (int p1 : particles)
                {
                    for (int p2 : particles)
                    {
                        const double v2 = v_cp0(a, h1, p1, p2, J1);
                        if (v2 == 0.0)
                            continue;
                        const double v3 = v_cp0(p1, p2, h2, b, J1);
                        if (v3 == 0.0)
                            continue;
                        const double de1 = e[a] + e[c] + e[h1] - e[p1] - e[p2] - e[d];
                        const double de2 = e[a] + e[h2] - e[p1] - e[p2];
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

void MBPT::d2_hp_7_1(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    const int j1_min = std::max(std::abs(dj[a] - dj[c]), std::abs(dj[b] - dj[d])) / 2;
    const int j1_max = std::min(dj[a] + dj[c], dj[b] + dj[d]) / 2;
    for (int J1 = j1_min; J1 <= j1_max; ++J1)
    {
        const double sixj1 = 0.5 * iphase(J + J1) * (2 * J1 + 1) * wigner_6j(dj[a], dj[b], 2 * J, dj[d], dj[c], 2 * J1);
        if (sixj1 == 0)
            continue;
        for (int p1 : particles)
        {
            for (int p2 : particles)
            {
                const double v1 = r_cp0(a, c, p2, p1, J1);
                if (v1 == 0.0)
                    continue;
                const int j2_min = std::max(std::abs(dj[p1] - dj[b]), std::abs(dj[p2] - dj[d])) / 2;
                const int j2_max = std::min(dj[p1] + dj[b], dj[p2] + dj[d]) / 2;
                for (int J2 = j2_min; J2 <= j2_max; ++J2)
                {
                    const double sixj2 = iphase((dj[a] - dj[p2]) / 2 + J2) * (2 * J2 + 1) *
                                         wigner_6j(dj[p2], dj[p1], 2 * J1, dj[b], dj[d], 2 * J2);
                    if (sixj2 == 0)
                        continue;
                    for (int h1 : holes)
                    {
                        for (int h2 : holes)
                        {
                            const double v2 = v_cp0(p1, b, h1, h2, J2);
                            if (v2 == 0.0)
                                continue;
                            const double v3 = v_cp0(h1, h2, p2, d, J2);
                            if (v3 == 0.0)
                                continue;
                            const double de1 = e[c] + e[h1] + e[h2] - e[p1] - e[b] - e[d];
                            const double de2 = e[a] + e[h1] + e[h2] - e[p2] - e[b] - e[d];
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

void MBPT::d2_hp_7_2(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    const int j1_min = std::max(std::abs(dj[a] - dj[c]), std::abs(dj[b] - dj[d])) / 2;
    const int j1_max = std::min(dj[a] + dj[c], dj[b] + dj[d]) / 2;
    for (int J1 = j1_min; J1 <= j1_max; ++J1)
    {
        const double sixj1 = 0.5 * iphase(J + J1) * (2 * J1 + 1) * wigner_6j(dj[a], dj[b], 2 * J, dj[d], dj[c], 2 * J1);
        if (sixj1 == 0)
            continue;
        for (int p1 : particles)
        {
            for (int p2 : particles)
            {
                const double v1 = r_cp0(p1, p2, b, d, J1);
                if (v1 == 0.0)
                    continue;
                const int j2_min = std::max(std::abs(dj[a] - dj[p2]), std::abs(dj[c] - dj[p1])) / 2;
                const int j2_max = std::min(dj[a] + dj[p2], dj[c] + dj[p1]) / 2;
                for (int J2 = j2_min; J2 <= j2_max; ++J2)
                {
                    const double sixj2 = iphase((dj[d] - dj[p2]) / 2 + J2) * (2 * J2 + 1) *
                                         wigner_6j(dj[a], dj[c], 2 * J1, dj[p1], dj[p2], 2 * J2);
                    if (sixj2 == 0)
                        continue;
                    for (int h1 : holes)
                    {
                        for (int h2 : holes)
                        {
                            const double v2 = v_cp0(a, p2, h1, h2, J2);
                            if (v2 == 0.0)
                                continue;
                            const double v3 = v_cp0(h1, h2, c, p1, J2);
                            if (v3 == 0.0)
                                continue;
                            const double de1 = e[h1] + e[h2] - e[p1] - e[d];
                            const double de2 = e[h1] + e[h2] - e[p2] - e[b];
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

void MBPT::d2_hp_7_3(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    for (int p1 : particles)
    {
        for (int p2 : particles)
        {
            const double v1 = t_cp0(a, b, p2, p1, J);
            if (v1 == 0.0)
                continue;
            const int j_min = std::max(std::abs(dj[p1] - dj[c]), std::abs(dj[p2] - dj[d])) / 2;
            const int j_max = std::min(dj[p1] + dj[c], dj[p2] + dj[d]) / 2;
            for (int J1 = j_min; J1 <= j_max; ++J1)
            {
                const double sixj = -0.5 * (2 * J1 + 1) * wigner_6j(dj[p2], dj[p1], 2 * J, dj[c], dj[d], 2 * J1);
                if (sixj == 0.0)
                    continue;
                for (int h1 : holes)
                {
                    for (int h2 : holes)
                    {
                        const double v2 = v_cp0(p2, d, h1, h2, J1);
                        if (v2 == 0.0)
                            continue;
                        const double v3 = v_cp0(h1, h2, c, p1, J1);
                        if (v3 == 0.0)
                            continue;
                        const double de1 = e[h1] + e[h2] - e[p1] - e[d];
                        const double de2 = e[a] + e[h1] + e[h2] - e[p2] - e[b] - e[d];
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

void MBPT::d2_hp_7_4(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    for (int p1 : particles)
    {
        for (int p2 : particles)
        {
            const double v1 = t_cp0(p1, p2, c, d, J);
            if (v1 == 0.0)
                continue;
            const int j_min = std::max(std::abs(dj[p2] - dj[a]), std::abs(dj[p1] - dj[b])) / 2;
            const int j_max = std::min(dj[p2] + dj[a], dj[p1] + dj[b]) / 2;
            for (int J1 = j_min; J1 <= j_max; ++J1)
            {
                const double sixj = -0.5 * (2 * J1 + 1) * wigner_6j(dj[a], dj[b], 2 * J, dj[p1], dj[p2], 2 * J1);
                if (sixj == 0.0)
                    continue;
                for (int h1 : holes)
                {
                    for (int h2 : holes)
                    {
                        const double v2 = v_cp0(a, p2, h1, h2, J1);
                        if (v2 == 0.0)
                            continue;
                        const double v3 = v_cp0(h1, h2, p1, b, J1);
                        if (v3 == 0.0)
                            continue;
                        const double de1 = e[c] + e[h1] + e[h2] - e[p1] - e[b] - e[d];
                        const double de2 = e[h1] + e[h2] - e[p2] - e[b];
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

void MBPT::d2_hp_8_1(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    const int j1_min = std::max(std::abs(dj[a] - dj[c]), std::abs(dj[b] - dj[d])) / 2;
    const int j1_max = std::min(dj[a] + dj[c], dj[b] + dj[d]) / 2;
    for (int J1 = j1_min; J1 <= j1_max; ++J1)
    {
        const double sixj1 = -iphase(J) * (2 * J1 + 1) * wigner_6j(dj[a], dj[b], 2 * J, dj[d], dj[c], 2 * J1);
        if (sixj1 == 0)
            continue;
        for (int h1 : holes)
        {
            for (int h2 : holes)
            {
                const double v1 = r_cp0(a, c, h1, h2, J1);
                if (v1 == 0.0)
                    continue;
                const int j2_min = std::max(std::abs(dj[h1] - dj[b]), std::abs(dj[h2] - dj[d])) / 2;
                const int j2_max = std::min(dj[h1] + dj[b], dj[h2] + dj[d]) / 2;
                for (int J2 = j2_min; J2 <= j2_max; ++J2)
                {
                    const double sixj2 = iphase((dj[a] - dj[h1]) / 2 + J2) * (2 * J2 + 1) *
                                         wigner_6j(dj[h1], dj[h2], 2 * J1, dj[d], dj[b], 2 * J2);
                    if (sixj2 == 0)
                        continue;
                    for (int p : particles)
                    {
                        for (int h3 : holes)
                        {
                            const double v2 = t_cp0(h1, b, p, h3, J2);
                            if (v2 == 0.0)
                                continue;
                            const double v3 = t_cp0(p, h3, h2, d, J2);
                            if (v3 == 0.0)
                                continue;
                            const double de1 = e[c] + e[h1] + e[h3] - e[p] - e[b] - e[d];
                            const double de2 = e[a] + e[h2] + e[h3] - e[p] - e[b] - e[d];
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

void MBPT::d2_hp_8_2(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    const int j1_min = std::max(std::abs(dj[a] - dj[c]), std::abs(dj[b] - dj[d])) / 2;
    const int j1_max = std::min(dj[a] + dj[c], dj[b] + dj[d]) / 2;
    for (int J1 = j1_min; J1 <= j1_max; ++J1)
    {
        const double sixj1 = -iphase(J) * (2 * J1 + 1) * wigner_6j(dj[a], dj[b], 2 * J, dj[d], dj[c], 2 * J1);
        if (sixj1 == 0)
            continue;
        for (int h1 : holes)
        {
            for (int h2 : holes)
            {
                const double v1 = r_cp0(h2, h1, b, d, J1);
                if (v1 == 0.0)
                    continue;
                const int j2_min = std::max(std::abs(dj[a] - dj[h2]), std::abs(dj[c] - dj[h1])) / 2;
                const int j2_max = std::min(dj[a] + dj[h2], dj[c] + dj[h1]) / 2;
                for (int J2 = j2_min; J2 <= j2_max; ++J2)
                {
                    const double sixj2 = iphase((dj[d] - dj[h1]) / 2 + J2) * (2 * J2 + 1) *
                                         wigner_6j(dj[a], dj[c], 2 * J1, dj[h1], dj[h2], 2 * J2);
                    if (sixj2 == 0)
                        continue;
                    for (int h3 : holes)
                    {
                        for (int p : particles)
                        {
                            const double v2 = t_cp0(a, h2, h3, p, J2);
                            if (v2 == 0.0)
                                continue;
                            const double v3 = t_cp0(h3, p, c, h1, J2);
                            if (v3 == 0.0)
                                continue;
                            const double de1 = e[h1] + e[h3] - e[p] - e[d];
                            const double de2 = e[h2] + e[h3] - e[p] - e[b];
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

void MBPT::d2_hp_8_3(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    for (int h1 : holes)
    {
        for (int h2 : holes)
        {
            const double v1 = t_cp0(a, b, h1, h2, J);
            if (v1 == 0.0)
                continue;
            const int j_min = std::max(std::abs(dj[h1] - dj[c]), std::abs(dj[h2] - dj[d])) / 2;
            const int j_max = std::min(dj[h1] + dj[c], dj[h2] + dj[d]) / 2;
            for (int J1 = j_min; J1 <= j_max; ++J1)
            {
                const double sixj = wigner_6j(dj[h1], dj[h2], 2 * J, dj[d], dj[c], 2 * J1);
                if (sixj == 0.0)
                    continue;
                const double factor = -iphase((dj[h1] + dj[d]) / 2 + J + J1) * (2 * J1 + 1) * sixj;
                for (int h3 : holes)
                {
                    for (int p : particles)
                    {
                        const double v2 = v_cp0(h1, c, p, h3, J1);
                        if (v2 == 0.0)
                            continue;
                        const double v3 = v_cp0(p, h3, h2, d, J1);
                        if (v3 == 0.0)
                            continue;
                        const double de1 = e[h1] + e[h3] - e[p] - e[d];
                        const double de2 = e[a] + e[h2] + e[h3] - e[p] - e[b] - e[d];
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

void MBPT::d2_hp_8_4(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    for (int h1 : holes)
    {
        for (int h2 : holes)
        {
            const double v1 = t_cp0(h2, h1, c, d, J);
            if (v1 == 0.0)
                continue;
            const int j_min = std::max(std::abs(dj[h2] - dj[a]), std::abs(dj[h1] - dj[b])) / 2;
            const int j_max = std::min(dj[h2] + dj[a], dj[h1] + dj[b]) / 2;
            for (int J1 = j_min; J1 <= j_max; ++J1)
            {
                const double sixj = wigner_6j(dj[a], dj[b], 2 * J, dj[h1], dj[h2], 2 * J1);
                if (sixj == 0.0)
                    continue;
                const double factor = -iphase((dj[a] + dj[h1]) / 2 + J + J1) * (2 * J1 + 1) * sixj;
                for (int h3 : holes)
                {
                    for (int p : particles)
                    {
                        const double v2 = v_cp0(a, h2, p, h3, J1);
                        if (v2 == 0.0)
                            continue;
                        const double v3 = v_cp0(p, h3, b, h1, J1);
                        if (v3 == 0.0)
                            continue;
                        const double de1 = e[c] + e[h1] + e[h3] - e[p] - e[b] - e[d];
                        const double de2 = e[h2] + e[h3] - e[p] - e[b];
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

void MBPT::d2_hp_6a_1(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    for (int h1 : holes)
    {
        if (!check_symmetry_1b_jptz(jorbit(d), jorbit(h1)))
            continue;
        const double v1 = t_cp0(a, b, c, h1, J);
        if (v1 == 0.0)
            continue;
        for (int h2 : holes)
        {
            const int j_min = std::max(std::abs(dj[h1] - dj[h2]), std::abs(dj[d] - dj[h2])) / 2;
            const int j_max = std::min(dj[h1] + dj[h2], dj[d] + dj[h2]) / 2;
            for (int jt = j_min; jt <= j_max; ++jt)
            {
                const double factor = 0.5 * double(2 * jt + 1) / double(dj[d] + 1);
                for (int p1 : particles)
                {
                    for (int p2 : particles)
                    {
                        const double v2 = v_cp0(h1, h2, p1, p2, jt);
                        if (v2 == 0.0)
                            continue;
                        const double v3 = v_cp0(p1, p2, d, h2, jt);
                        if (v3 == 0.0)
                            continue;
                        const double de1 = e[a] + e[h1] + e[h2] - e[p1] - e[p2] - e[b];
                        const double de2 = e[c] + e[h2] - e[p1] - e[p2];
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

void MBPT::d2_hp_6a_2(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    for (int h1 : holes)
    {
        if (!check_symmetry_1b_jptz(jorbit(a), jorbit(h1)))
            continue;
        const double v1 = t_cp0(h1, b, c, d, J);
        if (v1 == 0.0)
            continue;
        for (int h2 : holes)
        {
            const int j_min = std::max(std::abs(dj[a] - dj[h2]), std::abs(dj[h1] - dj[h2])) / 2;
            const int j_max = std::min(dj[a] + dj[h2], dj[h1] + dj[h2]) / 2;
            for (int jt = j_min; jt <= j_max; ++jt)
            {
                const double factor = 0.5 * double(2 * jt + 1) / double(dj[a] + 1);
                for (int p1 : particles)
                {
                    for (int p2 : particles)
                    {
                        const double v2 = v_cp0(h1, h2, p1, p2, jt);
                        if (v2 == 0.0)
                            continue;
                        const double v3 = v_cp0(p1, p2, a, h2, jt);
                        if (v3 == 0.0)
                            continue;
                        const double de1 = e[a] + e[c] + e[h2] - e[p1] - e[p2] - e[d];
                        const double de2 = e[a] + e[h1] + e[h2] - e[p1] - e[p2] - e[b];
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

void MBPT::d2_hp_6b_1(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    for (int h1 : holes)
    {
        if (!check_symmetry_1b_jptz(jorbit(b), jorbit(h1)))
            continue;
        const double v1 = t_cp0(a, h1, c, d, J);
        if (v1 == 0.0)
            continue;
        for (int h2 : holes)
        {
            const int j_min = std::max(std::abs(dj[h1] - dj[h2]), std::abs(dj[b] - dj[h2])) / 2;
            const int j_max = std::min(dj[h1] + dj[h2], dj[b] + dj[h2]) / 2;
            for (int jt = j_min; jt <= j_max; ++jt)
            {
                const double factor = 0.5 * double(2 * jt + 1) / double(dj[b] + 1);
                for (int p1 : particles)
                {
                    for (int p2 : particles)
                    {
                        const double v2 = v_cp0(b, h2, p1, p2, jt);
                        if (v2 == 0.0)
                            continue;
                        const double v3 = v_cp0(p1, p2, h1, h2, jt);
                        if (v3 == 0.0)
                            continue;
                        const double de1 = e[c] + e[h1] + e[h2] - e[p1] - e[p2] - e[d];
                        const double de2 = e[a] + e[h2] - e[p1] - e[p2];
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

void MBPT::d2_hp_6b_2(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    for (int h1 : holes)
    {
        if (!check_symmetry_1b_jptz(jorbit(c), jorbit(h1)))
            continue;
        const double v1 = t_cp0(a, b, h1, d, J);
        if (v1 == 0.0)
            continue;
        for (int h2 : holes)
        {
            const int j_min = std::max(std::abs(dj[h1] - dj[h2]), std::abs(dj[c] - dj[h2])) / 2;
            const int j_max = std::min(dj[h1] + dj[h2], dj[c] + dj[h2]) / 2;
            for (int jt = j_min; jt <= j_max; ++jt)
            {
                const double factor = 0.5 * double(2 * jt + 1) / double(dj[c] + 1);
                for (int p1 : particles)
                {
                    for (int p2 : particles)
                    {
                        const double v2 = v_cp0(c, h2, p1, p2, jt);
                        if (v2 == 0.0)
                            continue;
                        const double v3 = v_cp0(p1, p2, h1, h2, jt);
                        if (v3 == 0.0)
                            continue;
                        const double de1 = e[c] + e[h1] + e[h2] - e[p1] - e[p2] - e[d];
                        const double de2 = e[a] + e[c] + e[h2] - e[p1] - e[p2] - e[b];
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

void MBPT::d2_hp_9a_1(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    for (int p1 : particles)
    {
        if (!check_symmetry_1b_jptz(jorbit(d), jorbit(p1)))
            continue;
        const double v1 = t_cp0(a, b, c, p1, J);
        if (v1 == 0.0)
            continue;
        for (int p2 : particles)
        {
            const int j_min = std::max(std::abs(dj[p1] - dj[p2]), std::abs(dj[d] - dj[p2])) / 2;
            const int j_max = std::min(dj[p1] + dj[p2], dj[d] + dj[p2]) / 2;
            for (int jt = j_min; jt <= j_max; ++jt)
            {
                const double factor = 0.5 * double(2 * jt + 1) / double(dj[d] + 1);
                for (int h1 : holes)
                {
                    for (int h2 : holes)
                    {
                        const double v2 = v_cp0(p1, p2, h1, h2, jt);
                        if (v2 == 0.0)
                            continue;
                        const double v3 = v_cp0(h1, h2, d, p2, jt);
                        if (v3 == 0.0)
                            continue;
                        const double de1 = e[c] + e[h1] + e[h2] - e[p1] - e[p2] - e[d];
                        const double de2 = e[a] + e[h1] + e[h2] - e[p2] - e[b] - e[d];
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

void MBPT::d2_hp_9a_2(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    for (int p1 : particles)
    {
        if (!check_symmetry_1b_jptz(jorbit(a), jorbit(p1)))
            continue;
        const double v1 = t_cp0(p1, b, c, d, J);
        if (v1 == 0.0)
            continue;
        for (int p2 : particles)
        {
            const int j_min = std::max(std::abs(dj[p1] - dj[p2]), std::abs(dj[a] - dj[p2])) / 2;
            const int j_max = std::min(dj[p1] + dj[p2], dj[a] + dj[p2]) / 2;
            for (int jt = j_min; jt <= j_max; ++jt)
            {
                const double factor = 0.5 * double(2 * jt + 1) / double(dj[a] + 1);
                for (int h1 : holes)
                {
                    for (int h2 : holes)
                    {
                        const double v2 = v_cp0(p1, p2, h1, h2, jt);
                        if (v2 == 0.0)
                            continue;
                        const double v3 = v_cp0(h1, h2, a, p2, jt);
                        if (v3 == 0.0)
                            continue;
                        const double de1 = e[c] + e[h1] + e[h2] - e[p1] - e[p2] - e[d];
                        const double de2 = e[h1] + e[h2] - e[p2] - e[b];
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

void MBPT::d2_hp_9b_1(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    for (int p1 : particles)
    {
        if (!check_symmetry_1b_jptz(jorbit(b), jorbit(p1)))
            continue;
        const double v1 = t_cp0(a, p1, c, d, J);
        if (v1 == 0.0)
            continue;
        for (int p2 : particles)
        {
            const int j_min = std::max(std::abs(dj[p1] - dj[p2]), std::abs(dj[b] - dj[p2])) / 2;
            const int j_max = std::min(dj[p1] + dj[p2], dj[b] + dj[p2]) / 2;
            for (int jt = j_min; jt <= j_max; ++jt)
            {
                const double factor = 0.5 * double(2 * jt + 1) / double(dj[b] + 1);
                for (int h1 : holes)
                {
                    for (int h2 : holes)
                    {
                        const double v2 = v_cp0(b, p2, h1, h2, jt);
                        if (v2 == 0.0)
                            continue;
                        const double v3 = v_cp0(h1, h2, p1, p2, jt);
                        if (v3 == 0.0)
                            continue;
                        const double de1 = e[c] + e[h1] + e[h2] - e[p2] - e[b] - e[d];
                        const double de2 = e[a] + e[h1] + e[h2] - e[p1] - e[p2] - e[b];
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

void MBPT::d2_hp_9b_2(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    for (int p1 : particles)
    {
        if (!check_symmetry_1b_jptz(jorbit(c), jorbit(p1)))
            continue;
        const double v1 = t_cp0(a, b, p1, d, J);
        if (v1 == 0.0)
            continue;
        for (int p2 : particles)
        {
            const int j_min = std::max(std::abs(dj[p1] - dj[p2]), std::abs(dj[c] - dj[p2])) / 2;
            const int j_max = std::min(dj[p1] + dj[p2], dj[c] + dj[p2]) / 2;
            for (int jt = j_min; jt <= j_max; ++jt)
            {
                const double factor = 0.5 * double(2 * jt + 1) / double(dj[c] + 1);
                for (int h1 : holes)
                {
                    for (int h2 : holes)
                    {
                        const double v2 = v_cp0(c, p2, h1, h2, jt);
                        if (v2 == 0.0)
                            continue;
                        const double v3 = v_cp0(h1, h2, p1, p2, jt);
                        if (v3 == 0.0)
                            continue;
                        const double de1 = e[h1] + e[h2] - e[p2] - e[d];
                        const double de2 = e[a] + e[h1] + e[h2] - e[p1] - e[p2] - e[b];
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

void MBPT::d2_hp_10(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    const int j_min = std::max(std::abs(dj[a] - dj[d]), std::abs(dj[c] - dj[b])) / 2;
    const int j_max = std::min(dj[a] + dj[d], dj[c] + dj[b]) / 2;
    for (int jt = j_min; jt <= j_max; ++jt)
    {
        const double sixj = -0.25 * (2 * jt + 1) * wigner_6j(dj[a], dj[b], 2 * J, dj[c], dj[d], 2 * jt);
        if (sixj == 0.0)
            continue;
        for (int h1 : holes)
        {
            for (int h2 : holes)
            {
                const double v1 = v_cp0(a, d, h1, h2, jt);
                if (v1 == 0.0)
                    continue;
                const double de2 = e[h1] + e[h2] - e[b] - e[d];
                for (int h3 : holes)
                {
                    for (int h4 : holes)
                    {
                        const double v2 = v_cp0(h1, h2, h3, h4, jt);
                        if (v2 == 0.0)
                            continue;
                        const double v3 = v_cp0(h3, h4, c, b, jt);
                        if (v3 == 0.0)
                            continue;
                        const double de1 = e[h3] + e[h4] - e[b] - e[d];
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

void MBPT::d2_hp_22(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    const int j_min = std::max(std::abs(dj[a] - dj[d]), std::abs(dj[c] - dj[b])) / 2;
    const int j_max = std::min(dj[a] + dj[d], dj[c] + dj[b]) / 2;
    for (int jt = j_min; jt <= j_max; ++jt)
    {
        const double sixj = -0.25 * (2 * jt + 1) * wigner_6j(dj[a], dj[b], 2 * J, dj[c], dj[d], 2 * jt);
        if (sixj == 0.0)
            continue;
        for (int p1 : particles)
        {
            for (int p2 : particles)
            {
                const double v1 = v_cp0(a, d, p1, p2, jt);
                if (v1 == 0.0)
                    continue;
                const double de1 = e[a] + e[c] - e[p1] - e[p2];
                for (int p3 : particles)
                {
                    for (int p4 : particles)
                    {
                        const double v2 = v_cp0(p1, p2, p3, p4, jt);
                        if (v2 == 0.0)
                            continue;
                        const double v3 = v_cp0(p3, p4, c, b, jt);
                        if (v3 == 0.0)
                            continue;
                        const double de2 = e[a] + e[c] - e[p3] - e[p4];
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

void MBPT::d2_hp_11a(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    const int j_min = std::max(std::abs(dj[a] - dj[d]), std::abs(dj[c] - dj[b])) / 2;
    const int j_max = std::min(dj[a] + dj[d], dj[c] + dj[b]) / 2;
    for (int jt = j_min; jt <= j_max; ++jt)
    {
        const double sixj = -0.25 * (2 * jt + 1) * wigner_6j(dj[a], dj[b], 2 * J, dj[c], dj[d], 2 * jt);
        if (sixj == 0.0)
            continue;
        for (int h1 : holes)
        {
            for (int h2 : holes)
            {
                const double v1 = v_cp0(a, d, h1, h2, jt);
                if (v1 == 0.0)
                    continue;
                for (int p1 : particles)
                {
                    for (int p2 : particles)
                    {
                        const double v2 = v_cp0(h1, h2, p1, p2, jt);
                        if (v2 == 0.0)
                            continue;
                        const double v3 = v_cp0(p1, p2, c, b, jt);
                        if (v3 == 0.0)
                            continue;
                        const double de1 = e[c] + e[h1] + e[h2] - e[b] - e[d];
                        const double de2 = e[a] + e[c] - e[p1] - e[p2];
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

void MBPT::d2_hp_11b(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    const int j_min = std::max(std::abs(dj[a] - dj[d]), std::abs(dj[c] - dj[b])) / 2;
    const int j_max = std::min(dj[a] + dj[d], dj[c] + dj[b]) / 2;
    for (int jt = j_min; jt <= j_max; ++jt)
    {
        const double sixj = -0.25 * (2 * jt + 1) * wigner_6j(dj[a], dj[b], 2 * J, dj[c], dj[d], 2 * jt);
        if (sixj == 0.0)
            continue;
        for (int p1 : particles)
        {
            for (int p2 : particles)
            {
                const double v1 = v_cp0(a, d, p1, p2, jt);
                if (v1 == 0.0)
                    continue;
                const double de1 = e[a] + e[c] - e[p1] - e[p2];
                for (int h1 : holes)
                {
                    for (int h2 : holes)
                    {
                        const double v2 = v_cp0(p1, p2, h1, h2, jt);
                        if (v2 == 0.0)
                            continue;
                        const double v3 = v_cp0(h1, h2, c, b, jt);
                        if (v3 == 0.0)
                            continue;
                        const double de2 = e[a] + e[h1] + e[h2] - e[p1] - e[p2] - e[b];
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

void MBPT::d2_hp_23a(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    const int j_min = std::max(std::abs(dj[a] - dj[d]), std::abs(dj[c] - dj[b])) / 2;
    const int j_max = std::min(dj[a] + dj[d], dj[c] + dj[b]) / 2;
    for (int jt = j_min; jt <= j_max; ++jt)
    {
        const double sixj = -0.25 * (2 * jt + 1) * wigner_6j(dj[a], dj[b], 2 * J, dj[c], dj[d], 2 * jt);
        if (sixj == 0.0)
            continue;
        for (int h1 : holes)
        {
            for (int h2 : holes)
            {
                const double v1 = v_cp0(a, d, h1, h2, jt);
                if (v1 == 0.0)
                    continue;
                const double de2 = e[h1] + e[h2] - e[b] - e[d];
                for (int p1 : particles)
                {
                    for (int p2 : particles)
                    {
                        const double v2 = v_cp0(h1, h2, p1, p2, jt);
                        if (v2 == 0.0)
                            continue;
                        const double v3 = v_cp0(p1, p2, c, b, jt);
                        if (v3 == 0.0)
                            continue;
                        const double de1 = e[c] + e[h1] + e[h2] - e[p1] - e[p2] - e[d];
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

void MBPT::d2_hp_23b(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    const int j_min = std::max(std::abs(dj[a] - dj[d]), std::abs(dj[c] - dj[b])) / 2;
    const int j_max = std::min(dj[a] + dj[d], dj[c] + dj[b]) / 2;
    for (int jt = j_min; jt <= j_max; ++jt)
    {
        const double sixj = -0.25 * (2 * jt + 1) * wigner_6j(dj[a], dj[b], 2 * J, dj[c], dj[d], 2 * jt);
        if (sixj == 0.0)
            continue;
        for (int p1 : particles)
        {
            for (int p2 : particles)
            {
                const double v1 = v_cp0(a, d, p1, p2, jt);
                if (v1 == 0.0)
                    continue;
                for (int h1 : holes)
                {
                    for (int h2 : holes)
                    {
                        const double v2 = v_cp0(p1, p2, h1, h2, jt);
                        if (v2 == 0.0)
                            continue;
                        const double v3 = v_cp0(h1, h2, c, b, jt);
                        if (v3 == 0.0)
                            continue;
                        const double de1 = e[c] + e[h1] + e[h2] - e[p1] - e[p2] - e[d];
                        const double de2 = e[a] + e[c] - e[p1] - e[p2];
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

void MBPT::d2_hp_15_1(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    const int j_min = std::max(std::abs(dj[a] - dj[c]), std::abs(dj[b] - dj[d])) / 2;
    const int j_max = std::min(dj[a] + dj[c], dj[b] + dj[d]) / 2;
    for (int jt = j_min; jt <= j_max; ++jt)
    {
        const double sixj = wigner_6j(dj[a], dj[b], 2 * J, dj[d], dj[c], 2 * jt);
        if (sixj == 0)
            continue;
        const double factor = iphase((dj[a] - dj[d]) / 2 + J + jt) * (2 * jt + 1) * sixj;
        for (int p1 : particles)
        {
            for (int h1 : holes)
            {
                const double v1 = r_cp0(a, c, h1, p1, jt);
                if (v1 == 0.0)
                    continue;
                const double de2 = e[c] + e[h1] - e[p1] - e[b];
                for (int p2 : particles)
                {
                    for (int h2 : holes)
                    {
                        const double v2 = r_cp0(h1, p1, h2, p2, jt);
                        if (v2 == 0.0)
                            continue;
                        const double v3 = r_cp0(h2, p2, b, d, jt);
                        if (v3 == 0.0)
                            continue;
                        const double de1 = e[c] + e[h2] - e[p2] - e[b];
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

void MBPT::d2_hp_15_2(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    const int j_min = std::max(std::abs(dj[a] - dj[c]), std::abs(dj[b] - dj[d])) / 2;
    const int j_max = std::min(dj[a] + dj[c], dj[b] + dj[d]) / 2;
    for (int jt = j_min; jt <= j_max; ++jt)
    {
        const double sixj = wigner_6j(dj[a], dj[b], 2 * J, dj[d], dj[c], 2 * jt);
        if (sixj == 0)
            continue;
        const double factor = iphase((dj[a] - dj[d]) / 2 + J + jt) * (2 * jt + 1) * sixj;
        for (int p1 : particles)
        {
            for (int h1 : holes)
            {
                const double v1 = r_cp0(a, c, p1, h1, jt);
                if (v1 == 0.0)
                    continue;
                const double de1 = e[a] + e[h1] - e[p1] - e[d];
                for (int p2 : particles)
                {
                    for (int h2 : holes)
                    {
                        const double v2 = r_cp0(p1, h1, p2, h2, jt);
                        if (v2 == 0.0)
                            continue;
                        const double v3 = r_cp0(p2, h2, b, d, jt);
                        if (v3 == 0.0)
                            continue;
                        const double de2 = e[a] + e[h2] - e[p2] - e[d];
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

void MBPT::d2_hp_15_3(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    const int factor = -1;
    for (int h1 : holes)
    {
        for (int p1 : particles)
        {
            if (is_valence(h1) && is_valence(p1))
                continue;
            const double v1 = t_cp0(a, b, h1, p1, J);
            if (v1 == 0.0)
                continue;
            const double de2 = e[h1] - e[p1];
            for (int h2 : holes)
            {
                for (int p2 : particles)
                {
                    if (is_valence(h2) && is_valence(p2))
                        continue;
                    const double v2 = t_cp0(h1, p1, h2, p2, J);
                    if (v2 == 0.0)
                        continue;
                    const double v3 = t_cp0(h2, p2, c, d, J);
                    if (v3 == 0.0)
                        continue;
                    const double de1 = e[h2] - e[p2];
                    for (int i = 0; i < NE; ++i)
                    {
                        ans[i] += factor * v1 * v2 * v3 / ((e2b[i] + de1) * (e2b[i] + de2));
                    }
                }
            }
        }
    }
}

void MBPT::d2_hp_15_4(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    const int factor = -1;
    for (int p1 : particles)
    {
        for (int h1 : holes)
        {
            const double v1 = t_cp0(a, b, p1, h1, J);
            if (v1 == 0.0)
                continue;
            for (int p2 : particles)
            {
                for (int h2 : holes)
                {
                    const double v2 = t_cp0(p1, h1, p2, h2, J);
                    if (v2 == 0.0)
                        continue;
                    const double v3 = t_cp0(p2, h2, c, d, J);
                    if (v3 == 0.0)
                        continue;
                    const double de1 = e[a] + e[c] + e[h1] - e[p1] - e[b] - e[d];
                    const double de2 = e[a] + e[c] + e[h2] - e[p2] - e[b] - e[d];
                    for (int i = 0; i < NE; ++i)
                    {
                        ans[i] += factor * v1 * v2 * v3 / ((e2b[i] + de1) * (e2b[i] + de2));
                    }
                }
            }
        }
    }
}

void MBPT::d2_hp_16a_1(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    const int j_min = std::max(std::abs(dj[a] - dj[c]), std::abs(dj[b] - dj[d])) / 2;
    const int j_max = std::min(dj[a] + dj[c], dj[b] + dj[d]) / 2;
    for (int jt = j_min; jt <= j_max; ++jt)
    {
        const double sixj = wigner_6j(dj[a], dj[b], 2 * J, dj[d], dj[c], 2 * jt);
        if (sixj == 0)
            continue;
        const double factor = iphase((dj[a] - dj[d]) / 2 + J + jt) * (2 * jt + 1) * sixj;
        for (int h1 : holes)
        {
            for (int p1 : particles)
            {
                const double v1 = r_cp0(a, c, h1, p1, jt);
                if (v1 == 0.0)
                    continue;
                const double de2 = e[c] + e[h1] - e[p1] - e[b];
                for (int p2 : particles)
                {
                    for (int h2 : holes)
                    {
                        const double v2 = r_cp0(h1, p1, p2, h2, jt);
                        if (v2 == 0.0)
                            continue;
                        const double v3 = r_cp0(p2, h2, b, d, jt);
                        if (v3 == 0.0)
                            continue;
                        const double de1 = e[c] + e[h1] + e[h2] - e[p1] - e[p2] - e[d];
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

void MBPT::d2_hp_16a_2(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    const int j_min = std::max(std::abs(dj[a] - dj[c]), std::abs(dj[b] - dj[d])) / 2;
    const int j_max = std::min(dj[a] + dj[c], dj[b] + dj[d]) / 2;
    for (int jt = j_min; jt <= j_max; ++jt)
    {
        const double sixj = wigner_6j(dj[a], dj[b], 2 * J, dj[d], dj[c], 2 * jt);
        if (sixj == 0)
            continue;
        const double factor = iphase((dj[a] - dj[d]) / 2 + J + jt) * (2 * jt + 1) * sixj;
        for (int h1 : holes)
        {
            for (int p1 : particles)
            {
                const double v1 = r_cp0(a, c, h1, p1, jt);
                if (v1 == 0.0)
                    continue;
                for (int p2 : particles)
                {
                    for (int h2 : holes)
                    {
                        const double v2 = r_cp0(h1, p1, p2, h2, jt);
                        if (v2 == 0.0)
                            continue;
                        const double v3 = r_cp0(p2, h2, b, d, jt);
                        if (v3 == 0.0)
                            continue;
                        const double de1 = e[c] + e[h1] + e[h2] - e[p1] - e[p2] - e[d];
                        const double de2 = e[a] + e[h2] - e[p2] - e[d];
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

void MBPT::d2_hp_16a_3(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    const int factor = -1;
    for (int h1 : holes)
    {
        for (int p1 : particles)
        {
            if (is_valence(h1) && is_valence(p1))
                continue;
            const double v1 = t_cp0(a, b, h1, p1, J);
            if (v1 == 0.0)
                continue;
            const double de2 = e[h1] - e[p1];
            for (int p2 : particles)
            {
                for (int h2 : holes)
                {
                    const double v2 = t_cp0(h1, p1, p2, h2, J);
                    if (v2 == 0.0)
                        continue;
                    const double v3 = t_cp0(p2, h2, c, d, J);
                    if (v3 == 0.0)
                        continue;
                    const double de1 = e[c] + e[h1] + e[h2] - e[p1] - e[p2] - e[d];
                    for (int i = 0; i < NE; ++i)
                    {
                        ans[i] += factor * v1 * v2 * v3 / ((e2b[i] + de1) * (e2b[i] + de2));
                    }
                }
            }
        }
    }
}

void MBPT::d2_hp_16a_4(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    const int factor = -1;
    for (int h1 : holes)
    {
        for (int p1 : particles)
        {
            const double v1 = t_cp0(a, b, h1, p1, J);
            if (v1 == 0.0)
                continue;
            for (int p2 : particles)
            {
                for (int h2 : holes)
                {
                    const double v2 = t_cp0(h1, p1, p2, h2, J);
                    if (v2 == 0.0)
                        continue;
                    const double v3 = t_cp0(p2, h2, c, d, J);
                    if (v3 == 0.0)
                        continue;
                    const double de1 = e[c] + e[h1] + e[h2] - e[p1] - e[p2] - e[d];
                    const double de2 = e[a] + e[c] + e[h2] - e[p2] - e[b] - e[d];
                    for (int i = 0; i < NE; ++i)
                    {
                        ans[i] += factor * v1 * v2 * v3 / ((e2b[i] + de1) * (e2b[i] + de2));
                    }
                }
            }
        }
    }
}

void MBPT::d2_hp_16b_1(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    const int j_min = std::max(std::abs(dj[a] - dj[c]), std::abs(dj[b] - dj[d])) / 2;
    const int j_max = std::min(dj[a] + dj[c], dj[b] + dj[d]) / 2;
    for (int jt = j_min; jt <= j_max; ++jt)
    {
        const double sixj = wigner_6j(dj[a], dj[b], 2 * J, dj[d], dj[c], 2 * jt);
        if (sixj == 0)
            continue;
        const double factor = iphase((dj[a] - dj[d]) / 2 + J + jt) * (2 * jt + 1) * sixj;
        for (int p1 : particles)
        {
            for (int h1 : holes)
            {
                const double v1 = r_cp0(a, c, p1, h1, jt);
                if (v1 == 0.0)
                    continue;
                const double de1 = e[a] + e[h1] - e[p1] - e[d];
                for (int h2 : holes)
                {
                    for (int p2 : particles)
                    {
                        const double v2 = r_cp0(p1, h1, h2, p2, jt);
                        if (v2 == 0.0)
                            continue;
                        const double v3 = r_cp0(h2, p2, b, d, jt);
                        if (v3 == 0.0)
                            continue;
                        const double de2 = e[a] + e[h1] + e[h2] - e[p1] - e[p2] - e[b];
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

void MBPT::d2_hp_16b_2(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    const int j_min = std::max(std::abs(dj[a] - dj[c]), std::abs(dj[b] - dj[d])) / 2;
    const int j_max = std::min(dj[a] + dj[c], dj[b] + dj[d]) / 2;
    for (int jt = j_min; jt <= j_max; ++jt)
    {
        const double sixj = wigner_6j(dj[a], dj[b], 2 * J, dj[d], dj[c], 2 * jt);
        if (sixj == 0)
            continue;
        const double factor = iphase((dj[a] - dj[d]) / 2 + J + jt) * (2 * jt + 1) * sixj;
        for (int p1 : particles)
        {
            for (int h1 : holes)
            {
                const double v1 = r_cp0(a, c, p1, h1, jt);
                if (v1 == 0.0)
                    continue;
                for (int h2 : holes)
                {
                    for (int p2 : particles)
                    {
                        const double v2 = r_cp0(p1, h1, h2, p2, jt);
                        if (v2 == 0.0)
                            continue;
                        const double v3 = r_cp0(h2, p2, b, d, jt);
                        if (v3 == 0.0)
                            continue;
                        const double de1 = e[c] + e[h2] - e[p2] - e[b];
                        const double de2 = e[a] + e[h1] + e[h2] - e[p1] - e[p2] - e[b];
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

void MBPT::d2_hp_16b_3(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    const int factor = -1;
    for (int p1 : particles)
    {
        for (int h1 : holes)
        {
            const double v1 = t_cp0(a, b, p1, h1, J);
            if (v1 == 0.0)
                continue;
            const double de1 = e[a] + e[c] + e[h1] - e[p1] - e[b] - e[d];
            for (int h2 : holes)
            {
                for (int p2 : particles)
                {
                    const double v2 = t_cp0(p1, h1, h2, p2, J);
                    if (v2 == 0.0)
                        continue;
                    const double v3 = t_cp0(h2, p2, c, d, J);
                    if (v3 == 0.0)
                        continue;
                    const double de2 = e[a] + e[h1] + e[h2] - e[p1] - e[p2] - e[b];
                    for (int i = 0; i < NE; ++i)
                    {
                        ans[i] += factor * v1 * v2 * v3 / ((e2b[i] + de1) * (e2b[i] + de2));
                    }
                }
            }
        }
    }
}

void MBPT::d2_hp_16b_4(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    const int factor = -1;
    for (int h2 : holes)
    {
        for (int p2 : particles)
        {
            if (is_valence(h2) && is_valence(p2))
                continue;
            const double v1 = t_cp0(h2, p2, c, d, J);
            if (v1 == 0.0)
                continue;
            const double de1 = e[h2] - e[p2];
            for (int p1 : particles)
            {
                for (int h1 : holes)
                {
                    const double v2 = t_cp0(a, b, p1, h1, J);
                    if (v2 == 0.0)
                        continue;
                    const double v3 = t_cp0(p1, h1, h2, p2, J);
                    if (v3 == 0.0)
                        continue;
                    const double de2 = e[a] + e[h1] + e[h2] - e[p1] - e[p2] - e[b];
                    for (int i = 0; i < NE; ++i)
                    {
                        ans[i] += factor * v1 * v2 * v3 / ((e2b[i] + de1) * (e2b[i] + de2));
                    }
                }
            }
        }
    }
}

void MBPT::d2_hp_12a_1(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    const int j1_min = std::max(std::abs(dj[a] - dj[d]), std::abs(dj[c] - dj[b])) / 2;
    const int j1_max = std::min(dj[a] + dj[d], dj[c] + dj[b]) / 2;
    for (int J1 = j1_min; J1 <= j1_max; ++J1)
    {
        const double sixj1 = wigner_6j(dj[a], dj[b], 2 * J, dj[c], dj[d], 2 * J1);
        if (sixj1 == 0.0)
            continue;
        const double factor1 = iphase((dj[a] - dj[d]) / 2 + J1) * (2 * J1 + 1) * sixj1;
        for (int p1 : particles)
        {
            for (int p2 : particles)
            {
                const double v1 = v_cp0(c, b, p1, p2, J1);
                if (v1 == 0.0)
                    continue;
                const double de2 = e[a] + e[c] - e[p1] - e[p2];
                const int j2_min = std::max(std::abs(dj[a] - dj[p1]), std::abs(dj[p2] - dj[d])) / 2;
                const int j2_max = std::min(dj[a] + dj[p1], dj[p2] + dj[d]) / 2;
                for (int J2 = j2_min; J2 <= j2_max; ++J2)
                {
                    const double sixj2 = wigner_6j(dj[p1], dj[p2], 2 * J1, dj[d], dj[a], 2 * J2);
                    if (sixj2 == 0.0)
                        continue;
                    const double factor2 = (2 * J2 + 1) * sixj2;
                    for (int p3 : particles)
                    {
                        for (int h : holes)
                        {
                            const double v2 = r_cp0(a, p1, p3, h, J2);
                            if (v2 == 0.0)
                                continue;
                            const double v3 = r_cp0(p3, h, p2, d, J2);
                            if (v3 == 0.0)
                                continue;
                            const double de1 = e[a] + e[c] + e[h] - e[p1] - e[p3] - e[d];
                            for (int i = 0; i < NE; ++i)
                            {
                                ans[i] += factor1 * factor2 * v1 * v2 * v3 / ((e2b[i] + de1) * (e2b[i] + de2));
                            }
                        }
                    }
                }
            }
        }
    }
}

void MBPT::d2_hp_12a_2(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    const int j1_min = std::max(std::abs(dj[a] - dj[d]), std::abs(dj[c] - dj[b])) / 2;
    const int j1_max = std::min(dj[a] + dj[d], dj[c] + dj[b]) / 2;
    for (int J1 = j1_min; J1 <= j1_max; ++J1)
    {
        const double sixj1 = wigner_6j(dj[a], dj[b], 2 * J, dj[c], dj[d], 2 * J1);
        if (sixj1 == 0.0)
            continue;
        const double factor1 = iphase((dj[a] - dj[d]) / 2 + J1) * (2 * J1 + 1) * sixj1;
        for (int p1 : particles)
        {
            for (int p2 : particles)
            {
                const double v1 = v_cp0(c, b, p1, p2, J1);
                if (v1 == 0.0)
                    continue;
                const double de2 = e[a] + e[c] - e[p1] - e[p2];
                const int j2_min = std::max(std::abs(dj[a] - dj[p1]), std::abs(dj[p2] - dj[d])) / 2;
                const int j2_max = std::min(dj[a] + dj[p1], dj[p2] + dj[d]) / 2;
                for (int J2 = j2_min; J2 <= j2_max; ++J2)
                {
                    const double sixj2 = wigner_6j(dj[p1], dj[p2], 2 * J1, dj[d], dj[a], 2 * J2);
                    if (sixj2 == 0.0)
                        continue;
                    const double factor2 = (2 * J2 + 1) * sixj2;
                    for (int p3 : particles)
                    {
                        for (int h : holes)
                        {
                            const double v2 = r_cp0(a, p1, h, p3, J2);
                            if (v2 == 0.0)
                                continue;
                            const double v3 = r_cp0(h, p3, p2, d, J2);
                            if (v3 == 0.0)
                                continue;
                            const double de1 = e[c] + e[h] - e[p2] - e[p3];
                            for (int i = 0; i < NE; ++i)
                            {
                                ans[i] += factor1 * factor2 * v1 * v2 * v3 / ((e2b[i] + de1) * (e2b[i] + de2));
                            }
                        }
                    }
                }
            }
        }
    }
}

void MBPT::d2_hp_12b_1(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    const int j1_min = std::max(std::abs(dj[a] - dj[d]), std::abs(dj[c] - dj[b])) / 2;
    const int j1_max = std::min(dj[a] + dj[d], dj[c] + dj[b]) / 2;
    for (int J1 = j1_min; J1 <= j1_max; ++J1)
    {
        const double sixj1 = wigner_6j(dj[a], dj[b], 2 * J, dj[c], dj[d], 2 * J1);
        if (sixj1 == 0.0)
            continue;
        const double factor1 = iphase((dj[c] - dj[b]) / 2 + J1) * (2 * J1 + 1) * sixj1;
        for (int p1 : particles)
        {
            for (int p2 : particles)
            {
                const double v1 = v_cp0(p1, p2, a, d, J1);
                if (v1 == 0.0)
                    continue;
                const double de1 = e[a] + e[c] - e[p1] - e[p2];
                const int j2_min = std::max(std::abs(dj[c] - dj[p1]), std::abs(dj[p2] - dj[b])) / 2;
                const int j2_max = std::min(dj[c] + dj[p1], dj[p2] + dj[b]) / 2;
                for (int J2 = j2_min; J2 <= j2_max; ++J2)
                {
                    const double sixj2 = wigner_6j(dj[p1], dj[p2], 2 * J1, dj[b], dj[c], 2 * J2);
                    if (sixj2 == 0.0)
                        continue;
                    const double factor2 = (2 * J2 + 1) * sixj2;
                    for (int p3 : particles)
                    {
                        for (int h : holes)
                        {
                            const double v2 = r_cp0(c, p1, p3, h, J2);
                            if (v2 == 0.0)
                                continue;
                            const double v3 = r_cp0(p3, h, p2, b, J2);
                            if (v3 == 0.0)
                                continue;
                            const double de2 = e[a] + e[c] + e[h] - e[p1] - e[p3] - e[b];
                            for (int i = 0; i < NE; ++i)
                            {
                                ans[i] += factor1 * factor2 * v1 * v2 * v3 / ((e2b[i] + de1) * (e2b[i] + de2));
                            }
                        }
                    }
                }
            }
        }
    }
}

void MBPT::d2_hp_12b_2(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    const int j1_min = std::max(std::abs(dj[a] - dj[d]), std::abs(dj[c] - dj[b])) / 2;
    const int j1_max = std::min(dj[a] + dj[d], dj[c] + dj[b]) / 2;
    for (int J1 = j1_min; J1 <= j1_max; ++J1)
    {
        const double sixj1 = wigner_6j(dj[a], dj[b], 2 * J, dj[c], dj[d], 2 * J1);
        if (sixj1 == 0.0)
            continue;
        const double factor1 = iphase((dj[c] - dj[b]) / 2 + J1) * (2 * J1 + 1) * sixj1;
        for (int p1 : particles)
        {
            for (int p2 : particles)
            {
                const double v1 = v_cp0(p1, p2, a, d, J1);
                if (v1 == 0.0)
                    continue;
                const double de1 = e[a] + e[c] - e[p1] - e[p2];
                const int j2_min = std::max(std::abs(dj[c] - dj[p1]), std::abs(dj[p2] - dj[b])) / 2;
                const int j2_max = std::min(dj[c] + dj[p1], dj[p2] + dj[b]) / 2;
                for (int J2 = j2_min; J2 <= j2_max; ++J2)
                {
                    const double sixj2 = wigner_6j(dj[p1], dj[p2], 2 * J1, dj[b], dj[c], 2 * J2);
                    if (sixj2 == 0.0)
                        continue;
                    const double factor2 = (2 * J2 + 1) * sixj2;
                    for (int p3 : particles)
                    {
                        for (int h : holes)
                        {
                            const double v2 = r_cp0(c, p1, h, p3, J2);
                            if (v2 == 0.0)
                                continue;
                            const double v3 = r_cp0(h, p3, p2, b, J2);
                            if (v3 == 0.0)
                                continue;
                            const double de2 = e[a] + e[h] - e[p2] - e[p3];
                            for (int i = 0; i < NE; ++i)
                            {
                                ans[i] += factor1 * factor2 * v1 * v2 * v3 / ((e2b[i] + de1) * (e2b[i] + de2));
                            }
                        }
                    }
                }
            }
        }
    }
}

void MBPT::d2_hp_13a_1(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    const int j1_min = std::max(std::abs(dj[a] - dj[d]), std::abs(dj[c] - dj[b])) / 2;
    const int j1_max = std::min(dj[a] + dj[d], dj[c] + dj[b]) / 2;
    for (int J1 = j1_min; J1 <= j1_max; ++J1)
    {
        const double sixj1 = wigner_6j(dj[a], dj[b], 2 * J, dj[c], dj[d], 2 * J1);
        if (sixj1 == 0.0)
            continue;
        const double factor1 = iphase((dj[a] + dj[d]) / 2 + J1) * (2 * J1 + 1) * sixj1;
        for (int h1 : holes)
        {
            for (int p1 : particles)
            {
                const double v1 = v_cp0(c, b, h1, p1, J1);
                if (v1 == 0.0)
                    continue;
                const int j2_min = std::max(std::abs(dj[a] - dj[h1]), std::abs(dj[p1] - dj[d])) / 2;
                const int j2_max = std::min(dj[a] + dj[h1], dj[p1] + dj[d]) / 2;
                for (int J2 = j2_min; J2 <= j2_max; ++J2)
                {
                    const double sixj2 = wigner_6j(dj[h1], dj[p1], 2 * J1, dj[d], dj[a], 2 * J2);
                    if (sixj2 == 0.0)
                        continue;
                    const double factor2 = (2 * J2 + 1) * sixj2;
                    for (int h2 : holes)
                    {
                        for (int p2 : particles)
                        {
                            const double v2 = r_cp0(a, h1, h2, p2, J2);
                            if (v2 == 0.0)
                                continue;
                            const double v3 = r_cp0(h2, p2, p1, d, J2);
                            if (v3 == 0.0)
                                continue;
                            const double de1 = e[c] + e[h2] - e[p1] - e[p2];
                            const double de2 = e[h1] + e[h2] - e[p2] - e[b];
                            for (int i = 0; i < NE; ++i)
                            {
                                ans[i] += factor1 * factor2 * v1 * v2 * v3 / ((e2b[i] + de1) * (e2b[i] + de2));
                            }
                        }
                    }
                }
            }
        }
    }
}

void MBPT::d2_hp_13a_2(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    const int j1_min = std::max(std::abs(dj[a] - dj[d]), std::abs(dj[c] - dj[b])) / 2;
    const int j1_max = std::min(dj[a] + dj[d], dj[c] + dj[b]) / 2;
    for (int J1 = j1_min; J1 <= j1_max; ++J1)
    {
        const double sixj1 = wigner_6j(dj[a], dj[b], 2 * J, dj[c], dj[d], 2 * J1);
        if (sixj1 == 0.0)
            continue;
        const double factor1 = iphase((dj[a] + dj[d]) / 2 + J1) * (2 * J1 + 1) * sixj1;
        for (int p1 : particles)
        {
            for (int h1 : holes)
            {
                const double v1 = v_cp0(c, b, p1, h1, J1);
                if (v1 == 0.0)
                    continue;
                const int j2_min = std::max(std::abs(dj[a] - dj[p1]), std::abs(dj[h1] - dj[d])) / 2;
                const int j2_max = std::min(dj[a] + dj[p1], dj[h1] + dj[d]) / 2;
                for (int J2 = j2_min; J2 <= j2_max; ++J2)
                {
                    const double sixj2 = wigner_6j(dj[p1], dj[h1], 2 * J1, dj[d], dj[a], 2 * J2);
                    if (sixj2 == 0.0)
                        continue;
                    const double factor2 = (2 * J2 + 1) * sixj2;
                    for (int p2 : particles)
                    {
                        for (int h2 : holes)
                        {
                            const double v2 = r_cp0(a, p1, p2, h2, J2);
                            if (v2 == 0.0)
                                continue;
                            const double v3 = r_cp0(p2, h2, h1, d, J2);
                            if (v3 == 0.0)
                                continue;
                            const double de1 = e[a] + e[c] + e[h2] - e[p1] - e[p2] - e[d];
                            const double de2 = e[a] + e[h1] + e[h2] - e[p2] - e[b] - e[d];
                            for (int i = 0; i < NE; ++i)
                            {
                                ans[i] += factor1 * factor2 * v1 * v2 * v3 / ((e2b[i] + de1) * (e2b[i] + de2));
                            }
                        }
                    }
                }
            }
        }
    }
}

void MBPT::d2_hp_13b_1(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    const int j1_min = std::max(std::abs(dj[a] - dj[d]), std::abs(dj[c] - dj[b])) / 2;
    const int j1_max = std::min(dj[a] + dj[d], dj[c] + dj[b]) / 2;
    for (int J1 = j1_min; J1 <= j1_max; ++J1)
    {
        const double sixj1 = wigner_6j(dj[a], dj[b], 2 * J, dj[c], dj[d], 2 * J1);
        if (sixj1 == 0.0)
            continue;
        const double factor1 = iphase((dj[b] + dj[c]) / 2 + J1) * (2 * J1 + 1) * sixj1;
        for (int h1 : holes)
        {
            for (int p1 : particles)
            {
                const double v1 = v_cp0(h1, p1, a, d, J1);
                if (v1 == 0.0)
                    continue;
                const int j2_min = std::max(std::abs(dj[c] - dj[h1]), std::abs(dj[p1] - dj[b])) / 2;
                const int j2_max = std::min(dj[c] + dj[h1], dj[p1] + dj[b]) / 2;
                for (int J2 = j2_min; J2 <= j2_max; ++J2)
                {
                    const double sixj2 = wigner_6j(dj[h1], dj[p1], 2 * J1, dj[b], dj[c], 2 * J2);
                    if (sixj2 == 0.0)
                        continue;
                    const double factor2 = (2 * J2 + 1) * sixj2;
                    for (int h2 : holes)
                    {
                        for (int p2 : particles)
                        {
                            const double v2 = r_cp0(c, h1, h2, p2, J2);
                            if (v2 == 0.0)
                                continue;
                            const double v3 = r_cp0(h2, p2, p1, b, J2);
                            if (v3 == 0.0)
                                continue;
                            const double de1 = e[h1] + e[h2] - e[p2] - e[d];
                            const double de2 = e[a] + e[h2] - e[p1] - e[p2];
                            for (int i = 0; i < NE; ++i)
                            {
                                ans[i] += factor1 * factor2 * v1 * v2 * v3 / ((e2b[i] + de1) * (e2b[i] + de2));
                            }
                        }
                    }
                }
            }
        }
    }
}

void MBPT::d2_hp_13b_2(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    const int j1_min = std::max(std::abs(dj[a] - dj[d]), std::abs(dj[c] - dj[b])) / 2;
    const int j1_max = std::min(dj[a] + dj[d], dj[c] + dj[b]) / 2;
    for (int J1 = j1_min; J1 <= j1_max; ++J1)
    {
        const double sixj1 = wigner_6j(dj[a], dj[b], 2 * J, dj[c], dj[d], 2 * J1);
        if (sixj1 == 0.0)
            continue;
        const double factor1 = iphase((dj[b] + dj[c]) / 2 + J1) * (2 * J1 + 1) * sixj1;
        for (int p1 : particles)
        {
            for (int h1 : holes)
            {
                const double v1 = v_cp0(p1, h1, a, d, J1);
                if (v1 == 0.0)
                    continue;
                const int j2_min = std::max(std::abs(dj[c] - dj[p1]), std::abs(dj[h1] - dj[b])) / 2;
                const int j2_max = std::min(dj[c] + dj[p1], dj[h1] + dj[b]) / 2;
                for (int J2 = j2_min; J2 <= j2_max; ++J2)
                {
                    const double sixj2 = wigner_6j(dj[p1], dj[h1], 2 * J1, dj[b], dj[c], 2 * J2);
                    if (sixj2 == 0.0)
                        continue;
                    const double factor2 = (2 * J2 + 1) * sixj2;
                    for (int p2 : particles)
                    {
                        for (int h2 : holes)
                        {
                            const double v2 = r_cp0(c, p1, p2, h2, J2);
                            if (v2 == 0.0)
                                continue;
                            const double v3 = r_cp0(p2, h2, h1, b, J2);
                            if (v3 == 0.0)
                                continue;
                            const double de1 = e[c] + e[h1] + e[h2] - e[p2] - e[b] - e[d];
                            const double de2 = e[a] + e[c] + e[h2] - e[p1] - e[p2] - e[b];
                            for (int i = 0; i < NE; ++i)
                            {
                                ans[i] += factor1 * factor2 * v1 * v2 * v3 / ((e2b[i] + de1) * (e2b[i] + de2));
                            }
                        }
                    }
                }
            }
        }
    }
}

void MBPT::d2_hp_14a_1(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    const int j1_min = std::max(std::abs(dj[a] - dj[d]), std::abs(dj[c] - dj[b])) / 2;
    const int j1_max = std::min(dj[a] + dj[d], dj[c] + dj[b]) / 2;
    for (int J1 = j1_min; J1 <= j1_max; ++J1)
    {
        const double sixj1 = wigner_6j(dj[a], dj[b], 2 * J, dj[c], dj[d], 2 * J1);
        if (sixj1 == 0.0)
            continue;
        const double factor1 = iphase((dj[a] - dj[d]) / 2 + J1) * (2 * J1 + 1) * sixj1;
        for (int h1 : holes)
        {
            for (int h2 : holes)
            {
                const double v1 = v_cp0(c, b, h1, h2, J1);
                if (v1 == 0.0)
                    continue;
                const double de1 = e[h1] + e[h2] - e[b] - e[d];
                const int j2_min = std::max(std::abs(dj[a] - dj[h1]), std::abs(dj[h2] - dj[d])) / 2;
                const int j2_max = std::min(dj[a] + dj[h1], dj[h2] + dj[d]) / 2;
                for (int J2 = j2_min; J2 <= j2_max; ++J2)
                {
                    const double sixj2 = wigner_6j(dj[h1], dj[h2], 2 * J1, dj[d], dj[a], 2 * J2);
                    if (sixj2 == 0.0)
                        continue;
                    const double factor2 = (2 * J2 + 1) * sixj2;
                    for (int h3 : holes)
                    {
                        for (int p : particles)
                        {
                            const double v2 = r_cp0(a, h1, h3, p, J2);
                            if (v2 == 0.0)
                                continue;
                            const double v3 = r_cp0(h3, p, h2, d, J2);
                            if (v3 == 0.0)
                                continue;
                            const double de2 = e[h1] + e[h3] - e[p] - e[b];
                            for (int i = 0; i < NE; ++i)
                            {
                                ans[i] += factor1 * factor2 * v1 * v2 * v3 / ((e2b[i] + de1) * (e2b[i] + de2));
                            }
                        }
                    }
                }
            }
        }
    }
}

void MBPT::d2_hp_14a_2(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    const int j1_min = std::max(std::abs(dj[a] - dj[d]), std::abs(dj[c] - dj[b])) / 2;
    const int j1_max = std::min(dj[a] + dj[d], dj[c] + dj[b]) / 2;
    for (int J1 = j1_min; J1 <= j1_max; ++J1)
    {
        const double sixj1 = wigner_6j(dj[a], dj[b], 2 * J, dj[c], dj[d], 2 * J1);
        if (sixj1 == 0.0)
            continue;
        const double factor1 = iphase((dj[a] - dj[d]) / 2 + J1) * (2 * J1 + 1) * sixj1;
        for (int h1 : holes)
        {
            for (int h2 : holes)
            {
                const double v1 = v_cp0(c, b, h1, h2, J1);
                if (v1 == 0.0)
                    continue;
                const double de1 = e[h1] + e[h2] - e[b] - e[d];
                const int j2_min = std::max(std::abs(dj[a] - dj[h1]), std::abs(dj[h2] - dj[d])) / 2;
                const int j2_max = std::min(dj[a] + dj[h1], dj[h2] + dj[d]) / 2;
                for (int J2 = j2_min; J2 <= j2_max; ++J2)
                {
                    const double sixj2 = wigner_6j(dj[h1], dj[h2], 2 * J1, dj[d], dj[a], 2 * J2);
                    if (sixj2 == 0.0)
                        continue;
                    const double factor2 = (2 * J2 + 1) * sixj2;
                    for (int h3 : holes)
                    {
                        for (int p : particles)
                        {
                            const double v2 = r_cp0(a, h1, p, h3, J2);
                            if (v2 == 0.0)
                                continue;
                            const double v3 = r_cp0(p, h3, h2, d, J2);
                            if (v3 == 0.0)
                                continue;
                            const double de2 = e[a] + e[h2] + e[h3] - e[p] - e[b] - e[d];
                            for (int i = 0; i < NE; ++i)
                            {
                                ans[i] += factor1 * factor2 * v1 * v2 * v3 / ((e2b[i] + de1) * (e2b[i] + de2));
                            }
                        }
                    }
                }
            }
        }
    }
}

void MBPT::d2_hp_14b_1(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    const int j1_min = std::max(std::abs(dj[a] - dj[d]), std::abs(dj[c] - dj[b])) / 2;
    const int j1_max = std::min(dj[a] + dj[d], dj[c] + dj[b]) / 2;
    for (int J1 = j1_min; J1 <= j1_max; ++J1)
    {
        const double sixj1 = wigner_6j(dj[a], dj[b], 2 * J, dj[c], dj[d], 2 * J1);
        if (sixj1 == 0.0)
            continue;
        const double factor1 = iphase((dj[c] - dj[b]) / 2 + J1) * (2 * J1 + 1) * sixj1;
        for (int h1 : holes)
        {
            for (int h2 : holes)
            {
                const double v1 = v_cp0(h1, h2, a, d, J1);
                if (v1 == 0.0)
                    continue;
                const double de1 = e[h1] + e[h2] - e[b] - e[d];
                const int j2_min = std::max(std::abs(dj[c] - dj[h1]), std::abs(dj[h2] - dj[b])) / 2;
                const int j2_max = std::min(dj[c] + dj[h1], dj[h2] + dj[b]) / 2;
                for (int J2 = j2_min; J2 <= j2_max; ++J2)
                {
                    const double sixj2 = wigner_6j(dj[h1], dj[h2], 2 * J1, dj[b], dj[c], 2 * J2);
                    if (sixj2 == 0.0)
                        continue;
                    const double factor2 = (2 * J2 + 1) * sixj2;
                    for (int h3 : holes)
                    {
                        for (int p : particles)
                        {
                            const double v2 = r_cp0(c, h1, h3, p, J2);
                            if (v2 == 0.0)
                                continue;
                            const double v3 = r_cp0(h3, p, h2, b, J2);
                            if (v3 == 0.0)
                                continue;
                            const double de2 = e[h1] + e[h3] - e[p] - e[d];
                            for (int i = 0; i < NE; ++i)
                            {
                                ans[i] += factor1 * factor2 * v1 * v2 * v3 / ((e2b[i] + de1) * (e2b[i] + de2));
                            }
                        }
                    }
                }
            }
        }
    }
}

void MBPT::d2_hp_14b_2(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    const int j1_min = std::max(std::abs(dj[a] - dj[d]), std::abs(dj[c] - dj[b])) / 2;
    const int j1_max = std::min(dj[a] + dj[d], dj[c] + dj[b]) / 2;
    for (int J1 = j1_min; J1 <= j1_max; ++J1)
    {
        const double sixj1 = wigner_6j(dj[a], dj[b], 2 * J, dj[c], dj[d], 2 * J1);
        if (sixj1 == 0.0)
            continue;
        const double factor1 = iphase((dj[c] - dj[b]) / 2 + J1) * (2 * J1 + 1) * sixj1;
        for (int h1 : holes)
        {
            for (int h2 : holes)
            {
                const double v1 = v_cp0(h1, h2, a, d, J1);
                if (v1 == 0.0)
                    continue;
                const double de1 = e[h1] + e[h2] - e[b] - e[d];
                const int j2_min = std::max(std::abs(dj[c] - dj[h1]), std::abs(dj[h2] - dj[b])) / 2;
                const int j2_max = std::min(dj[c] + dj[h1], dj[h2] + dj[b]) / 2;
                for (int J2 = j2_min; J2 <= j2_max; ++J2)
                {
                    const double sixj2 = wigner_6j(dj[h1], dj[h2], 2 * J1, dj[b], dj[c], 2 * J2);
                    if (sixj2 == 0.0)
                        continue;
                    const double factor2 = (2 * J2 + 1) * sixj2;
                    for (int h3 : holes)
                    {
                        for (int p : particles)
                        {
                            const double v2 = r_cp0(c, h1, p, h3, J2);
                            if (v2 == 0.0)
                                continue;
                            const double v3 = r_cp0(p, h3, h2, b, J2);
                            if (v3 == 0.0)
                                continue;
                            const double de2 = e[c] + e[h2] + e[h3] - e[p] - e[b] - e[d];
                            for (int i = 0; i < NE; ++i)
                            {
                                ans[i] += factor1 * factor2 * v1 * v2 * v3 / ((e2b[i] + de1) * (e2b[i] + de2));
                            }
                        }
                    }
                }
            }
        }
    }
}

void MBPT::d2_hp_17a_1(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    const int j1_min = std::max(std::abs(dj[a] - dj[c]), std::abs(dj[b] - dj[d])) / 2;
    const int j1_max = std::min(dj[a] + dj[c], dj[b] + dj[d]) / 2;
    for (int J1 = j1_min; J1 <= j1_max; ++J1)
    {
        const double sixj1 = wigner_6j(dj[a], dj[b], 2 * J, dj[d], dj[c], 2 * J1);
        if (sixj1 == 0.0)
            continue;
        const double factor1 = (2 * J1 + 1) * sixj1;
        for (int h1 : holes)
        {
            for (int p1 : particles)
            {
                const double v1 = r_cp0(a, c, h1, p1, J1);
                if (v1 == 0.0)
                    continue;
                const double de2 = e[c] + e[h1] - e[p1] - e[b];
                const int j2_min = std::max(std::abs(dj[h1] - dj[b]), std::abs(dj[p1] - dj[d])) / 2;
                const int j2_max = std::min(dj[h1] + dj[b], dj[p1] + dj[d]) / 2;
                for (int J2 = j2_min; J2 <= j2_max; ++J2)
                {
                    const double sixj2 = wigner_6j(dj[h1], dj[p1], 2 * J1, dj[d], dj[b], 2 * J2);
                    if (sixj2 == 0.0)
                        continue;
                    const double factor2 = iphase((dj[a] - dj[h1]) / 2 + J + J2) * (2 * J2 + 1) * sixj2;
                    for (int h2 : holes)
                    {
                        for (int p2 : particles)
                        {
                            const double v2 = t_cp0(h1, b, h2, p2, J2);
                            if (v2 == 0.0)
                                continue;
                            const double v3 = t_cp0(h2, p2, p1, d, J2);
                            if (v3 == 0.0)
                                continue;
                            const double de1 = e[c] + e[h2] - e[p1] - e[p2];
                            for (int i = 0; i < NE; ++i)
                            {
                                ans[i] += factor1 * factor2 * v1 * v2 * v3 / ((e2b[i] + de1) * (e2b[i] + de2));
                            }
                        }
                    }
                }
            }
        }
    }
}

void MBPT::d2_hp_17a_2(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    const int j1_min = std::max(std::abs(dj[a] - dj[c]), std::abs(dj[b] - dj[d])) / 2;
    const int j1_max = std::min(dj[a] + dj[c], dj[b] + dj[d]) / 2;
    for (int J1 = j1_min; J1 <= j1_max; ++J1)
    {
        const double sixj1 = wigner_6j(dj[a], dj[b], 2 * J, dj[d], dj[c], 2 * J1);
        if (sixj1 == 0.0)
            continue;
        const double factor1 = (2 * J1 + 1) * sixj1;
        for (int p1 : particles)
        {
            for (int h1 : holes)
            {
                const double v1 = r_cp0(p1, h1, b, d, J1);
                if (v1 == 0.0)
                    continue;
                const double de2 = e[a] + e[h1] - e[p1] - e[d];
                const int j2_min = std::max(std::abs(dj[a] - dj[p1]), std::abs(dj[c] - dj[h1])) / 2;
                const int j2_max = std::min(dj[a] + dj[p1], dj[c] + dj[h1]) / 2;
                for (int J2 = j2_min; J2 <= j2_max; ++J2)
                {
                    const double sixj2 = wigner_6j(dj[a], dj[c], 2 * J1, dj[h1], dj[p1], 2 * J2);
                    if (sixj2 == 0.0)
                        continue;
                    const double factor2 = iphase((dj[d] - dj[h1]) / 2 + J + J2) * (2 * J2 + 1) * sixj2;
                    for (int p2 : particles)
                    {
                        for (int h2 : holes)
                        {
                            const double v2 = t_cp0(a, p1, p2, h2, J2);
                            if (v2 == 0.0)
                                continue;
                            const double v3 = t_cp0(p2, h2, c, h1, J2);
                            if (v3 == 0.0)
                                continue;
                            const double de1 = e[a] + e[c] + e[h2] - e[p1] - e[p2] - e[d];
                            for (int i = 0; i < NE; ++i)
                            {
                                ans[i] += factor1 * factor2 * v1 * v2 * v3 / ((e2b[i] + de1) * (e2b[i] + de2));
                            }
                        }
                    }
                }
            }
        }
    }
}

void MBPT::d2_hp_17a_3(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    for (int h1 : holes)
    {
        for (int p1 : particles)
        {
            if (is_valence(h1) && is_valence(p1))
                continue;
            const double v1 = t_cp0(a, b, h1, p1, J);
            if (v1 == 0.0)
                continue;
            const double de2 = e[h1] - e[p1];
            const int j_min = std::max(std::abs(dj[h1] - dj[c]), std::abs(dj[p1] - dj[d])) / 2;
            const int j_max = std::min(dj[h1] + dj[c], dj[p1] + dj[d]) / 2;
            for (int J1 = j_min; J1 <= j_max; ++J1)
            {
                const double sixj = wigner_6j(dj[h1], dj[p1], 2 * J, dj[d], dj[c], 2 * J1);
                if (sixj == 0.0)
                    continue;
                const double factor = iphase((dj[h1] + dj[d]) / 2 + J + J1) * (2 * J1 + 1) * sixj;
                for (int h2 : holes)
                {
                    for (int p2 : particles)
                    {
                        const double v2 = r_cp0(h1, c, h2, p2, J1);
                        if (v2 == 0.0)
                            continue;
                        const double v3 = r_cp0(h2, p2, p1, d, J1);
                        if (v3 == 0.0)
                            continue;
                        const double de1 = e[c] + e[h2] - e[p1] - e[p2];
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

void MBPT::d2_hp_17a_4(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    for (int p1 : particles)
    {
        for (int h1 : holes)
        {
            const double v1 = t_cp0(p1, h1, c, d, J);
            if (v1 == 0.0)
                continue;
            const double de2 = e[a] + e[c] + e[h1] - e[p1] - e[b] - e[d];
            const int j_min = std::max(std::abs(dj[a] - dj[p1]), std::abs(dj[b] - dj[h1])) / 2;
            const int j_max = std::min(dj[a] + dj[p1], dj[b] + dj[h1]) / 2;
            for (int J1 = j_min; J1 <= j_max; ++J1)
            {
                const double sixj = wigner_6j(dj[a], dj[b], 2 * J, dj[h1], dj[p1], 2 * J1);
                if (sixj == 0.0)
                    continue;
                const double factor = iphase((dj[a] + dj[h1]) / 2 + J + J1) * (2 * J1 + 1) * sixj;
                for (int p2 : particles)
                {
                    for (int h2 : holes)
                    {
                        const double v2 = r_cp0(a, p1, p2, h2, J1);
                        if (v2 == 0.0)
                            continue;
                        const double v3 = r_cp0(p2, h2, b, h1, J1);
                        if (v3 == 0.0)
                            continue;
                        const double de1 = e[a] + e[c] + e[h2] - e[p1] - e[p2] - e[d];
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

void MBPT::d2_hp_17b_1(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    const int j1_min = std::max(std::abs(dj[a] - dj[c]), std::abs(dj[b] - dj[d])) / 2;
    const int j1_max = std::min(dj[a] + dj[c], dj[b] + dj[d]) / 2;
    for (int J1 = j1_min; J1 <= j1_max; ++J1)
    {
        const double sixj1 = wigner_6j(dj[a], dj[b], 2 * J, dj[d], dj[c], 2 * J1);
        if (sixj1 == 0.0)
            continue;
        const double factor1 = (2 * J1 + 1) * sixj1;
        for (int p1 : particles)
        {
            for (int h1 : holes)
            {
                const double v1 = r_cp0(a, c, p1, h1, J1);
                if (v1 == 0.0)
                    continue;
                const double de1 = e[a] + e[h1] - e[p1] - e[d];
                const int j2_min = std::max(std::abs(dj[p1] - dj[b]), std::abs(dj[h1] - dj[d])) / 2;
                const int j2_max = std::min(dj[p1] + dj[b], dj[h1] + dj[d]) / 2;
                for (int J2 = j2_min; J2 <= j2_max; ++J2)
                {
                    const double sixj2 = wigner_6j(dj[p1], dj[h1], 2 * J1, dj[d], dj[b], 2 * J2);
                    if (sixj2 == 0.0)
                        continue;
                    const double factor2 = iphase((dj[a] - dj[p1]) / 2 + J + J2) * (2 * J2 + 1) * sixj2;
                    for (int h2 : holes)
                    {
                        for (int p2 : particles)
                        {
                            const double v2 = t_cp0(p1, b, h2, p2, J2);
                            if (v2 == 0.0)
                                continue;
                            const double v3 = t_cp0(h2, p2, h1, d, J2);
                            if (v3 == 0.0)
                                continue;
                            const double de2 = e[a] + e[h2] - e[p1] - e[p2];
                            for (int i = 0; i < NE; ++i)
                            {
                                ans[i] += factor1 * factor2 * v1 * v2 * v3 / ((e2b[i] + de1) * (e2b[i] + de2));
                            }
                        }
                    }
                }
            }
        }
    }
}

void MBPT::d2_hp_17b_2(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    const int j1_min = std::max(std::abs(dj[a] - dj[c]), std::abs(dj[b] - dj[d])) / 2;
    const int j1_max = std::min(dj[a] + dj[c], dj[b] + dj[d]) / 2;
    for (int J1 = j1_min; J1 <= j1_max; ++J1)
    {
        const double sixj1 = wigner_6j(dj[a], dj[b], 2 * J, dj[d], dj[c], 2 * J1);
        if (sixj1 == 0.0)
            continue;
        const double factor1 = (2 * J1 + 1) * sixj1;
        for (int h1 : holes)
        {
            for (int p1 : particles)
            {
                const double v1 = r_cp0(h1, p1, b, d, J1);
                if (v1 == 0.0)
                    continue;
                const double de1 = e[c] + e[h1] - e[p1] - e[b];
                const int j2_min = std::max(std::abs(dj[a] - dj[h1]), std::abs(dj[c] - dj[p1])) / 2;
                const int j2_max = std::min(dj[a] + dj[h1], dj[c] + dj[p1]) / 2;
                for (int J2 = j2_min; J2 <= j2_max; ++J2)
                {
                    const double sixj2 = wigner_6j(dj[a], dj[c], 2 * J1, dj[p1], dj[h1], 2 * J2);
                    if (sixj2 == 0.0)
                        continue;
                    const double factor2 = iphase((dj[d] - dj[p1]) / 2 + J + J2) * (2 * J2 + 1) * sixj2;
                    for (int p2 : particles)
                    {
                        for (int h2 : holes)
                        {
                            const double v2 = t_cp0(a, h1, p2, h2, J2);
                            if (v2 == 0.0)
                                continue;
                            const double v3 = t_cp0(p2, h2, c, p1, J2);
                            if (v3 == 0.0)
                                continue;
                            const double de2 = e[a] + e[c] + e[h2] - e[p1] - e[p2] - e[b];
                            for (int i = 0; i < NE; ++i)
                            {
                                ans[i] += factor1 * factor2 * v1 * v2 * v3 / ((e2b[i] + de1) * (e2b[i] + de2));
                            }
                        }
                    }
                }
            }
        }
    }
}

void MBPT::d2_hp_17b_3(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    for (int p1 : particles)
    {
        for (int h1 : holes)
        {
            const double v1 = t_cp0(a, b, p1, h1, J);
            if (v1 == 0.0)
                continue;
            const double de1 = e[a] + e[c] + e[h1] - e[p1] - e[b] - e[d];
            const int j_min = std::max(std::abs(dj[p1] - dj[c]), std::abs(dj[h1] - dj[d])) / 2;
            const int j_max = std::min(dj[p1] + dj[c], dj[h1] + dj[d]) / 2;
            for (int J1 = j_min; J1 <= j_max; ++J1)
            {
                const double sixj = wigner_6j(dj[p1], dj[h1], 2 * J, dj[d], dj[c], 2 * J1);
                if (sixj == 0.0)
                    continue;
                const double factor = iphase((dj[p1] + dj[d]) / 2 + J + J1) * (2 * J1 + 1) * sixj;
                for (int h2 : holes)
                {
                    for (int p2 : particles)
                    {
                        const double v2 = r_cp0(p1, c, h2, p2, J1);
                        if (v2 == 0.0)
                            continue;
                        const double v3 = r_cp0(h2, p2, h1, d, J1);
                        if (v3 == 0.0)
                            continue;
                        const double de2 = e[a] + e[c] + e[h2] - e[p1] - e[p2] - e[b];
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

void MBPT::d2_hp_17b_4(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    for (int h1 : holes)
    {
        for (int p1 : particles)
        {
            if (is_valence(h1) && is_valence(p1))
                continue;
            const double v1 = t_cp0(h1, p1, c, d, J);
            if (v1 == 0.0)
                continue;
            const double de1 = e[h1] - e[p1];
            const int j_min = std::max(std::abs(dj[a] - dj[h1]), std::abs(dj[b] - dj[p1])) / 2;
            const int j_max = std::min(dj[a] + dj[h1], dj[b] + dj[p1]) / 2;
            for (int J1 = j_min; J1 <= j_max; ++J1)
            {
                const double sixj = wigner_6j(dj[a], dj[b], 2 * J, dj[p1], dj[h1], 2 * J1);
                if (sixj == 0.0)
                    continue;
                const double factor = iphase((dj[a] + dj[p1]) / 2 + J + J1) * (2 * J1 + 1) * sixj;
                for (int p2 : particles)
                {
                    for (int h2 : holes)
                    {
                        const double v2 = r_cp0(a, h1, p2, h2, J1);
                        if (v2 == 0.0)
                            continue;
                        const double v3 = r_cp0(p2, h2, b, p1, J1);
                        if (v3 == 0.0)
                            continue;
                        const double de2 = e[a] + e[h2] - e[p1] - e[p2];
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

void MBPT::d2_hp_18a_1(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    const int j1_min = std::max(std::abs(dj[a] - dj[c]), std::abs(dj[b] - dj[d])) / 2;
    const int j1_max = std::min(dj[a] + dj[c], dj[b] + dj[d]) / 2;
    for (int J1 = j1_min; J1 <= j1_max; ++J1)
    {
        const double sixj1 = wigner_6j(dj[a], dj[b], 2 * J, dj[d], dj[c], 2 * J1);
        if (sixj1 == 0.0)
            continue;
        const double factor1 = (2 * J1 + 1) * sixj1;
        for (int p1 : particles)
        {
            for (int h1 : holes)
            {
                const double v1 = r_cp0(p1, h1, b, d, J1);
                if (v1 == 0.0)
                    continue;
                const double de2 = e[a] + e[h1] - e[p1] - e[d];
                const int j2_min = std::max(std::abs(dj[a] - dj[p1]), std::abs(dj[c] - dj[h1])) / 2;
                const int j2_max = std::min(dj[a] + dj[p1], dj[c] + dj[h1]) / 2;
                for (int J2 = j2_min; J2 <= j2_max; ++J2)
                {
                    const double sixj2 = wigner_6j(dj[a], dj[c], 2 * J1, dj[h1], dj[p1], 2 * J2);
                    if (sixj2 == 0.0)
                        continue;
                    const double factor2 = iphase((dj[d] - dj[h1]) / 2 + J + J2) * (2 * J2 + 1) * sixj2;
                    for (int h2 : holes)
                    {
                        for (int p2 : particles)
                        {
                            const double v2 = t_cp0(a, p1, h2, p2, J2);
                            if (v2 == 0.0)
                                continue;
                            const double v3 = t_cp0(p2, h2, c, h1, J2);
                            if (v3 == 0.0)
                                continue;
                            const double de1 = e[h1] + e[h2] - e[p2] - e[d];
                            for (int i = 0; i < NE; ++i)
                            {
                                ans[i] += factor1 * factor2 * v1 * v2 * v3 / ((e2b[i] + de1) * (e2b[i] + de2));
                            }
                        }
                    }
                }
            }
        }
    }
}

void MBPT::d2_hp_18a_2(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    const int j1_min = std::max(std::abs(dj[a] - dj[c]), std::abs(dj[b] - dj[d])) / 2;
    const int j1_max = std::min(dj[a] + dj[c], dj[b] + dj[d]) / 2;
    for (int J1 = j1_min; J1 < j1_max; ++J1)
    {
        const double sixj1 = wigner_6j(dj[a], dj[b], 2 * J, dj[d], dj[c], 2 * J1);
        if (sixj1 == 0.0)
            continue;
        const double factor1 = (2 * J1 + 1) * sixj1;
        for (int h1 : holes)
        {
            for (int p1 : particles)
            {
                const double v1 = r_cp0(a, c, h1, p1, J1);
                if (v1 == 0.0)
                    continue;
                const double de2 = e[c] + e[h1] - e[p1] - e[b];
                const int j2_min = std::max(std::abs(dj[h1] - dj[b]), std::abs(dj[p1] - dj[d])) / 2;
                const int j2_max = std::min(dj[h1] + dj[b], dj[p1] + dj[d]) / 2;
                for (int J2 = j2_min; J2 <= j2_max; ++J2)
                {
                    const double sixj2 = wigner_6j(dj[h1], dj[p1], 2 * J1, dj[d], dj[b], 2 * J2);
                    if (sixj2 == 0.0)
                        continue;
                    const double factor2 = iphase((dj[a] - dj[h1]) / 2 + J + J2) * (2 * J2 + 1) * sixj2;
                    for (int p2 : particles)
                    {
                        for (int h2 : holes)
                        {
                            const double v2 = t_cp0(h1, b, p2, h2, J2);
                            if (v2 == 0.0)
                                continue;
                            const double v3 = t_cp0(p2, h2, p1, d, J2);
                            if (v3 == 0.0)
                                continue;
                            const double de1 = e[c] + e[h1] + e[h2] - e[p2] - e[b] - e[d];
                            for (int i = 0; i < NE; ++i)
                            {
                                ans[i] += factor1 * factor2 * v1 * v2 * v3 / ((e2b[i] + de1) * (e2b[i] + de2));
                            }
                        }
                    }
                }
            }
        }
    }
}

void MBPT::d2_hp_18a_3(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    for (int p1 : particles)
    {
        for (int h1 : holes)
        {
            const double v1 = t_cp0(p1, h1, c, d, J);
            if (v1 == 0.0)
                continue;
            const double de2 = e[a] + e[c] + e[h1] - e[p1] - e[b] - e[d];
            const int j_min = std::max(std::abs(dj[a] - dj[p1]), std::abs(dj[b] - dj[h1])) / 2;
            const int j_max = std::min(dj[a] + dj[p1], dj[b] + dj[h1]) / 2;
            for (int J1 = j_min; J1 <= j_max; ++J1)
            {
                const double sixj = wigner_6j(dj[a], dj[b], 2 * J, dj[h1], dj[p1], 2 * J1);
                if (sixj == 0.0)
                    continue;
                const double factor = iphase((dj[a] + dj[h1]) / 2 + J + J1) * (2 * J1 + 1) * sixj;
                for (int h2 : holes)
                {
                    for (int p2 : particles)
                    {
                        const double v2 = r_cp0(a, p1, h2, p2, J1);
                        if (v2 == 0.0)
                            continue;
                        const double v3 = r_cp0(h2, p2, b, h1, J1);
                        if (v3 == 0.0)
                            continue;
                        const double de1 = e[c] + e[h1] + e[h2] - e[p2] - e[b] - e[d];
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

void MBPT::d2_hp_18a_4(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    for (int h1 : holes)
    {
        for (int p1 : particles)
        {
            if (is_valence(h1) && is_valence(p1))
                continue;
            const double v1 = t_cp0(a, b, h1, p1, J);
            if (v1 == 0.0)
                continue;
            const double de2 = e[h1] - e[p1];
            const int j_min = std::max(std::abs(dj[h1] - dj[c]), std::abs(dj[p1] - dj[d])) / 2;
            const int j_max = std::min(dj[h1] + dj[c], dj[p1] + dj[d]) / 2;
            for (int J1 = j_min; J1 <= j_max; ++J1)
            {
                const double sixj = wigner_6j(dj[h1], dj[p1], 2 * J, dj[d], dj[c], 2 * J1);
                if (sixj == 0.0)
                    continue;
                const double factor = iphase((dj[h1] + dj[d]) / 2 + J + J1) * (2 * J1 + 1) * sixj;
                for (int p2 : particles)
                {
                    for (int h2 : holes)
                    {
                        const double v2 = r_cp0(h1, c, p2, h2, J1);
                        if (v2 == 0.0)
                            continue;
                        const double v3 = r_cp0(p2, h2, p1, d, J1);
                        if (v3 == 0.0)
                            continue;
                        const double de1 = e[h1] + e[h2] - e[p2] - e[d];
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

void MBPT::d2_hp_18b_1(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    const int j1_min = std::max(std::abs(dj[a] - dj[c]), std::abs(dj[b] - dj[d])) / 2;
    const int j1_max = std::min(dj[a] + dj[c], dj[b] + dj[d]) / 2;
    for (int J1 = j1_min; J1 <= j1_max; ++J1)
    {
        const double sixj1 = wigner_6j(dj[a], dj[b], 2 * J, dj[d], dj[c], 2 * J1);
        if (sixj1 == 0.0)
            continue;
        const double factor1 = (2 * J1 + 1) * sixj1;
        for (int h1 : holes)
        {
            for (int p1 : particles)
            {
                const double v1 = r_cp0(h1, p1, b, d, J1);
                if (v1 == 0.0)
                    continue;
                const double de2 = e[c] + e[h1] - e[p1] - e[b];
                const int j2_min = std::max(std::abs(dj[a] - dj[h1]), std::abs(dj[c] - dj[p1])) / 2;
                const int j2_max = std::min(dj[a] + dj[h1], dj[c] + dj[p1]) / 2;
                for (int J2 = j2_min; J2 <= j2_max; ++J2)
                {
                    const double sixj2 = wigner_6j(dj[a], dj[c], 2 * J1, dj[p1], dj[h1], 2 * J2);
                    if (sixj2 == 0.0)
                        continue;
                    const double factor2 = iphase((dj[d] - dj[p1]) / 2 + J + J2) * (2 * J2 + 1) * sixj2;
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
                            const double de1 = e[h1] + e[h2] - e[p2] - e[b];
                            for (int i = 0; i < NE; ++i)
                            {
                                ans[i] += factor1 * factor2 * v1 * v2 * v3 / ((e2b[i] + de1) * (e2b[i] + de2));
                            }
                        }
                    }
                }
            }
        }
    }
}

void MBPT::d2_hp_18b_2(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    const int j1_min = std::max(std::abs(dj[a] - dj[c]), std::abs(dj[b] - dj[d])) / 2;
    const int j1_max = std::min(dj[a] + dj[c], dj[b] + dj[d]) / 2;
    for (int J1 = j1_min; J1 <= j1_max; ++J1)
    {
        const double sixj1 = wigner_6j(dj[a], dj[b], 2 * J, dj[d], dj[c], 2 * J1);
        if (sixj1 == 0.0)
            continue;
        const double factor1 = (2 * J1 + 1) * sixj1;
        for (int p1 : particles)
        {
            for (int h1 : holes)
            {
                const double v1 = r_cp0(a, c, p1, h1, J1);
                if (v1 == 0.0)
                    continue;
                const double de1 = e[a] + e[h1] - e[p1] - e[d];
                const int j2_min = std::max(std::abs(dj[p1] - dj[b]), std::abs(dj[h1] - dj[d])) / 2;
                const int j2_max = std::min(dj[p1] + dj[b], dj[h1] + dj[d]) / 2;
                for (int J2 = j2_min; J2 <= j2_max; ++J2)
                {
                    const double sixj2 = wigner_6j(dj[p1], dj[h1], 2 * J1, dj[d], dj[b], 2 * J2);
                    if (sixj2 == 0.0)
                        continue;
                    const double factor2 = iphase((dj[a] - dj[p1]) / 2 + J + J2) * (2 * J2 + 1) * sixj2;
                    for (int p2 : particles)
                    {
                        for (int h2 : holes)
                        {
                            const double v2 = t_cp0(p1, b, p2, h2, J2);
                            if (v2 == 0.0)
                                continue;
                            const double v3 = t_cp0(p2, h2, h1, d, J2);
                            if (v3 == 0.0)
                                continue;
                            const double de2 = e[a] + e[h1] + e[h2] - e[p2] - e[b] - e[d];
                            for (int i = 0; i < NE; ++i)
                            {
                                ans[i] += factor1 * factor2 * v1 * v2 * v3 / ((e2b[i] + de1) * (e2b[i] + de2));
                            }
                        }
                    }
                }
            }
        }
    }
}

void MBPT::d2_hp_18b_3(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    for (int h1 : holes)
    {
        for (int p1 : particles)
        {
            if (is_valence(h1) && is_valence(p1))
                continue;
            const double v1 = t_cp0(h1, p1, c, d, J);
            if (v1 == 0.0)
                continue;
            const double de1 = e[h1] - e[p1];
            const int j_min = std::max(std::abs(dj[a] - dj[h1]), std::abs(dj[b] - dj[p1])) / 2;
            const int j_max = std::min(dj[a] + dj[h1], dj[b] + dj[p1]) / 2;
            for (int J1 = j_min; J1 <= j_max; ++J1)
            {
                const double sixj = wigner_6j(dj[a], dj[b], 2 * J, dj[p1], dj[h1], 2 * J1);
                if (sixj == 0.0)
                    continue;
                const double factor = iphase((dj[a] + dj[p1]) / 2 + J + J1) * (2 * J1 + 1) * sixj;
                for (int h2 : holes)
                {
                    for (int p2 : particles)
                    {
                        const double v2 = r_cp0(a, h1, h2, p2, J1);
                        if (v2 == 0.0)
                            continue;
                        const double v3 = r_cp0(h2, p2, b, p1, J1);
                        if (v3 == 0.0)
                            continue;
                        const double de2 = e[h1] + e[h2] - e[p2] - e[b];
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

void MBPT::d2_hp_18b_4(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    for (int p1 : particles)
    {
        for (int h1 : holes)
        {
            const double v1 = t_cp0(a, b, p1, h1, J);
            if (v1 == 0.0)
                continue;
            const double de1 = e[a] + e[c] + e[h1] - e[p1] - e[b] - e[d];
            const int j_min = std::max(std::abs(dj[p1] - dj[c]), std::abs(dj[h1] - dj[d])) / 2;
            const int j_max = std::min(dj[p1] + dj[c], dj[h1] + dj[d]) / 2;
            for (int J1 = j_min; J1 <= j_max; ++J1)
            {
                const double sixj = wigner_6j(dj[p1], dj[h1], 2 * J, dj[d], dj[c], 2 * J1);
                if (sixj == 0.0)
                    continue;
                const double factor = iphase((dj[p1] + dj[d]) / 2 + J + J1) * (2 * J1 + 1) * sixj;
                for (int p2 : particles)
                {
                    for (int h2 : holes)
                    {
                        const double v2 = r_cp0(p1, c, p2, h2, J1);
                        if (v2 == 0.0)
                            continue;
                        const double v3 = r_cp0(p2, h2, h1, d, J1);
                        if (v3 == 0.0)
                            continue;
                        const double de2 = e[a] + e[h1] + e[h2] - e[p2] - e[b] - e[d];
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

void MBPT::d2_hp_19a_1(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    const int j1_min = std::max(std::abs(dj[a] - dj[c]), std::abs(dj[b] - dj[d])) / 2;
    const int j1_max = std::min(dj[a] + dj[c], dj[b] + dj[d]) / 2;
    for (int J1 = j1_min; J1 <= j1_max; ++J1)
    {
        const double sixj1 = wigner_6j(dj[a], dj[b], 2 * J, dj[d], dj[c], 2 * J1);
        if (sixj1 == 0.0)
            continue;
        const double factor1 = -0.5 * iphase(J + J1) * (2 * J1 + 1) * sixj1;
        for (int p1 : particles)
        {
            for (int h1 : holes)
            {
                const double v1 = r_cp0(p1, h1, b, d, J1);
                if (v1 == 0.0)
                    continue;
                const double de2 = e[a] + e[h1] - e[p1] - e[d];
                const int j2_min = std::max(std::abs(dj[a] - dj[h1]), std::abs(dj[c] - dj[p1])) / 2;
                const int j2_max = std::min(dj[a] + dj[h1], dj[c] + dj[p1]) / 2;
                for (int J2 = j2_min; J2 <= j2_max; ++J2)
                {
                    const double sixj2 = wigner_6j(dj[a], dj[c], 2 * J1, dj[p1], dj[h1], 2 * J2);
                    if (sixj2 == 0.0)
                        continue;
                    const double factor2 = iphase((dj[d] - dj[h1]) / 2 + J2) * (2 * J2 + 1) * sixj2;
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
                            const double de1 = e[h2] + e[h3] - e[p1] - e[d];
                            for (int i = 0; i < NE; ++i)
                            {
                                ans[i] += factor1 * factor2 * v1 * v2 * v3 / ((e2b[i] + de1) * (e2b[i] + de2));
                            }
                        }
                    }
                }
            }
        }
    }
}

void MBPT::d2_hp_19a_2(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    const int j1_min = std::max(std::abs(dj[a] - dj[c]), std::abs(dj[b] - dj[d])) / 2;
    const int j1_max = std::min(dj[a] + dj[c], dj[b] + dj[d]) / 2;
    for (int J1 = j1_min; J1 <= j1_max; ++J1)
    {
        const double sixj1 = wigner_6j(dj[a], dj[b], 2 * J, dj[d], dj[c], 2 * J1);
        if (sixj1 == 0.0)
            continue;
        const double factor1 = -0.5 * iphase(J + J1) * (2 * J1 + 1) * sixj1;
        for (int h1 : holes)
        {
            for (int p1 : particles)
            {
                const double v1 = r_cp0(a, c, h1, p1, J1);
                if (v1 == 0.0)
                    continue;
                const double de2 = e[c] + e[h1] - e[p1] - e[b];
                const int j2_min = std::max(std::abs(dj[h1] - dj[d]), std::abs(dj[p1] - dj[b])) / 2;
                const int j2_max = std::min(dj[h1] + dj[d], dj[p1] + dj[b]) / 2;
                for (int J2 = j2_min; J2 <= j2_max; ++J2)
                {
                    const double sixj2 = wigner_6j(dj[h1], dj[p1], 2 * J1, dj[b], dj[d], 2 * J2);
                    if (sixj2 == 0.0)
                        continue;
                    const double factor2 = iphase((dj[a] - dj[h1]) / 2 + J2) * (2 * J2 + 1) * sixj2;
                    for (int h2 : holes)
                    {
                        for (int h3 : holes)
                        {
                            const double v2 = v_cp0(h1, d, h2, h3, J2);
                            if (v2 == 0.0)
                                continue;
                            const double v3 = v_cp0(h2, h3, p1, b, J2);
                            if (v3 == 0.0)
                                continue;
                            const double de1 = e[c] + e[h2] + e[h3] - e[p1] - e[b] - e[d];
                            for (int i = 0; i < NE; ++i)
                            {
                                ans[i] += factor1 * factor2 * v1 * v2 * v3 / ((e2b[i] + de1) * (e2b[i] + de2));
                            }
                        }
                    }
                }
            }
        }
    }
}

void MBPT::d2_hp_19a_3(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    for (int p1 : particles)
    {
        for (int h1 : holes)
        {
            const double v1 = t_cp0(p1, h1, c, d, J);
            if (v1 == 0.0)
                continue;
            const double de2 = e[a] + e[c] + e[h1] - e[p1] - e[b] - e[d];
            const int j_min = std::max(std::abs(dj[a] - dj[h1]), std::abs(dj[p1] - dj[b])) / 2;
            const int j_max = std::min(dj[a] + dj[h1], dj[p1] + dj[b]) / 2;
            for (int J1 = j_min; J1 <= j_max; ++J1)
            {
                const double sixj = wigner_6j(dj[a], dj[b], 2 * J, dj[p1], dj[h1], 2 * J1);
                if (sixj == 0.0)
                    continue;
                const double factor = 0.5 * (2 * J1 + 1) * sixj;
                for (int h2 : holes)
                {
                    for (int h3 : holes)
                    {
                        const double v2 = v_cp0(a, h1, h2, h3, J1);
                        if (v2 == 0.0)
                            continue;
                        const double v3 = v_cp0(h2, h3, p1, b, J1);
                        if (v3 == 0.0)
                            continue;
                        const double de1 = e[c] + e[h2] + e[h3] - e[p1] - e[b] - e[d];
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

void MBPT::d2_hp_19a_4(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    for (int h1 : holes)
    {
        for (int p1 : particles)
        {
            if (is_valence(h1) && is_valence(p1))
                continue;
            const double v1 = t_cp0(a, b, h1, p1, J);
            if (v1 == 0.0)
                continue;
            const double de2 = e[h1] - e[p1];
            const int j_min = std::max(std::abs(dj[h1] - dj[d]), std::abs(dj[c] - dj[p1])) / 2;
            const int j_max = std::min(dj[h1] + dj[d], dj[c] + dj[p1]) / 2;
            for (int J1 = j_min; J1 <= j_max; ++J1)
            {
                const double sixj = wigner_6j(dj[h1], dj[p1], 2 * J, dj[c], dj[d], 2 * J1);
                if (sixj == 0.0)
                    continue;
                const double factor = 0.5 * (2 * J1 + 1) * sixj;
                for (int h2 : holes)
                {
                    for (int h3 : holes)
                    {
                        const double v2 = v_cp0(h1, d, h2, h3, J1);
                        if (v2 == 0.0)
                            continue;
                        const double v3 = v_cp0(h2, h3, c, p1, J1);
                        if (v3 == 0.0)
                            continue;
                        const double de1 = e[h2] + e[h3] - e[p1] - e[d];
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

void MBPT::d2_hp_19b_1(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    const int j1_min = std::max(std::abs(dj[a] - dj[c]), std::abs(dj[b] - dj[d])) / 2;
    const int j1_max = std::min(dj[a] + dj[c], dj[b] + dj[d]) / 2;
    for (int J1 = j1_min; J1 <= j1_max; ++J1)
    {
        const double sixj1 = wigner_6j(dj[a], dj[b], 2 * J, dj[d], dj[c], 2 * J1);
        if (sixj1 == 0.0)
            continue;
        const double factor1 = -0.5 * iphase(J + J1) * (2 * J1 + 1) * sixj1;
        for (int h1 : holes)
        {
            for (int p1 : particles)
            {
                const double v1 = r_cp0(h1, p1, b, d, J1);
                if (v1 == 0.0)
                    continue;
                const double de1 = e[c] + e[h1] - e[p1] - e[b];
                const int j2_min = std::max(std::abs(dj[a] - dj[p1]), std::abs(dj[c] - dj[h1])) / 2;
                const int j2_max = std::min(dj[a] + dj[p1], dj[c] + dj[h1]) / 2;
                for (int J2 = j2_min; J2 <= j2_max; ++J2)
                {
                    const double sixj2 = wigner_6j(dj[a], dj[c], 2 * J1, dj[h1], dj[p1], 2 * J2);
                    if (sixj2 == 0.0)
                        continue;
                    const double factor2 = iphase((dj[d] - dj[p1]) / 2 + J2) * (2 * J2 + 1) * sixj2;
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
                            const double de2 = e[h2] + e[h3] - e[p1] - e[b];
                            for (int i = 0; i < NE; ++i)
                            {
                                ans[i] += factor1 * factor2 * v1 * v2 * v3 / ((e2b[i] + de1) * (e2b[i] + de2));
                            }
                        }
                    }
                }
            }
        }
    }
}

void MBPT::d2_hp_19b_2(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    const int j1_min = std::max(std::abs(dj[a] - dj[c]), std::abs(dj[b] - dj[d])) / 2;
    const int j1_max = std::min(dj[a] + dj[c], dj[b] + dj[d]) / 2;
    for (int J1 = j1_min; J1 <= j1_max; ++J1)
    {
        const double sixj1 = wigner_6j(dj[a], dj[b], 2 * J, dj[d], dj[c], 2 * J1);
        if (sixj1 == 0.0)
            continue;
        const double factor1 = -0.5 * iphase(J + J1) * (2 * J1 + 1) * sixj1;
        for (int p1 : particles)
        {
            for (int h1 : holes)
            {
                const double v1 = r_cp0(a, c, p1, h1, J1);
                if (v1 == 0.0)
                    continue;
                const double de1 = e[a] + e[h1] - e[p1] - e[d];
                const int j2_min = std::max(std::abs(dj[p1] - dj[d]), std::abs(dj[h1] - dj[b])) / 2;
                const int j2_max = std::min(dj[p1] + dj[d], dj[h1] + dj[b]) / 2;
                for (int J2 = j2_min; J2 <= j2_max; ++J2)
                {
                    const double sixj2 = wigner_6j(dj[p1], dj[h1], 2 * J1, dj[b], dj[d], 2 * J2);
                    if (sixj2 == 0.0)
                        continue;
                    const double factor2 = iphase((dj[a] - dj[p1]) / 2 + J2) * (2 * J2 + 1) * sixj2;
                    for (int h2 : holes)
                    {
                        for (int h3 : holes)
                        {
                            const double v2 = v_cp0(p1, d, h2, h3, J2);
                            if (v2 == 0.0)
                                continue;
                            const double v3 = v_cp0(h2, h3, h1, b, J2);
                            if (v3 == 0.0)
                                continue;
                            const double de2 = e[a] + e[h2] + e[h3] - e[p1] - e[b] - e[d];
                            for (int i = 0; i < NE; ++i)
                            {
                                ans[i] += factor1 * factor2 * v1 * v2 * v3 / ((e2b[i] + de1) * (e2b[i] + de2));
                            }
                        }
                    }
                }
            }
        }
    }
}

void MBPT::d2_hp_19b_3(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    for (int h1 : holes)
    {
        for (int p1 : particles)
        {
            if (is_valence(h1) && is_valence(p1))
                continue;
            const double v1 = t_cp0(h1, p1, c, d, J);
            if (v1 == 0.0)
                continue;
            const double de1 = e[h1] - e[p1];
            const int j_min = std::max(std::abs(dj[a] - dj[p1]), std::abs(dj[h1] - dj[b])) / 2;
            const int j_max = std::min(dj[a] + dj[p1], dj[h1] + dj[b]) / 2;
            for (int J1 = j_min; J1 <= j_max; ++J1)
            {
                const double sixj = wigner_6j(dj[a], dj[b], 2 * J, dj[h1], dj[p1], 2 * J1);
                if (sixj == 0.0)
                    continue;
                const double factor = 0.5 * (2 * J1 + 1) * sixj;
                for (int h2 : holes)
                {
                    for (int h3 : holes)
                    {
                        const double v2 = v_cp0(a, p1, h2, h3, J1);
                        if (v2 == 0.0)
                            continue;
                        const double v3 = v_cp0(h2, h3, h1, b, J1);
                        if (v3 == 0.0)
                            continue;
                        const double de2 = e[h2] + e[h3] - e[p1] - e[b];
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

void MBPT::d2_hp_19b_4(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    for (int p1 : particles)
    {
        for (int h1 : holes)
        {
            const double v1 = t_cp0(a, b, p1, h1, J);
            if (v1 == 0.0)
                continue;
            const double de1 = e[a] + e[c] + e[h1] - e[p1] - e[b] - e[d];
            const int j_min = std::max(std::abs(dj[p1] - dj[d]), std::abs(dj[c] - dj[h1])) / 2;
            const int j_max = std::min(dj[p1] + dj[d], dj[c] + dj[h1]) / 2;
            for (int J1 = j_min; J1 <= j_max; ++J1)
            {
                const double sixj = wigner_6j(dj[p1], dj[h1], 2 * J, dj[c], dj[d], 2 * J1);
                if (sixj == 0.0)
                    continue;
                const double factor = 0.5 * (2 * J1 + 1) * sixj;
                for (int h2 : holes)
                {
                    for (int h3 : holes)
                    {
                        const double v2 = v_cp0(p1, d, h2, h3, J1);
                        if (v2 == 0.0)
                            continue;
                        const double v3 = v_cp0(h2, h3, c, h1, J1);
                        if (v3 == 0.0)
                            continue;
                        const double de2 = e[a] + e[h2] + e[h3] - e[p1] - e[b] - e[d];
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

void MBPT::d2_hp_20a_1(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    const int j1_min = std::max(std::abs(dj[a] - dj[c]), std::abs(dj[b] - dj[d])) / 2;
    const int j1_max = std::min(dj[a] + dj[c], dj[b] + dj[d]) / 2;
    for (int J1 = j1_min; J1 <= j1_max; ++J1)
    {
        const double sixj1 = wigner_6j(dj[a], dj[b], 2 * J, dj[d], dj[c], 2 * J1);
        if (sixj1 == 0.0)
            continue;
        const double factor1 = -0.5 * iphase(J + J1) * (2 * J1 + 1) * sixj1;
        for (int h1 : holes)
        {
            for (int p1 : particles)
            {
                const double v1 = r_cp0(a, c, h1, p1, J1);
                if (v1 == 0.0)
                    continue;
                const double de2 = e[c] + e[h1] - e[p1] - e[b];
                const int j2_min = std::max(std::abs(dj[h1] - dj[d]), std::abs(dj[p1] - dj[b])) / 2;
                const int j2_max = std::min(dj[h1] + dj[d], dj[p1] + dj[b]) / 2;
                for (int J2 = j2_min; J2 <= j2_max; ++J2)
                {
                    const double sixj2 = wigner_6j(dj[h1], dj[p1], 2 * J1, dj[b], dj[d], 2 * J2);
                    if (sixj2 == 0.0)
                        continue;
                    const double factor2 = iphase((dj[a] - dj[h1]) / 2 + J2) * (2 * J2 + 1) * sixj2;
                    for (int p2 : particles)
                    {
                        for (int p3 : particles)
                        {
                            const double v2 = v_cp0(h1, d, p2, p3, J2);
                            if (v2 == 0.0)
                                continue;
                            const double v3 = v_cp0(p2, p3, p1, b, J2);
                            if (v3 == 0.0)
                                continue;
                            const double de1 = e[c] + e[h1] - e[p2] - e[p3];
                            for (int i = 0; i < NE; ++i)
                            {
                                ans[i] += factor1 * factor2 * v1 * v2 * v3 / ((e2b[i] + de1) * (e2b[i] + de2));
                            }
                        }
                    }
                }
            }
        }
    }
}

void MBPT::d2_hp_20a_2(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    const int j1_min = std::max(std::abs(dj[a] - dj[c]), std::abs(dj[b] - dj[d])) / 2;
    const int j1_max = std::min(dj[a] + dj[c], dj[b] + dj[d]) / 2;
    for (int J1 = j1_min; J1 <= j1_max; ++J1)
    {
        const double sixj1 = wigner_6j(dj[a], dj[b], 2 * J, dj[d], dj[c], 2 * J1);
        if (sixj1 == 0.0)
            continue;
        const double factor1 = -0.5 * iphase(J + J1) * (2 * J1 + 1) * sixj1;
        for (int p1 : particles)
        {
            for (int h1 : holes)
            {
                const double v1 = r_cp0(p1, h1, b, d, J1);
                if (v1 == 0.0)
                    continue;
                const double de2 = e[a] + e[h1] - e[p1] - e[d];
                const int j2_min = std::max(std::abs(dj[a] - dj[h1]), std::abs(dj[c] - dj[p1])) / 2;
                const int j2_max = std::min(dj[a] + dj[h1], dj[c] + dj[p1]) / 2;
                for (int J2 = j2_min; J2 <= j2_max; ++J2)
                {
                    const double sixj2 = wigner_6j(dj[a], dj[c], 2 * J1, dj[p1], dj[h1], 2 * J2);
                    if (sixj2 == 0.0)
                        continue;
                    const double factor2 = iphase((dj[d] - dj[h1]) / 2 + J2) * (2 * J2 + 1) * sixj2;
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
                            const double de1 = e[a] + e[c] + e[h1] - e[p2] - e[p3] - e[d];
                            for (int i = 0; i < NE; ++i)
                            {
                                ans[i] += factor1 * factor2 * v1 * v2 * v3 / ((e2b[i] + de1) * (e2b[i] + de2));
                            }
                        }
                    }
                }
            }
        }
    }
}

void MBPT::d2_hp_20a_3(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    for (int h1 : holes)
    {
        for (int p1 : particles)
        {
            if (is_valence(h1) && is_valence(p1))
                continue;
            const double v1 = t_cp0(a, b, h1, p1, J);
            if (v1 == 0.0)
                continue;
            const double de2 = e[h1] - e[p1];
            const int j_min = std::max(std::abs(dj[h1] - dj[d]), std::abs(dj[c] - dj[p1])) / 2;
            const int j_max = std::min(dj[h1] + dj[d], dj[c] + dj[p1]) / 2;
            for (int J1 = j_min; J1 <= j_max; ++J1)
            {
                const double sixj = wigner_6j(dj[h1], dj[p1], 2 * J, dj[c], dj[d], 2 * J1);
                if (sixj == 0.0)
                    continue;
                const double factor = 0.5 * (2 * J1 + 1) * sixj;
                for (int p2 : particles)
                {
                    for (int p3 : particles)
                    {
                        const double v2 = v_cp0(h1, d, p2, p3, J1);
                        if (v2 == 0.0)
                            continue;
                        const double v3 = v_cp0(p2, p3, c, p1, J1);
                        if (v3 == 0.0)
                            continue;
                        const double de1 = e[c] + e[h1] - e[p2] - e[p3];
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

void MBPT::d2_hp_20a_4(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    for (int p1 : particles)
    {
        for (int h1 : holes)
        {
            const double v1 = t_cp0(p1, h1, c, d, J);
            if (v1 == 0.0)
                continue;
            const double de2 = e[a] + e[c] + e[h1] - e[p1] - e[b] - e[d];
            const int j_min = std::max(std::abs(dj[a] - dj[h1]), std::abs(dj[p1] - dj[b])) / 2;
            const int j_max = std::min(dj[a] + dj[h1], dj[p1] + dj[b]) / 2;
            for (int J1 = j_min; J1 <= j_max; ++J1)
            {
                const double sixj = wigner_6j(dj[a], dj[b], 2 * J, dj[p1], dj[h1], 2 * J1);
                if (sixj == 0.0)
                    continue;
                const double factor = 0.5 * (2 * J1 + 1) * sixj;
                for (int p2 : particles)
                {
                    for (int p3 : particles)
                    {
                        const double v2 = v_cp0(a, h1, p2, p3, J1);
                        if (v2 == 0.0)
                            continue;
                        const double v3 = v_cp0(p2, p3, p1, b, J1);
                        if (v3 == 0.0)
                            continue;
                        const double de1 = e[a] + e[c] + e[h1] - e[p2] - e[p3] - e[d];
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

void MBPT::d2_hp_20b_1(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    const int j1_min = std::max(std::abs(dj[a] - dj[c]), std::abs(dj[b] - dj[d])) / 2;
    const int j1_max = std::min(dj[a] + dj[c], dj[b] + dj[d]) / 2;
    for (int J1 = j1_min; J1 <= j1_max; ++J1)
    {
        const double sixj1 = wigner_6j(dj[a], dj[b], 2 * J, dj[d], dj[c], 2 * J1);
        if (sixj1 == 0.0)
            continue;
        const double factor1 = -0.5 * iphase(J + J1) * (2 * J1 + 1) * sixj1;
        for (int p1 : particles)
        {
            for (int h1 : holes)
            {
                const double v1 = r_cp0(a, c, p1, h1, J1);
                if (v1 == 0.0)
                    continue;
                const double de1 = e[a] + e[h1] - e[p1] - e[d];
                const int j2_min = std::max(std::abs(dj[p1] - dj[d]), std::abs(dj[h1] - dj[b])) / 2;
                const int j2_max = std::min(dj[p1] + dj[d], dj[h1] + dj[b]) / 2;
                for (int J2 = j2_min; J2 <= j2_max; ++J2)
                {
                    const double sixj2 = wigner_6j(dj[p1], dj[h1], 2 * J1, dj[b], dj[d], 2 * J2);
                    if (sixj2 == 0.0)
                        continue;
                    const double factor2 = iphase((dj[a] - dj[p1]) / 2 + J2) * (2 * J2 + 1) * sixj2;
                    for (int p2 : particles)
                    {
                        for (int p3 : particles)
                        {
                            const double v2 = v_cp0(p1, d, p2, p3, J2);
                            if (v2 == 0.0)
                                continue;
                            const double v3 = v_cp0(p2, p3, h1, b, J2);
                            if (v3 == 0.0)
                                continue;
                            const double de2 = e[a] + e[h1] - e[p2] - e[p3];
                            for (int i = 0; i < NE; ++i)
                            {
                                ans[i] += factor1 * factor2 * v1 * v2 * v3 / ((e2b[i] + de1) * (e2b[i] + de2));
                            }
                        }
                    }
                }
            }
        }
    }
}

void MBPT::d2_hp_20b_2(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    const int j1_min = std::max(std::abs(dj[a] - dj[c]), std::abs(dj[b] - dj[d])) / 2;
    const int j1_max = std::min(dj[a] + dj[c], dj[b] + dj[d]) / 2;
    for (int J1 = j1_min; J1 <= j1_max; ++J1)
    {
        const double sixj1 = wigner_6j(dj[a], dj[b], 2 * J, dj[d], dj[c], 2 * J1);
        if (sixj1 == 0.0)
            continue;
        const double factor1 = -0.5 * iphase(J + J1) * (2 * J1 + 1) * sixj1;
        for (int h1 : holes)
        {
            for (int p1 : particles)
            {
                const double v1 = r_cp0(h1, p1, b, d, J1);
                if (v1 == 0.0)
                    continue;
                const double de1 = e[c] + e[h1] - e[p1] - e[b];
                const int j2_min = std::max(std::abs(dj[a] - dj[p1]), std::abs(dj[c] - dj[h1])) / 2;
                const int j2_max = std::min(dj[a] + dj[p1], dj[c] + dj[h1]) / 2;
                for (int J2 = j2_min; J2 <= j2_max; ++J2)
                {
                    const double sixj2 = wigner_6j(dj[a], dj[c], 2 * J1, dj[h1], dj[p1], 2 * J2);
                    if (sixj2 == 0.0)
                        continue;
                    const double factor2 = iphase((dj[d] - dj[p1]) / 2 + J2) * (2 * J2 + 1) * sixj2;
                    for (int p2 : particles)
                    {
                        for (int p3 : particles)
                        {
                            const double v2 = v_cp0(a, p1, p2, p3, J2);
                            if (v2 == 0.0)
                                continue;
                            const double v3 = v_cp0(p2, p3, c, p1, J2);
                            if (v3 == 0.0)
                                continue;
                            const double de2 = e[a] + e[c] + e[h1] - e[p2] - e[p3] - e[b];
                            for (int i = 0; i < NE; ++i)
                            {
                                ans[i] += factor1 * factor2 * v1 * v2 * v3 / ((e2b[i] + de1) * (e2b[i] + de2));
                            }
                        }
                    }
                }
            }
        }
    }
}

void MBPT::d2_hp_20b_3(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    for (int p1 : particles)
    {
        for (int h1 : holes)
        {
            const double v1 = t_cp0(a, b, p1, h1, J);
            if (v1 == 0.0)
                continue;
            const double de1 = e[a] + e[c] + e[h1] - e[p1] - e[b] - e[d];
            const int j_min = std::max(std::abs(dj[p1] - dj[d]), std::abs(dj[c] - dj[h1])) / 2;
            const int j_max = std::min(dj[p1] + dj[d], dj[c] + dj[h1]) / 2;
            for (int J1 = j_min; J1 <= j_max; ++J1)
            {
                const double sixj = wigner_6j(dj[p1], dj[h1], 2 * J, dj[c], dj[d], 2 * J1);
                if (sixj == 0.0)
                    continue;
                const double factor = 0.5 * (2 * J1 + 1) * sixj;
                for (int p2 : particles)
                {
                    for (int p3 : particles)
                    {
                        const double v2 = v_cp0(p1, d, p2, p3, J1);
                        if (v2 == 0.0)
                            continue;
                        const double v3 = v_cp0(p2, p3, c, h1, J1);
                        if (v3 == 0.0)
                            continue;
                        const double de2 = e[a] + e[c] + e[h1] - e[p2] - e[p3] - e[b];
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

void MBPT::d2_hp_20b_4(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    for (int h1 : holes)
    {
        for (int p1 : particles)
        {
            if (is_valence(h1) && is_valence(p1))
                continue;
            const double v1 = t_cp0(h1, p1, c, d, J);
            if (v1 == 0.0)
                continue;
            const double de1 = e[h1] - e[p1];
            const int j_min = std::max(std::abs(dj[a] - dj[p1]), std::abs(dj[h1] - dj[b])) / 2;
            const int j_max = std::min(dj[a] + dj[p1], dj[h1] + dj[b]) / 2;
            for (int J1 = j_min; J1 <= j_max; ++J1)
            {
                const double sixj = wigner_6j(dj[a], dj[b], 2 * J, dj[h1], dj[p1], 2 * J1);
                if (sixj == 0.0)
                    continue;
                const double factor = 0.5 * (2 * J1 + 1) * sixj;
                for (int p2 : particles)
                {
                    for (int p3 : particles)
                    {
                        const double v2 = v_cp0(a, p1, p2, p3, J1);
                        if (v2 == 0.0)
                            continue;
                        const double v3 = v_cp0(p2, p3, h1, b, J1);
                        if (v3 == 0.0)
                            continue;
                        const double de2 = e[a] + e[h1] - e[p2] - e[p3];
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

void MBPT::d2_hp_24a_1(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    for (int p1 : particles)
    {
        if (!check_symmetry_1b_jptz(jorbit(p1), jorbit(d)))
            continue;
        if (is_valence(p1))
            continue;
        const double v1 = t_cp0(a, b, c, p1, J);
        if (v1 == 0.0)
            continue;
        const double de2 = e[c] - e[p1];
        for (int h1 : holes)
        {
            const int j_min = std::max(std::abs(dj[h1] - dj[p1]), std::abs(dj[h1] - dj[d])) / 2;
            const int j_max = std::min(dj[h1] + dj[p1], dj[h1] + dj[d]) / 2;
            for (int jt = j_min; jt <= j_max; ++jt)
            {
                const double factor = -0.5 * double(2 * jt + 1) / double(dj[d] + 1);
                for (int p2 : particles)
                {
                    for (int p3 : particles)
                    {
                        const double v2 = v_cp0(h1, p1, p2, p3, jt);
                        if (v2 == 0.0)
                            continue;
                        const double v3 = v_cp0(p2, p3, h1, d, jt);
                        if (v3 == 0.0)
                            continue;
                        const double de1 = e[c] + e[h1] - e[p2] - e[p3];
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

void MBPT::d2_hp_24a_2(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    for (int p1 : particles)
    {
        if (!check_symmetry_1b_jptz(jorbit(p1), jorbit(a)))
            continue;
        const double v1 = t_cp0(p1, b, c, d, J);
        if (v1 == 0.0)
            continue;
        const double de2 = e[a] + e[c] - e[p1] - e[d];
        for (int h1 : holes)
        {
            const int j_min = std::max(std::abs(dj[p1] - dj[h1]), std::abs(dj[a] - dj[h1])) / 2;
            const int j_max = std::min(dj[p1] + dj[h1], dj[a] + dj[h1]) / 2;
            for (int jt = j_min; jt <= j_max; ++jt)
            {
                const double factor = -0.5 * double(2 * jt + 1) / double(dj[a] + 1);
                for (int p2 : particles)
                {
                    for (int p3 : particles)
                    {
                        const double v2 = v_cp0(p1, h1, p2, p3, jt);
                        if (v2 == 0.0)
                            continue;
                        const double v3 = v_cp0(p2, p3, a, h1, jt);
                        if (v3 == 0.0)
                            continue;
                        const double de1 = e[a] + e[c] + e[h1] - e[p2] - e[p3] - e[d];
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

void MBPT::d2_hp_24b_1(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    for (int p1 : particles)
    {
        if (!check_symmetry_1b_jptz(jorbit(b), jorbit(p1)))
            continue;
        if (is_valence(p1))
            continue;
        const double v1 = t_cp0(a, p1, c, d, J);
        if (v1 == 0.0)
            continue;
        const double de1 = e[a] - e[p1];
        for (int h1 : holes)
        {
            const int j_min = std::max(std::abs(dj[h1] - dj[b]), std::abs(dj[h1] - dj[p1])) / 2;
            const int j_max = std::min(dj[h1] + dj[b], dj[h1] + dj[p1]) / 2;
            for (int jt = j_min; jt <= j_max; ++jt)
            {
                const double factor = -0.5 * double(2 * jt + 1) / double(dj[b] + 1);
                for (int p2 : particles)
                {
                    for (int p3 : particles)
                    {
                        const double v2 = v_cp0(h1, b, p2, p3, jt);
                        if (v2 == 0.0)
                            continue;
                        const double v3 = v_cp0(p2, p3, h1, p1, jt);
                        if (v3 == 0.0)
                            continue;
                        const double de2 = e[a] + e[h1] - e[p2] - e[p3];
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

void MBPT::d2_hp_24b_2(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    for (int p1 : particles)
    {
        if (!check_symmetry_1b_jptz(jorbit(c), jorbit(p1)))
            continue;
        const double v1 = t_cp0(a, b, p1, d, J);
        if (v1 == 0.0)
            continue;
        const double de1 = e[a] + e[c] - e[p1] - e[b];
        for (int h1 : holes)
        {
            const int j_min = std::max(std::abs(dj[c] - dj[h1]), std::abs(dj[p1] - dj[h1])) / 2;
            const int j_max = std::min(dj[c] + dj[h1], dj[p1] + dj[h1]) / 2;
            for (int jt = j_min; jt <= j_max; ++jt)
            {
                const double factor = -0.5 * double(2 * jt + 1) / double(dj[c] + 1);
                for (int p2 : particles)
                {
                    for (int p3 : particles)
                    {
                        const double v2 = v_cp0(c, h1, p2, p3, jt);
                        if (v2 == 0.0)
                            continue;
                        const double v3 = v_cp0(p2, p3, p1, h1, jt);
                        if (v3 == 0.0)
                            continue;
                        const double de2 = e[a] + e[c] + e[h1] - e[p2] - e[p3] - e[b];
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

void MBPT::d2_hp_26a_1(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    for (int h1 : holes)
    {
        if (!check_symmetry_1b_jptz(jorbit(h1), jorbit(a)))
            continue;
        if (is_valence(h1))
            continue;
        const double v1 = t_cp0(h1, b, c, d, J);
        if (v1 == 0.0)
            continue;
        const double de1 = e[h1] - e[b];
        for (int p1 : particles)
        {
            const int j_min = std::max(std::abs(dj[h1] - dj[p1]), std::abs(dj[a] - dj[p1])) / 2;
            const int j_max = std::min(dj[h1] + dj[p1], dj[a] + dj[p1]) / 2;
            for (int jt = j_min; jt <= j_max; ++jt)
            {
                const double factor = -0.5 * double(2 * jt + 1) / double(dj[a] + 1);
                for (int h2 : holes)
                {
                    for (int h3 : holes)
                    {
                        const double v2 = v_cp0(h1, p1, h2, h3, jt);
                        if (v2 == 0.0)
                            continue;
                        const double v3 = v_cp0(h2, h3, a, p1, jt);
                        if (v3 == 0.0)
                            continue;
                        const double de2 = e[h2] + e[h3] - e[p1] - e[b];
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

void MBPT::d2_hp_26a_2(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    for (int h1 : holes)
    {
        if (!check_symmetry_1b_jptz(jorbit(h1), jorbit(d)))
            continue;
        const double v1 = t_cp0(a, b, c, h1, J);
        if (v1 == 0.0)
            continue;
        const double de1 = e[a] + e[h1] - e[b] - e[d];
        for (int p1 : particles)
        {
            const int j_min = std::max(std::abs(dj[p1] - dj[h1]), std::abs(dj[p1] - dj[d])) / 2;
            const int j_max = std::min(dj[p1] + dj[h1], dj[p1] + dj[d]) / 2;
            for (int jt = j_min; jt <= j_max; ++jt)
            {
                const double factor = -0.5 * double(2 * jt + 1) / double(dj[d] + 1);
                for (int h2 : holes)
                {
                    for (int h3 : holes)
                    {
                        const double v2 = v_cp0(p1, h1, h2, h3, jt);
                        if (v2 == 0.0)
                            continue;
                        const double v3 = v_cp0(h2, h3, p1, d, jt);
                        if (v3 == 0.0)
                            continue;
                        const double de2 = e[a] + e[h2] + e[h3] - e[p1] - e[b] - e[d];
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

void MBPT::d2_hp_26b_1(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    for (int h1 : holes)
    {
        if (!check_symmetry_1b_jptz(jorbit(c), jorbit(h1)))
            continue;
        if (is_valence(h1))
            continue;
        const double v1 = t_cp0(a, b, h1, d, J);
        if (v1 == 0.0)
            continue;
        const double de2 = e[h1] - e[d];
        for (int p1 : particles)
        {
            const int j_min = std::max(std::abs(dj[c] - dj[p1]), std::abs(dj[h1] - dj[p1])) / 2;
            const int j_max = std::min(dj[c] + dj[p1], dj[h1] + dj[p1]) / 2;
            for (int jt = j_min; jt <= j_max; ++jt)
            {
                const double factor = -0.5 * double(2 * jt + 1) / double(dj[c] + 1);
                for (int h2 : holes)
                {
                    for (int h3 : holes)
                    {
                        const double v2 = v_cp0(c, p1, h2, h3, jt);
                        if (v2 == 0.0)
                            continue;
                        const double v3 = v_cp0(h2, h3, h1, p1, jt);
                        if (v3 == 0.0)
                            continue;
                        const double de1 = e[h2] + e[h3] - e[p1] - e[d];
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

void MBPT::d2_hp_26b_2(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    for (int h1 : holes)
    {
        if (!check_symmetry_1b_jptz(jorbit(b), jorbit(h1)))
            continue;
        const double v1 = t_cp0(a, h1, c, d, J);
        if (v1 == 0.0)
            continue;
        const double de2 = e[c] + e[h1] - e[b] - e[d];
        for (int p1 : particles)
        {
            const int j_min = std::max(std::abs(dj[p1] - dj[b]), std::abs(dj[p1] - dj[h1])) / 2;
            const int j_max = std::min(dj[p1] + dj[b], dj[p1] + dj[h1]) / 2;
            for (int jt = j_min; jt <= j_max; ++jt)
            {
                const double factor = -0.5 * double(2 * jt + 1) / double(dj[b] + 1);
                for (int h2 : holes)
                {
                    for (int h3 : holes)
                    {
                        const double v2 = v_cp0(p1, b, h2, h3, jt);
                        if (v2 == 0.0)
                            continue;
                        const double v3 = v_cp0(h2, h3, p1, h1, jt);
                        if (v3 == 0.0)
                            continue;
                        const double de1 = e[c] + e[h2] + e[h3] - e[p1] - e[b] - e[d];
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

void MBPT::d2_hp_25a_1(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    for (int p1 : particles)
    {
        if (!check_symmetry_1b_jptz(jorbit(p1), jorbit(d)))
            continue;
        if (is_valence(p1))
            continue;
        const double v1 = t_cp0(a, b, c, p1, J);
        if (v1 == 0.0)
            continue;
        const double de2 = e[c] - e[p1];
        for (int p2 : particles)
        {
            const int j_min = std::max(std::abs(dj[p2] - dj[p1]), std::abs(dj[p2] - dj[d])) / 2;
            const int j_max = std::min(dj[p2] + dj[p1], dj[p2] + dj[d]) / 2;
            for (int jt = j_min; jt <= j_max; ++jt)
            {
                const double factor = 0.5 * double(2 * jt + 1) / double(dj[d] + 1);
                for (int h1 : holes)
                {
                    for (int h2 : holes)
                    {
                        const double v2 = v_cp0(p2, p1, h1, h2, jt);
                        if (v2 == 0.0)
                            continue;
                        const double v3 = v_cp0(h1, h2, p2, d, jt);
                        if (v3 == 0.0)
                            continue;
                        const double de1 = e[c] + e[h1] + e[h2] - e[p1] - e[p2] - e[d];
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

void MBPT::d2_hp_25a_2(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    for (int p1 : particles)
    {
        if (!check_symmetry_1b_jptz(jorbit(p1), jorbit(a)))
            continue;
        const double v1 = t_cp0(p1, b, c, d, J);
        if (v1 == 0.0)
            continue;
        const double de2 = e[a] + e[c] - e[p1] - e[d];
        for (int p2 : particles)
        {
            const int j_min = std::max(std::abs(dj[p1] - dj[p2]), std::abs(dj[a] - dj[p2])) / 2;
            const int j_max = std::min(dj[p1] + dj[p2], dj[a] + dj[p2]) / 2;
            for (int jt = j_min; jt <= j_max; ++jt)
            {
                const double factor = 0.5 * double(2 * jt + 1) / double(dj[a] + 1);
                for (int h1 : holes)
                {
                    for (int h2 : holes)
                    {
                        const double v2 = v_cp0(p1, p2, h1, h2, jt);
                        if (v2 == 0.0)
                            continue;
                        const double v3 = v_cp0(h1, h2, a, p2, jt);
                        if (v3 == 0.0)
                            continue;
                        const double de1 = e[c] + e[h1] + e[h2] - e[p1] - e[p2] - e[d];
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

void MBPT::d2_hp_25b_1(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    for (int p1 : particles)
    {
        if (!check_symmetry_1b_jptz(jorbit(b), jorbit(p1)))
            continue;
        if (is_valence(p1))
            continue;
        const double v1 = t_cp0(a, p1, c, d, J);
        if (v1 == 0.0)
            continue;
        const double de1 = e[a] - e[p1];
        for (int p2 : particles)
        {
            const int j_min = std::max(std::abs(dj[p2] - dj[b]), std::abs(dj[p2] - dj[p1])) / 2;
            const int j_max = std::min(dj[p2] + dj[b], dj[p2] + dj[p1]) / 2;
            for (int jt = j_min; jt <= j_max; ++jt)
            {
                const double factor = 0.5 * double(2 * jt + 1) / double(dj[b] + 1);
                for (int h1 : holes)
                {
                    for (int h2 : holes)
                    {
                        const double v2 = v_cp0(p2, b, h1, h2, jt);
                        if (v2 == 0.0)
                            continue;
                        const double v3 = v_cp0(h1, h2, p2, p1, jt);
                        if (v3 == 0.0)
                            continue;
                        const double de2 = e[a] + e[h1] + e[h2] - e[p1] - e[p2] - e[b];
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

void MBPT::d2_hp_25b_2(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    for (int p1 : particles)
    {
        if (!check_symmetry_1b_jptz(jorbit(c), jorbit(p1)))
            continue;
        const double v1 = t_cp0(a, b, p1, d, J);
        if (v1 == 0.0)
            continue;
        const double de1 = e[a] + e[c] - e[p1] - e[b];
        for (int p2 : particles)
        {
            const int j_min = std::max(std::abs(dj[c] - dj[p2]), std::abs(dj[p1] - dj[p2])) / 2;
            const int j_max = std::min(dj[c] + dj[p2], dj[p1] + dj[p2]) / 2;
            for (int jt = j_min; jt <= j_max; ++jt)
            {
                const double factor = 0.5 * double(2 * jt + 1) / double(dj[c] + 1);
                for (int h1 : holes)
                {
                    for (int h2 : holes)
                    {
                        const double v2 = v_cp0(c, p2, h1, h2, jt);
                        if (v2 == 0.0)
                            continue;
                        const double v3 = v_cp0(h1, h2, p1, p2, jt);
                        if (v3 == 0.0)
                            continue;
                        const double de2 = e[a] + e[h1] + e[h2] - e[p1] - e[p2] - e[b];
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

void MBPT::d2_hp_27a_1(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    for (int h1 : holes)
    {
        if (!check_symmetry_1b_jptz(jorbit(h1), jorbit(d)))
            continue;
        const double v1 = t_cp0(a, b, c, h1, J);
        if (v1 == 0.0)
            continue;
        const double de1 = e[a] + e[h1] - e[b] - e[d];
        for (int h2 : holes)
        {
            const int j_min = std::max(std::abs(dj[h2] - dj[h1]), std::abs(dj[h2] - dj[d])) / 2;
            const int j_max = std::min(dj[h2] + dj[h1], dj[h2] + dj[d]) / 2;
            for (int jt = j_min; jt <= j_max; ++jt)
            {
                const double factor = 0.5 * double(2 * jt + 1) / double(dj[d] + 1);
                for (int p1 : particles)
                {
                    for (int p2 : particles)
                    {
                        const double v2 = v_cp0(h2, h1, p1, p2, jt);
                        if (v2 == 0.0)
                            continue;
                        const double v3 = v_cp0(p1, p2, h2, d, jt);
                        if (v3 == 0.0)
                            continue;
                        const double de2 = e[a] + e[h1] + e[h2] - e[p1] - e[p2] - e[b];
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

void MBPT::d2_hp_27a_2(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    for (int h1 : holes)
    {
        if (!check_symmetry_1b_jptz(jorbit(h1), jorbit(a)))
            continue;
        if (is_valence(h1))
            continue;
        const double v1 = t_cp0(h1, b, c, d, J);
        if (v1 == 0.0)
            continue;
        const double de1 = e[h1] - e[b];
        for (int h2 : holes)
        {
            const int j_min = std::max(std::abs(dj[h1] - dj[h2]), std::abs(dj[a] - dj[h2])) / 2;
            const int j_max = std::min(dj[h1] + dj[h2], dj[a] + dj[h2]) / 2;
            for (int jt = j_min; jt <= j_max; ++jt)
            {
                const double factor = 0.5 * double(2 * jt + 1) / double(dj[a] + 1);
                for (int p1 : particles)
                {
                    for (int p2 : particles)
                    {
                        const double v2 = v_cp0(h1, h2, p1, p2, jt);
                        if (v2 == 0.0)
                            continue;
                        const double v3 = v_cp0(p1, p2, a, h2, jt);
                        if (v3 == 0.0)
                            continue;
                        const double de2 = e[a] + e[h1] + e[h2] - e[p1] - e[p2] - e[b];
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

void MBPT::d2_hp_27b_1(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    for (int h1 : holes)
    {
        if (!check_symmetry_1b_jptz(jorbit(b), jorbit(h1)))
            continue;
        const double v1 = t_cp0(a, h1, c, d, J);
        if (v1 == 0.0)
            continue;
        const double de2 = e[c] + e[h1] - e[b] - e[d];
        for (int h2 : holes)
        {
            const int j_min = std::max(std::abs(dj[h2] - dj[b]), std::abs(dj[h2] - dj[h1])) / 2;
            const int j_max = std::min(dj[h2] + dj[b], dj[h2] + dj[h1]) / 2;
            for (int jt = j_min; jt <= j_max; ++jt)
            {
                const double factor = 0.5 * double(2 * jt + 1) / double(dj[b] + 1);
                for (int p1 : particles)
                {
                    for (int p2 : particles)
                    {
                        const double v2 = v_cp0(h2, b, p1, p2, jt);
                        if (v2 == 0.0)
                            continue;
                        const double v3 = v_cp0(p1, p2, h2, h1, jt);
                        if (v3 == 0.0)
                            continue;
                        const double de1 = e[c] + e[h1] + e[h2] - e[p1] - e[p2] - e[d];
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

void MBPT::d2_hp_27b_2(int a, int b, int c, int d, int J, MatEle_t &ans) const
{
    ans.fill(0.0);
    for (int h1 : holes)
    {
        if (!check_symmetry_1b_jptz(jorbit(c), jorbit(h1)))
            continue;
        if (is_valence(h1))
            continue;
        const double v1 = t_cp0(a, b, h1, d, J);
        if (v1 == 0.0)
            continue;
        const double de1 = e[h1] - e[d];
        for (int h2 : holes)
        {
            const int j_min = std::max(std::abs(dj[c] - dj[h2]), std::abs(dj[h1] - dj[h2])) / 2;
            const int j_max = std::min(dj[c] + dj[h2], dj[h1] + dj[h2]) / 2;
            for (int jt = j_min; jt <= j_max; ++jt)
            {
                const double factor = 0.5 * double(2 * jt + 1) / double(dj[c] + 1);
                for (int p1 : particles)
                {
                    for (int p2 : particles)
                    {
                        const double v2 = v_cp0(c, h2, p1, p2, jt);
                        if (v2 == 0.0)
                            continue;
                        const double v3 = v_cp0(p1, p2, h1, h2, jt);
                        if (v3 == 0.0)
                            continue;
                        const double de2 = e[c] + e[h1] + e[h2] - e[p1] - e[p2] - e[d];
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
