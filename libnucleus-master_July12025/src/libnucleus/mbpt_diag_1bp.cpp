#include "mbpt.hpp"

namespace nucleus
{

void MBPT::diag_1bp_1(int a, int c, MatEle_t &ans) const
{
    double r = 0.;
    for (int h : holes)
    {
        const int j_min = std::abs(dj[a] - dj[h]) / 2;
        const int j_max = (dj[a] + dj[h]) / 2;
        for (int jph = j_min; jph <= j_max; ++jph)
        {
            const double v = v_cp0(a, h, c, h, jph);
            if (v == 0.0)
                continue;
            const double factor = double(2 * jph + 1) / double(dj[a] + 1);
            r = r + factor * v;
        }
    }
    ans.fill(r);
}

void MBPT::diag_1bp_2(int a, int c, MatEle_t &ans) const
{
    ans.fill(0.);
    for (int h : holes)
    {
        const int j_min = std::abs(dj[a] - dj[h]) / 2;
        const int j_max = (dj[a] + dj[h]) / 2;
        for (int jt = j_min; jt <= j_max; ++jt)
        {
            const double factor = 0.5 * double(2 * jt + 1) / double(dj[a] + 1);
            for (int p1 : particles)
            {
                for (int p2 : particles)
                {
                    if (!can_couple(dj[p1], dj[p2], 2 * jt))
                        continue;
                    const double v1 = v_cp0(a, h, p1, p2, jt);
                    if (v1 == 0.0)
                        continue;
                    const double v2 = v_cp0(p1, p2, c, h, jt);
                    if (v2 == 0.0)
                        continue;
                    const double de = e[h] - e[p1] - e[p2];
                    for (int i = 0; i < NE; ++i)
                    {
                        ans[i] += factor * v1 * v2 / (de + e1b[i]);
                    }
                }
            }
        }
    }
}

void MBPT::diag_1bp_3(int a, int c, MatEle_t &ans) const
{
    ans.fill(0.);
    for (int p : particles)
    {
        const int j_min = std::abs(dj[a] - dj[p]) / 2;
        const int j_max = (dj[a] + dj[p]) / 2;
        for (int jt = j_min; jt <= j_max; ++jt)
        {
            const double factor = -0.5 * double(2 * jt + 1) / double(dj[a] + 1);
            for (int h1 : holes)
            {
                for (int h2 : holes)
                {
                    if (!can_couple(dj[h1], dj[h2], 2 * jt))
                        continue;
                    const double v1 = v_cp0(h1, h2, c, p, jt);
                    if (v1 == 0.0)
                        continue;
                    const double v2 = v_cp0(a, p, h1, h2, jt);
                    if (v2 == 0.0)
                        continue;
                    const double de = e[h1] + e[h2] - e[a] - e[c] - e[p];
                    for (int i = 0; i < NE; ++i)
                    {
                        ans[i] += factor * v1 * v2 / (de + e1b[i]);
                    }
                }
            }
        }
    }
}

void MBPT::diag_1bp_4(int a, int c, MatEle_t &ans) const
{
    ans.fill(0.);
    for (int h : holes)
    {
        const int j_min = std::abs(dj[a] - dj[h]) / 2;
        const int j_max = (dj[a] + dj[h]) / 2;
        for (int jt = j_min; jt <= j_max; ++jt)
        {
            const double factor = 0.25 * double(2 * jt + 1) / double(dj[a] + 1);
            for (int p1 : particles)
            {
                for (int p2 : particles)
                {
                    if (!can_couple(dj[p1], dj[p2], 2 * jt))
                        continue;
                    const double v1 = v_cp0(a, h, p1, p2, jt);
                    if (v1 == 0.0)
                        continue;
                    const double de1 = e[h] - e[p1] - e[p2];
                    for (int p3 : particles)
                    {
                        for (int p4 : particles)
                        {
                            if (!can_couple(dj[p3], dj[p4], 2 * jt))
                                continue;
                            const double v2 = v_cp0(p1, p2, p3, p4, jt);
                            if (v2 == 0.0)
                                continue;
                            const double v3 = v_cp0(p3, p4, c, h, jt);
                            if (v3 == 0.0)
                                continue;
                            const double de2 = e[h] - e[p3] - e[p4];
                            for (int i = 0; i < NE; ++i)
                            {
                                ans[i] += factor * v1 * v2 * v3 / ((e1b[i] + de1) * (e1b[i] + de2));
                            }
                        }
                    }
                }
            }
        }
    }
}

void MBPT::diag_1bp_5(int a, int c, MatEle_t &ans) const
{
    ans.fill(0.);
    for (int p3 : particles)
    {
        const int j_min = std::abs(dj[a] - dj[p3]) / 2;
        const int j_max = (dj[a] + dj[p3]) / 2;
        for (int jt = j_min; jt <= j_max; ++jt)
        {
            const double factor = -0.25 * double(2 * jt + 1) / double(dj[a] + 1);
            for (int h1 : holes)
            {
                for (int h2 : holes)
                {
                    if (!can_couple(dj[h1], dj[h2], 2 * jt))
                        continue;
                    const double v3 = v_cp0(h1, h2, c, p3, jt);
                    if (v3 == 0.0)
                        continue;
                    const double de1 = e[h1] + e[h2] - e[a] - e[c] - e[p3];
                    for (int p1 : particles)
                    {
                        for (int p2 : particles)
                        {
                            if (!can_couple(dj[p1], dj[p2], 2 * jt))
                                continue;
                            const double v1 = v_cp0(a, p3, p1, p2, jt);
                            if (v1 == 0.0)
                                continue;
                            const double v2 = v_cp0(p1, p2, h1, h2, jt);
                            if (v2 == 0.0)
                                continue;
                            const double de2 = e[h1] + e[h2] - e[p1] - e[p2] - e[c];
                            for (int i = 0; i < NE; ++i)
                            {
                                ans[i] += factor * v1 * v2 * v3 / ((e1b[i] + de1) * (e1b[i] + de2));
                            }
                        }
                    }
                }
            }
        }
    }
}

void MBPT::diag_1bp_6(int a, int c, MatEle_t &ans) const
{
    ans.fill(0.);
    for (int p3 : particles)
    {
        const int j_min = std::abs(dj[a] - dj[p3]) / 2;
        const int j_max = (dj[a] + dj[p3]) / 2;
        for (int jt = j_min; jt <= j_max; ++jt)
        {
            const double factor = -0.25 * double(2 * jt + 1) / double(dj[a] + 1);
            for (int h1 : holes)
            {
                for (int h2 : holes)
                {
                    if (!can_couple(dj[h1], dj[h2], 2 * jt))
                        continue;
                    const double v1 = v_cp0(a, p3, h1, h2, jt);
                    if (v1 == 0.0)
                        continue;
                    const double de1 = e[h1] + e[h2] - e[a] - e[c] - e[p3];
                    for (int p1 : particles)
                    {
                        for (int p2 : particles)
                        {
                            if (!can_couple(dj[p1], dj[p2], 2 * jt))
                                continue;
                            const double v2 = v_cp0(h1, h2, p1, p2, jt);
                            if (v2 == 0.0)
                                continue;
                            const double v3 = v_cp0(p1, p2, c, p3, jt);
                            if (v3 == 0.0)
                                continue;
                            const double de2 = e[h1] + e[h2] - e[p1] - e[p2] - e[a];
                            for (int i = 0; i < NE; ++i)
                            {
                                ans[i] += factor * v1 * v2 * v3 / ((e1b[i] + de1) * (e1b[i] + de2));
                            }
                        }
                    }
                }
            }
        }
    }
}

void MBPT::diag_1bp_7(int a, int c, MatEle_t &ans) const
{
    ans.fill(0.);
    for (int p : particles)
    {
        const int j_min = std::abs(dj[a] - dj[p]) / 2;
        const int j_max = (dj[a] + dj[p]) / 2;
        for (int jt = j_min; jt <= j_max; ++jt)
        {
            const double factor = -0.25 * double(2 * jt + 1) / double(dj[a] + 1);
            for (int h1 : holes)
            {
                for (int h2 : holes)
                {
                    if (!can_couple(dj[h1], dj[h2], 2 * jt))
                        continue;
                    const double v1 = v_cp0(a, p, h1, h2, jt);
                    if (v1 == 0.0)
                        continue;
                    const double de1 = e[h1] + e[h2] - e[a] - e[c] - e[p];
                    for (int h3 : holes)
                    {
                        for (int h4 : holes)
                        {
                            if (!can_couple(dj[h3], dj[h4], 2 * jt))
                                continue;
                            const double v2 = v_cp0(h1, h2, h3, h4, jt);
                            if (v2 == 0.0)
                                continue;
                            const double v3 = v_cp0(h3, h4, c, p, jt);
                            if (v3 == 0.0)
                                continue;
                            const double de2 = e[h3] + e[h4] - e[a] - e[c] - e[p];
                            for (int i = 0; i < NE; ++i)
                            {
                                ans[i] += factor * v1 * v2 * v3 / ((e1b[i] + de1) * (e1b[i] + de2));
                            }
                        }
                    }
                }
            }
        }
    }
}

void MBPT::diag_1bp_8(int a, int c, MatEle_t &ans) const
{
    ans.fill(0.);
    for (int h3 : holes)
    {
        const int j_min = std::abs(dj[a] - dj[h3]) / 2;
        const int j_max = (dj[a] + dj[h3]) / 2;
        for (int jt = j_min; jt <= j_max; ++jt)
        {
            const double factor = 0.25 * double(2 * jt + 1) / double(dj[a] + 1);
            for (int h1 : holes)
            {
                for (int h2 : holes)
                {
                    if (!can_couple(dj[h1], dj[h2], 2 * jt))
                        continue;
                    const double v3 = v_cp0(h1, h2, c, h3, jt);
                    if (v3 == 0.0)
                        continue;
                    for (int p1 : particles)
                    {
                        for (int p2 : particles)
                        {
                            if (!can_couple(dj[p1], dj[p2], 2 * jt))
                                continue;
                            const double v1 = v_cp0(a, h3, p1, p2, jt);
                            if (v1 == 0.0)
                                continue;
                            const double v2 = v_cp0(p1, p2, h1, h2, jt);
                            if (v2 == 0.0)
                                continue;
                            const double de1 = e[h3] - e[p1] - e[p2];
                            const double de2 = e[h1] + e[h2] - e[p1] - e[p2] - e[c];
                            for (int i = 0; i < NE; ++i)
                            {
                                ans[i] += factor * v1 * v2 * v3 / ((e1b[i] + de1) * (e1b[i] + de2));
                            }
                        }
                    }
                }
            }
        }
    }
}

void MBPT::diag_1bp_9(int a, int c, MatEle_t &ans) const
{
    ans.fill(0.);
    for (int h3 : holes)
    {
        const int j_min = std::abs(dj[a] - dj[h3]) / 2;
        const int j_max = (dj[a] + dj[h3]) / 2;
        for (int jt = j_min; jt <= j_max; ++jt)
        {
            const double factor = 0.25 * double(2 * jt + 1) / double(dj[a] + 1);
            for (int h1 : holes)
            {
                for (int h2 : holes)
                {
                    if (!can_couple(dj[h1], dj[h2], 2 * jt))
                        continue;
                    const double v2 = v_cp0(a, h3, h1, h2, jt);
                    if (v2 == 0.0)
                        continue;
                    for (int p1 : particles)
                    {
                        for (int p2 : particles)
                        {
                            if (!can_couple(dj[p1], dj[p2], 2 * jt))
                                continue;
                            const double v1 = v_cp0(h1, h2, p1, p2, jt);
                            if (v1 == 0.0)
                                continue;
                            const double v3 = v_cp0(p1, p2, c, h3, jt);
                            if (v3 == 0.0)
                                continue;
                            const double de1 = e[h1] + e[h2] - e[p1] - e[p2] - e[a];
                            const double de2 = e[h3] - e[p1] - e[p2];
                            for (int i = 0; i < NE; ++i)
                            {
                                ans[i] += factor * v1 * v2 * v3 / ((e1b[i] + de1) * (e1b[i] + de2));
                            }
                        }
                    }
                }
            }
        }
    }
}

void MBPT::diag_1bp_10(int a, int c, MatEle_t &ans) const
{
    ans.fill(0.);
    for (int h1 : holes)
    {
        for (int h2 : holes)
        {
            if (!check_symmetry_1b_jptz(jorbit(h1), jorbit(h2)))
                continue;
            const int j1_min = std::abs(dj[a] - dj[h1]) / 2;
            const int j1_max = (dj[a] + dj[h1]) / 2;
            for (int jt1 = j1_min; jt1 <= j1_max; ++jt1)
            {
                const double factor1 = -0.5 * double(2 * jt1 + 1) / double(dj[a] + 1);
                const double v2 = v_cp0(a, h1, c, h2, jt1);
                if (v2 == 0.0)
                    continue;
                for (int h3 : holes)
                {
                    const int j2_min = std::abs(dj[h1] - dj[h3]) / 2;
                    const int j2_max = (dj[h1] + dj[h3]) / 2;
                    for (int jt2 = j2_min; jt2 <= j2_max; ++jt2)
                    {
                        const double factor2 = double(2 * jt2 + 1) / double(dj[h1] + 1);
                        for (int p1 : particles)
                        {
                            for (int p2 : particles)
                            {
                                if (!can_couple(dj[p1], dj[p2], 2 * jt2))
                                    continue;
                                const double v1 = v_cp0(h2, h3, p1, p2, jt2);
                                if (v1 == 0.0)
                                    continue;
                                const double v3 = v_cp0(p1, p2, h1, h3, jt2);
                                if (v3 == 0.0)
                                    continue;
                                const double de1 = e[h2] + e[h3] - e[p1] - e[p2] - e[a];
                                const double de2 = e[h1] + e[h3] - e[p1] - e[p2] - e[c];
                                for (int i = 0; i < NE; ++i)
                                {
                                    ans[i] += factor1 * factor2 * v1 * v2 * v3 / ((e1b[i] + de1) * (e1b[i] + de2));
                                }
                            }
                        }
                    }
                }
            }
        }
    }
}

void MBPT::diag_1bp_11(int a, int c, MatEle_t &ans) const
{
    ans.fill(0.);
    for (int p1 : particles)
    {
        for (int p2 : particles)
        {
            if (!check_symmetry_1b_jptz(jorbit(p1), jorbit(p2)))
                continue;
            const int j1_min = std::abs(dj[a] - dj[p1]) / 2;
            const int j1_max = (dj[a] + dj[p1]) / 2;
            for (int p3 : particles)
            {
                for (int jt1 = j1_min; jt1 <= j1_max; ++jt1)
                {
                    const double factor1 = 0.5 * double(2 * jt1 + 1) / double(dj[a] + 1);
                    const double v2 = v_cp0(a, p2, c, p1, jt1);
                    if (v2 == 0.0)
                        continue;

                    const int j2_min = std::abs(dj[p1] - dj[p3]) / 2;
                    const int j2_max = (dj[p1] + dj[p3]) / 2;
                    for (int jt2 = j2_min; jt2 <= j2_max; ++jt2)
                    {
                        const double factor2 = double(2 * jt2 + 1) / double(dj[p1] + 1);
                        for (int h1 : holes)
                        {
                            for (int h2 : holes)
                            {
                                if (!can_couple(dj[h1], dj[h2], 2 * jt2))
                                    continue;
                                const double v1 = v_cp0(h1, h2, p2, p3, jt2);
                                if (v1 == 0.0)
                                    continue;
                                const double v3 = v_cp0(p1, p3, h1, h2, jt2);
                                if (v3 == 0.0)
                                    continue;
                                const double de1 = e[h1] + e[h2] - e[p2] - e[p3] - e[a];
                                const double de2 = e[h1] + e[h2] - e[p1] - e[p3] - e[c];
                                for (int i = 0; i < NE; ++i)
                                {
                                    ans[i] += factor1 * factor2 * v1 * v2 * v3 / ((e1b[i] + de1) * (e1b[i] + de2));
                                }
                            }
                        }
                    }
                }
            }
        }
    }
}

void MBPT::diag_1bp_12(int a, int c, MatEle_t &ans) const
{
    ans.fill(0.);
    for (int p1 : particles)
    {
        for (int h1 : holes)
        {
            if (!check_symmetry_1b_jptz(jorbit(h1), jorbit(p1)))
                continue;
            for (int h2 : holes)
            {
                const int j1_min = std::abs(dj[a] - dj[h1]) / 2;
                const int j1_max = (dj[a] + dj[h1]) / 2;
                for (int jt1 = j1_min; jt1 <= j1_max; ++jt1)
                {
                    const double v1 = v_cp0(a, h1, c, p1, jt1);
                    if (v1 == 0.0)
                        continue;

                    const double factor1 = 0.5 * double(2 * jt1 + 1) / double(dj[a] + 1);
                    const int j2_min = std::abs(dj[h1] - dj[h2]) / 2;
                    const int j2_max = (dj[h1] + dj[h2]) / 2;
                    for (int jt2 = j2_min; jt2 <= j2_max; ++jt2)
                    {
                        const double factor2 = double(2 * jt2 + 1) / double(dj[h1] + 1);
                        for (int p2 : particles)
                        {
                            for (int p3 : particles)
                            {
                                if (!can_couple(dj[p2], dj[p3], 2 * jt2))
                                    continue;
                                const double v2 = v_cp0(p1, h2, p2, p3, jt2);
                                if (v2 == 0.0)
                                    continue;
                                const double v3 = v_cp0(p2, p3, h1, h2, jt2);
                                if (v3 == 0.0)
                                    continue;
                                const double de1 = e[h1] - e[p1] - e[c];
                                const double de2 = e[h1] + e[h2] - e[p2] - e[p3] - e[c];
                                for (int i = 0; i < NE; ++i)
                                {
                                    ans[i] += factor1 * factor2 * v1 * v2 * v3 / ((e1b[i] + de1) * (e1b[i] + de2));
                                }
                            }
                        }
                    }
                }
            }
        }
    }
}

void MBPT::diag_1bp_13(int a, int c, MatEle_t &ans) const
{
    ans.fill(0.);
    for (int h1 : holes)
    {
        for (int p1 : particles)
        {
            if (!check_symmetry_1b_jptz(jorbit(h1), jorbit(p1)))
                continue;
            const int j1_min = std::abs(dj[a] - dj[h1]) / 2;
            const int j1_max = (dj[a] + dj[h1]) / 2;
            for (int jt1 = j1_min; jt1 <= j1_max; ++jt1)
            {
                const double factor1 = 0.5 * double(2 * jt1 + 1) / double(dj[a] + 1);

                const double v3 = v_cp0(a, p1, c, h1, jt1);
                if (v3 == 0.0)
                    continue;
                for (int h2 : holes)
                {
                    const int j2_min = std::abs(dj[h1] - dj[h2]) / 2;
                    const int j2_max = (dj[h1] + dj[h2]) / 2;
                    for (int jt2 = j2_min; jt2 <= j2_max; ++jt2)
                    {
                        const double factor2 = double(2 * jt2 + 1) / double(dj[h1] + 1);
                        for (int p2 : particles)
                        {
                            for (int p3 : particles)
                            {
                                if (!can_couple(dj[p2], dj[p3], 2 * jt2))
                                    continue;
                                const double v1 = v_cp0(h1, h2, p2, p3, jt2);
                                if (v1 == 0.0)
                                    continue;
                                const double v2 = v_cp0(p2, p3, p1, h2, jt2);
                                if (v2 == 0.0)
                                    continue;
                                const double de1 = e[h1] + e[h2] - e[p2] - e[p3] - e[a];
                                const double de2 = e[h1] - e[p1] - e[a];
                                for (int i = 0; i < NE; ++i)
                                {
                                    ans[i] += factor1 * factor2 * v1 * v2 * v3 / ((e1b[i] + de1) * (e1b[i] + de2));
                                }
                            }
                        }
                    }
                }
            }
        }
    }
}

void MBPT::diag_1bp_14(int a, int c, MatEle_t &ans) const
{
    ans.fill(0.);
    for (int h1 : holes)
    {
        for (int p1 : particles)
        {
            if (!check_symmetry_1b_jptz(jorbit(h1), jorbit(p1)))
                continue;
            const int j1_min = std::abs(dj[a] - dj[h1]) / 2;
            const int j1_max = (dj[a] + dj[h1]) / 2;
            for (int jt1 = j1_min; jt1 <= j1_max; ++jt1)
            {
                const double factor1 = -0.5 * double(2 * jt1 + 1) / double(dj[a] + 1);
                const double v1 = v_cp0(a, h1, c, p1, jt1);
                if (v1 == 0.0)
                    continue;
                for (int p2 : particles)
                {
                    const int j2_min = std::abs(dj[p1] - dj[p2]) / 2;
                    const int j2_max = (dj[p1] + dj[p2]) / 2;
                    for (int jt2 = j2_min; jt2 <= j2_max; ++jt2)
                    {
                        const double factor2 = double(2 * jt2 + 1) / double(dj[p1] + 1);
                        for (int h2 : holes)
                        {
                            for (int h3 : holes)
                            {
                                if (!can_couple(dj[h2], dj[h3], 2 * jt2))
                                    continue;
                                const double v2 = v_cp0(h2, h3, h1, p2, jt2);
                                if (v2 == 0.0)
                                    continue;
                                const double v3 = v_cp0(p1, p2, h2, h3, jt2);
                                if (v3 == 0.0)
                                    continue;
                                const double de1 = e[h1] - e[p1] - e[c];
                                const double de2 = e[h2] + e[h3] - e[p1] - e[p2] - e[c];
                                for (int i = 0; i < NE; ++i)
                                {
                                    ans[i] += factor1 * factor2 * v1 * v2 * v3 / ((e1b[i] + de1) * (e1b[i] + de2));
                                }
                            }
                        }
                    }
                }
            }
        }
    }
}

void MBPT::diag_1bp_15(int a, int c, MatEle_t &ans) const
{
    ans.fill(0.);
    for (int h1 : holes)
    {
        for (int p1 : particles)
        {
            if (!check_symmetry_1b_jptz(jorbit(h1), jorbit(p1)))
                continue;
            const int j1_min = std::abs(dj[a] - dj[h1]) / 2;
            const int j1_max = (dj[a] + dj[h1]) / 2;
            for (int jt1 = j1_min; jt1 <= j1_max; ++jt1)
            {
                const double factor1 = -0.5 * double(2 * jt1 + 1) / double(dj[a] + 1);
                const double v3 = v_cp0(a, p1, c, h1, jt1);
                if (v3 == 0.0)
                    continue;
                for (int p2 : particles)
                {
                    const int j2_min = std::abs(dj[p1] - dj[p2]) / 2;
                    const int j2_max = (dj[p1] + dj[p2]) / 2;
                    for (int jt2 = j2_min; jt2 <= j2_max; ++jt2)
                    {
                        const double factor2 = double(2 * jt2 + 1) / double(dj[h1] + 1);
                        for (int h2 : holes)
                        {
                            for (int h3 : holes)
                            {
                                if (!can_couple(dj[h2], dj[h3], 2 * jt2))
                                    continue;
                                const double v1 = v_cp0(h2, h3, p1, p2, jt2);
                                if (v1 == 0.0)
                                    continue;
                                const double v2 = v_cp0(h1, p2, h2, h3, jt2);
                                if (v2 == 0.0)
                                    continue;
                                const double de1 = e[h2] + e[h3] - e[p1] - e[p2] - e[a];
                                const double de2 = e[h1] - e[p1] - e[a];
                                for (int i = 0; i < NE; ++i)
                                {
                                    ans[i] += factor1 * factor2 * v1 * v2 * v3 / ((e1b[i] + de1) * (e1b[i] + de2));
                                }
                            }
                        }
                    }
                }
            }
        }
    }
}

void MBPT::diag_1bp_16(int a, int c, MatEle_t &ans) const
{
    ans.fill(0.);
    for (int h : holes)
    {
        const int j_min = std::abs(dj[a] - dj[h]) / 2;
        const int j_max = (dj[a] + dj[h]) / 2;
        for (int jt = j_min; jt <= j_max; ++jt)
        {
            const double factor = -double(2 * jt + 1) / double(dj[a] + 1);
            for (int p1 : particles)
            {
                for (int h1 : holes)
                {
                    if (!can_couple(dj[p1], dj[h1], 2 * jt))
                        continue;
                    const double v2 = r_cp0(a, h, p1, h1, jt);
                    if (v2 == 0.0)
                        continue;
                    for (int p2 : particles)
                    {
                        for (int h2 : holes)
                        {
                            if (!can_couple(dj[p2], dj[h2], 2 * jt))
                                continue;
                            const double v1 = r_cp0(p1, h1, h2, p2, jt);
                            if (v1 == 0.0)
                                continue;
                            const double v3 = r_cp0(h2, p2, c, h, jt);
                            if (v3 == 0.0)
                                continue;
                            const double de1 = e[h] + e[h2] - e[a] - e[c] - e[p2];
                            const double de2 = e[h1] + e[h2] - e[c] - e[p1] - e[p2];
                            for (int i = 0; i < NE; ++i)
                            {
                                ans[i] += factor * v1 * v2 * v3 / ((e1b[i] + de1) * (e1b[i] + de2));
                            }
                        }
                    }
                }
            }
        }
    }
}

void MBPT::diag_1bp_17(int a, int c, MatEle_t &ans) const
{
    ans.fill(0.);
    for (int h : holes)
    {
        const int j_min = std::abs(dj[a] - dj[h]) / 2;
        const int j_max = (dj[a] + dj[h]) / 2;
        for (int jt = j_min; jt <= j_max; ++jt)
        {
            const double factor = -double(2 * jt + 1) / double(dj[a] + 1);
            for (int p1 : particles)
            {
                for (int h1 : holes)
                {
                    if (!can_couple(dj[p1], dj[h1], 2 * jt))
                        continue;
                    const double v2 = r_cp0(p1, h1, c, h, jt);
                    if (v2 == 0.0)
                        continue;
                    for (int p2 : particles)
                    {
                        for (int h2 : holes)
                        {
                            if (!can_couple(dj[p2], dj[h2], 2 * jt))
                                continue;
                            const double v1 = r_cp0(h2, p2, p1, h1, jt);
                            if (v1 == 0.0)
                                continue;
                            const double v3 = r_cp0(a, h, h2, p2, jt);
                            if (v3 == 0.0)
                                continue;
                            const double de1 = e[h] + e[h2] - e[a] - e[c] - e[p2];
                            const double de2 = e[h1] + e[h2] - e[p1] - e[p2] - e[a];
                            for (int i = 0; i < NE; ++i)
                            {
                                ans[i] += factor * v1 * v2 * v3 / ((e1b[i] + de1) * (e1b[i] + de2));
                            }
                        }
                    }
                }
            }
        }
    }
}

void MBPT::diag_1bp_18(int a, int c, MatEle_t &ans) const
{
    ans.fill(0.);
    for (int p : particles)
    {
        const int j_min = std::abs(dj[a] - dj[p]) / 2;
        const int j_max = (dj[a] + dj[p]) / 2;
        for (int jt = j_min; jt <= j_max; ++jt)
        {
            const double factor = double(2 * jt + 1) / double(dj[a] + 1);
            for (int h1 : holes)
            {
                for (int p1 : particles)
                {
                    if (!can_couple(dj[h1], dj[p1], 2 * jt))
                        continue;
                    const double v2 = r_cp0(h1, p1, c, p, jt);
                    if (v2 == 0.0)
                        continue;
                    for (int h2 : holes)
                    {
                        for (int p2 : particles)
                        {
                            if (!can_couple(dj[h2], dj[p2], 2 * jt))
                                continue;
                            const double v1 = r_cp0(p2, h2, h1, p1, jt);
                            if (v1 == 0.0)
                                continue;
                            const double v3 = r_cp0(a, p, p2, h2, jt);
                            if (v3 == 0.0)
                                continue;
                            const double de1 = e[h2] - e[p] - e[p2];
                            const double de2 = e[h1] + e[h2] - e[c] - e[p1] - e[p2];
                            for (int i = 0; i < NE; ++i)
                            {
                                ans[i] += factor * v1 * v2 * v3 / ((e1b[i] + de1) * (e1b[i] + de2));
                            }
                        }
                    }
                }
            }
        }
    }
}

void MBPT::diag_1bp_19(int a, int c, MatEle_t &ans) const
{
    ans.fill(0.);
    for (int p : particles)
    {
        const int j_min = std::abs(dj[a] - dj[p]) / 2;
        const int j_max = (dj[a] + dj[p]) / 2;
        for (int jt = j_min; jt <= j_max; ++jt)
        {
            const double factor = double(2 * jt + 1) / double(dj[a] + 1);
            for (int h1 : holes)
            {
                for (int p1 : particles)
                {
                    if (!can_couple(dj[h1], dj[p1], 2 * jt))
                        continue;
                    const double v2 = r_cp0(a, p, h1, p1, jt);
                    if (v2 == 0.0)
                        continue;
                    for (int h2 : holes)
                    {
                        for (int p2 : particles)
                        {
                            if (!can_couple(dj[h2], dj[p2], 2 * jt))
                                continue;
                            const double v1 = r_cp0(h1, p1, p2, h2, jt);
                            if (v1 == 0.0)
                                continue;
                            const double v3 = r_cp0(p2, h2, c, p, jt);
                            if (v3 == 0.0)
                                continue;
                            const double de1 = e[h2] - e[p] - e[p2];
                            const double de2 = e[h1] + e[h2] - e[p1] - e[p2] - e[a];
                            for (int i = 0; i < NE; ++i)
                            {
                                ans[i] += factor * v1 * v2 * v3 / ((e1b[i] + de1) * (e1b[i] + de2));
                            }
                        }
                    }
                }
            }
        }
    }
}

void MBPT::diag_1bp_20(int a, int c, MatEle_t &ans) const
{
    ans.fill(0.);
    for (int h : holes)
    {
        const int j_min = std::abs(dj[a] - dj[h]) / 2;
        const int j_max = (dj[a] + dj[h]) / 2;
        for (int jt = j_min; jt <= j_max; ++jt)
        {
            const double factor = -double(2 * jt + 1) / double(dj[a] + 1);
            for (int p1 : particles)
            {
                for (int h1 : holes)
                {
                    if (!can_couple(dj[p1], dj[h1], 2 * jt))
                        continue;
                    const double v3 = r_cp0(a, h, h1, p1, jt);
                    if (v3 == 0.0)
                        continue;
                    const double de2 = e[h1] + e[h] - e[p1] - e[a] - e[c];
                    for (int p2 : particles)
                    {
                        for (int h2 : holes)
                        {
                            if (!can_couple(dj[p2], dj[h2], 2 * jt))
                                continue;
                            const double v1 = r_cp0(h2, p2, c, h, jt);
                            if (v1 == 0.0)
                                continue;
                            const double v2 = r_cp0(h1, p1, h2, p2, jt);
                            if (v2 == 0.0)
                                continue;
                            const double de1 = e[h] + e[h2] - e[a] - e[c] - e[p2];
                            for (int i = 0; i < NE; ++i)
                            {
                                ans[i] += factor * v1 * v2 * v3 / ((e1b[i] + de1) * (e1b[i] + de2));
                            }
                        }
                    }
                }
            }
        }
    }
}

void MBPT::diag_1bp_21(int a, int c, MatEle_t &ans) const
{
    ans.fill(0.);
    for (int p : particles)
    {
        const int j_min = std::abs(dj[a] - dj[p]) / 2;
        const int j_max = (dj[a] + dj[p]) / 2;
        for (int jt = j_min; jt <= j_max; ++jt)
        {
            const double factor = double(2 * jt + 1) / double(dj[a] + 1);
            for (int h1 : holes)
            {
                for (int p1 : particles)
                {
                    if (!can_couple(dj[h1], dj[p1], 2 * jt))
                        continue;
                    const double v3 = r_cp0(p1, h1, c, p, jt);
                    if (v3 == 0.0)
                        continue;
                    const double de2 = e[h1] - e[p1] - e[p];
                    for (int h2 : holes)
                    {
                        for (int p2 : particles)
                        {
                            if (!can_couple(dj[h2], dj[p2], 2 * jt))
                                continue;
                            const double v1 = r_cp0(a, p, p2, h2, jt);
                            if (v1 == 0.0)
                                continue;
                            const double v2 = r_cp0(p2, h2, p1, h1, jt);
                            if (v2 == 0.0)
                                continue;
                            const double de1 = e[h2] - e[p] - e[p2];
                            for (int i = 0; i < NE; ++i)
                            {
                                ans[i] += factor * v1 * v2 * v3 / ((e1b[i] + de1) * (e1b[i] + de2));
                            }
                        }
                    }
                }
            }
        }
    }
}

} // end namespace nucleus