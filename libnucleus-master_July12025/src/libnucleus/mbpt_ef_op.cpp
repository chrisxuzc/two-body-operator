#include "mbpt.hpp"

namespace nucleus
{

void MBPT::ef_op_1(int a, int c, MatEle_t &ans) const
{
    ans.fill(0.);
    for (int p : particles)
    {
        for (int h : holes)
        {
            const double t = op_1b(h, p);
            if (t == 0.)
                continue;
            const double v = r_cp0(a, c, h, p, lambda);
            if (v == 0.)
                continue;
            const double de = e[h] - e[a] - e[p];
            for (int i = 0; i < NE; ++i)
            {
                ans[i] += v * t / (de + e1b[i]);
            }
        }
    }
}

void MBPT::ef_op_2(int a, int c, MatEle_t &ans) const
{
    ans.fill(0.);
    for (int h : holes)
    {
        for (int p : particles)
        {
            const double t = op_1b(p, h);
            if (t == 0.)
                continue;
            const double v = r_cp0(a, c, p, h, lambda);
            if (v == 0.)
                continue;
            const double de = e[h] - e[c] - e[p];
            for (int i = 0; i < NE; ++i)
            {
                ans[i] += v * t / (de + e1b[i]);
            }
        }
    }
}

void MBPT::ef_op_3(int a, int c, MatEle_t &ans) const
{
    ans.fill(0.);
    for (int p1 : particles)
    {
        for (int h1 : holes)
        {
            const double v1 = r_cp0(a, c, h1, p1, lambda);
            if (v1 == 0.)
                continue;
            const double de1 = e[h1] - e[a] - e[p1];
            for (int p2 : particles)
            {
                for (int h2 : holes)
                {
                    const double t = op_1b(h2, p2);
                    if (t == 0.)
                        continue;
                    const double v2 = r_cp0(h1, p1, h2, p2, lambda);
                    if (v2 == 0.)
                        continue;
                    const double de2 = e[h2] - e[a] - e[p2];
                    for (int i = 0; i < NE; ++i)
                    {
                        ans[i] += v1 * v2 * t / ((e1b[i] + de1) * (e1b[i] + de2));
                    }
                }
            }
        }
    }
}

void MBPT::ef_op_4(int a, int c, MatEle_t &ans) const
{
    ans.fill(0.);
    for (int h1 : holes)
    {
        for (int p1 : particles)
        {
            const double v1 = r_cp0(a, c, p1, h1, lambda);
            if (v1 == 0.)
                continue;
            const double de1 = e[h1] - e[c] - e[p1];
            for (int h2 : holes)
            {
                for (int p2 : particles)
                {
                    const double t = op_1b(p2, h2);
                    if (t == 0.)
                        continue;
                    const double v2 = r_cp0(p1, h1, p2, h2, lambda);
                    if (v2 == 0.)
                        continue;
                    const double de2 = e[h2] - e[c] - e[p2];
                    for (int i = 0; i < NE; ++i)
                    {
                        ans[i] += v1 * v2 * t / ((e1b[i] + de1) * (e1b[i] + de2));
                    }
                }
            }
        }
    }
}

void MBPT::ef_op_5(int a, int c, MatEle_t &ans) const
{
    ans.fill(0.);
    for (int p1 : particles)
    {
        for (int h1 : holes)
        {
            const double v1 = r_cp0(a, c, h1, p1, lambda);
            if (v1 == 0.)
                continue;
            const double de1 = e[h1] - e[a] - e[p1];
            for (int h2 : holes)
            {
                for (int p2 : particles)
                {
                    const double t = op_1b(p2, h2);
                    if (t == 0.)
                        continue;
                    const double v2 = r_cp0(h1, p1, p2, h2, lambda);
                    if (v2 == 0.)
                        continue;
                    const double de2 = e[h1] + e[h2] - e[a] - e[p1] - e[p2];
                    for (int i = 0; i < NE; ++i)
                    {
                        ans[i] += v1 * v2 * t / ((e1b_t1[i] + de1) * (e1b_t2[i] + de2));
                    }
                }
            }
        }
    }
}

void MBPT::ef_op_6(int a, int c, MatEle_t &ans) const
{
    ans.fill(0.);
    for (int h1 : holes)
    {
        for (int p1 : particles)
        {
            const double v1 = r_cp0(a, c, p1, h1, lambda);
            if (v1 == 0.)
                continue;
            const double de2 = e[h1] - e[c] - e[p1];
            for (int p2 : particles)
            {
                for (int h2 : holes)
                {
                    const double t = op_1b(h2, p2);
                    if (t == 0.)
                        continue;
                    const double v2 = r_cp0(p1, h1, h2, p2, lambda);
                    if (v2 == 0.)
                        continue;
                    const double de1 = e[h1] + e[h2] - e[c] - e[p1] - e[p2];
                    for (int i = 0; i < NE; ++i)
                    {
                        ans[i] += v1 * v2 * t / ((e1b_t1[i] + de1) * (e1b_t2[i] + de2));
                    }
                }
            }
        }
    }
}

void MBPT::ef_op_7(int a, int c, MatEle_t &ans) const
{
    ans.fill(0.);
    for (int p1 : particles)
    {
        for (int h1 : holes)
        {
            const double v1 = r_cp0(a, c, h1, p1, lambda);
            if (v1 == 0.)
                continue;
            for (int h2 : holes)
            {
                for (int p2 : particles)
                {
                    const double t = op_1b(p2, h2);
                    if (t == 0.)
                        continue;
                    const double v2 = r_cp0(h1, p1, p2, h2, lambda);
                    if (v2 == 0.)
                        continue;
                    const double de1 = e[h2] - e[c] - e[p2];
                    const double de2 = e[h1] + e[h2] - e[a] - e[p1] - e[p2];
                    for (int i = 0; i < NE; ++i)
                    {
                        ans[i] += v1 * v2 * t / ((e1b[i] + de1) * (e1b[i] + de2));
                    }
                }
            }
        }
    }
}

void MBPT::ef_op_8(int a, int c, MatEle_t &ans) const
{
    ans.fill(0.);
    for (int h1 : holes)
    {
        for (int p1 : particles)
        {
            const double v1 = r_cp0(a, c, p1, h1, lambda);
            if (v1 == 0.)
                continue;
            for (int p2 : particles)
            {
                for (int h2 : holes)
                {
                    const double t = op_1b(h2, p2);
                    if (t == 0.)
                        continue;
                    const double v2 = r_cp0(p1, h1, h2, p2, lambda);
                    if (v2 == 0.)
                        continue;
                    const double de1 = e[h1] + e[h2] - e[p1] - e[p2] - e[c];
                    const double de2 = e[h2] - e[a] - e[p2];
                    for (int i = 0; i < NE; ++i)
                    {
                        ans[i] += v1 * v2 * t / ((e1b[i] + de1) * (e1b[i] + de2));
                    }
                }
            }
        }
    }
}

void MBPT::ef_op_9(int a, int c, MatEle_t &ans) const
{
    ans.fill(0.0);
    for (int p2 : particles)
    {
        for (int p3 : particles)
        {
            const double t = op_1b(p3, p2);
            if (t == 0.)
                continue;
            const int j_min = std::max(std::abs(dj[a] - dj[p3]), std::abs(dj[c] - dj[p2])) / 2;
            const int j_max = std::min(dj[a] + dj[p3], dj[c] + dj[p2]) / 2;
            for (int jt = j_min; jt <= j_max; ++jt)
            {
                const double sixj = iphase((dj[a] + dj[p2]) / 2 + lambda + jt) * (2 * jt + 1) *
                                    wigner_6j(dj[a], dj[c], 2 * lambda, dj[p2], dj[p3], 2 * jt);
                if (sixj == 0.)
                    continue;
                for (int p1 : particles)
                {
                    for (int h : holes)
                    {
                        const double v1 = t_cp0(a, p3, p1, h, jt);
                        if (v1 == 0.)
                            continue;
                        const double v2 = t_cp0(p1, h, c, p2, jt);
                        if (v2 == 0.)
                            continue;
                        const double de1 = e[h] - e[p1] - e[p2];
                        const double de2 = e[h] - e[p1] - e[p3];
                        for (int i = 0; i < NE; ++i)
                        {
                            ans[i] += sixj * v1 * v2 * t / ((e1b_t1[i] + de1) * (e1b_t2[i] + de2));
                        }
                    }
                }
            }
        }
    }
}

void MBPT::ef_op_10(int a, int c, MatEle_t &ans) const
{
    ans.fill(0.0);
    for (int h1 : holes)
    {
        for (int h2 : holes)
        {
            const double t = op_1b(h1, h2);
            if (t == 0.)
                continue;
            const int j_min = std::max(std::abs(dj[a] - dj[h2]), std::abs(dj[c] - dj[h1])) / 2;
            const int j_max = std::min(dj[a] + dj[h2], dj[c] + dj[h1]) / 2;
            for (int jt = j_min; jt <= j_max; ++jt)
            {
                const double sixj = -0.5 * iphase((dj[a] + dj[h2]) / 2 - jt) * (2 * jt + 1) *
                                    wigner_6j(dj[a], dj[c], 2 * lambda, dj[h1], dj[h2], 2 * jt);
                if (sixj == 0.)
                    continue;
                for (int p1 : particles)
                {
                    for (int p2 : particles)
                    {
                        const double v1 = v_cp0(a, h2, p1, p2, jt);
                        if (v1 == 0.)
                            continue;
                        const double v2 = v_cp0(p1, p2, c, h1, jt);
                        if (v2 == 0.)
                            continue;
                        const double de1 = e[h1] - e[p1] - e[p2];
                        const double de2 = e[h2] - e[p1] - e[p2];
                        for (int i = 0; i < NE; ++i)
                        {
                            ans[i] += sixj * v1 * v2 * t / ((e1b_t1[i] + de1) * (e1b_t2[i] + de2));
                        }
                    }
                }
            }
        }
    }
}

void MBPT::ef_op_11(int a, int c, MatEle_t &ans) const
{
    ans.fill(0.0);
    for (int h2 : holes)
    {
        for (int h3 : holes)
        {
            const double t = op_1b(h3, h2);
            if (t == 0.)
                continue;
            const int j_min = std::max(std::abs(dj[a] - dj[h3]), std::abs(dj[c] - dj[h2])) / 2;
            const int j_max = std::min(dj[a] + dj[h3], dj[c] + dj[h2]) / 2;
            for (int jt = j_min; jt <= j_max; ++jt)
            {
                const double sixj = iphase((dj[a] + dj[h2]) / 2 + lambda + jt) * (2 * jt + 1) *
                                    wigner_6j(dj[a], dj[c], 2 * lambda, dj[h2], dj[h3], 2 * jt);
                if (sixj == 0.)
                    continue;
                for (int p : particles)
                {
                    for (int h1 : holes)
                    {
                        const double v1 = t_cp0(a, h3, h1, p, jt);
                        if (v1 == 0.)
                            continue;
                        const double v2 = t_cp0(h1, p, c, h2, jt);
                        if (v2 == 0.)
                            continue;
                        const double de1 = e[h1] + e[h3] - e[p] - e[a] - e[c];
                        const double de2 = e[h1] + e[h2] - e[p] - e[a] - e[c];
                        for (int i = 0; i < NE; ++i)
                        {
                            ans[i] += sixj * v1 * v2 * t / ((e1b_t1[i] + de1) * (e1b_t2[i] + de2));
                        }
                    }
                }
            }
        }
    }
}

void MBPT::ef_op_12(int a, int c, MatEle_t &ans) const
{
    ans.fill(0.);
    for (int p1 : particles)
    {
        for (int p2 : particles)
        {
            const double t = op_1b(p1, p2);
            if (t == 0.)
                continue;
            const int j_min = std::max(std::abs(dj[a] - dj[p2]), std::abs(dj[c] - dj[p1])) / 2;
            const int j_max = std::min(dj[a] + dj[p2], dj[c] + dj[p1]) / 2;
            for (int jt = j_min; jt <= j_max; ++jt)
            {
                const double sixj = -0.5 * iphase((dj[a] + dj[p2]) / 2 - jt) * (2 * jt + 1) *
                                    wigner_6j(dj[a], dj[c], 2 * lambda, dj[p1], dj[p2], 2 * jt);
                if (sixj == 0.)
                    continue;
                for (int h1 : holes)
                {
                    for (int h2 : holes)
                    {
                        const double v1 = v_cp0(a, p2, h1, h2, jt);
                        if (v1 == 0.)
                            continue;
                        const double v2 = v_cp0(h1, h2, c, p1, jt);
                        if (v2 == 0.)
                            continue;
                        const double de1 = e[h1] + e[h2] - e[p2] - e[a] - e[c];
                        const double de2 = e[h1] + e[h2] - e[p1] - e[a] - e[c];
                        for (int i = 0; i < NE; ++i)
                        {
                            ans[i] += sixj * v1 * v2 * t / ((e1b_t1[i] + de1) * (e1b_t2[i] + de2));
                        }
                    }
                }
            }
        }
    }
}

void MBPT::ef_op_13(int a, int c, MatEle_t &ans) const
{
    ans.fill(0.0);
    for (int p3 : particles)
    {
        for (int h : holes)
        {
            const double t = op_1b(h, p3);
            if (t == 0.)
                continue;
            const int j_min = std::max(std::abs(dj[a] - dj[p3]), std::abs(dj[c] - dj[h])) / 2;
            const int j_max = std::min(dj[a] + dj[p3], dj[c] + dj[h]) / 2;
            for (int jt = j_min; jt <= j_max; ++jt)
            {
                const double sixj = 0.5 * iphase((dj[a] + dj[p3]) / 2 - jt) * (2 * jt + 1) *
                                    wigner_6j(dj[a], dj[c], 2 * lambda, dj[h], dj[p3], 2 * jt);
                if (sixj == 0.)
                    continue;
                for (int p1 : particles)
                {
                    for (int p2 : particles)
                    {
                        const double v1 = v_cp0(a, p3, p1, p2, jt);
                        if (v1 == 0.)
                            continue;
                        const double v2 = v_cp0(p1, p2, c, h, jt);
                        if (v2 == 0.)
                            continue;
                        const double de1 = e[h] - e[p1] - e[p2];
                        const double de2 = e[h] - e[p3] - e[a];
                        for (int i = 0; i < NE; ++i)
                        {
                            ans[i] += sixj * v1 * v2 * t / ((e1b[i] + de1) * (e1b[i] + de2));
                        }
                    }
                }
            }
        }
    }
}

void MBPT::ef_op_14(int a, int c, MatEle_t &ans) const
{
    ans.fill(0.0);
    for (int h : holes)
    {
        for (int p3 : particles)
        {
            const double t = op_1b(p3, h);
            if (t == 0.)
                continue;
            const int j_min = std::max(std::abs(dj[a] - dj[h]), std::abs(dj[c] - dj[p3])) / 2;
            const int j_max = std::min(dj[a] + dj[h], dj[c] + dj[p3]) / 2;
            for (int jt = j_min; jt <= j_max; ++jt)
            {
                const double sixj = 0.5 * iphase((dj[a] + dj[h]) / 2 - jt) * (2 * jt + 1) *
                                    wigner_6j(dj[a], dj[c], 2 * lambda, dj[p3], dj[h], 2 * jt);
                if (sixj == 0.)
                    continue;
                for (int p1 : particles)
                {
                    for (int p2 : particles)
                    {
                        const double v1 = v_cp0(a, h, p1, p2, jt);
                        if (v1 == 0.)
                            continue;
                        const double v2 = v_cp0(p1, p2, c, p3, jt);
                        if (v2 == 0.)
                            continue;
                        const double de1 = e[h] - e[p1] - e[p2];
                        const double de2 = e[h] - e[p3] - e[c];
                        for (int i = 0; i < NE; ++i)
                        {
                            ans[i] += sixj * v1 * v2 * t / ((e1b[i] + de1) * (e1b[i] + de2));
                        }
                    }
                }
            }
        }
    }
}

void MBPT::ef_op_15(int a, int c, MatEle_t &ans) const
{
    ans.fill(0.);
    for (int p : particles)
    {
        for (int h3 : holes)
        {
            const double t = op_1b(h3, p);
            if (t == 0.)
                continue;
            const int j_min = std::max(std::abs(dj[a] - dj[p]), std::abs(dj[c] - dj[h3])) / 2;
            const int j_max = std::min(dj[a] + dj[p], dj[c] + dj[h3]) / 2;
            for (int jt = j_min; jt <= j_max; ++jt)
            {
                const double sixj = 0.5 * iphase((dj[a] + dj[p]) / 2 - jt) * (2 * jt + 1) *
                                    wigner_6j(dj[a], dj[c], 2 * lambda, dj[h3], dj[p], 2 * jt);
                if (sixj == 0.)
                    continue;
                for (int h1 : holes)
                {
                    for (int h2 : holes)
                    {
                        const double v1 = v_cp0(a, p, h1, h2, jt);
                        if (v1 == 0.)
                            continue;
                        const double v2 = v_cp0(h1, h2, c, h3, jt);
                        if (v2 == 0.)
                            continue;
                        const double de1 = e[h1] + e[h2] - e[p] - e[a] - e[c];
                        const double de2 = e[h3] - e[p] - e[a];
                        for (int i = 0; i < NE; ++i)
                        {
                            ans[i] += sixj * v1 * v2 * t / ((e1b[i] + de1) * (e1b[i] + de2));
                        }
                    }
                }
            }
        }
    }
}

void MBPT::ef_op_16(int a, int c, MatEle_t &ans) const
{
    ans.fill(0.);
    for (int h3 : holes)
    {
        for (int p : particles)
        {
            const double t = op_1b(p, h3);
            if (t == 0.)
                continue;
            const int j_min = std::max(std::abs(dj[a] - dj[h3]), std::abs(dj[c] - dj[p])) / 2;
            const int j_max = std::min(dj[a] + dj[h3], dj[c] + dj[p]) / 2;
            for (int jt = j_min; jt <= j_max; ++jt)
            {
                const double sixj = 0.5 * iphase((dj[a] + dj[h3]) / 2 - jt) * (2 * jt + 1) *
                                    wigner_6j(dj[a], dj[c], 2 * lambda, dj[p], dj[h3], 2 * jt);
                if (sixj == 0.)
                    continue;
                for (int h1 : holes)
                {
                    for (int h2 : holes)
                    {
                        const double v1 = v_cp0(a, h3, h1, h2, jt);
                        if (v1 == 0.)
                            continue;
                        const double v2 = v_cp0(h1, h2, c, p, jt);
                        if (v2 == 0.)
                            continue;
                        const double de1 = e[h1] + e[h2] - e[p] - e[a] - e[c];
                        const double de2 = e[h3] - e[p] - e[c];
                        for (int i = 0; i < NE; ++i)
                        {
                            ans[i] += sixj * v1 * v2 * t / ((e1b[i] + de1) * (e1b[i] + de2));
                        }
                    }
                }
            }
        }
    }
}

void MBPT::ef_op_17(int a, int c, MatEle_t &ans) const
{
    ans.fill(0.);
    for (int p2 : particles)
    {
        for (int h2 : holes)
        {
            const double t = op_1b(h2, p2);
            if (t == 0.)
                continue;
            const int j_min = std::max(std::abs(dj[a] - dj[h2]), std::abs(dj[c] - dj[p2])) / 2;
            const int j_max = std::min(dj[a] + dj[h2], dj[c] + dj[p2]) / 2;
            for (int jt = j_min; jt <= j_max; ++jt)
            {
                const double sixj = iphase((dj[a] - dj[p2]) / 2 + lambda + jt) * (2 * jt + 1) *
                                    wigner_6j(dj[a], dj[c], 2 * lambda, dj[p2], dj[h2], 2 * jt);
                if (sixj == 0.)
                    continue;
                for (int p1 : particles)
                {
                    for (int h1 : holes)
                    {
                        const double v1 = t_cp0(a, h2, h1, p1, jt);
                        if (v1 == 0.)
                            continue;
                        const double v2 = t_cp0(h1, p1, c, p2, jt);
                        if (v2 == 0.)
                            continue;
                        const double de1 = e[h2] - e[p2] - e[a];
                        const double de2 = e[h1] + e[h2] - e[p1] - e[a] - e[c];
                        for (int i = 0; i < NE; ++i)
                        {
                            ans[i] += sixj * v1 * v2 * t / ((e1b[i] + de1) * (e1b[i] + de2));
                        }
                    }
                }
            }
        }
    }
}

void MBPT::ef_op_18(int a, int c, MatEle_t &ans) const
{
    ans.fill(0.);
    for (int h2 : holes)
    {
        for (int p2 : particles)
        {
            const double t = op_1b(p2, h2);
            if (t == 0.)
                continue;
            const int j_min = std::max(std::abs(dj[a] - dj[p2]), std::abs(dj[c] - dj[h2])) / 2;
            const int j_max = std::min(dj[a] + dj[p2], dj[c] + dj[h2]) / 2;
            for (int jt = j_min; jt <= j_max; ++jt)
            {
                const double sixj = iphase((dj[a] - dj[h2]) / 2 + lambda + jt) * (2 * jt + 1) *
                                    wigner_6j(dj[a], dj[c], 2 * lambda, dj[h2], dj[p2], 2 * jt);
                if (sixj == 0.)
                    continue;
                for (int p1 : particles)
                {
                    for (int h1 : holes)
                    {
                        const double v1 = t_cp0(a, p2, h1, p1, jt);
                        if (v1 == 0.)
                            continue;
                        const double v2 = t_cp0(h1, p1, c, h2, jt);
                        if (v2 == 0.)
                            continue;
                        const double de1 = e[h2] - e[p2] - e[c];
                        const double de2 = e[h1] + e[h2] - e[p1] - e[a] - e[c];
                        for (int i = 0; i < NE; ++i)
                        {
                            ans[i] += sixj * v1 * v2 * t / ((e1b[i] + de1) * (e1b[i] + de2));
                        }
                    }
                }
            }
        }
    }
}

void MBPT::ef_op_19(int a, int c, MatEle_t &ans) const
{
    ans.fill(0.);
    for (int h2 : holes)
    {
        for (int p2 : particles)
        {
            const double t = op_1b(h2, p2);
            if (t == 0.)
                continue;
            const int j_min = std::max(std::abs(dj[a] - dj[h2]), std::abs(dj[c] - dj[p2])) / 2;
            const int j_max = std::min(dj[a] + dj[h2], dj[c] + dj[p2]) / 2;
            for (int jt = j_min; jt <= j_max; ++jt)
            {
                const double sixj = iphase((dj[a] - dj[p2]) / 2 + lambda + jt) * (2 * jt + 1) *
                                    wigner_6j(dj[a], dj[c], 2 * lambda, dj[p2], dj[h2], 2 * jt);
                if (sixj == 0.)
                    continue;
                for (int p1 : particles)
                {
                    for (int h1 : holes)
                    {
                        const double v1 = t_cp0(a, h2, p1, h1, jt);
                        if (v1 == 0.)
                            continue;
                        const double v2 = t_cp0(p1, h1, c, p2, jt);
                        if (v2 == 0.)
                            continue;
                        const double de1 = e[h2] - e[p2] - e[a];
                        const double de2 = e[h1] - e[p1] - e[p2];
                        for (int i = 0; i < NE; ++i)
                        {
                            ans[i] += sixj * v1 * v2 * t / ((e1b[i] + de1) * (e1b[i] + de2));
                        }
                    }
                }
            }
        }
    }
}

void MBPT::ef_op_20(int a, int c, MatEle_t &ans) const
{
    ans.fill(0.);
    for (int p2 : particles)
    {
        for (int h2 : holes)
        {
            const double t = op_1b(p2, h2);
            if (t == 0.)
                continue;
            const int j_min = std::max(std::abs(dj[a] - dj[p2]), std::abs(dj[c] - dj[h2])) / 2;
            const int j_max = std::min(dj[a] + dj[p2], dj[c] + dj[h2]) / 2;
            for (int jt = j_min; jt <= j_max; ++jt)
            {
                const double sixj = iphase((dj[a] - dj[h2]) / 2 + lambda + jt) * (2 * jt + 1) *
                                    wigner_6j(dj[a], dj[c], 2 * lambda, dj[h2], dj[p2], 2 * jt);
                if (sixj == 0.)
                    continue;
                for (int p1 : particles)
                {
                    for (int h1 : holes)
                    {
                        const double v1 = t_cp0(a, p2, p1, h1, jt);
                        if (v1 == 0.)
                            continue;
                        const double v2 = t_cp0(p1, h1, c, h2, jt);
                        if (v2 == 0.)
                            continue;
                        const double de1 = e[h2] - e[p2] - e[c];
                        const double de2 = e[h1] - e[p1] - e[p2];
                        for (int i = 0; i < NE; ++i)
                        {
                            ans[i] += sixj * v1 * v2 * t / ((e1b[i] + de1) * (e1b[i] + de2));
                        }
                    }
                }
            }
        }
    }
}

void MBPT::ef_op_21(int a, int c, MatEle_t &ans) const
{
    ans.fill(0.0);
    for (int p1 : particles)
    {
        if (!check_symmetry_1b_jptz(jorbit(c), jorbit(p1)))
            continue;
        const double t = op_1b(a, p1);
        if (t == 0.)
            continue;
        for (int p2 : particles)
        {
            const int j_min = std::max(std::abs(dj[p1] - dj[p2]), std::abs(dj[c] - dj[p2])) / 2;
            const int j_max = std::min(dj[p1] + dj[p2], dj[c] + dj[p2]) / 2;
            for (int jt = j_min; jt <= j_max; ++jt)
            {
                const double factor = -0.5 * double(2 * jt + 1) / double(dj[c] + 1);
                for (int h1 : holes)
                {
                    for (int h2 : holes)
                    {
                        const double v1 = v_cp0(p1, p2, h1, h2, jt);
                        if (v1 == 0.)
                            continue;
                        const double v2 = v_cp0(h1, h2, c, p2, jt);
                        if (v2 == 0.)
                            continue;
                        const double de1 = e[h1] + e[h2] - e[p1] - e[p2] - e[c];
                        const double de2 = e[h1] + e[h2] - e[p2] - e[a] - e[c];
                        for (int i = 0; i < NE; ++i)
                        {
                            ans[i] += factor * v1 * v2 * t / ((e1b_t1[i] + de1) * (e1b_t2[i] + de2));
                        }
                    }
                }
            }
        }
    }
}

void MBPT::ef_op_22(int a, int c, MatEle_t &ans) const
{
    ans.fill(0.0);
    for (int p1 : particles)
    {
        if (!check_symmetry_1b_jptz(jorbit(a), jorbit(p1)))
            continue;
        const double t = op_1b(p1, c);
        if (t == 0.)
            continue;
        for (int p2 : particles)
        {
            const int j_min = std::max(std::abs(dj[p1] - dj[p2]), std::abs(dj[a] - dj[p2])) / 2;
            const int j_max = std::min(dj[p1] + dj[p2], dj[a] + dj[p2]) / 2;
            for (int jt = j_min; jt <= j_max; ++jt)
            {
                const double factor = -0.5 * double(2 * jt + 1) / double(dj[a] + 1);
                for (int h1 : holes)
                {
                    for (int h2 : holes)
                    {
                        const double v1 = v_cp0(a, p2, h1, h2, jt);
                        if (v1 == 0.)
                            continue;
                        const double v2 = v_cp0(h1, h2, p1, p2, jt);
                        if (v2 == 0.)
                            continue;
                        const double de1 = e[h1] + e[h2] - e[p2] - e[a] - e[c];
                        const double de2 = e[h1] + e[h2] - e[p1] - e[p2] - e[a];
                        for (int i = 0; i < NE; ++i)
                        {
                            ans[i] += factor * v1 * v2 * t / ((e1b_t1[i] + de1) * (e1b_t2[i] + de2));
                        }
                    }
                }
            }
        }
    }
}

void MBPT::ef_op_23(int a, int c, MatEle_t &ans) const
{
    ans.fill(0.0);
    for (int h1 : holes)
    {
        if (!check_symmetry_1b_jptz(jorbit(a), jorbit(h1)))
            continue;
        const double t = op_1b(h1, c);
        if (t == 0.)
            continue;
        for (int h2 : holes)
        {
            const int j_min = std::max(std::abs(dj[h1] - dj[h2]), std::abs(dj[a] - dj[h2])) / 2;
            const int j_max = std::min(dj[h1] + dj[h2], dj[a] + dj[h2]) / 2;
            for (int jt = j_min; jt <= j_max; ++jt)
            {
                const double factor = -0.5 * double(2 * jt + 1) / double(dj[a] + 1);
                for (int p1 : particles)
                {
                    for (int p2 : particles)
                    {
                        const double v1 = v_cp0(a, h2, p1, p2, jt);
                        if (v1 == 0.)
                            continue;
                        const double v2 = v_cp0(p1, p2, h1, h2, jt);
                        if (v2 == 0.)
                            continue;
                        const double de1 = e[h1] + e[h2] - e[p1] - e[p2] - e[c];
                        const double de2 = e[h2] - e[p1] - e[p2];
                        for (int i = 0; i < NE; ++i)
                        {
                            ans[i] += factor * v1 * v2 * t / ((e1b_t1[i] + de1) * (e1b_t2[i] + de2));
                        }
                    }
                }
            }
        }
    }
}

void MBPT::ef_op_24(int a, int c, MatEle_t &ans) const
{
    ans.fill(0.0);
    for (int h1 : holes)
    {
        if (!check_symmetry_1b_jptz(jorbit(c), jorbit(h1)))
            continue;
        const double t = op_1b(a, h1);
        if (t == 0.)
            continue;
        for (int h2 : holes)
        {
            const int j_min = std::max(std::abs(dj[h1] - dj[h2]), std::abs(dj[c] - dj[h2])) / 2;
            const int j_max = std::min(dj[h1] + dj[h2], dj[c] + dj[h2]) / 2;
            for (int jt = j_min; jt <= j_max; ++jt)
            {
                const double factor = -0.5 * double(2 * jt + 1) / double(dj[c] + 1);
                for (int p1 : particles)
                {
                    for (int p2 : particles)
                    {
                        const double v1 = v_cp0(p1, p2, c, h2, jt);
                        if (v1 == 0.)
                            continue;
                        const double v2 = v_cp0(h1, h2, p1, p2, jt);
                        if (v2 == 0.)
                            continue;
                        const double de1 = e[h2] - e[p1] - e[p2];
                        const double de2 = e[h1] + e[h2] - e[p1] - e[p2] - e[a];
                        for (int i = 0; i < NE; ++i)
                        {
                            ans[i] += factor * v1 * v2 * t / ((e1b_t1[i] + de1) * (e1b_t2[i] + de2));
                        }
                    }
                }
            }
        }
    }
}

void MBPT::ef_op_25(int a, int c, MatEle_t &ans) const
{
    ans.fill(0.);
    for (int p1 : particles)
    {
        if (!check_symmetry_1b_jptz(jorbit(a), jorbit(p1)))
            continue;
        if (is_valence(p1))
            continue;
        const double t = op_1b(p1, c);
        if (t == 0.)
            continue;
        const double de1 = -e[p1];
        for (int h : holes)
        {
            const int j_min = std::max(std::abs(dj[a] - dj[h]), std::abs(dj[p1] - dj[h])) / 2;
            const int j_max = std::min(dj[a] + dj[h], dj[p1] + dj[h]) / 2;
            for (int jt = j_min; jt <= j_max; ++jt)
            {
                const double factor = 0.5 * double(2 * jt + 1) / double(dj[a] + 1);
                for (int p2 : particles)
                {
                    for (int p3 : particles)
                    {
                        const double v1 = v_cp0(a, h, p2, p3, jt);
                        if (v1 == 0.)
                            continue;
                        const double v2 = v_cp0(p2, p3, p1, h, jt);
                        if (v2 == 0.)
                            continue;
                        const double de2 = e[h] - e[p2] - e[p3];
                        for (int i = 0; i < NE; ++i)
                        {
                            ans[i] += factor * v1 * v2 * t / ((e1b[i] + de1) * (e1b[i] + de2));
                        }
                    }
                }
            }
        }
    }
}

void MBPT::ef_op_26(int a, int c, MatEle_t &ans) const
{
    ans.fill(0.0);
    for (int p1 : particles)
    {
        if (!check_symmetry_1b_jptz(jorbit(c), jorbit(p1)))
            continue;
        if (is_valence(p1))
            continue;
        const double t = op_1b(a, p1);
        if (t == 0.)
            continue;
        const double de1 = -e[p1];
        for (int h : holes)
        {
            const int j_min = std::max(std::abs(dj[c] - dj[h]), std::abs(dj[p1] - dj[h])) / 2;
            const int j_max = std::min(dj[c] + dj[h], dj[p1] + dj[h]) / 2;
            for (int jt = j_min; jt <= j_max; ++jt)
            {
                const double factor = 0.5 * double(2 * jt + 1) / double(dj[c] + 1);
                for (int p2 : particles)
                {
                    for (int p3 : particles)
                    {
                        const double v1 = v_cp0(p1, h, p2, p3, jt);
                        if (v1 == 0.)
                            continue;
                        const double v2 = v_cp0(p2, p3, c, h, jt);
                        if (v2 == 0.)
                            continue;
                        const double de2 = e[h] - e[p2] - e[p3];
                        for (int i = 0; i < NE; ++i)
                        {
                            ans[i] += factor * v1 * v2 * t / ((e1b[i] + de1) * (e1b[i] + de2));
                        }
                    }
                }
            }
        }
    }
}

void MBPT::ef_op_27(int a, int c, MatEle_t &ans) const
{
    ans.fill(0.);
    for (int h1 : holes)
    {
        if (!check_symmetry_1b_jptz(jorbit(a), jorbit(h1)))
            continue;
        const double t = op_1b(h1, c);
        if (t == 0.)
            continue;
        const double de1 = e[h1] - e[a] - e[c];
        for (int h2 : holes)
        {
            const int j_min = std::max(std::abs(dj[a] - dj[h2]), std::abs(dj[h1] - dj[h2])) / 2;
            const int j_max = std::min(dj[a] + dj[h2], dj[h1] + dj[h2]) / 2;
            for (int jt = j_min; jt <= j_max; ++jt)
            {
                const double factor = -0.5 * double(2 * jt + 1) / double(dj[a] + 1);
                for (int p1 : particles)
                {
                    for (int p2 : particles)
                    {
                        const double v1 = v_cp0(a, h2, p1, p2, jt);
                        if (v1 == 0.)
                            continue;
                        const double v2 = v_cp0(p1, p2, h1, h2, jt);
                        if (v2 == 0.)
                            continue;
                        const double de2 = e[h1] + e[h2] - e[p1] - e[p2] - e[c];
                        for (int i = 0; i < NE; ++i)
                        {
                            ans[i] += factor * v1 * v2 * t / ((e1b[i] + de1) * (e1b[i] + de2));
                        }
                    }
                }
            }
        }
    }
}

void MBPT::ef_op_28(int a, int c, MatEle_t &ans) const
{
    ans.fill(0.);
    for (int h1 : holes)
    {
        if (!check_symmetry_1b_jptz(jorbit(c), jorbit(h1)))
            continue;
        const double t = op_1b(a, h1);
        if (t == 0.)
            continue;
        const double de1 = e[h1] - e[a] - e[c];
        for (int h2 : holes)
        {
            const int j_min = std::max(std::abs(dj[c] - dj[h2]), std::abs(dj[h1] - dj[h2])) / 2;
            const int j_max = std::min(dj[c] + dj[h2], dj[h1] + dj[h2]) / 2;
            for (int jt = j_min; jt <= j_max; ++jt)
            {
                const double factor = -0.5 * double(2 * jt + 1) / double(dj[c] + 1);
                for (int p1 : particles)
                {
                    for (int p2 : particles)
                    {
                        const double v1 = v_cp0(p1, p2, c, h2, jt);
                        if (v1 == 0.)
                            continue;
                        const double v2 = v_cp0(h1, h2, p1, p2, jt);
                        if (v2 == 0.)
                            continue;
                        const double de2 = e[h1] + e[h2] - e[p1] - e[p2] - e[a];
                        for (int i = 0; i < NE; ++i)
                        {
                            ans[i] += factor * v1 * v2 * t / ((e1b[i] + de1) * (e1b[i] + de2));
                        }
                    }
                }
            }
        }
    }
}

void MBPT::ef_op_29(int a, int c, MatEle_t &ans) const
{
    ans.fill(0.0);
    for (int p1 : particles)
    {
        if (!check_symmetry_1b_jptz(jorbit(c), jorbit(p1)))
            continue;
        if (is_valence(p1))
            continue;
        const double t = op_1b(a, p1);
        if (t == 0.)
            continue;
        const double de1 = -e[p1];
        for (int p2 : particles)
        {
            const int j_min = std::max(std::abs(dj[p1] - dj[p2]), std::abs(dj[c] - dj[p2])) / 2;
            const int j_max = std::min(dj[p1] + dj[p2], dj[c] + dj[p2]) / 2;
            for (int jt = j_min; jt <= j_max; ++jt)
            {
                const double factor = -0.5 * double(2 * jt + 1) / double(dj[c] + 1);
                for (int h1 : holes)
                {
                    for (int h2 : holes)
                    {
                        const double v1 = v_cp0(p1, p2, h1, h2, jt);
                        if (v1 == 0.)
                            continue;
                        const double v2 = v_cp0(h1, h2, c, p2, jt);
                        if (v2 == 0.)
                            continue;
                        const double de2 = e[h1] + e[h2] - e[p1] - e[p2] - e[c];
                        for (int i = 0; i < NE; ++i)
                        {
                            ans[i] += factor * v1 * v2 * t / ((e1b[i] + de1) * (e1b[i] + de2));
                        }
                    }
                }
            }
        }
    }
}

void MBPT::ef_op_30(int a, int c, MatEle_t &ans) const
{
    ans.fill(0.0);
    for (int p1 : particles)
    {
        if (!check_symmetry_1b_jptz(jorbit(a), jorbit(p1)))
            continue;
        if (is_valence(p1))
            continue;
        const double t = op_1b(p1, c);
        if (t == 0.)
            continue;
        const double de1 = -e[p1];
        for (int p2 : particles)
        {
            const int j_min = std::max(std::abs(dj[p1] - dj[p2]), std::abs(dj[a] - dj[p2])) / 2;
            const int j_max = std::min(dj[p1] + dj[p2], dj[a] + dj[p2]) / 2;
            for (int jt = j_min; jt <= j_max; ++jt)
            {
                const double factor = -0.5 * double(2 * jt + 1) / double(dj[a] + 1);
                for (int h1 : holes)
                {
                    for (int h2 : holes)
                    {
                        const double v1 = v_cp0(a, p2, h1, h2, jt);
                        if (v1 == 0.)
                            continue;
                        const double v2 = v_cp0(h1, h2, p1, p2, jt);
                        if (v2 == 0.)
                            continue;
                        const double de2 = e[h1] + e[h2] - e[p1] - e[p2] - e[a];
                        for (int i = 0; i < NE; ++i)
                        {
                            ans[i] += factor * v1 * v2 * t / ((e1b[i] + de1) * (e1b[i] + de2));
                        }
                    }
                }
            }
        }
    }
}

void MBPT::ef_op_31(int a, int c, MatEle_t &ans) const
{
    ans.fill(0.0);
    for (int h1 : holes)
    {
        if (!check_symmetry_1b_jptz(jorbit(a), jorbit(h1)))
            continue;
        const double t = op_1b(h1, c);
        if (t == 0.)
            continue;
        const double de1 = e[h1] - e[a] - e[c];
        for (int p : particles)
        {
            const int j_min = std::max(std::abs(dj[a] - dj[p]), std::abs(dj[h1] - dj[p])) / 2;
            const int j_max = std::min(dj[a] + dj[p], dj[h1] + dj[p]) / 2;
            for (int jt = j_min; jt <= j_max; ++jt)
            {
                const double factor = 0.5 * double(2 * jt + 1) / double(dj[a] + 1);
                for (int h2 : holes)
                {
                    for (int h3 : holes)
                    {
                        const double v1 = v_cp0(a, p, h2, h3, jt);
                        if (v1 == 0.)
                            continue;
                        const double v2 = v_cp0(h2, h3, h1, p, jt);
                        if (v2 == 0.)
                            continue;
                        const double de2 = e[h2] + e[h3] - e[p] - e[a] - e[c];
                        for (int i = 0; i < NE; ++i)
                        {
                            ans[i] += factor * v1 * v2 * t / ((e1b[i] + de1) * (e1b[i] + de2));
                        }
                    }
                }
            }
        }
    }
}

void MBPT::ef_op_32(int a, int c, MatEle_t &ans) const
{
    ans.fill(0.0);
    for (int h1 : holes)
    {
        if (!check_symmetry_1b_jptz(jorbit(c), jorbit(h1)))
            continue;
        const double t = op_1b(a, h1);
        if (t == 0.)
            continue;
        const double de1 = e[h1] - e[a] - e[c];
        for (int p : particles)
        {
            const int j_min = std::max(std::abs(dj[c] - dj[p]), std::abs(dj[h1] - dj[p])) / 2;
            const int j_max = std::min(dj[c] + dj[p], dj[h1] + dj[p]) / 2;
            for (int jt = j_min; jt <= j_max; ++jt)
            {
                const double factor = 0.5 * double(2 * jt + 1) / double(dj[c] + 1);
                for (int h2 : holes)
                {
                    for (int h3 : holes)
                    {
                        const double v1 = v_cp0(h1, p, h2, h3, jt);
                        if (v1 == 0.)
                            continue;
                        const double v2 = v_cp0(h2, h3, c, p, jt);
                        if (v2 == 0.)
                            continue;
                        const double de2 = e[h2] + e[h3] - e[p] - e[a] - e[c];
                        for (int i = 0; i < NE; ++i)
                        {
                            ans[i] += factor * v1 * v2 * t / ((e1b[i] + de1) * (e1b[i] + de2));
                        }
                    }
                }
            }
        }
    }
}

} // namespace nucleus
