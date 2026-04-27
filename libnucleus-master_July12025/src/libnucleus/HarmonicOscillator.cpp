#include "HarmonicOscillator.hpp"

namespace nucleus
{

int HarmonicOscillator::cached_emax = 0;
parallel_map<uint64_t, double> HarmonicOscillator::moshinsky_cache;

void HarmonicOscillator::prepare_moshinsky(int Emax)
{
    if (Emax <= cached_emax)
        return;
    cached_emax = Emax;
#pragma omp parallel for schedule(dynamic, 1)
    for (int N = cached_emax; N <= Emax / 2; ++N)
    {
        parallel_map<uint64_t, double> local_cache;
        for (int n = 0; n <= std::min(N, Emax / 2 - N); ++n)
        {
            const int Lmax = Emax - 2 * N - 2 * n;
            for (int L = 0; L <= Lmax; ++L)
            {
                const int lmax = (N == n ? std::min(L, Lmax - L) : Lmax - L);
                for (int l = 0; l <= lmax; ++l)
                {
                    const int E = 2 * N + 2 * n + L + l;
                    for (int lambda = std::abs(L - l); lambda <= L + l; ++lambda)
                    {
                        for (int n1 = 0; n1 <= N; ++n1)
                        {
                            for (int n2 = 0; n2 <= std::min(n1, E / 2 - n1); ++n2)
                            {
                                const int l1max = (n1 == N ? std::min(L, E - 2 * n1 - 2 * n2) : E - 2 * n1 - 2 * n2);
                                for (int l1 = 0; l1 <= l1max; ++l1)
                                {
                                    const int l2 = E - 2 * n1 - 2 * n2 - l1;
                                    if (l2 < std::abs(lambda - l1) || l2 > lambda + l1)
                                        continue;
                                    const uint64_t key = mosh_hash(N, L, n, l, n1, l1, n2, l2, lambda);
                                    local_cache[key] = Moshinsky(N, L, n, l, n1, l1, n2, l2, lambda);
                                }
                            }
                        }
                    }
                }
            }
        }
#pragma omp critical
        {
            moshinsky_cache.insert(local_cache.begin(), local_cache.end());
        }
    }
}

double HarmonicOscillator::get_moshinsky(int N, int L, int n, int l, int n1, int l1, int n2, int l2, int lambda)
{
    int phase = 1;
    if (std::make_tuple(n2, l2) > std::make_tuple(n1, l1))
    {
        std::swap(n1, n2);
        std::swap(l1, l2);
        phase *= iphase(L + lambda);
    }
    if (std::make_tuple(n, l) > std::make_tuple(N, L))
    {
        std::swap(n, N);
        std::swap(l, L);
        phase *= iphase(l1 + lambda);
    }
    if (std::make_tuple(n1, l1, n2, l2) > std::make_tuple(N, L, n, l))
    {
        std::swap(N, n1);
        std::swap(L, l1);
        std::swap(n, n2);
        std::swap(l, l2);
    }
    const uint64_t key = mosh_hash(N, L, n, l, n1, l1, n2, l2, lambda);
    double ret = 0;
    if (moshinsky_cache.if_contains(key, [&ret](const auto &v) { ret = v.second; }))
    {
        return ret * phase;
    }
    // auto it = moshinsky_cache.find(key);
    // if (it != moshinsky_cache.end())
    // {
    //     return it->second * phase;
    // }
    const double result = Moshinsky(N, L, n, l, n1, l1, n2, l2, lambda);
    moshinsky_cache.try_emplace_l(
        key, [](auto &v) {}, result);
    return result * phase;
}

double HarmonicOscillator::num_r1r2(const Orbit &ob1, const Orbit &ob2, const Orbit &ob3, const Orbit &ob4, int J)
{
    const int n1 = ob1.n;
    const int n2 = ob2.n;
    const int n3 = ob3.n;
    const int n4 = ob4.n;
    const int l1 = ob1.l;
    const int l2 = ob2.l;
    const int l3 = ob3.l;
    const int l4 = ob4.l;
    const int j1 = ob1.j;
    const int j2 = ob2.j;
    const int j3 = ob3.j;
    const int j4 = ob4.j;

    const int f12 = 2 * n1 + l1 + 2 * n2 + l2;
    const int f34 = 2 * n3 + l3 + 2 * n4 + l4;
    if (std::abs(f12 - f34) > 2 || isodd(f12 - f34))
        return 0;

    double sum_r1r2 = 0.;
    const int L_min = std::max(std::abs(l1 - l2), std::abs(l3 - l4));
    const int L_max = std::min(l1 + l2, l3 + l4);
    for (int L = L_min; L <= L_max; ++L)
    {
        for (int S : {0, 1})
        {
            if (std::abs(L - S) > J || L + S < J)
                continue;
            const double ninej12 = lsjj(l1, l2, j1, j2, L, S, J);
            if (ninej12 == 0.0)
                continue;
            const double ninej34 = lsjj(l3, l4, j3, j4, L, S, J);
            if (ninej34 == 0.0)
                continue;
            for (int f12_rel = 0; f12_rel <= f12; ++f12_rel)
            {
                const int f12_com = f12 - f12_rel;
                for (int l12_rel = f12_rel & 0x01; l12_rel <= f12_rel; l12_rel += 2)
                {
                    const int anti_sym_factor = (ob1.tz == ob3.tz) * (ob2.tz == ob4.tz) +
                                                iphase(l12_rel + S) * (ob1.tz == ob4.tz) * (ob2.tz == ob3.tz);
                    if (anti_sym_factor == 0)
                        continue;
                    const int n12_rel = (f12_rel - l12_rel) / 2;
                    const int l34_rel = l12_rel;
                    for (int l12_com = f12_com & 0x01; l12_com <= f12_com; l12_com += 2)
                    {
                        const int n12_com = (f12_com - l12_com) / 2;
                        const int l34_com = l12_com;
                        const double mosh12 = get_moshinsky(n12_com, l12_com, n12_rel, l12_rel, n1, l1, n2, l2, L);
                        if (std::abs(mosh12) < epsilon)
                            continue;

                        for (int n34_com = std::max(0, n12_com - 1); n34_com <= n12_com + 1; ++n34_com)
                        {
                            const int n34_rel = (f34 - 2 * n34_com - l34_com - l34_rel) / 2;
                            if (n34_rel < 0)
                                continue;

                            // 质心 N 和相对运动 n 总有一个要相等
                            if (n12_com != n34_com && n12_rel != n34_rel)
                                continue;

                            const double mosh34 = get_moshinsky(n34_com, l34_com, n34_rel, l34_rel, n3, l3, n4, l4, L);
                            if (std::abs(mosh34) < epsilon)
                                continue;

                            double v_com = 0;
                            double v_rel = 0;
                            if (n12_com == n34_com)
                            {
                                v_rel = numVho(n12_rel, n34_rel, l12_rel);
                            }
                            if (n12_rel == n34_rel)
                            {
                                v_com = numVho(n12_com, n34_com, l12_com);
                            }
                            sum_r1r2 += (v_com - v_rel) * ninej12 * ninej34 * mosh12 * mosh34 * anti_sym_factor;
                        }
                    }
                }
            }
        }
    }
    return sum_r1r2;
}

double HarmonicOscillator::num_k1k2(const Orbit &ob1, const Orbit &ob2, const Orbit &ob3, const Orbit &ob4, int J)
{
    const int n1 = ob1.n;
    const int n2 = ob2.n;
    const int n3 = ob3.n;
    const int n4 = ob4.n;
    const int l1 = ob1.l;
    const int l2 = ob2.l;
    const int l3 = ob3.l;
    const int l4 = ob4.l;
    const int j1 = ob1.j;
    const int j2 = ob2.j;
    const int j3 = ob3.j;
    const int j4 = ob4.j;

    const int f12 = 2 * n1 + l1 + 2 * n2 + l2;
    const int f34 = 2 * n3 + l3 + 2 * n4 + l4;
    if (std::abs(f12 - f34) > 2 || isodd(f12 - f34))
        return 0;

    double sum_k1k2 = 0.;
    const int L_min = std::max(std::abs(l1 - l2), std::abs(l3 - l4));
    const int L_max = std::min(l1 + l2, l3 + l4);
    for (int L = L_min; L <= L_max; ++L)
    {
        for (int S : {0, 1})
        {
            if (std::abs(L - S) > J || L + S < J)
                continue;
            const double ninej12 = lsjj(l1, l2, j1, j2, L, S, J);
            if (ninej12 == 0.0)
                continue;
            const double ninej34 = lsjj(l3, l4, j3, j4, L, S, J);
            if (ninej34 == 0.0)
                continue;
            for (int f12_rel = 0; f12_rel <= f12; ++f12_rel)
            {
                const int f12_com = f12 - f12_rel;
                for (int l12_rel = f12_rel & 0x01; l12_rel <= f12_rel; l12_rel += 2)
                {
                    const int anti_sym_factor = (ob1.tz == ob3.tz) * (ob2.tz == ob4.tz) +
                                                iphase(l12_rel + S) * (ob1.tz == ob4.tz) * (ob2.tz == ob3.tz);
                    if (anti_sym_factor == 0)
                        continue;
                    const int n12_rel = (f12_rel - l12_rel) / 2;
                    const int l34_rel = l12_rel;
                    for (int l12_com = f12_com & 0x01; l12_com <= f12_com; l12_com += 2)
                    {
                        const int n12_com = (f12_com - l12_com) / 2;
                        const int l34_com = l12_com;
                        const double mosh12 = get_moshinsky(n12_com, l12_com, n12_rel, l12_rel, n1, l1, n2, l2, L);
                        if (std::abs(mosh12) < epsilon)
                            continue;

                        for (int n34_com = std::max(0, n12_com - 1); n34_com <= n12_com + 1; ++n34_com)
                        {
                            const int n34_rel = (f34 - 2 * n34_com - l34_com - l34_rel) / 2;
                            if (n34_rel < 0)
                                continue;

                            // 质心 N 和相对运动 n 总有一个要相等
                            if (n12_com != n34_com && n12_rel != n34_rel)
                                continue;

                            const double mosh34 = get_moshinsky(n34_com, l34_com, n34_rel, l34_rel, n3, l3, n4, l4, L);
                            if (std::abs(mosh34) < epsilon)
                                continue;

                            double t_com = 0;
                            double t_rel = 0;
                            if (n12_com == n34_com)
                            {
                                t_rel = numEk(n12_rel, n34_rel, l12_rel);
                            }
                            if (n12_rel == n34_rel)
                            {
                                t_com = numEk(n12_com, n34_com, l12_com);
                            }
                            sum_k1k2 += (t_com - t_rel) * ninej12 * ninej34 * mosh12 * mosh34 * anti_sym_factor;
                        }
                    }
                }
            }
        }
    }
    return sum_k1k2;
}

std::tuple<double, double> HarmonicOscillator::num_k1k2_r1r2( //
    const Orbit &ob1, const Orbit &ob2, const Orbit &ob3, const Orbit &ob4, int J)
{
    const int n1 = ob1.n;
    const int n2 = ob2.n;
    const int n3 = ob3.n;
    const int n4 = ob4.n;
    const int l1 = ob1.l;
    const int l2 = ob2.l;
    const int l3 = ob3.l;
    const int l4 = ob4.l;
    const int j1 = ob1.j;
    const int j2 = ob2.j;
    const int j3 = ob3.j;
    const int j4 = ob4.j;

    const int f12 = 2 * n1 + l1 + 2 * n2 + l2;
    const int f34 = 2 * n3 + l3 + 2 * n4 + l4;
    if (std::abs(f12 - f34) > 2 || isodd(f12 - f34))
        return std::make_tuple(0., 0.);

    double sum_k1k2 = 0.;
    double sum_r1r2 = 0.;
    const int L_min = std::max(std::abs(l1 - l2), std::abs(l3 - l4));
    const int L_max = std::min(l1 + l2, l3 + l4);
    for (int L = L_min; L <= L_max; ++L)
    {
        for (int S : {0, 1})
        {
            if (std::abs(L - S) > J || L + S < J)
                continue;
            const double ninej12 = lsjj(l1, l2, j1, j2, L, S, J);
            if (ninej12 == 0.0)
                continue;
            const double ninej34 = lsjj(l3, l4, j3, j4, L, S, J);
            if (ninej34 == 0.0)
                continue;
            for (int f12_rel = 0; f12_rel <= f12; ++f12_rel)
            {
                const int f12_com = f12 - f12_rel;
                for (int l12_rel = f12_rel & 0x01; l12_rel <= f12_rel; l12_rel += 2)
                {
                    const int anti_sym_factor = (ob1.tz == ob3.tz) * (ob2.tz == ob4.tz) +
                                                iphase(l12_rel + S) * (ob1.tz == ob4.tz) * (ob2.tz == ob3.tz);
                    if (anti_sym_factor == 0)
                        continue;
                    const int n12_rel = (f12_rel - l12_rel) / 2;
                    const int l34_rel = l12_rel;
                    for (int l12_com = f12_com & 0x01; l12_com <= f12_com; l12_com += 2)
                    {
                        const int n12_com = (f12_com - l12_com) / 2;
                        const int l34_com = l12_com;
                        const double mosh12 = get_moshinsky(n12_com, l12_com, n12_rel, l12_rel, n1, l1, n2, l2, L);
                        if (std::abs(mosh12) < epsilon)
                            continue;

                        for (int n34_com = std::max(0, n12_com - 1); n34_com <= n12_com + 1; ++n34_com)
                        {
                            const int n34_rel = (f34 - 2 * n34_com - l34_com - l34_rel) / 2;
                            if (n34_rel < 0)
                                continue;

                            // 质心 N 和相对运动 n 总有一个要相等
                            if (n12_com != n34_com && n12_rel != n34_rel)
                                continue;

                            const double mosh34 = get_moshinsky(n34_com, l34_com, n34_rel, l34_rel, n3, l3, n4, l4, L);
                            if (std::abs(mosh34) < epsilon)
                                continue;

                            double t_com = 0;
                            double t_rel = 0;
                            double v_com = 0;
                            double v_rel = 0;
                            if (n12_com == n34_com)
                            {
                                t_rel = numEk(n12_rel, n34_rel, l12_rel);
                                v_rel = numVho(n12_rel, n34_rel, l12_rel);
                            }
                            if (n12_rel == n34_rel)
                            {
                                t_com = numEk(n12_com, n34_com, l12_com);
                                v_com = numVho(n12_com, n34_com, l12_com);
                            }
                            double factor = ninej12 * ninej34 * mosh12 * mosh34 * anti_sym_factor;
                            sum_k1k2 += factor * (t_com - t_rel);
                            sum_r1r2 += factor * (v_com - v_rel);
                        }
                    }
                }
            }
        }
    }
    return std::make_tuple(sum_k1k2, sum_r1r2);
}

std::tuple<double, double, double> HarmonicOscillator::num_Oslo( //
    const Orbit &ob1, const Orbit &ob2, const Orbit &ob3, const Orbit &ob4, int J)
{
    const int n1 = ob1.n;
    const int n2 = ob2.n;
    const int n3 = ob3.n;
    const int n4 = ob4.n;
    const int l1 = ob1.l;
    const int l2 = ob2.l;
    const int l3 = ob3.l;
    const int l4 = ob4.l;
    const int j1 = ob1.j;
    const int j2 = ob2.j;
    const int j3 = ob3.j;
    const int j4 = ob4.j;

    const int f12 = 2 * n1 + l1 + 2 * n2 + l2;
    const int f34 = 2 * n3 + l3 + 2 * n4 + l4;
    if (std::abs(f12 - f34) > 2 || isodd(f12 - f34))
        return std::make_tuple(0., 0., 0.);

    double sum_k1k2 = 0.;
    double sum_r1r2 = 0.;
    double sum_vrel = 0.;
    const int L_min = std::max(std::abs(l1 - l2), std::abs(l3 - l4));
    const int L_max = std::min(l1 + l2, l3 + l4);
    for (int L = L_min; L <= L_max; ++L)
    {
        for (int S : {0, 1})
        {
            if (std::abs(L - S) > J || L + S < J)
                continue;
            const double ninej12 = lsjj(l1, l2, j1, j2, L, S, J);
            if (ninej12 == 0.0)
                continue;
            const double ninej34 = lsjj(l3, l4, j3, j4, L, S, J);
            if (ninej34 == 0.0)
                continue;
            for (int f12_rel = 0; f12_rel <= f12; ++f12_rel)
            {
                const int f12_com = f12 - f12_rel;
                for (int l12_rel = f12_rel & 0x01; l12_rel <= f12_rel; l12_rel += 2)
                {
                    const int anti_sym_factor = (ob1.tz == ob3.tz) * (ob2.tz == ob4.tz) +
                                                iphase(l12_rel + S) * (ob1.tz == ob4.tz) * (ob2.tz == ob3.tz);
                    if (anti_sym_factor == 0)
                        continue;
                    const int n12_rel = (f12_rel - l12_rel) / 2;
                    const int l34_rel = l12_rel;
                    for (int l12_com = f12_com & 0x01; l12_com <= f12_com; l12_com += 2)
                    {
                        const int n12_com = (f12_com - l12_com) / 2;
                        const int l34_com = l12_com;
                        const double mosh12 = get_moshinsky(n12_com, l12_com, n12_rel, l12_rel, n1, l1, n2, l2, L);
                        if (std::abs(mosh12) < epsilon)
                            continue;

                        for (int n34_com = std::max(0, n12_com - 1); n34_com <= n12_com + 1; ++n34_com)
                        {
                            const int n34_rel = (f34 - 2 * n34_com - l34_com - l34_rel) / 2;
                            if (n34_rel < 0)
                                continue;

                            // 质心 N 和相对运动 n 总有一个要相等
                            if (n12_com != n34_com && n12_rel != n34_rel)
                                continue;

                            const double mosh34 = get_moshinsky(n34_com, l34_com, n34_rel, l34_rel, n3, l3, n4, l4, L);
                            if (std::abs(mosh34) < epsilon)
                                continue;

                            double t_com = 0;
                            double t_rel = 0;
                            double v_com = 0;
                            double v_rel = 0;
                            if (n12_com == n34_com)
                            {
                                t_rel = numEk(n12_rel, n34_rel, l12_rel);
                                v_rel = numVho(n12_rel, n34_rel, l12_rel);
                            }
                            if (n12_rel == n34_rel)
                            {
                                t_com = numEk(n12_com, n34_com, l12_com);
                                v_com = numVho(n12_com, n34_com, l12_com);
                            }
                            double factor = ninej12 * ninej34 * mosh12 * mosh34 * anti_sym_factor;
                            sum_k1k2 += factor * (t_com - t_rel);
                            sum_r1r2 += factor * (v_com - v_rel);
                            sum_vrel += factor * v_rel;
                        }
                    }
                }
            }
        }
    }
    return std::make_tuple(sum_k1k2 + sum_r1r2, 2 * sum_vrel, sum_k1k2);
}

JBasisSet HarmonicOscillator::make_ho_basis(const int Emax, const std::string &order) const
{
    std::vector<Orbit> j_orbits;
    int index = 0;
    if (order == "me2j")
    {
        for (int f = 0; f <= Emax; ++f)
        {
            for (int l = f & 0x01; l <= f; l += 2)
            {
                const int n = (f - l) / 2;
                for (int j : {2 * l - 1, 2 * l + 1})
                {
                    if (j < 0)
                        continue;
                    for (int tz : {-1, 1})
                    {
                        Orbit ob;
                        ob.index = index;
                        ob.n = n;
                        ob.l = l;
                        ob.j = j;
                        ob.tz = tz;
                        ob.m = 0;
                        ob.energy = m_hbar_omega * (f + 1.5);
                        ob.ienergy = 0.;
                        ++index;
                        j_orbits.push_back(ob);
                    }
                }
            }
        }
    }
    else
    {
        for (int f = 0; f <= Emax; ++f)
        {
            // 从 n 最小，即 l 最大开始
            for (int n = 0; n <= f / 2; ++n)
            {
                const int l = f - 2 * n;
                for (int j : {2 * l + 1, 2 * l - 1})
                {
                    if (j < 0)
                        continue;
                    for (int tz : {-1, 1})
                    {
                        Orbit ob;
                        ob.index = index;
                        ob.n = n;
                        ob.l = l;
                        ob.j = j;
                        ob.tz = tz;
                        ob.m = 0;
                        ob.energy = m_hbar_omega * (f + 1.5);
                        ob.ienergy = 0.;
                        ++index;
                        j_orbits.push_back(ob);
                    }
                }
            }
        }
    }
    return JBasisSet(j_orbits, m_hbar_omega);
}

} // end namespace nucleus