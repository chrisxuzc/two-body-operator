#pragma once
#ifndef LIBNUCLEUS_FCI_UTIL_HPP
#define LIBNUCLEUS_FCI_UTIL_HPP

#include "Hamiltonian.hpp"
#include "basis.hpp"

namespace nucleus
{

// number of m-scheme orbits
constexpr int NMO = 64;
// determinant
using Det = std::bitset<NMO>;

// get first true index
inline int get_one(const Det &D)
{
#ifdef __GNUC__
    return D._Find_first();
#else
    for (int i = 0; i < NMO; ++i)
    {
        if (D[i])
            return i;
    }
    return NMO;
#endif
}

// get first and second true index
inline std::tuple<int, int> get_two(const Det &D)
{
#ifdef __GNUC__
    int first = D._Find_first();
    return std::make_tuple(first, D._Find_next(first));
#else
    int first = get_one(D);
    for (int i = first + 1; i < NMO; ++i)
    {
        if (D[i])
        {
            return std::make_tuple(first, i);
        }
    }
    return std::make_tuple(first, NMO);
#endif
}

constexpr int popcount(uint32_t n)
{
#ifdef __GNUC__
    return __builtin_popcount(n);
#else
    int count = 0;
    while (n)
    {
        n &= n - 1;
        ++count;
    }
    return count;
#endif
}

struct CI_truncation
{
    struct ph_truncation
    {
        std::vector<int> j_indeces;
        int min_num = 0;
        int max_num = 0;
    };
    struct hw_truncation
    {
        int hw = std::numeric_limits<int>::max();
    };

    struct parity_truncation
    {
        int parity = 0;
    };

    std::vector<ph_truncation> ph_truncs;
    hw_truncation hw_trunc;
    parity_truncation parity_trunc;
};

// occupation partitions, a intermediate representation of FCI partition
struct OccupationPTNs
{
    std::vector<int> proton_indices;
    std::vector<int> neutron_indices;
    // example: in sd-shell, total 4 particles, 2 protons and 2 neutrons
    // proton_ptns = {{2, 0, 0}, {1, 1, 0}, {1, 0, 1}, {0, 2, 0}, {0, 1, 1}, {0, 0, 2}}
    // neutron_ptns = {{2, 0, 0}, {1, 1, 0}, {1, 0, 1}, {0, 2, 0}, {0, 1, 1}, {0, 0, 2}}
    std::vector<std::vector<int>> proton_p_ptns;  // proton positive parity partitions
    std::vector<std::vector<int>> proton_n_ptns;  // proton negative parity partitions
    std::vector<std::vector<int>> neutron_p_ptns; // neutron positive parity partitions
    std::vector<std::vector<int>> neutron_n_ptns; // neutron negative parity partitions;
};

// 将`n`个小球放入`capacities.size()`个容器内，每个容器的容量由`capacities`数组指定
// 生成所有可能得放置方式
std::vector<std::vector<int>> partition(int n, const std::vector<int> &capacities);

// 生成所有可能的组态，不考虑截断
OccupationPTNs make_occ_ptns(const JBasisSet &basis, int num_proton, int num_neutron);

// 根据截断条件，合并所有可能的组态
std::vector<std::vector<int>> merge_ptns(const JBasisSet &basis, const OccupationPTNs &occ_ptns,
                                         const CI_truncation &trunc);

// ret[j/2][n] 表示所有可能的组态，`j`是轨道角动量，`n`是填充粒子数
std::vector<std::vector<std::vector<uint32_t>>> possible_dets(int jmax);

class CIspace
{
  public:
    const JBasisSet &jbasis;
    const MBasisSet mbasis;
    int num_proton = 0;
    int num_neutron = 0;
    CI_truncation trunc;
    Det min_det;
    std::vector<std::vector<int>> ptns;
    const Hamiltonian *H;

    // check constant NMO, you should change the NMO if m_orbit_number() is too large
    void check_m_orbital_number() const
    {
        if (m_orbit_number() > NMO)
        {
            log_error_stop("NMO is too small, please reset NMO to ", m_orbit_number());
        }
        else if (ceil_div(m_orbit_number(), std::size_t(64)) * 64 < NMO)
        {
            log_warn("warning: NMO is too large, please reset NMO to ", m_orbit_number());
        }
    }

    Det find_minimum_det() const;

    CIspace(const Hamiltonian *h, int proton_number, int neutron_number, CI_truncation ci_trunc = {})
        : H(h), jbasis(h->get_jbasis()), mbasis(jbasis), num_proton(proton_number), num_neutron(neutron_number),
          trunc(std::move(ci_trunc))
    {
        check_m_orbital_number();
        OccupationPTNs occ_ptns = make_occ_ptns(jbasis, num_proton, num_neutron);
        ptns = merge_ptns(jbasis, occ_ptns, trunc);
        min_det = find_minimum_det();
        log_info("m_orbit_number = ", m_orbit_number());
    }

    std::size_t m_orbit_number() const { return mbasis.m_orbit_number(); }
    const Orbit &morbit(int i) const { return mbasis.morbit(i); }
    int find_m_orbit(const Orbit &ob) const { return mbasis.find_m_orbit(ob); }

    int proton_number() const { return num_proton; }
    int neutron_number() const { return num_neutron; }

    // the total M quantum number of a determinant
    int M(const Det &D) const;
    // the total Tz quantum number of a determinant
    int Tz(const Det &D) const;
    // the parity of a determinant
    int parity(const Det &D) const;

    // count the number of proton and neutron
    std::tuple<int, int> pn_count(const Det &D) const;
    // find all orbits indeces of a determinant
    std::vector<int> orbit_indices(const Det &D) const;

    // a list of determinants constructed with minimum energy orbits,
    // because of the m-quantum number degenercy,
    // there are always more than one determinants
    std::vector<Det> minimum_determinants() const;

    // only one determinant constructed with minimum energy orbits,
    // it is choosen by such rules:
    // 1. even-even nucleus: fill the m-orbits starts from the minimum abs(m) pair orbits
    // 2. odd-A nucleus: for example: even `np` and odd `nn`.
    //    fill the proton m-orbits with rule 1, and fill `nn + 1` neutrons with rule 1,
    //    remove the `m = -1/2` orbit, so the total `M = 1/2`
    // 3. odd-odd nucleus: fill the proton m-orbits to `M = 1/2` with rule 2,
    //    and fill the neutron m-orbits to `M = -1/2` with rule 2,
    //    so the total `M = 0`
    Det minimum_det() const { return min_det; }

    // build the full configurations
    std::vector<Det> build_configurations() const;

    // only calculate the size of m-scheme configurations
    // it cost less time and memory than `build_configurations`,
    // you can use it to calculate the expected size,
    // to esitmate the final cost in the later calculation
    // (not realized yet)
    std::size_t m_config_size() const;

    // ---------- configuration matrix element ----------

    // get matrix element of two configurations
    double Hmat(const Det &Df, const Det &Di) const;
    // 上面的 `H` 函数有大量不必要的检查，由于激发算法的结果一定保证量子数守恒
    // 因此很多检查是可以省略的，一下对于三种情况分别定义组态矩阵元算法
    // 对角元
    double Hmat0(const Det &D) const;
    // 单激发，从 a 激发到 b，`D` 是前后不变的部分（注意千万不要传入 `Di`或`Df`）
    double Hmat1(const Det &D, int a, int b) const;
    // 两激发，从 a, b 激发到 c, d, `D` 是前后不变的部分
    // 假定 `a < b, c < d` 否则会出错
    double Hmat2(const Det &D, int a, int b, int c, int d) const;

    // calculate the <Df|J^2|Di> matrix element
    double J2(const Det &Df, const Det &Di) const;
    // 同理定义一些不检查的 J2 算符
    double J2mat0(const Det &D) const;
    // J2 算符仅有两激发的可能
    double J2mat2(const Det &Df, const Det &Di) const;
};

} // end namespace nucleus

#endif // LIBNUCLEUS_FCI_UTIL_HPP