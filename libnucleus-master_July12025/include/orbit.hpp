#pragma once
#ifndef LIBNUCLEUS_ORBIT_HPP
#define LIBNUCLEUS_ORBIT_HPP

#include "util.hpp"

namespace nucleus
{

// orbit label, l = 0~12
// for l >= 13, all is `x`
constexpr char g_orbit_name_table[] = "spdfghijklmnox";

// struct of one Orbit
struct Orbit
{
    int index;      // j-scheme orbital index
    int n;          // main quantum number
    int l;          // orbital angular momentum
    int j;          // total angular momentum
    int m;          // megnetic quantum number
    int tz;         // isospin quantum number
    double energy;  // single particle orbital energy
    double ienergy; // imaginary part of single particle orbital energy, if it is a resonant state

    // determine if two Orbit are equal
    friend bool operator==(const Orbit &ob1, const Orbit &ob2)
    {
        return ob1.index == ob2.index && ob1.n == ob2.n && ob1.l == ob2.l && ob1.j == ob2.j && ob1.m == ob2.m &&
               ob1.tz == ob2.tz && ob1.energy == ob2.energy;
    }
};

inline bool is_proton(const Orbit &ob) { return ob.tz == -1; }
inline bool is_neutron(const Orbit &ob) { return ob.tz == 1; }

// 在单粒子基中，m-scheme轨道的 j 量子数必须相同
inline bool check_symmetry_1b_jmptz(const Orbit &oba, const Orbit &obb)
{
    return oba.j == obb.j && oba.m == obb.m && oba.tz == obb.tz && is_same_parity(oba.l, obb.l);
}

// 但是在多体组态中，m-scheme轨道的 j 量子数不必相同
inline bool check_symmetry_1b_mptz(const Orbit &oba, const Orbit &obb)
{
    return oba.m == obb.m && oba.tz == obb.tz && is_same_parity(oba.l, obb.l);
}

inline bool check_symmetry_1b_jptz(const Orbit &oba, const Orbit &obb)
{
    return oba.j == obb.j && oba.tz == obb.tz && is_same_parity(oba.l, obb.l);
}

inline bool check_symmetry_2b_mptz(const Orbit &oba, const Orbit &obb, const Orbit &obc, const Orbit &obd)
{
    return (oba.m + obb.m) == (obc.m + obd.m) && (oba.tz + obb.tz) == (obc.tz + obd.tz) &&
           is_same_parity(oba.l + obb.l, obc.l + obd.l);
}

inline bool check_symmetry_2b_ptz(const Orbit &oba, const Orbit &obb, const Orbit &obc, const Orbit &obd)
{
    return (oba.tz + obb.tz) == (obc.tz + obd.tz) && is_same_parity(oba.l + obb.l, obc.l + obd.l);
}

// 查找第一个具有相同的 [n, l, j, tz, m] 量子数的轨道
int find_m_orbit(const std::vector<Orbit> &orbit_list, const Orbit &ob);
// 查找第一个具有相同的 [n, l, j, tz] 量子数的轨道
int find_j_orbit(const std::vector<Orbit> &orbit_list, const Orbit &ob);
// 找到与`ob`在同一个单粒子channel的轨道
std::vector<int> find_ch_orbits(const std::vector<Orbit> &orbit_list, const Orbit &ob);

// name of a j-scheme one-body channel, example: p(s1/2)
std::string channel_name(int j, int parity, int tz);
// name of a j-scheme orbit, example: 0d5/2
std::string orbit_name(const Orbit &ob);
// name of a j-scheme orbit, with proton or neutron label, exmple: p(0d5/2)
std::string orbit_tz_name(const Orbit &ob);
// name of a j-schemem orbit, with proton or neutron label,
// and with a filled number label in the begin, example: 4n(0d5/2)
// if the `filled_number` equals to the orbit capacity, it returns `orbit_tz_name`
std::string orbit_fill_name(const Orbit &ob, int filled_number);

// same output as GSM code
std::string gsm_name(const Orbit &ob);

// parse a j-scheme channel name, example: p(s1/2)
Orbit parse_channel(const std::string &line);
// parse a j-scheme orbit name, example: 0d5/2
Orbit parse_orbit(const std::string &line);
// parse a j-scheme orbit name, with proton or neutron label, exmple: p(0d5/2)
Orbit parse_tz_orbit(const std::string &line);
// parse a j-scheme orbit name, with proton or neutron label, allow range of `n` quantum number
// example: n(1-19d3/2)
std::vector<Orbit> parse_tz_orbit_range(const std::string &line);
// parse a j-scheme orbit name, with proton or neutron label,
// and with a filled number label in the begin, example: 4n(0d5/2)
std::pair<Orbit, int> parse_fill_orbit(const std::string &line);

// clang-format off
constexpr const char *shell_model_order[] = {
    "0s1/2",
    "0p3/2", "0p1/2",
    "0d5/2", "1s1/2", "0d3/2",
    "0f7/2", "1p3/2", "0f5/2", "1p1/2", "0g9/2",
    "0g7/2", "1d5/2", "1d3/2", "2s1/2", "0h11/2",
    "0h9/2", "1f7/2", "1f5/2", "2p3/2", "2p1/2", "0i13/2"
};
// clang-format on

std::vector<Orbit> p_shell_order();
std::vector<Orbit> sd_shell_order();
std::vector<Orbit> pf_shell_order();
std::vector<Orbit> sdpf_shell_order();
std::vector<Orbit> pfg_shell_order();

// 从字符串解析轨道顺序
// 使用逗号`,`作为分隔符
// 分隔符之间的内容可以是：
// 1. 包含`p,n`标识的轨道符号
// 2. 一些常见的壳缩写，目前支持
//    n(@p), n(@sd), n(@pf), n(@sdpf), n(@pfg)
// 以及对应`p`的版本
std::vector<Orbit> parse_orbit_order(const std::string &line);

// 常见的一些核芯
std::vector<Orbit> core_orbits(Isotope core);

// 从字符串解析核芯轨道
// 使用逗号`,`作为分隔符
// 第一个内容必须是 `core_orbits` 函数支持的核素符号
// 之后的内容同 `parse_orbit_order`
std::vector<Orbit> parse_core_orbits(const std::string &line);

} // end namespace nucleus

#endif // LIBNUCLEUS_ORBIT_HPP