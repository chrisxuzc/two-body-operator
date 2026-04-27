#pragma once
#ifndef LIBNUCLEUS_BASIS_HPP
#define LIBNUCLEUS_BASIS_HPP

#include "constant.hpp"
#include "orbit.hpp"
#include "util.hpp"

namespace nucleus
{

// m-scheme one-body states
// total m-scheme channel number = 2 * 2 * (2 * j_max + 1)
struct OneBodyStates_M
{
    struct Channel : public std::vector<int>
    {
        int parity; // parity of this channel
        int tz;     // isospin of this channel
        int m;      // magnetic quantum number of this channel
    };
    std::vector<Channel> channels;
    void init_with_jmax(int djmax)
    {
        channels.resize(4 * (djmax + 1));
        for (int m = -djmax; m <= djmax; m += 2)
        {
            for (int p : {0, 1})
            {
                for (int tz : {-1, 1})
                {
                    Channel &ch = get_channel(p, tz, m);
                    ch.parity = p;
                    ch.tz = tz;
                    ch.m = m;
                }
            }
        }
    }
    Channel &get_channel(int p, int tz, int m) { return channels[channel_index(p, tz, m)]; }
    const Channel &get_channel(int p, int tz, int m) const { return channels[channel_index(p, tz, m)]; }

    // parity, isospin, magnetic quantum number
    // here we use `0, 1` to represent parity, other than `-1, 1`
    static int channel_index(int p, int tz, int m)
    {
        int tz_index = static_cast<int>(tz > 0);
        return m2index(m) * 4 + p * 2 + tz_index;
    }
};

// j-scheme two-body states
// total j-scheme channel number = 2 * 2 * (j_max + 1/2)
struct OneBodyStates_J
{
    struct Channel : public std::vector<int>
    {
        int parity; // parity of this channel
        int tz;     // isospin of this channel
        int j;      // total angular momentum of this channel
    };
    std::vector<Channel> channels;
    // djmax: the max j quantum number of the basis set
    void init_with_jmax(int djmax)
    {
        channels.resize(2 * (djmax + 1));
        for (int dj = 1; dj <= djmax; dj += 2)
        {
            for (int p : {0, 1})
            {
                for (int tz : {-1, 1})
                {
                    Channel &ch = get_channel(p, tz, dj);
                    ch.parity = p;
                    ch.tz = tz;
                    ch.j = dj;
                }
            }
        }
    }
    Channel &get_channel(int p, int tz, int j) { return channels[channel_index(p, tz, j)]; }
    const Channel &get_channel(int p, int tz, int j) const { return channels[channel_index(p, tz, j)]; }

    // parity, isospin, magnetic quantum number
    // here we use `0, 1` to represent parity, other than `-1, 1`
    static int channel_index(int p, int tz, int j)
    {
        int tz_index = static_cast<int>(tz > 0);
        // j -> j_index = (j-1)/2, for example [1,3,5,7] -> [0,1,2,3]
        // so the index algorithm is `4 * j_index + 2 * p + tz_index`
        return 2 * (j + p - 1) + tz_index;
    }
};

// m-scheme two-body states
// total m-scheme two-body channel number = 2 * 3 * (4 * j_max + 1)
struct TwoBodyStates_M
{
    using State = std::tuple<int, int>;
    struct Channel : public std::vector<State>
    {
        int Parity; // parity of this channel
        int Tz;     // isospin of this channel
        int M;      // magnetic quantum number of this channel
    };
    std::vector<Channel> channels;
    void init_with_jmax(int djmax)
    {
        channels.resize(6 * (2 * djmax + 1));
        for (int M = -2 * djmax; M <= 2 * djmax; M += 2)
        {
            for (int P : {0, 1})
            {
                for (int Tz : {-2, 0, 2})
                {
                    Channel &ch = get_channel(P, Tz, M);
                    ch.Parity = P;
                    ch.Tz = Tz;
                    ch.M = M;
                }
            }
        }
    }
    Channel &get_channel(int P, int Tz, int M) { return channels[channel_index(P, Tz, M)]; }
    const Channel &get_channel(int P, int Tz, int M) const { return channels[channel_index(P, Tz, M)]; }

    // parity, isospin, magnetic quantum number
    // here we use `0, 1` to represent parity, other than `-1, 1`
    // here Tz, M is the twice of the exact quantum number
    static int channel_index(int P, int Tz, int M)
    {
        int tz = m2index(Tz);
        int m = m2index(M);
        return m * 6 + P * 3 + tz;
    }
};

// j-scheme two-body states
// total j-scheme two-body channel number = 2 * 3 * (2 * j_max + 1)
struct TwoBodyStates_J
{
    using State = std::tuple<int, int>; // only a, b; the J information is in the channel
    struct Channel : public std::vector<State>
    {
        int Parity; // parity of this channel
        int Tz;     // isospin of this channel
        int J;      // total angular momentum of this channel
    };
    std::vector<Channel> channels;
    // djmax: the max j quantum number of the basis set
    void init_with_jmax(int djmax)
    {
        channels.resize(6 * (djmax + 1));
        for (int J = 0; J <= djmax; ++J)
        {
            for (int P : {0, 1})
            {
                for (int Tz : {-2, 0, 2})
                {
                    Channel &ch = get_channel(P, Tz, J);
                    ch.Parity = P;
                    ch.Tz = Tz;
                    ch.J = J;
                }
            }
        }
    }
    Channel &get_channel(int P, int Tz, int J) { return channels[channel_index(P, Tz, J)]; }
    const Channel &get_channel(int P, int Tz, int J) const { return channels[channel_index(P, Tz, J)]; }

    // parity, isospin, magnetic quantum number
    // here we use `0, 1` to represent parity, other than `-1, 1`
    // here Tz is the twice of the exact quantum number
    // but J is the exact quantum number
    static int channel_index(int P, int Tz, int J)
    {
        int tz = m2index(Tz);
        return J * 6 + P * 3 + tz;
    }
};

// 某一个态（单体或两体均可）在 channel 中的标志
struct Channel_label
{
    int index;    // 该态在第几个 channel 中
    int position; // 该态在这个 channel 中的位置
};

class JBasisSet
{
  public:
    JBasisSet() = default;
    JBasisSet(std::vector<Orbit> j_orbits) : j_orbits(std::move(j_orbits)), hbar_omega(0.0) { build_channels(); }
    JBasisSet(std::vector<Orbit> j_orbits, double hbar_omega) : j_orbits(std::move(j_orbits)), hbar_omega(hbar_omega)
    {
        build_channels();
    }

    void set_hbar_omega(double hw) { hbar_omega = hw; }
    double get_hbar_omega() const { return hbar_omega; }

    // ---------- get data ----------
    bool empty() const { return j_orbits.empty(); }
    std::size_t orbit_number() const { return j_orbits.size(); }
    std::size_t j1b_channel_number() const { return j1b_states.channels.size(); }
    std::size_t j2b_channel_number() const { return j2b_states.channels.size(); }
    const std::vector<Orbit> &get_orbits() const { return j_orbits; }
    const Orbit &orbit(int a) const { return j_orbits[a]; }
    Orbit &orbit(int a) { return j_orbits[a]; }

    // 仅对Emax截断的谐振子基有效，其他情况行为不确定
    JBasisSet truncated(int Emax);

    // get the index'th j-scheme one-body channel
    const OneBodyStates_J::Channel &j1b_channel(int index) const { return j1b_states.channels[index]; }
    // get the index'th m-scheme two-body channel
    const TwoBodyStates_J::Channel &j2b_channel(int index) const { return j2b_states.channels[index]; }

    const OneBodyStates_J::Channel &get_1b_channel(int p, int tz, int j) const
    {
        return j1b_states.get_channel(p, tz, j);
    }
    const TwoBodyStates_J::Channel &get_2b_channel(int P, int Tz, int J) const
    {
        return j2b_states.get_channel(P, Tz, J);
    }

    // the two-body channel label index of state |abJ>
    int twobody_index(int a, int b, int J) const { return (J * orbit_number() + a) * orbit_number() + b; }

    // get the one-body channel of j-scheme orbit a
    Channel_label j1b_channel_label(int a) const { return j1b_labels[a]; }
    // get the two-body channel of j-scheme two-body state |abJ>
    Channel_label j2b_channel_label(int a, int b, int J) const { return j2b_labels[twobody_index(a, b, J)]; }

    // find which channel is the orbit a in
    const OneBodyStates_J::Channel &j1b_channel_of(int a) const { return j1b_states.channels[j1b_labels[a].index]; }
    // find which channel is the state |abJ> in
    const TwoBodyStates_J::Channel &j2b_channel_of(int a, int b, int J) const
    {
        return j2b_states.channels[j2b_labels[twobody_index(a, b, J)].index];
    }

    // ---------- some tools ----------

    // find the max j quantum number of the basis set
    int max_j() const
    {
        auto pos = std::max_element(j_orbits.cbegin(), j_orbits.cend(),
                                    [](const Orbit &ob1, const Orbit &ob2) { return ob1.j < ob2.j; });
        if (pos == j_orbits.cend())
        {
            return 0;
        }
        return pos->j;
    }
    // find the max l quantum number of the basis set
    int max_l() const
    {
        auto pos = std::max_element(j_orbits.cbegin(), j_orbits.cend(),
                                    [](const Orbit &ob1, const Orbit &ob2) { return ob1.l < ob2.l; });
        if (pos == j_orbits.cend())
        {
            return 0;
        }
        return pos->l;
    }
    // find the max n quantum number of the basis set
    int max_n() const
    {
        auto pos = std::max_element(j_orbits.cbegin(), j_orbits.cend(),
                                    [](const Orbit &ob1, const Orbit &ob2) { return ob1.n < ob2.n; });
        if (pos == j_orbits.cend())
        {
            return 0;
        }
        return pos->n;
    }
    // find the max 2n+l of the basis set
    int max_2n_l() const
    {
        auto pos = std::max_element(j_orbits.cbegin(), j_orbits.cend(),
                                    [](const Orbit &ob1, const Orbit &ob2)
                                    { return (2 * ob1.n + ob1.l) < (2 * ob2.n + ob2.l); });
        if (pos == j_orbits.cend())
        {
            return 0;
        }
        return 2 * pos->n + pos->l;
    }

    // the minimum 2n+l if filled with proton_number protons and neutron_number neutrons
    int min_2n_l(int proton_number, int neutron_number) const;

    // 需要注意的是，我们采取的算法可以对任意的 channel 给定一个不随体系改变的指标
    // 相应的代价是，某个体系不一定含有所有的 channel
    // 在所有涉及 channel 迭代的过程中，都应该有判空的步骤
    int j1b_channel_number()
    {
        int jmax = max_j();
        return 2 * (jmax + 1);
    }
    int j2b_channel_number()
    {
        int jmax = max_j();
        return 6 * (jmax + 1);
    }

    // how many two-body matrix elements in this basis set
    void Oslo_j2b_vmat_number(int &pp, int &pn, int &nn, int &total) const
    {
        pp = pn = nn = total = 0;
        for (int ch_idx = 0; ch_idx < j2b_channel_number(); ++ch_idx)
        {
            const auto &ch = j2b_channel(ch_idx);
            if (ch.empty())
                continue;
            const int ch_size = ch.size();
            int ch_number = (ch_size * (ch_size + 1)) / 2;
            pp += (ch.Tz == -2) * ch_number;
            pn += (ch.Tz == 0) * ch_number;
            nn += (ch.Tz == 2) * ch_number;
            total += ch_number;
        }
    }

    // how many particle can this basis set contains
    int capacity() const
    {
        int num = 0;
        for (const auto &ob : j_orbits)
        {
            num += ob.j + 1;
        }
        return num;
    }
    std::tuple<int, int> pn_orbit_number() const
    {
        int pn = 0, nn = 0;
        for (const auto &ob : j_orbits)
        {
            if (is_proton(ob))
                ++pn;
            else
                ++nn;
        }
        return std::make_tuple(pn, nn);
    }

    // how many proton and neutron can this basis set contains
    std::tuple<int, int> pn_capacity() const
    {
        int pc = 0, nc = 0;
        for (const auto &ob : j_orbits)
        {
            if (is_proton(ob))
                pc += ob.j + 1;
            else
                nc += ob.j + 1;
        }
        return std::make_tuple(pc, nc);
    }

    static double norm(int a, int b)
    {
        if (a == b)
            return 1 / sqrt_2;
        else
            return 1.;
    }

    // index j-scheme one-body Hamiltonian matrix element
    std::tuple<int, int, int> h1b_index(int a, int b) const
    {
        auto label = j1b_channel_label(a);
        int index = label.index;
        int bra = label.position;
        int ket = j1b_channel_label(b).position;
        return std::make_tuple(index, bra, ket);
    }
    // the jvmat is ordered by [channel, position^2]
    std::tuple<int, int, int> jvmat_index(int a, int b, int c, int d, int J) const
    {
        auto label = j2b_channel_label(a, b, J);
        int index = label.index;
        int bra = label.position;
        int ket = j2b_channel_label(c, d, J).position;
        return std::make_tuple(index, bra, ket);
    }

  private:
    double hbar_omega = 0;
    std::vector<Orbit> j_orbits;
    OneBodyStates_J j1b_states;
    TwoBodyStates_J j2b_states;
    std::vector<Channel_label> j1b_labels;
    std::vector<Channel_label> j2b_labels;

    void build_channels();
};

class MBasisSet
{
  public:
    MBasisSet() {}
    MBasisSet(const JBasisSet &jbasis) : MBasisSet(jbasis.get_orbits()) {}
    MBasisSet(std::vector<Orbit> j_orbits);

    // ---------- get data ----------
    bool empty() const { return j_orbits.empty(); }
    std::size_t j_orbit_number() const { return j_orbits.size(); }
    std::size_t m_orbit_number() const { return m_orbits.size(); }
    std::size_t m1b_channel_number() const { return m1b_states.channels.size(); }
    std::size_t m2b_channel_number() const { return m2b_states.channels.size(); }
    std::size_t j1b_channel_number() const { return j1b_states.channels.size(); }
    std::size_t j2b_channel_number() const { return j2b_states.channels.size(); }
    const std::vector<Orbit> &get_j_orbits() const { return j_orbits; }
    const std::vector<Orbit> &get_m_orbits() const { return m_orbits; }
    const Orbit &morbit(int a) const { return m_orbits[a]; }
    const Orbit &jorbit(int a) const { return j_orbits[a]; }

    // get the index'th m-scheme one body channel
    const OneBodyStates_M::Channel &m1b_channel(int index) const { return m1b_states.channels[index]; }
    // get the index'th j-scheme one body channel
    const OneBodyStates_J::Channel &j1b_channel(int index) const { return j1b_states.channels[index]; }
    // get the index'th m-scheme two body channel
    const TwoBodyStates_M::Channel &m2b_channel(int index) const { return m2b_states.channels[index]; }
    // get the index'th j-scheme two body channel
    const TwoBodyStates_J::Channel &j2b_channel(int index) const { return j2b_states.channels[index]; }

    // get the one-body channel label of m-scheme orbit a
    Channel_label m1b_channel_label(int a) const { return m1b_labels[a]; }

    // get the two-body channel label of m-scheme orbit |ab>
    Channel_label m2b_channel_label(int a, int b) const { return m2b_labels[twobody_index_M(a, b)]; }

    // get the one-body channel label of j-scheme orbit a
    Channel_label j1b_channel_label(int a) const { return j1b_labels[a]; }

    // get the two-body channel label of j-scheme orbit |abJ>
    Channel_label j2b_channel_label(int a, int b, int J) const { return j2b_labels[twobody_index_J(a, b, J)]; }

    // find which channel is the orbit a in
    const OneBodyStates_M::Channel &m1b_channel_of(int a) const { return m1b_states.channels[m1b_labels[a].index]; }
    // find which channel is the state |ab> in
    const TwoBodyStates_M::Channel &m2b_channel_of(int a, int b) const
    {
        return m2b_states.channels[m2b_labels[twobody_index_M(a, b)].index];
    }

    // find which channel is the orbit a in
    const OneBodyStates_J::Channel &j1b_channel_of(int a) const { return j1b_states.channels[j1b_labels[a].index]; }
    // find which channel is the state |abJ> in
    const TwoBodyStates_J::Channel &j2b_channel_of(int a, int b, int J) const
    {
        return j2b_states.channels[j2b_labels[twobody_index_J(a, b, J)].index];
    }

    // ---------- some tools ----------

    // find the max j quantum number fo the basis set
    int max_j() const
    {
        auto pos = std::max_element(j_orbits.cbegin(), j_orbits.cend(),
                                    [](const Orbit &ob1, const Orbit &ob2) { return ob1.j < ob2.j; });
        if (pos == j_orbits.cend())
            return 0;
        return pos->j;
    }

    // the two-body channel label index of state |ab>
    int twobody_index_M(int a, int b) const { return a * m_orbit_number() + b; }
    // the two-body channel label index of state |abJ>
    int twobody_index_J(int a, int b, int J) const { return (J * j_orbit_number() + a) * j_orbit_number() + b; }

    // find m-orbit and return the index
    int find_m_orbit(const Orbit &ob) const
    {
        auto pos = std::find(m_orbits.cbegin(), m_orbits.cend(), ob);
        return pos - m_orbits.cbegin();
    }

    // ---------- some api for Hamiltonian ----------

    // the mvmath is ordered by [channel, position^2]
    std::tuple<int, int, int> mvmat_index(int a, int b, int c, int d) const
    {
        auto label = m2b_labels[twobody_index_M(a, b)];
        int index = label.index;
        int bra = label.position;
        int ket = m2b_labels[twobody_index_M(c, d)].position;
        return std::make_tuple(index, bra, ket);
    }

    // the jvmat is ordered by [channel, position^2]
    std::tuple<int, int, int> jvmat_index(int a, int b, int c, int d, int J) const
    {
        auto label = j2b_labels[twobody_index_J(a, b, J)];
        int index = label.index;
        int bra = label.position;
        int ket = j2b_labels[twobody_index_J(c, d, J)].position;
        return std::make_tuple(index, bra, ket);
    }
    std::tuple<int, int> pn_orbit_number() const
    {
        int pn = 0, nn = 0;
        for (const auto &ob : m_orbits)
        {
            if (is_proton(ob))
                ++pn;
            else
                ++nn;
        }
        return std::make_tuple(pn, nn);
    }

  private:
    double hbar_omega = 0;
    std::vector<Orbit> j_orbits;
    std::vector<Orbit> m_orbits;
    OneBodyStates_M m1b_states;
    TwoBodyStates_M m2b_states;
    OneBodyStates_J j1b_states;
    TwoBodyStates_J j2b_states;
    std::vector<Channel_label> m1b_labels;
    std::vector<Channel_label> m2b_labels;
    std::vector<Channel_label> j1b_labels;
    std::vector<Channel_label> j2b_labels;

  public:
    void build_channels();
};

} // end namespace nucleus

#endif // LIBNUCLEUS_BASIS_HPP