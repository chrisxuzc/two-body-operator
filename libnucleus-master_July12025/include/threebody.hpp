#pragma once
#ifndef LIBNUCLEUS_THREE_BODY_HPP
#define LIBNUCLEUS_THREE_BODY_HPP

#include "basis.hpp"
#include "filemap.hpp"
#include "span.hpp"
#include <memory>

namespace nucleus
{

class NO2BME
{
  public:
    // 和 `basis.hpp` 类似，但是没有 `tz`量子数
    struct OneBodyStates
    {
        struct Channel : public std::vector<int>
        {
            int parity;
            int j;
        };
        std::vector<Channel> channels;
        // djmax: the max j quantum number of the basis set
        void init_with_jmax(int djmax)
        {
            channels.resize(djmax + 1);
            for (int dj = 1; dj <= djmax; dj += 2)
            {
                for (int p : {0, 1})
                {
                    Channel &channel = get_channel(p, dj);
                    channel.parity = p;
                    channel.j = dj;
                }
            }
        }

        // here we use `0, 1` to represent parity,
        static int channel_index(int p, int j) { return j + p - 1; }

        Channel &get_channel(int p, int j) { return channels[channel_index(p, j)]; }
        const Channel &get_channel(int p, int j) const { return channels[channel_index(p, j)]; }
    };

    struct TwoBodyStates
    {
        using State = std::tuple<int, int>;
        struct Channel : public std::vector<State>
        {
            int Parity;
            int J;
        };
        std::vector<Channel> channels;
        // djmax: the max j quantum number of the basis set
        void init_with_jmax(int djmax)
        {
            channels.resize(2 * (djmax + 1));
            for (int J = 0; J <= djmax; ++J)
            {
                for (int P : {0, 1})
                {
                    Channel &channel = get_channel(P, J);
                    channel.Parity = P;
                    channel.J = J;
                }
            }
        }

        // here we use `0, 1` to represent parity,
        static int channel_index(int P, int J) { return 2 * J + P; }
        Channel &get_channel(int P, int J) { return channels[channel_index(P, J)]; }
        const Channel &get_channel(int P, int J) const { return channels[channel_index(P, J)]; }
    };

    struct MatEle_t
    {
        uint32_t tag;
        std::array<float, 5> value;
    };

    static constexpr std::array<std::array<int, 3>, 5> T_cases = {
        {{0, 0, 1}, {0, 1, 1}, {1, 0, 1}, {1, 1, 1}, {1, 1, 3}}};

    friend class Hamiltonian;
    friend class HartreeFock;
    friend class GamowHartreeFock;
    NO2BME(JBasisSet basis, int E3max, bool only_no1b = false)
        : jbasis(std::move(basis)), E3max(E3max), only1b(only_no1b)
    {
        const int E1max = jbasis.max_2n_l();
        orbits = make_basis(E1max, "oslo");
        setup_channels();
    }

    const util::span<MatEle_t> &get_no1b_at_channel(int p1, int j1, int p2, int j2, int p3, int j3) const
    {
        const int idx1 = OneBodyStates::channel_index(p1, j1);
        const int idx2 = OneBodyStates::channel_index(p2, j2);
        const int idx3 = OneBodyStates::channel_index(p3, j3);
        return ch_no1b[(idx1 * j1b_channel_size + idx2) * j1b_channel_size + idx3];
    }

    const util::span<MatEle_t> &get_no2b_at_channel(int P12, int J12, int P3, int J3) const
    {
        const int idx2b = TwoBodyStates::channel_index(P12, J12);
        const int idx1b = OneBodyStates::channel_index(P3, J3);
        return ch_no2b[(idx2b * j1b_channel_size + idx1b)];
    }

    double GetNO1B_pn(int a, int b, int c, int d, int e, int f) const;

    double GetME_pn(int j12, int a, int b, int c, int d, int e, int f) const;

    void from_file(const std::string &fmt, const std::string &fname, int fEmax, int fE3max);

    // 读取马师兄的三体力文件
    void read_boost(const std::string &fname, int fEmax, int fE3max);

    // 读取 `me3j` 文件
    void read_me3j(const std::string &fname, int fEmax, int fE3max);

    // 这里的的 `fEmax, fE3max` 指文件本身的参数，
    // 我们实际想要的部分由构造函数的参数确定
    // 它允许我们截断读取，如果`fEmax, fE3max`小于构造函数的参数，没有的部分填充为0
    void read_me3j_no2b(const std::string &fname, int fEmax, int fE3max);

    // 也可以做到前面类似的效果，`fEmax, fE3max` 已经保存在文件中了
    void load_packno2b(const std::string &fname, int fEmax, int fE3max);

    void dump_packno2b(const std::string &fname) const;

  private:
    bool only1b;
    JBasisSet jbasis;
    int E3max;
    std::vector<Orbit> orbits;
    std::size_t j1b_channel_size;
    std::size_t j2b_channel_size;
    OneBodyStates one_body_states;
    TwoBodyStates two_body_states;
    std::vector<unsigned> index1b;
    std::vector<std::vector<unsigned>> index2b;
    std::vector<std::tuple<int, int, int>> ch1b_grid;
    std::vector<std::tuple<int, int>> ch2b_grid;
    std::vector<util::span<MatEle_t>> ch_no1b;
    std::vector<util::span<MatEle_t>> ch_no2b;

    struct DataDeleter
    {
        FileMapReader *reader = nullptr;
        DataDeleter() : reader(nullptr) {}
        DataDeleter(FileMapReader *r) : reader(r) {}
        void operator()(MatEle_t *p) const
        {
            if (reader)
                delete reader;
            else
                delete[] p;
        }
    };

    std::unique_ptr<MatEle_t[], DataDeleter> data;
    std::size_t data_size = 0;

    static std::vector<Orbit> make_basis(int Emax, const std::string &order = "oslo");
    void setup_channels();
    void allocate();

    // compute no1b from no2b
    void compute_no1b();

    void truncate_from(const NO2BME &other);

    template <typename Stream>
    void read_me3j_no2b_from_stream(Stream &stream, int fEmax, int fE3max);

    // `4,4,4,4,4,4` bits
    static uint32_t pack_1b(int ia, int ib, int ic, int id, int ie, int _if)
    {
        return (ia << 20) | (ib << 16) | (ic << 12) | (id << 8) | (ie << 4) | _if;
    }

    static void unpack_1b(uint32_t tag, int &ia, int &ib, int &ic, int &id, int &ie, int &_if)
    {
        ia = (tag >> 20) & 0xf;
        ib = (tag >> 16) & 0xf;
        ic = (tag >> 12) & 0xf;
        id = (tag >> 8) & 0xf;
        ie = (tag >> 4) & 0xf;
        _if = tag & 0xf;
    }

    // `12,12,4,4` bits
    static uint32_t pack_2b(int iab, int ide, int ic, int _if) { return (iab << 20) | (ide << 8) | (ic << 4) | _if; }
    static void unpack_2b(uint32_t tag, int &iab, int &ide, int &ic, int &_if)
    {
        iab = (tag >> 20) & 0xfff;
        ide = (tag >> 8) & 0xfff;
        ic = (tag >> 4) & 0xf;
        _if = tag & 0xf;
    }
};

} // end namespace nucleus

#endif // LIBNUCLEUS_THREE_BODY_HPP