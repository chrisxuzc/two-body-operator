#include "threebody.hpp"
#include "HarmonicOscillator.hpp"

#ifdef GHF_THREEBODY
#include "multi_pack.h"
#include "serial_multi_control.h"
#endif
#ifdef ME3J_THREEBODY
#include "me3j.hpp"
#endif

#include <boost/iostreams/copy.hpp>
#include <boost/iostreams/filter/gzip.hpp>
#include <boost/iostreams/filtering_stream.hpp>
#include <boost/iostreams/filtering_streambuf.hpp>

namespace nucleus
{

static constexpr const char *no2bme_header = "packno2b";

static void check_header(std::ifstream &fp, const char *header)
{
    char buf[8];
    fp.read(buf, 8 * sizeof(char));
    const auto buf_view = std::string_view(buf, 8);
    if (buf_view != header)
    {
        log_error_stop("invalid header: ", buf_view);
    }
}

std::vector<Orbit> NO2BME::make_basis(int Emax, const std::string &order)
{
    std::vector<Orbit> orbits;
    int index = 0;
    if (order == "me2j")
    {
        for (int f = 0; f <= Emax; ++f)
        {
            // 从 n 最大，即 l 最小开始
            for (int l = f & 0x01; l <= f; l += 2)
            {
                const int n = (f - l) / 2;
                for (int j : {2 * l - 1, 2 * l + 1})
                {
                    if (j < 0)
                        continue;
                    Orbit ob;
                    ob.index = 2 * index;
                    ob.n = n;
                    ob.l = l;
                    ob.j = j;
                    ob.tz = 0;
                    ob.m = 0;
                    ob.energy = 0;
                    ob.ienergy = 0;
                    ++index;
                    orbits.push_back(ob);
                }
            }
        }
        return orbits;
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
                    Orbit ob;
                    ob.index = 2 * index;
                    ob.n = n;
                    ob.l = l;
                    ob.j = j;
                    ob.tz = 0;
                    ob.m = 0;
                    ob.energy = 0;
                    ob.ienergy = 0;
                    ++index;
                    orbits.push_back(ob);
                }
            }
        }
        return orbits;
    }
}

void NO2BME::setup_channels()
{
    const int djmax = jbasis.max_j();
    one_body_states.init_with_jmax(djmax);
    for (int a = 0; a < orbits.size(); ++a)
    {
        const auto &oa = orbits[a];
        one_body_states.get_channel(isodd(oa.l), oa.j).emplace_back(a);
    }
    index1b.resize(orbits.size());
    for (int ch_idx = 0; ch_idx < one_body_states.channels.size(); ++ch_idx)
    {
        const auto &ch = one_body_states.channels[ch_idx];
        for (int pos = 0; pos < ch.size(); ++pos)
        {
            index1b[ch[pos]] = pos;
        }
    }

    two_body_states.init_with_jmax(djmax);
    for (int a = 0; a < orbits.size(); ++a)
    {
        const auto &oa = orbits[a];
        const int ja = oa.j;
        for (int b = a; b < orbits.size(); ++b)
        {
            const auto &ob = orbits[b];
            const int jb = ob.j;
            const int P = isodd(oa.l + ob.l);
            for (int J = std::abs(ja - jb) / 2; J <= (ja + jb) / 2; ++J)
            {
                two_body_states.get_channel(P, J).emplace_back(a, b);
            }
        }
    }
    index2b.resize(djmax + 1);
    for (int J = 0; J <= djmax; ++J)
    {
        index2b[J].resize(orbits.size() * orbits.size(), -1);
    }
    for (int ch_idx = 0; ch_idx < two_body_states.channels.size(); ++ch_idx)
    {
        const auto &ch = two_body_states.channels[ch_idx];
        for (int pos = 0; pos < ch.size(); ++pos)
        {
            const auto [a, b] = ch[pos];
            index2b[ch.J][a * orbits.size() + b] = pos;
        }
    }

    j1b_channel_size = one_body_states.channels.size();
    j2b_channel_size = two_body_states.channels.size();
    for (int iad = 0; iad < j1b_channel_size; ++iad)
    {
        const auto &chad = one_body_states.channels[iad];
        if (chad.empty())
            continue;
        for (int ibe = 0; ibe < j1b_channel_size; ++ibe)
        {
            const auto &chbe = one_body_states.channels[ibe];
            if (chbe.empty())
                continue;
            for (int icf = 0; icf < j1b_channel_size; ++icf)
            {
                const auto &chcf = one_body_states.channels[icf];
                if (chcf.empty())
                    continue;
                ch1b_grid.emplace_back(iad, ibe, icf);
            }
        }
    }

    for (int ch2b_idx = 0; ch2b_idx < j2b_channel_size; ++ch2b_idx)
    {
        const auto &ch2b = two_body_states.channels[ch2b_idx];
        if (ch2b.empty())
            continue;
        for (int ch1b_idx = 0; ch1b_idx < j1b_channel_size; ++ch1b_idx)
        {
            const auto &ch1b = one_body_states.channels[ch1b_idx];
            if (ch1b.empty())
                continue;
            ch2b_grid.emplace_back(ch2b_idx, ch1b_idx);
        }
    }
}

void NO2BME::allocate()
{
    std::size_t total_size = 0;
    std::vector<std::pair<std::size_t, std::size_t>> ch1b_sizes(ch1b_grid.size());
    for (std::size_t idx = 0; idx < ch1b_grid.size(); ++idx)
    {
        const auto [iad, ibe, icf] = ch1b_grid[idx];
        const auto &chad = one_body_states.channels[iad];
        const auto &chbe = one_body_states.channels[ibe];
        const auto &chcf = one_body_states.channels[icf];
        const auto Na = chad.size();
        const auto Nb = chbe.size();
        const auto Nc = chcf.size();
        std::size_t ch_size = 0;
        for (int ia = 0; ia < Na; ++ia)
        {
            const int a = chad[ia];
            const auto &oa = orbits[a];
            const int ea = 2 * oa.n + oa.l;
            for (int ib = 0; ib < Nb; ++ib)
            {
                const int b = chbe[ib];
                const auto &ob = orbits[b];
                const int eb = 2 * ob.n + ob.l;
                for (int ic = 0; ic < Nc; ++ic)
                {
                    const int c = chcf[ic];
                    const auto &oc = orbits[c];
                    const int ec = 2 * oc.n + oc.l;
                    if ((ea + eb + ec) > E3max)
                        break;
                    for (int id = ia; id < Na; ++id)
                    {
                        const int d = chad[id];
                        const auto &od = orbits[d];
                        const int ed = 2 * od.n + od.l;
                        for (int ie = 0; ie < Nb; ++ie)
                        {
                            const int e = chbe[ie];
                            const auto &oe = orbits[e];
                            const int ee = 2 * oe.n + oe.l;
                            for (int _if = 0; _if < Nc; ++_if)
                            {
                                const int f = chcf[_if];
                                const auto &of = orbits[f];
                                const int ef = 2 * of.n + of.l;
                                if ((ed + ee + ef) > E3max)
                                    break;
                                ++ch_size;
                            }
                        }
                    }
                }
            }
        }
        ch1b_sizes[idx] = {total_size, ch_size};
        total_size += ch_size;
    }
    std::vector<std::pair<std::size_t, std::size_t>> ch2b_sizes;
    if (only1b)
    {
        data = std::unique_ptr<MatEle_t[], DataDeleter>(new MatEle_t[total_size]);
        log_info("allocate NO1BME memory size: ", total_size * sizeof(MatEle_t) / 1024.0 / 1024.0, " MB");
    }
    else
    {
        ch2b_sizes.resize(ch2b_grid.size());
        for (std::size_t idx = 0; idx < ch2b_grid.size(); ++idx)
        {
            const auto [ch2b_idx, ch1b_idx] = ch2b_grid[idx];
            const auto &ch2b = two_body_states.channels[ch2b_idx];
            const auto &ch1b = one_body_states.channels[ch1b_idx];
            const auto ch2b_size = ch2b.size();
            const auto ch1b_size = ch1b.size();
            std::size_t ch_size = 0;
            for (int iab = 0; iab < ch2b_size; ++iab)
            {
                const auto [a, b] = ch2b[iab];
                const auto &oa = orbits[a];
                const auto &ob = orbits[b];
                const int ea = 2 * oa.n + oa.l;
                const int eb = 2 * ob.n + ob.l;
                if ((ea + eb) > E3max)
                    continue;
                for (int ide = iab; ide < ch2b_size; ++ide)
                {
                    const auto [d, e] = ch2b[ide];
                    const auto &od = orbits[d];
                    const auto &oe = orbits[e];
                    const int ed = 2 * od.n + od.l;
                    const int ee = 2 * oe.n + oe.l;
                    if ((ed + ee) > E3max)
                        continue;
                    for (int ic = 0; ic < ch1b_size; ++ic)
                    {
                        const int c = ch1b[ic];
                        const auto &oc = orbits[c];
                        const int ec = 2 * oc.n + oc.l;
                        if ((ea + eb + ec) > E3max)
                            break;
                        for (int _if = 0; _if < ch1b_size; ++_if)
                        {
                            const int f = ch1b[_if];
                            const auto &of = orbits[f];
                            const int ef = 2 * of.n + of.l;
                            if ((ed + ee + ef) > E3max)
                                break;
                            ++ch_size;
                        }
                    }
                }
            }
            ch2b_sizes[idx] = {total_size, ch_size};
            total_size += ch_size;
        }
        data = std::unique_ptr<MatEle_t[], DataDeleter>(new MatEle_t[total_size]);
        log_info("allocate NO2BME memory size: ", total_size * sizeof(MatEle_t) / 1024.0 / 1024.0, " MB");
    }
    data_size = total_size;

    ch_no1b.resize(j1b_channel_size * j1b_channel_size * j1b_channel_size);
#pragma omp parallel for
    for (std::size_t idx = 0; idx < ch1b_grid.size(); ++idx)
    {
        const auto [iad, ibe, icf] = ch1b_grid[idx];
        const auto &chad = one_body_states.channels[iad];
        const auto &chbe = one_body_states.channels[ibe];
        const auto &chcf = one_body_states.channels[icf];
        const auto Na = chad.size();
        const auto Nb = chbe.size();
        const auto Nc = chcf.size();
        std::size_t no1b_idx = (iad * j1b_channel_size + ibe) * j1b_channel_size + icf;
        const auto [start, size] = ch1b_sizes[idx];
        ch_no1b[no1b_idx] = util::span<MatEle_t>(&data[start], size);
        std::size_t ch_size = 0;
        for (int ia = 0; ia < Na; ++ia)
        {
            const int a = chad[ia];
            const auto &oa = orbits[a];
            const int ea = 2 * oa.n + oa.l;
            for (int ib = 0; ib < Nb; ++ib)
            {
                const int b = chbe[ib];
                const auto &ob = orbits[b];
                const int eb = 2 * ob.n + ob.l;
                for (int ic = 0; ic < Nc; ++ic)
                {
                    const int c = chcf[ic];
                    const auto &oc = orbits[c];
                    const int ec = 2 * oc.n + oc.l;
                    if ((ea + eb + ec) > E3max)
                        break;
                    for (int id = ia; id < Na; ++id)
                    {
                        const int d = chad[id];
                        const auto &od = orbits[d];
                        const int ed = 2 * od.n + od.l;
                        for (int ie = 0; ie < Nb; ++ie)
                        {
                            const int e = chbe[ie];
                            const auto &oe = orbits[e];
                            const int ee = 2 * oe.n + oe.l;
                            for (int _if = 0; _if < Nc; ++_if)
                            {
                                const int f = chcf[_if];
                                const auto &of = orbits[f];
                                const int ef = 2 * of.n + of.l;
                                if ((ed + ee + ef) > E3max)
                                    break;
                                MatEle_t &ele = ch_no1b[no1b_idx][ch_size];
                                ele.tag = pack_1b(ia, ib, ic, id, ie, _if);
                                ele.value.fill(0);
                                ++ch_size;
                            }
                        }
                    }
                }
            }
        }
    }
    if (only1b)
        return;

    ch_no2b.resize(j2b_channel_size * j1b_channel_size);
#pragma omp parallel for
    for (std::size_t idx = 0; idx < ch2b_grid.size(); ++idx)
    {
        const auto [ch2b_idx, ch1b_idx] = ch2b_grid[idx];
        const auto &ch2b = two_body_states.channels[ch2b_idx];
        const auto &ch1b = one_body_states.channels[ch1b_idx];
        const auto ch2b_size = ch2b.size();
        const auto ch1b_size = ch1b.size();
        std::size_t no2b_idx = ch2b_idx * j1b_channel_size + ch1b_idx;
        const auto [start, size] = ch2b_sizes[idx];
        ch_no2b[no2b_idx] = util::span<MatEle_t>(&data[start], size);
        std::size_t ch_size = 0;
        for (int iab = 0; iab < ch2b_size; ++iab)
        {
            const auto [a, b] = ch2b[iab];
            const auto &oa = orbits[a];
            const auto &ob = orbits[b];
            const int ea = 2 * oa.n + oa.l;
            const int eb = 2 * ob.n + ob.l;
            if ((ea + eb) > E3max)
                continue;
            for (int ide = iab; ide < ch2b_size; ++ide)
            {
                const auto [d, e] = ch2b[ide];
                const auto &od = orbits[d];
                const auto &oe = orbits[e];
                const int ed = 2 * od.n + od.l;
                const int ee = 2 * oe.n + oe.l;
                if ((ed + ee) > E3max)
                    continue;
                for (int ic = 0; ic < ch1b_size; ++ic)
                {
                    const int c = ch1b[ic];
                    const auto &oc = orbits[c];
                    const int ec = 2 * oc.n + oc.l;
                    if ((ea + eb + ec) > E3max)
                        break;
                    for (int _if = 0; _if < ch1b_size; ++_if)
                    {
                        const int f = ch1b[_if];
                        const auto &of = orbits[f];
                        const int ef = 2 * of.n + of.l;
                        if ((ed + ee + ef) > E3max)
                            break;
                        MatEle_t &ele = ch_no2b[no2b_idx][ch_size];
                        ele.tag = pack_2b(iab, ide, ic, _if);
                        ele.value.fill(0);
                        ++ch_size;
                    }
                }
            }
        }
    }
}

double NO2BME::GetNO1B_pn(int a, int b, int c, int d, int e, int f) const
{
    const auto &oa = jbasis.orbit(a);
    const auto &ob = jbasis.orbit(b);
    const auto &oc = jbasis.orbit(c);
    const auto &od = jbasis.orbit(d);
    const auto &oe = jbasis.orbit(e);
    const auto &of = jbasis.orbit(f);
    if (!check_symmetry_1b_jptz(oa, od))
        return 0;
    if (!check_symmetry_1b_jptz(ob, oe))
        return 0;
    if (!check_symmetry_1b_jptz(oc, of))
        return 0;
    const int p1 = isodd(oa.l);
    const int p2 = isodd(ob.l);
    const int p3 = isodd(oc.l);
    const int iab = OneBodyStates::channel_index(p1, oa.j);
    const int ide = OneBodyStates::channel_index(p2, ob.j);
    const int icf = OneBodyStates::channel_index(p3, oc.j);
    a = a / 2;
    b = b / 2;
    c = c / 2;
    d = d / 2;
    e = e / 2;
    f = f / 2;
    const int osize = orbits.size();
    if (a >= osize || b >= osize || c >= osize || d >= osize || e >= osize || f >= osize)
    {
        log_error_stop("orbit index out of range");
    }
    if (a > d)
    {
        std::swap(a, d);
        std::swap(b, e);
        std::swap(c, f);
    }
    const int ia = index1b[a];
    const int ib = index1b[b];
    const int ic = index1b[c];
    const int id = index1b[d];
    const int ie = index1b[e];
    const int _if = index1b[f];
    uint32_t tag = pack_1b(ia, ib, ic, id, ie, _if);
    const auto &mat = ch_no1b[(iab * j1b_channel_size + ide) * j1b_channel_size + icf];
    auto it = std::lower_bound(mat.cbegin(), mat.cend(), tag, [](const MatEle_t &a, uint32_t b) { return a.tag < b; });
    if (it == mat.cend() || it->tag != tag)
    {
        log_info(orbit_name(orbits[a]), ",", orbit_name(orbits[b]), ",", orbit_name(orbits[c]), ",",
                 orbit_name(orbits[d]), ",", orbit_name(orbits[e]), ",", orbit_name(orbits[f]));
        log_info(a, ",", b, ",", c, ",", d, ",", e, ",", f);
        log_error_stop("(ia, ib, ic, id, ie, if, tag) = (", ia, ",", ib, ",", ic, ",", id, ",", ie, ",", _if, ",", tag,
                       ") not found");
        return 0;
    }
    const auto &value = it->value;
    double v = 0;
    for (int i = 0; i < 5; ++i)
    {
        const auto [Tab, Tde, T] = T_cases[i];
        const double Cbra = CG3spin(oa.tz, ob.tz, oc.tz, Tab, T);
        const double Cket = CG3spin(od.tz, oe.tz, of.tz, Tde, T);
        v += value[i] * Cbra * Cket;
    }
    return v;
}

double NO2BME::GetME_pn(int J12, int a, int b, int c, int d, int e, int f) const
{
    const auto &oa = jbasis.orbit(a);
    const auto &ob = jbasis.orbit(b);
    const auto &oc = jbasis.orbit(c);
    const auto &od = jbasis.orbit(d);
    const auto &oe = jbasis.orbit(e);
    const auto &of = jbasis.orbit(f);
    if (!check_symmetry_2b_ptz(oa, ob, od, oe))
        return 0;
    if (!check_symmetry_1b_jptz(oc, of))
        return 0;
    const int P12 = isodd(oa.l + ob.l);
    const int p3 = isodd(oc.l);
    const int j3 = oc.j;
    a = a / 2;
    b = b / 2;
    c = c / 2;
    d = d / 2;
    e = e / 2;
    f = f / 2;
    const int osize = orbits.size();
    if (a >= osize || b >= osize || c >= osize || d >= osize || e >= osize || f >= osize)
    {
        log_error_stop("orbit index out of range");
    }
    int phase = 1;
    bool ab_swaped = false, de_swaped = false;
    if (a > b)
    {
        ab_swaped = true;
        std::swap(a, b);
        phase *= iphase((oa.j + ob.j) / 2 - J12 + 1);
    }
    if (d > e)
    {
        de_swaped = true;
        std::swap(d, e);
        phase *= iphase((od.j + oe.j) / 2 - J12 + 1);
    }
    if (std::make_tuple(a, b) > std::make_tuple(d, e))
    {
        std::swap(a, d);
        std::swap(b, e);
        std::swap(c, f);
        std::swap(ab_swaped, de_swaped);
    }
    const int iab = index2b[J12][a * orbits.size() + b];
    const int ide = index2b[J12][d * orbits.size() + e];
    const int ic = index1b[c];
    const int _if = index1b[f];
    uint32_t tag = pack_2b(iab, ide, ic, _if);
    const int ch2b_idx = TwoBodyStates::channel_index(P12, J12);
    const int ch1b_idx = OneBodyStates::channel_index(p3, j3);
    const auto &mat = ch_no2b[(ch2b_idx * j1b_channel_size + ch1b_idx)];
    auto it = std::lower_bound(mat.cbegin(), mat.cend(), tag, [](const MatEle_t &a, uint32_t b) { return a.tag < b; });
    if (it == mat.cend() || it->tag != tag)
    {
        log_info(orbit_name(orbits[a]), ",", orbit_name(orbits[b]), ",", orbit_name(orbits[c]), ",",
                 orbit_name(orbits[d]), ",", orbit_name(orbits[e]), ",", orbit_name(orbits[f]));
        log_info(a, ",", b, ",", c, ",", d, ",", e, ",", f, ",", J12, ",", P12, ",", j3, ",", p3);
        log_error_stop("(iab, ide, ic, if, tag) = (", iab, ",", ide, ",", ic, ",", _if, ",", tag, ") not found");
        return 0;
    }
    const auto &value = it->value;
    double v = 0;
    for (int i = 0; i < 5; ++i)
    {
        const auto [Tab, Tde, T] = T_cases[i];
        const double Cbra = CG3spin(oa.tz, ob.tz, oc.tz, Tab, T);
        const double Cket = CG3spin(od.tz, oe.tz, of.tz, Tde, T);
        int t_phase = phase;
        if (ab_swaped)
            t_phase *= iphase(1 + Tab);
        if (de_swaped)
            t_phase *= iphase(1 + Tde);
        v += value[i] * Cbra * Cket * t_phase;
    }
    return v;
}

void NO2BME::load_packno2b(const std::string &fname, int fEmax, int fE3max)
{
    auto *reader = new FileMapReader(fname);
    if (!reader->good())
    {
        log_error_stop(reader->error_msg());
    }
    const void *ptr = reader->data();
    ptr = static_cast<const void *>(static_cast<const char *>(ptr) + 8);
    ptr = static_cast<const void *>(static_cast<const char *>(ptr) + 2 * sizeof(int));

    data_size = 0;

    std::vector<std::pair<std::size_t, std::size_t>> ch1b_sizes(ch1b_grid.size());
    for (std::size_t idx = 0; idx < ch1b_grid.size(); ++idx)
    {
        std::size_t N;
        std::memcpy(&N, ptr, sizeof(std::size_t));
        ptr = static_cast<const void *>(static_cast<const char *>(ptr) + sizeof(std::size_t));
        ch1b_sizes[idx] = {data_size, N};
        data_size += N;
    }

    std::size_t ch2b_data_size = data_size;
    std::vector<std::pair<std::size_t, std::size_t>> ch2b_sizes(ch2b_grid.size());
    for (std::size_t idx = 0; idx < ch2b_grid.size(); ++idx)
    {
        std::size_t N;
        std::memcpy(&N, ptr, sizeof(std::size_t));
        ptr = static_cast<const void *>(static_cast<const char *>(ptr) + sizeof(std::size_t));
        ch2b_sizes[idx] = {ch2b_data_size, N};
        ch2b_data_size += N;
    }
    if (!only1b)
        data_size = ch2b_data_size;
    data =
        std::unique_ptr<MatEle_t[], DataDeleter>(static_cast<MatEle_t *>(const_cast<void *>(ptr)), DataDeleter(reader));
    log_info("maped NO2BME memory size: ", data_size * sizeof(MatEle_t) / 1024.0 / 1024.0, " MB");

    ch_no1b.resize(j1b_channel_size * j1b_channel_size * j1b_channel_size);
#pragma omp parallel for
    for (std::size_t idx = 0; idx < ch1b_grid.size(); ++idx)
    {
        const auto [iad, ibe, icf] = ch1b_grid[idx];
        const auto &chad = one_body_states.channels[iad];
        const auto &chbe = one_body_states.channels[ibe];
        const auto &chcf = one_body_states.channels[icf];
        std::size_t no1b_idx = (iad * j1b_channel_size + ibe) * j1b_channel_size + icf;
        const auto [start, N] = ch1b_sizes[idx];
        ch_no1b[no1b_idx] = util::span<MatEle_t>(&data[start], N);
    }
    if (only1b)
        return;

    ch_no2b.resize(j2b_channel_size * j1b_channel_size);
#pragma omp parallel for
    for (std::size_t idx = 0; idx < ch2b_grid.size(); ++idx)
    {
        const auto [ch2b_idx, ch1b_idx] = ch2b_grid[idx];
        const auto &ch2b = two_body_states.channels[ch2b_idx];
        const auto &ch1b = one_body_states.channels[ch1b_idx];
        std::size_t no2b_idx = ch2b_idx * j1b_channel_size + ch1b_idx;
        const auto [start, N] = ch2b_sizes[idx];
        ch_no2b[no2b_idx] = util::span<MatEle_t>(&data[start], N);
    }
}

void NO2BME::dump_packno2b(const std::string &fname) const
{
    std::ofstream fp(fname, std::ios::binary);
    if (!fp)
    {
        log_error_stop("failed to open file: ", fname);
    }
    fp.write(no2bme_header, 8 * sizeof(char));
    const int Emax = jbasis.max_2n_l();
    fp.write(reinterpret_cast<const char *>(&Emax), sizeof(int));
    fp.write(reinterpret_cast<const char *>(&E3max), sizeof(int));
    for (std::size_t idx = 0; idx < ch1b_grid.size(); ++idx)
    {
        const auto [iad, ibe, icf] = ch1b_grid[idx];
        const auto &mat = ch_no1b[(iad * j1b_channel_size + ibe) * j1b_channel_size + icf];
        std::size_t N = mat.size();
        fp.write(reinterpret_cast<const char *>(&N), sizeof(std::size_t));
    }
    for (std::size_t idx = 0; idx < ch2b_grid.size(); ++idx)
    {
        const auto [ch2b_idx, ch1b_idx] = ch2b_grid[idx];
        const auto &mat = ch_no2b[ch2b_idx * j1b_channel_size + ch1b_idx];
        std::size_t N = mat.size();
        fp.write(reinterpret_cast<const char *>(&N), sizeof(std::size_t));
    }
    fp.write(reinterpret_cast<const char *>(data.get()), sizeof(MatEle_t) * (data_size));
    log_info("finish dump packno2b to file: ", fname);
}

void NO2BME::from_file(const std::string &fmt, const std::string &fname, int fEmax, int fE3max)
{
    if (fmt == "no2b")
        only1b = false;
    if (fmt != "packno2b")
        allocate();
    if (fmt == "boost")
    {
        read_boost(fname, fEmax, fE3max);
    }
    else if (fmt == "me3j")
    {
        read_me3j(fname, fEmax, fE3max);
    }
    else if (fmt == "no2b")
    {
        read_me3j_no2b(fname, fEmax, fE3max);
    }
    else if (fmt == "packno2b")
    {
        std::ifstream fp(fname, std::ios::binary);
        if (!fp)
        {
            log_error_stop("failed to open file: ", fname);
        }
        check_header(fp, no2bme_header);
        int tfEmax, tfE3max;
        fp.read(reinterpret_cast<char *>(&tfEmax), sizeof(int));
        fp.read(reinterpret_cast<char *>(&tfE3max), sizeof(int));
        if (fEmax != tfEmax || fE3max != tfE3max)
        {
            log_warn("given param(", fEmax, ",", fE3max, ") is not equal to file param(", tfEmax, ",", tfE3max, ")");
            log_warn("using file param(", tfEmax, ",", tfE3max, ")");
            fEmax = tfEmax;
            fE3max = tfE3max;
        }
        fp.close();

        int Emax = jbasis.max_2n_l();
        Emax = std::min(fEmax, Emax);
        E3max = std::min(fE3max, E3max);
        if (fEmax == Emax && fE3max == E3max)
        {
            HarmonicOscillator ho(16.0); // 这个 hw 参数不重要
            *this = NO2BME(ho.make_ho_basis(fEmax), fE3max, only1b);
            load_packno2b(fname, fEmax, fE3max);
            return;
        }
        HarmonicOscillator ho(16.0); // 这个 hw 参数不重要
        NO2BME tmp(ho.make_ho_basis(fEmax), fE3max, only1b);
        tmp.load_packno2b(fname, fEmax, fE3max);
        truncate_from(tmp);
        return;
    }
    else
    {
        log_error_stop("invalid format: ", fmt);
    }
}

template <typename Stream>
void NO2BME::read_me3j_no2b_from_stream(Stream &fp, const int fEmax, const int fE3max)
{
    const int Emax = jbasis.max_2n_l();
    log_info("reading me3j-no2b (", Emax, ", ", E3max, ") from file (", fEmax, ", ", fE3max, ")");
    auto oslo_orbits = make_basis(std::max(Emax, fEmax), "oslo");
    std::vector<int> me2j_map;
    for (int f = 0; f <= fEmax; ++f)
    {
        for (int l = f & 0x01; l <= f; l += 2)
        {
            const int n = (f - l) / 2;
            for (int j : {2 * l - 1, 2 * l + 1})
            {
                if (j < 0)
                    continue;
                Orbit ob;
                ob.n = n;
                ob.l = l;
                ob.j = j;
                ob.tz = 0;
                const int index = find_j_orbit(oslo_orbits, ob);
                me2j_map.push_back(index);
            }
        }
    }
    const int nljmax = me2j_map.size();
    skip_lines(fp, 1);
    std::size_t nread = 0;
    for (int nlj1 = 0; nlj1 < nljmax; ++nlj1)
    {
        const int a = me2j_map[nlj1];
        const auto &oa = oslo_orbits[a];
        const int ea = 2 * oa.n + oa.l;
        const int ja = oa.j;
        if (ea > fEmax || ea > fE3max)
            break;
        // 只有第一个指标可以这样做，如果 `Emax < fEmax`或`E3max < fE3max`，后面的部分可以不用读了
        // 后边的指标只判断 `fEmax`和`fE3max`（循环范围本身限制了`fEmax`，所以仅需判断`fE3max`）
        // 后面的指标判断`E3max`是错误的，因为文件就是有`fE3max`这么多内容，跳过去了就不对了
        if (ea > Emax || ea > E3max)
            break;
        for (int nlj2 = 0; nlj2 <= nlj1; ++nlj2)
        {
            const int b = me2j_map[nlj2];
            const auto &ob = oslo_orbits[b];
            const int eb = 2 * ob.n + ob.l;
            const int jb = ob.j;
            if ((ea + eb) > fE3max)
                break;
            const int Jab_min = std::abs(ja - jb) / 2;
            const int Jab_max = (ja + jb) / 2;
            for (int nlj3 = 0; nlj3 < nljmax; ++nlj3)
            {
                const int c = me2j_map[nlj3];
                const auto &oc = oslo_orbits[c];
                const int ec = 2 * oc.n + oc.l;
                const int jc = oc.j;
                if ((ea + eb + ec) > fE3max)
                    break;
                for (int nlj4 = 0; nlj4 <= nlj1; ++nlj4)
                {
                    const int d = me2j_map[nlj4];
                    const auto &od = oslo_orbits[d];
                    const int ed = 2 * od.n + od.l;
                    const int jd = od.j;
                    for (int nlj5 = 0; nlj5 <= nlj4; ++nlj5)
                    {
                        const int e = me2j_map[nlj5];
                        const auto &oe = oslo_orbits[e];
                        const int ee = 2 * oe.n + oe.l;
                        const int je = oe.j;
                        if ((ed + ee) > fE3max)
                            break;
                        const int Jde_min = std::abs(jd - je) / 2;
                        const int Jde_max = (jd + je) / 2;
                        const int J12_min = std::max(Jab_min, Jde_min);
                        const int J12_max = std::min(Jab_max, Jde_max);
                        for (int nlj6 = 0; nlj6 < nljmax; ++nlj6)
                        {
                            const int f = me2j_map[nlj6];
                            const auto &of = oslo_orbits[f];
                            const int ef = 2 * of.n + of.l;
                            const int jf = of.j;
                            if ((ed + ee + ef) > fE3max)
                                break;
                            if (oc.l != of.l || oc.j != of.j)
                                continue;
                            if (isodd(oa.l + ob.l + od.l + oe.l))
                                continue;
                            for (int J12 = J12_min; J12 <= J12_max; ++J12)
                            {
                                std::array<float, 5> value;
                                for (int _ = 0; _ < 5; ++_)
                                {
                                    fp >> value[_];
                                }
                                nread += 5;
                                bool goodstate = true;
                                for (int i = 0; i < 5; ++i)
                                {
                                    const auto [tab, tde, T] = T_cases[i];
                                    const float v = value[i];
                                    bool autozero = false;
                                    if ((a == b && (tab + J12) % 2 == 0) || (d == e && (tde + J12) % 2 == 0) ||
                                        (a == b && a == c && T == 3 && ja < 3) ||
                                        (d == e && d == f && T == 3 && jd < 3))
                                        autozero = true;

                                    if (autozero && (abs(v) > 1e-6 && eb <= Emax && ec <= Emax))
                                    {
                                        log_warn("NO2BME::read_me3j_no2b: v should be zero, but is ", v);
                                        goodstate = false;
                                    }
                                }
                                if (!goodstate || !fp.good())
                                {
                                    log_error_stop("NO2BME::read_me3j_no2b: somthing wrong");
                                }
                                if (ec > Emax || ef > Emax || (ea + eb + ec > E3max) || (ed + ee + ef > E3max))
                                    continue;
                                // 转换为 a <= b, d <= e, (a, b) <= (d, e)
                                int phase = 1;
                                int ra = a, rb = b, rc = c, rd = d, re = e, rf = f;
                                bool ab_swaped = false, de_swaped = false, cf_swaped = false;
                                if (ra > rb)
                                {
                                    ab_swaped = true;
                                    std::swap(ra, rb);
                                    phase *= iphase((ja + jb) / 2 - J12 + 1);
                                }
                                if (rd > re)
                                {
                                    de_swaped = true;
                                    std::swap(rd, re);
                                    phase *= iphase((jd + je) / 2 - J12 + 1);
                                }
                                if (std::make_tuple(ra, rb) > std::make_tuple(rd, re))
                                {
                                    cf_swaped = true;
                                    std::swap(ra, rd);
                                    std::swap(rb, re);
                                    std::swap(rc, rf);
                                    std::swap(ab_swaped, de_swaped);
                                }
                                const int iab = index2b[J12][ra * orbits.size() + rb];
                                const int ide = index2b[J12][rd * orbits.size() + re];
                                const int ic = index1b[rc];
                                const int _if = index1b[rf];
                                const uint32_t tag = pack_2b(iab, ide, ic, _if);
                                const int P12 = isodd(oa.l + ob.l);
                                const int j3 = oc.j;
                                const int p3 = isodd(oc.l);
                                const int ch2b_idx = TwoBodyStates::channel_index(P12, J12);
                                const int ch1b_idx = OneBodyStates::channel_index(p3, j3);
                                auto &mat = ch_no2b[(ch2b_idx * j1b_channel_size + ch1b_idx)];
                                auto it = std::lower_bound(mat.begin(), mat.end(), tag,
                                                           [](const MatEle_t &a, uint32_t b) { return a.tag < b; });
                                if (it == mat.end() || it->tag != tag)
                                {
                                    log_info(a, ",", b, ",", c, ",", d, ",", e, ",", f, ",", J12, ",", P12, ",", j3,
                                             ",", p3);
                                    log_info(iab, ",", ide, ",", ic, ",", _if, ",", tag);
                                    log_error_stop("NO2BME::read_me3j_no2b: tag not found");
                                }
                                if (cf_swaped)
                                    std::swap(value[1], value[2]);
                                for (int i = 0; i < 5; ++i)
                                {
                                    int t_phase = phase;
                                    auto [tab, tde, T] = T_cases[i];
                                    if (ab_swaped)
                                        t_phase *= iphase(1 + tab);
                                    if (de_swaped)
                                        t_phase *= iphase(1 + tde);
                                    it->value[i] = value[i] * t_phase;
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    log_info("read me3j-no2b: ", nread * sizeof(float) / 1024.0 / 1024.0, " MB");
    compute_no1b();
}

void NO2BME::read_me3j_no2b(const std::string &fname, int fEmax, int fE3max)
{
    auto ext = std::filesystem::path(fname).extension();
    if (ext == ".gz")
    {
        std::ifstream fp(fname, std::ios::in | std::ios::binary);
        if (!fp)
        {
            log_error_stop("failed to open file: ", fname);
        }
        boost::iostreams::filtering_istream zipstream;
        zipstream.push(boost::iostreams::gzip_decompressor());
        zipstream.push(fp);
        read_me3j_no2b_from_stream(zipstream, fEmax, fE3max);
    }
    else
    {
        if (ext != ".me3j")
        {
            log_warn("Assuming ", fname, " is a me3j-no2b txt file");
        }
        std::ifstream fp(fname);
        if (!fp)
        {
            log_error_stop("failed to open file: ", fname);
        }
        read_me3j_no2b_from_stream(fp, fEmax, fE3max);
    }
}

void NO2BME::compute_no1b()
{
#pragma omp parallel for schedule(dynamic)
    for (std::size_t idx = 0; idx < ch1b_grid.size(); ++idx)
    {
        const auto [iad, ibe, icf] = ch1b_grid[idx];
        const auto &chad = one_body_states.channels[iad];
        const auto &chbe = one_body_states.channels[ibe];
        const auto &chcf = one_body_states.channels[icf];
        const int ja = chad.j;
        const int jb = chbe.j;
        const int j12min = std::abs(ja - jb) / 2;
        const int j12max = (ja + jb) / 2;
        const int P12 = isodd(chad.parity + chbe.parity);
        const int p3 = chcf.parity;
        const int j3 = chcf.j;
        const int no1b_idx = (iad * j1b_channel_size + ibe) * j1b_channel_size + icf;
        auto &mat = ch_no1b[no1b_idx];
        for (auto &ele : mat)
        {
            int ia, ib, ic, id, ie, _if;
            unpack_1b(ele.tag, ia, ib, ic, id, ie, _if);
            const int a = chad[ia];
            const int b = chbe[ib];
            const int c = chcf[ic];
            const int d = chad[id];
            const int e = chbe[ie];
            const int f = chcf[_if];
            std::array<double, 5> value{0, 0, 0, 0, 0};
            for (int j12 = j12min; j12 <= j12max; ++j12)
            {
                int ra = a, rb = b, rc = c, rd = d, re = e, rf = f;
                int phase = 1;
                bool ab_swaped = false, de_swaped = false;
                if (ra > rb)
                {
                    ab_swaped = true;
                    std::swap(ra, rb);
                    phase *= iphase((ja + jb) / 2 - j12 + 1);
                }
                if (rd > re)
                {
                    de_swaped = true;
                    std::swap(rd, re);
                    phase *= iphase((ja + jb) / 2 - j12 + 1);
                }
                if (std::make_tuple(ra, rb) > std::make_tuple(rd, re))
                {
                    std::swap(ra, rd);
                    std::swap(rb, re);
                    std::swap(rc, rf);
                    std::swap(ab_swaped, de_swaped);
                }
                const int iab = index2b[j12][ra * orbits.size() + rb];
                const int ide = index2b[j12][rd * orbits.size() + re];
                const int ic = index1b[rc];
                const int _if = index1b[rf];
                uint32_t tag = pack_2b(iab, ide, ic, _if);
                const int ch2b_idx = TwoBodyStates::channel_index(P12, j12);
                const int ch1b_idx = OneBodyStates::channel_index(p3, j3);
                const auto &mat2b = ch_no2b[(ch2b_idx * j1b_channel_size + ch1b_idx)];
                auto it2b = std::lower_bound(mat2b.cbegin(), mat2b.cend(), tag,
                                             [](const MatEle_t &a, uint32_t b) { return a.tag < b; });
                if (it2b == mat2b.cend() || it2b->tag != tag)
                {
                    log_info(orbit_name(orbits[a]), ",", orbit_name(orbits[b]), ",", orbit_name(orbits[c]), ",",
                             orbit_name(orbits[d]), ",", orbit_name(orbits[e]), ",", orbit_name(orbits[f]));
                    log_info(a, ",", b, ",", c, ",", d, ",", e, ",", f, ",", j12, ",", P12, ",", j3, ",", p3);
                    log_info(iab, ",", ide, ",", ic, ",", _if, ",", tag);
                    log_error_stop("NO2BME::compute_no1b: tag not found");
                }
                const auto &value2b = it2b->value;
                for (int i = 0; i < 5; ++i)
                {
                    const auto [tab, tde, T] = T_cases[i];
                    int t_phase = phase;
                    if (ab_swaped)
                        t_phase *= iphase(1 + tab);
                    if (de_swaped)
                        t_phase *= iphase(1 + tde);
                    value[i] += value2b[i] * t_phase;
                }
            }
            for (int i = 0; i < 5; ++i)
            {
                ele.value[i] = value[i];
            }
        }
    }
}

void NO2BME::read_boost(const std::string &fname, int fEmax, int fE3max)
{
#ifndef GHF_THREEBODY
    log_error_stop("GHF_THREEBODY is not defined, can not read boost file");
#else
    ghf::Serial_Multi_SL ser_mul;
    ghf::Multi_Pack pack;
    ser_mul.load(pack, fname);
    log_info("finish loading multi pack: ", fname);
    pack.E_max = E3max;
    ghf::ThreeBodyME tbme(pack.SP, pack.TP, pack.vec_S, pack.vec_flag_S, pack.E_max);
#pragma omp parallel for schedule(dynamic)
    for (std::size_t idx = 0; idx < ch1b_grid.size(); ++idx)
    {
        const auto [iad, ibe, icf] = ch1b_grid[idx];
        const auto &chad = one_body_states.channels[iad];
        const auto &chbe = one_body_states.channels[ibe];
        const auto &chcf = one_body_states.channels[icf];
        const int ja = chad.j;
        const int jb = chbe.j;
        const int j12min = std::abs(ja - jb) / 2;
        const int j12max = (ja + jb) / 2;
        const int j3 = chcf.j;
        const int no1b_idx = (iad * j1b_channel_size + ibe) * j1b_channel_size + icf;
        auto &mat = ch_no1b[no1b_idx];
        for (auto &ele : mat)
        {
            int ia, ib, ic, id, ie, _if;
            unpack_1b(ele.tag, ia, ib, ic, id, ie, _if);
            const int a = 2 * chad[ia];
            const int b = 2 * chbe[ib];
            const int c = 2 * chcf[ic];
            const int d = 2 * chad[id];
            const int e = 2 * chbe[ie];
            const int f = 2 * chcf[_if];
            std::array<double, 5> value{0, 0, 0, 0, 0};
            for (int j12 = j12min; j12 <= j12max; ++j12)
            {
                const int Jmin = std::abs(2 * j12 - j3);
                const int Jmax = 2 * j12 + j3;
                for (int J = Jmin; J <= Jmax; J += 2)
                {
                    for (int i = 0; i < 5; ++i)
                    {
                        const auto [tab, tde, T] = T_cases[i];
                        double v = tbme.AccessME(J, 2 * j12, 2 * j12, T, 2 * tab, 2 * tde, a, b, c, d, e, f);
                        value[i] += (J + 1) * v;
                    }
                }
            }
            for (int i = 0; i < 5; ++i)
            {
                ele.value[i] = value[i];
            }
        }
    }

    if (only1b)
        return;

#pragma omp parallel for schedule(dynamic)
    for (std::size_t idx = 0; idx < ch2b_grid.size(); ++idx)
    {
        const auto [ch2b_idx, ch1b_idx] = ch2b_grid[idx];
        const auto &ch2b = two_body_states.channels[ch2b_idx];
        const auto &ch1b = one_body_states.channels[ch1b_idx];
        const int J12 = ch2b.J;
        const int j3 = ch1b.j;
        const int Jmin = std::abs(2 * J12 - j3);
        const int Jmax = 2 * J12 + j3;
        auto &mat = ch_no2b[ch2b_idx * j1b_channel_size + ch1b_idx];
        for (auto &ele : mat)
        {
            int iab, ide, ic, _if;
            unpack_2b(ele.tag, iab, ide, ic, _if);
            const auto [ta, tb] = ch2b[iab];
            const auto [td, te] = ch2b[ide];
            const int a = 2 * ta;
            const int b = 2 * tb;
            const int c = 2 * ch1b[ic];
            const int d = 2 * td;
            const int e = 2 * te;
            const int f = 2 * ch1b[_if];
            std::array<double, 5> value{0, 0, 0, 0, 0};
            for (int J = Jmin; J <= Jmax; J += 2)
            {
                for (int i = 0; i < 5; ++i)
                {
                    const auto [tab, tde, T] = T_cases[i];
                    value[i] += (J + 1) * tbme.AccessME(J, 2 * J12, 2 * J12, T, 2 * tab, 2 * tde, a, b, c, d, e, f);
                }
            }
            for (int i = 0; i < 5; ++i)
            {
                ele.value[i] = value[i];
            }
        }
    }
#endif
}

void NO2BME::read_me3j(const std::string &fname, int fEmax, int fE3max)
{
#ifndef ME3J_THREEBODY
    log_error_stop("ME3J_THREEBODY is not defined, can not read me3j file");
#else
    const int Emax = jbasis.max_2n_l();
    // 保证IMSRG读取三体力程序的单粒子轨道数目是足够的
    fEmax = std::max(fEmax, Emax);
    auto tbme = me3j::read_me3j(fname, fEmax, fE3max, jbasis.get_hbar_omega());
#pragma omp parallel for schedule(dynamic)
    for (std::size_t idx = 0; idx < ch1b_grid.size(); ++idx)
    {
        const auto [iad, ibe, icf] = ch1b_grid[idx];
        const auto &chad = one_body_states.channels[iad];
        const auto &chbe = one_body_states.channels[ibe];
        const auto &chcf = one_body_states.channels[icf];
        const int ja = chad.j;
        const int jb = chbe.j;
        const int j12min = std::abs(ja - jb) / 2;
        const int j12max = (ja + jb) / 2;
        const int j3 = chcf.j;
        const int no1b_idx = (iad * j1b_channel_size + ibe) * j1b_channel_size + icf;
        auto &mat = ch_no1b[no1b_idx];
        for (auto &ele : mat)
        {
            int ia, ib, ic, id, ie, _if;
            unpack_1b(ele.tag, ia, ib, ic, id, ie, _if);
            const int a = 2 * chad[ia];
            const int b = 2 * chbe[ib];
            const int c = 2 * chcf[ic];
            const int d = 2 * chad[id];
            const int e = 2 * chbe[ie];
            const int f = 2 * chcf[_if];
            std::array<double, 5> value{0, 0, 0, 0, 0};
            for (int j12 = j12min; j12 <= j12max; ++j12)
            {
                const int Jmin = std::abs(2 * j12 - j3);
                const int Jmax = 2 * j12 + j3;
                for (int J = Jmin; J <= Jmax; J += 2)
                {
                    for (int i = 0; i < 5; ++i)
                    {
                        const auto [tab, tde, T] = T_cases[i];
                        value[i] += (J + 1) * tbme.GetME(j12, j12, J, tab, tde, T, a, b, c, d, e, f);
                    }
                }
            }
            for (int i = 0; i < 5; ++i)
            {
                ele.value[i] = value[i];
            }
        }
    }

    if (only1b)
        return;

#pragma omp parallel for schedule(dynamic)
    for (std::size_t idx = 0; idx < ch2b_grid.size(); ++idx)
    {
        const auto [ch2b_idx, ch1b_idx] = ch2b_grid[idx];
        const auto &ch2b = two_body_states.channels[ch2b_idx];
        const auto &ch1b = one_body_states.channels[ch1b_idx];
        const int J12 = ch2b.J;
        const int j3 = ch1b.j;
        const int Jmin = std::abs(2 * J12 - j3);
        const int Jmax = 2 * J12 + j3;
        auto &mat = ch_no2b[ch2b_idx * j1b_channel_size + ch1b_idx];
        for (auto &ele : mat)
        {
            int iab, ide, ic, _if;
            unpack_2b(ele.tag, iab, ide, ic, _if);
            const auto [ta, tb] = ch2b[iab];
            const auto [td, te] = ch2b[ide];
            const int a = 2 * ta;
            const int b = 2 * tb;
            const int c = 2 * ch1b[ic];
            const int d = 2 * td;
            const int e = 2 * te;
            const int f = 2 * ch1b[_if];
            std::array<double, 5> value{0, 0, 0, 0, 0};
            for (int J = Jmin; J <= Jmax; J += 2)
            {
                for (int i = 0; i < 5; ++i)
                {
                    const auto [tab, tde, T] = T_cases[i];
                    value[i] += (J + 1) * tbme.GetME(J12, J12, J, tab, tde, T, a, b, c, d, e, f);
                }
            }
            for (int i = 0; i < 5; ++i)
            {
                ele.value[i] = value[i];
            }
        }
    }
#endif
}

void NO2BME::truncate_from(const NO2BME &other)
{
    log_info("truncate from NO2BME(", other.jbasis.max_2n_l(), ",", other.E3max, ") to NO2BME(", jbasis.max_2n_l(), ",",
             E3max, ")");
    this->allocate();
#pragma omp parallel for schedule(dynamic)
    for (std::size_t idx = 0; idx < ch1b_grid.size(); ++idx)
    {
        const auto [iad, ibe, icf] = ch1b_grid[idx];
        const auto &chad = one_body_states.channels[iad];
        const auto &chbe = one_body_states.channels[ibe];
        const auto &chcf = one_body_states.channels[icf];
        const int no1b_idx = (iad * j1b_channel_size + ibe) * j1b_channel_size + icf;
        auto &mat = ch_no1b[no1b_idx];
        const int other_idx = (iad * other.j1b_channel_size + ibe) * other.j1b_channel_size + icf;
        const auto &other_mat = other.ch_no1b[other_idx];
        auto it = other_mat.cbegin();
        for (auto &ele : mat)
        {
            uint32_t tag = ele.tag;
            while (it != other_mat.cend() && it->tag < tag)
            {
                ++it;
            }
            if (it == other_mat.cend() || it->tag != tag)
            {
                log_error_stop("NO2BME::truncate_from: no1b tag not found");
            }
            ele.value = it->value;
        }
    }
    if (only1b)
        return;
#pragma omp parallel for schedule(dynamic)
    for (std::size_t idx = 0; idx < ch2b_grid.size(); ++idx)
    {
        const auto [ch2b_idx, ch1b_idx] = ch2b_grid[idx];
        const auto &ch2b = two_body_states.channels[ch2b_idx];
        const auto &ch1b = one_body_states.channels[ch1b_idx];
        const int J12 = ch2b.J;
        auto &mat = ch_no2b[ch2b_idx * j1b_channel_size + ch1b_idx];
        const auto &other_mat = other.ch_no2b[ch2b_idx * other.j1b_channel_size + ch1b_idx];
        auto it = other_mat.cbegin();
        for (auto &ele : mat)
        {
            uint32_t tag = ele.tag;
            int iab, ide, ic, _if;
            unpack_2b(tag, iab, ide, ic, _if);
            const auto [a, b] = ch2b[iab];
            const auto [d, e] = ch2b[ide];
            const int o_iab = other.index2b[J12][a * other.orbits.size() + b];
            const int o_ide = other.index2b[J12][d * other.orbits.size() + e];
            const uint32_t o_tag = pack_2b(o_iab, o_ide, ic, _if);
            while (it != other_mat.cend() && it->tag < o_tag)
            {
                ++it;
            }
            if (it == other_mat.cend() || it->tag != o_tag)
            {
                log_error_stop("NO2BME::truncate_from: no2b tag not found");
            }
            ele.value = it->value;
        }
    }
}

} // end namespace nucleus