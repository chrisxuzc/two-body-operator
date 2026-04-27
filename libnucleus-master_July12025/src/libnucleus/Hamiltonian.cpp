#include "Hamiltonian.hpp"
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
#include <filesystem>
#include <fstream>

namespace nucleus
{

constexpr const char *minipack_header = "minipack";
constexpr const char *oslopack_header = "oslopack";
constexpr const char *rdump_header = "rhamdump";
constexpr const char *pack3b_header = "packno2b";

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

void Hamiltonian::allocate_j2b(bool has_onebody)
{
    if (jbasis.empty())
    {
        log_warn("jbasis is empty, skip allocate_j2b");
        return;
    }
    if (has_onebody)
    {
        ch_j1b_vmat.resize(jbasis.j1b_channel_number());
        for (int ch_idx = 0; ch_idx < jbasis.j1b_channel_number(); ++ch_idx)
        {
            const auto &ch = jbasis.j1b_channel(ch_idx);
            const auto N = ch.size();
            ch_j1b_vmat[ch_idx] = Eigen::MatrixXd::Zero(N, N);
        }
    }
    ch_j2b_vmat.resize(jbasis.j2b_channel_number());
    for (int index = 0; index < jbasis.j2b_channel_number(); ++index)
    {
        const auto &ch = jbasis.j2b_channel(index);
        const auto N = ch.size();
        ch_j2b_vmat[index] = Eigen::MatrixXd::Zero(N, N);
    }
}

void Hamiltonian::setup(InteractionReader &reader)
{
    jbasis = reader.get_basis();
    wigner_init(jbasis.max_j(), "Jmax", 9);
    core = reader.get_core();
    zero_body = reader.zero_body();

    allocate_j2b(reader.has_onebody());

    if (reader.has_onebody())
    {
        while (!reader.eof1b())
        {
            auto item = reader.nextV1b();
            if (!check_symmetry_1b_jptz(jbasis.orbit(item.a), jbasis.orbit(item.b)))
            {
                if (item.v != 0.)
                    log_warn("1b interaction is not JPTz symmetric: ", item.a, ",", item.b, ",", item.v);
            }
            auto [index, bra, ket] = jbasis.h1b_index(item.a, item.b);
            ch_j1b_vmat[index](bra, ket) = item.v;
            ch_j1b_vmat[index](ket, bra) = item.v;
        }
    }

    while (!reader.eof2b())
    {
        auto item = reader.nextV2b();
        int a = item.a;
        int b = item.b;
        int c = item.c;
        int d = item.d;
        int J = item.J;
        int phase = 1;
        if (a > b)
        {
            int ja = jbasis.orbit(a).j;
            int jb = jbasis.orbit(b).j;
            phase *= iphase((ja + jb) / 2 - J + 1);
            std::swap(a, b);
        }
        if (c > d)
        {
            int jc = jbasis.orbit(c).j;
            int jd = jbasis.orbit(d).j;
            phase *= iphase((jc + jd) / 2 - J + 1);
            std::swap(c, d);
        }
        if (std::make_tuple(a, b) > std::make_tuple(c, d))
        {
            std::swap(a, c);
            std::swap(b, d);
        }
        auto [index, bra, ket] = jbasis.jvmat_index(a, b, c, d, J);
        // 这里确实存了部分的冗余，硬要压缩，自己搞三角形索引也不是不可以
        // 两倍的冗余通常还是可以接受的
        ch_j2b_vmat[index](bra, ket) = phase * item.v;
        ch_j2b_vmat[index](ket, bra) = phase * item.v;
    }
    log_info("finished setup Hamiltonian");
}

void Hamiltonian::truncate(const int Emax)
{
    const int old_Emax = jbasis.max_2n_l();
    if (Emax == old_Emax)
        return;
    if (Emax > old_Emax)
        log_error_stop("Hamiltonian::truncate Emax > old_Emax");
    JBasisSet new_jbasis = jbasis.truncated(Emax);
    if (!ch_j1b_vmat.empty())
    {
#pragma omp parallel for schedule(dynamic)
        for (int ch_idx = 0; ch_idx < new_jbasis.j1b_channel_number(); ++ch_idx)
        {
            const auto &new_ch = new_jbasis.j1b_channel(ch_idx);
            const auto &ch = jbasis.j1b_channel(ch_idx);
            const auto new_N = new_ch.size();
            // 单体直接 block 是可行的
            Eigen::MatrixXd new_vmat = ch_j1b_vmat[ch_idx].block(0, 0, new_N, new_N);
            ch_j1b_vmat[ch_idx] = new_vmat;
        }
    }
#pragma omp parallel for schedule(dynamic)
    for (int ch_idx = 0; ch_idx < new_jbasis.j2b_channel_number(); ++ch_idx)
    {
        const auto &new_ch = new_jbasis.j2b_channel(ch_idx);
        const auto new_N = new_ch.size();
        const int J = new_ch.J;
        Eigen::MatrixXd new_vmat = Eigen::MatrixXd::Zero(new_N, new_N);
        for (int ab_idx = 0; ab_idx < new_N; ++ab_idx)
        {
            const auto [a, b] = new_ch[ab_idx];
            for (int cd_idx = ab_idx; cd_idx < new_N; ++cd_idx)
            {
                const auto [c, d] = new_ch[cd_idx];
                // 得益于谐振子基的轨道顺序总是一致的，两边的指标也是一样的
                new_vmat(ab_idx, cd_idx) = find_j2b_vmat(a, b, c, d, J);
                new_vmat(cd_idx, ab_idx) = new_vmat(ab_idx, cd_idx);
            }
        }
        ch_j2b_vmat[ch_idx] = new_vmat;
    }
    jbasis = new_jbasis;
}

void Hamiltonian::read_me2j(const std::string &fname, const double hw, const int Emax)
{
    HarmonicOscillator ho(hw);
    jbasis = ho.make_ho_basis(Emax, "Oslo");
    wigner_init(jbasis.max_j(), "Jmax", 9);
    core = Isotope(0, 0);
    zero_body = 0.;
    allocate_j2b(false);

    std::vector<int> me2j_orbits;
    for (int e = 0; e <= Emax; ++e)
    {
        for (int l = e & 0x01; l <= e; l += 2)
        {
            const int n = (e - l) / 2;
            for (int j : {2 * l - 1, 2 * l + 1})
            {
                if (j < 0)
                    continue;
                Orbit ob;
                ob.n = n;
                ob.l = l;
                ob.j = j;
                ob.tz = -1;
                const int idx = find_j_orbit(jbasis.get_orbits(), ob);
                if (idx < 0)
                {
                    log_error_stop("can't find orbit: ", orbit_tz_name(ob));
                }
                me2j_orbits.push_back(idx);
            }
        }
    }
    auto read = [this, &me2j_orbits](std::istream &is)
    {
        skip_lines(is, 1);
        for (int aidx = 0; aidx < me2j_orbits.size(); ++aidx)
        {
            const int a = me2j_orbits[aidx];
            const auto &oa = jbasis.orbit(a);
            for (int bidx = 0; bidx <= aidx; ++bidx)
            {
                const int b = me2j_orbits[bidx];
                const auto &ob = jbasis.orbit(b);
                const int Parity = isodd(oa.l + ob.l);
                const double normab = jbasis.norm(a, b);
                for (int cidx = 0; cidx <= aidx; ++cidx)
                {
                    const int c = me2j_orbits[cidx];
                    const auto &oc = jbasis.orbit(c);
                    for (int didx = 0; didx <= (cidx == aidx ? bidx : cidx); ++didx)
                    {
                        const int d = me2j_orbits[didx];
                        const auto &od = jbasis.orbit(d);
                        if (isodd(oc.l + od.l) != Parity)
                            continue;
                        const double normcd = jbasis.norm(c, d);
                        const double norm = normab * normcd;
                        const int jmin = std::max(std::abs(oa.j - ob.j), std::abs(oc.j - od.j)) / 2;
                        const int jmax = std::min(oa.j + ob.j, oc.j + od.j) / 2;
                        for (int J = jmin; J <= jmax; ++J)
                        {
                            double v00, vnn, v10, vpp;
                            is >> v00 >> vnn >> v10 >> vpp;
                            set_jvmat(a, b, c, d, J, norm * vpp);
                            set_jvmat(a + 1, b + 1, c + 1, d + 1, J, norm * vnn);
                            set_jvmat(a, b + 1, c, d + 1, J, 0.5 * (v10 + v00));
                            set_jvmat(a, b + 1, c + 1, d, J, 0.5 * (v10 - v00));
                            set_jvmat(a + 1, b, c, d + 1, J, 0.5 * (v10 - v00));
                            set_jvmat(a + 1, b, c + 1, d, J, 0.5 * (v10 + v00));
                        }
                    }
                }
            }
        }
    };
    auto ext = std::filesystem::path(fname).extension();
    if (ext == ".gz")
    {
        std::ifstream fp(fname, std::ios::in | std::ios::binary);
        if (!fp.is_open())
            log_error_stop("failed to open file: ", fname);
        boost::iostreams::filtering_istream zipstream;
        zipstream.push(boost::iostreams::gzip_decompressor());
        zipstream.push(fp);
        read(zipstream);
    }
    else
    {
        if (ext != ".me2j")
            log_warn("Assuming ", fname, " is a me2j file");
        std::ifstream fp(fname);
        if (!fp.is_open())
            log_error_stop("failed to open file: ", fname);
        read(fp);
    }
}

void Hamiltonian::read_minipack(const std::string &fname, const int A, double beta)
{
    std::ifstream fp(fname, std::ios::binary);
    if (!fp.is_open())
    {
        log_error_stop("failed to open interaction file: ", fname);
    }
    check_header(fp, minipack_header);
    double hbar_omega;
    int Emax, tbme_number;
    fp.read(reinterpret_cast<char *>(&hbar_omega), sizeof(double));
    fp.read(reinterpret_cast<char *>(&Emax), sizeof(int));
    fp.read(reinterpret_cast<char *>(&tbme_number), sizeof(int));
    HarmonicOscillator ho(hbar_omega);
    jbasis = ho.make_ho_basis(Emax, "Oslo");
    wigner_init(jbasis.max_j(), "Jmax", 9);
    core = Isotope(0, 0);
    zero_body = -1.5 * beta * hbar_omega;
    allocate_j2b(true);
    for (int a = 0; a < jbasis.orbit_number(); ++a)
    {
        Orbit &ob = const_cast<Orbit &>(jbasis.orbit(a));
        ob.energy = (1. + (beta - 1.) / A) * ob.energy;
    }
    // 计算单体部分
    for (int ch_idx = 0; ch_idx < jbasis.j1b_channel_number(); ++ch_idx)
    {
        const auto &ch = jbasis.j1b_channel(ch_idx);
        if (ch.empty())
            continue;
        const auto ch_size = ch.size();
        for (int bra = 0; bra < ch_size; ++bra)
        {
            const int a = ch[bra];
            for (int ket = bra; ket < ch_size; ++ket)
            {
                const int b = ch[ket];
                const int na = jbasis.orbit(a).n;
                const int nb = jbasis.orbit(b).n;
                const int la = jbasis.orbit(a).l; // lb = la
                const double t = hbar_omega * ho.numEk(na, nb, la);
                const double u = hbar_omega * ho.numVho(na, nb, la);
                const double h = (1. - (1. - beta) / A) * t + beta / A * u;
                ch_j1b_vmat[ch_idx](bra, ket) = h;
                ch_j1b_vmat[ch_idx](ket, bra) = h;
            }
        }
    }
    for (int Tz : {-2, 0, 2})
    {
        for (int P : {0, 1})
        {
            for (int J = 0; J <= jbasis.max_j(); ++J)
            {
                const int ch_idx = TwoBodyStates_J::channel_index(P, Tz, J);
                const auto &ch = jbasis.j2b_channel(ch_idx);
                if (ch.empty())
                    continue;
                const int ch_size = ch.size();
                for (int ab_idx = 0; ab_idx < ch_size; ++ab_idx)
                {
                    const auto [a, b] = ch[ab_idx];
                    const Orbit &oba = jbasis.orbit(a);
                    const Orbit &obb = jbasis.orbit(b);
                    for (int cd_idx = ab_idx; cd_idx < ch_size; ++cd_idx)
                    {
                        const auto [c, d] = ch[cd_idx];
                        const Orbit &obc = jbasis.orbit(c);
                        const Orbit &obd = jbasis.orbit(d);
                        float v = 0, hcom = 0, pipj = 0;
                        fp.read(reinterpret_cast<char *>(&v), sizeof(float));
                        if (!ho.k1k2_is_zero(oba, obb, obc, obd))
                        {
                            fp.read(reinterpret_cast<char *>(&hcom), sizeof(float));
                            fp.read(reinterpret_cast<char *>(&pipj), sizeof(float));
                        }
                        const double dv = v + (hbar_omega / A) * (beta * hcom - pipj);
                        ch_j2b_vmat[ch_idx](ab_idx, cd_idx) = dv;
                        ch_j2b_vmat[ch_idx](cd_idx, ab_idx) = dv;
                    }
                }
            }
        }
    }
}

void Hamiltonian::read_no2b(int E3max, bool only1b, const std::string &fmt, const std::string &fname, int fEmax,
                            int fE3max)
{
    if (fmt == "none")
        return;
    no2bme = std::make_unique<NO2BME>(jbasis, E3max, only1b);
    no2bme->from_file(fmt, fname, fEmax, fE3max);
}

void Hamiltonian::add_Trel(const int A, const double beta)
{
    if (ch_j2b_vmat.empty())
    {
        log_warn("add_Trel must called after setup, skiped");
        return;
    }
    const double hbar_omega = jbasis.get_hbar_omega();
    zero_body = -1.5 * beta * hbar_omega;
    HarmonicOscillator ho(hbar_omega);
    ho.prepare_moshinsky(jbasis.max_2n_l());
    for (int a = 0; a < jbasis.orbit_number(); ++a)
    {
        Orbit &ob = jbasis.orbit(a);
        const int e = 2 * ob.n + ob.l;
        ob.energy = (1. + (beta - 1.) / A) * (e + 1.5) * hbar_omega;
        ob.ienergy = 0.;
    }
    ch_j1b_vmat.resize(jbasis.j1b_channel_number());
    for (int ch_idx = 0; ch_idx < jbasis.j1b_channel_number(); ++ch_idx)
    {
        const auto &ch = jbasis.j1b_channel(ch_idx);
        const auto N = ch.size();
        ch_j1b_vmat[ch_idx] = Eigen::MatrixXd::Zero(N, N);
        for (int bra = 0; bra < N; ++bra)
        {
            const int a = ch[bra];
            const auto &oa = jbasis.orbit(a);
            for (int ket = bra; ket < N; ++ket)
            {
                const int b = ch[ket];
                const auto &ob = jbasis.orbit(b);
                const double t = hbar_omega * ho.numEk(oa.n, ob.n, oa.l);
                const double u = hbar_omega * ho.numVho(oa.n, ob.n, oa.l);
                const double v = (1. - (1. - beta) / A) * t + beta / A * u;
                ch_j1b_vmat[ch_idx](bra, ket) = v;
                ch_j1b_vmat[ch_idx](ket, bra) = v;
            }
        }
    }
#pragma omp parallel for schedule(dynamic)
    for (int ch_idx = 0; ch_idx < jbasis.j2b_channel_number(); ++ch_idx)
    {
        const auto &ch = jbasis.j2b_channel(ch_idx);
        if (ch.empty())
            continue;
        const auto N = ch.size();
        log_info("add Trel to channel: ", ch.Tz, ",", ch.Parity, ",", ch.J);
        for (int ab_idx = 0; ab_idx < N; ++ab_idx)
        {
            const auto [a, b] = ch[ab_idx];
            const auto &oa = jbasis.orbit(a);
            const auto &ob = jbasis.orbit(b);
            for (int cd_idx = ab_idx; cd_idx < N; ++cd_idx)
            {
                const auto [c, d] = ch[cd_idx];
                const double norm = jbasis.norm(a, b) * jbasis.norm(c, d);
                const auto &oc = jbasis.orbit(c);
                const auto &od = jbasis.orbit(d);
                auto [hcom, rirj, pipj] = ho.num_Oslo(oa, ob, oc, od, ch.J);
                if (hcom == 0 && rirj == 0 && pipj == 0)
                    continue;
                hcom = hcom * norm;
                rirj = rirj * norm;
                pipj = pipj * norm;
                double v = ch_j2b_vmat[ch_idx](ab_idx, cd_idx);
                v = v + hbar_omega / A * (beta * hcom - pipj);
                ch_j2b_vmat[ch_idx](ab_idx, cd_idx) = v;
                ch_j2b_vmat[ch_idx](cd_idx, ab_idx) = v;
            }
        }
    }
}

void Hamiltonian::add_empirical_Hcom(const int vA, double beta)
{
    if (ch_j2b_vmat.empty())
    {
        log_error_stop("add_empirical_Hcom must called after setup");
    }
    const int A = vA + core.getA();
    HarmonicOscillator ho(jbasis.get_hbar_omega());
    ho.set_empirical_hw(A);
    const double hbar_omega = ho.get_hw();
    ho.prepare_moshinsky(jbasis.max_2n_l());

    zero_body = -1.5 * beta * hbar_omega;
    for (int a = 0; a < jbasis.orbit_number(); ++a)
    {
        Orbit &ob = jbasis.orbit(a);
        const int e = 2 * ob.n + ob.l;
        ob.energy += (beta / A) * (e + 1.5) * hbar_omega;
    }
    if (has_onebody())
    {
        for (int ch_idx = 0; ch_idx < jbasis.j1b_channel_number(); ++ch_idx)
        {
            const auto &ch = jbasis.j1b_channel(ch_idx);
            if (ch.empty())
                continue;
            const auto N = ch.size();
            for (int ia = 0; ia < N; ++ia)
            {
                const auto &oa = jbasis.orbit(ch[ia]);
                const int e = 2 * oa.n + oa.l;
                ch_j1b_vmat[ch_idx](ia, ia) += (beta / A) * (e + 1.5) * hbar_omega;
            }
        }
    }
#pragma omp parallel for schedule(dynamic)
    for (int ch_idx = 0; ch_idx < jbasis.j2b_channel_number(); ++ch_idx)
    {
        const auto &ch = jbasis.j2b_channel(ch_idx);
        if (ch.empty())
            continue;
        const auto N = ch.size();
        for (int ab_idx = 0; ab_idx < N; ++ab_idx)
        {
            const auto [a, b] = ch[ab_idx];
            const auto &oa = jbasis.orbit(a);
            const auto &ob = jbasis.orbit(b);
            for (int cd_idx = ab_idx; cd_idx < N; ++cd_idx)
            {
                const auto [c, d] = ch[cd_idx];
                const double norm = jbasis.norm(a, b) * jbasis.norm(c, d);
                const auto &oc = jbasis.orbit(c);
                const auto &od = jbasis.orbit(d);
                auto [pipj, rirj] = ho.num_k1k2_r1r2(oa, ob, oc, od, ch.J);
                if (rirj == 0 && pipj == 0)
                    continue;
                rirj = rirj * norm;
                pipj = pipj * norm;
                double v = ch_j2b_vmat[ch_idx](ab_idx, cd_idx);
                v = v + (beta / A) * (rirj + pipj) * hbar_omega;
                ch_j2b_vmat[ch_idx](ab_idx, cd_idx) = v;
                ch_j2b_vmat[ch_idx](cd_idx, ab_idx) = v;
            }
        }
    }
}

void Hamiltonian::write_me2j(const std::string &fname) const
{
    std::FILE *fp = std::fopen(fname.c_str(), "w");
    if (fp == nullptr)
        log_error_stop("failed to open file: ", fname);
    std::fprintf(fp, "NN int. calculated by libnucleus@0.382 :\n");
    const int Emax = jbasis.max_2n_l();
    std::vector<int> me2j_orbits;
    for (int e = 0; e <= Emax; ++e)
    {
        for (int l = e & 0x01; l <= e; l += 2)
        {
            const int n = (e - l) / 2;
            for (int j : {2 * l - 1, 2 * l + 1})
            {
                if (j < 0)
                    continue;
                Orbit ob;
                ob.n = n;
                ob.l = l;
                ob.j = j;
                ob.tz = -1;
                const int idx = find_j_orbit(jbasis.get_orbits(), ob);
                if (idx < 0)
                {
                    log_error_stop("can't find orbit: ", orbit_tz_name(ob));
                }
                me2j_orbits.push_back(idx);
            }
        }
    }
    int count = 0;
    for (int aidx = 0; aidx < me2j_orbits.size(); ++aidx)
    {
        const int a = me2j_orbits[aidx];
        const auto &oa = jbasis.orbit(a);
        for (int bidx = 0; bidx <= aidx; ++bidx)
        {
            const int b = me2j_orbits[bidx];
            const auto &ob = jbasis.orbit(b);
            const int Parity = isodd(oa.l + ob.l);
            const double normab = jbasis.norm(a, b);
            for (int cidx = 0; cidx <= aidx; ++cidx)
            {
                const int c = me2j_orbits[cidx];
                const auto &oc = jbasis.orbit(c);
                for (int didx = 0; didx <= (cidx == aidx ? bidx : cidx); ++didx)
                {
                    const int d = me2j_orbits[didx];
                    const auto &od = jbasis.orbit(d);
                    if (isodd(oc.l + od.l) != Parity)
                        continue;
                    const double normcd = jbasis.norm(c, d);
                    const double norm = normab * normcd;
                    const int jmin = std::max(std::abs(oa.j - ob.j), std::abs(oc.j - od.j)) / 2;
                    const int jmax = std::min(oa.j + ob.j, oc.j + od.j) / 2;
                    for (int J = jmin; J <= jmax; ++J)
                    {
                        const double vpp = get_jvmat(a, b, c, d, J) / norm;
                        const double vnn = get_jvmat(a + 1, b + 1, c + 1, d + 1, J) / norm;
                        const double vpnpn = get_jvmat(a, b + 1, c, d + 1, J);
                        const double vpnnp = get_jvmat(a, b + 1, c + 1, d, J);
                        const double v10 = vpnpn + vpnnp;
                        const double v00 = vpnpn - vpnnp;
                        std::fprintf(fp, "%16.8f", v00);
                        if ((++count) % 10 == 0)
                            std::fprintf(fp, "\n");
                        std::fprintf(fp, "%16.8f", vnn);
                        if ((++count) % 10 == 0)
                            std::fprintf(fp, "\n");
                        std::fprintf(fp, "%16.8f", v10);
                        if ((++count) % 10 == 0)
                            std::fprintf(fp, "\n");
                        std::fprintf(fp, "%16.8f", vpp);
                        if ((++count) % 10 == 0)
                            std::fprintf(fp, "\n");
                    }
                }
            }
        }
    }
    std::fprintf(fp, "\n");
    std::fclose(fp);
    log_info("finished writing to me2j file: ", fname);
}

Hamiltonian Hamiltonian::reroder_to(const std::vector<Orbit> &orbits) const
{
    if (orbits.size() != jbasis.orbit_number())
    {
        log_error_stop("Hamiltonian::reroder_to: orbits.size() != jbasis.orbit_number()");
    }
    std::vector<int> index_map(jbasis.orbit_number());
    for (int idx = 0; idx < orbits.size(); ++idx)
    {
        const auto &ob = orbits[idx];
        const int a = find_j_orbit(jbasis.get_orbits(), ob);
        if (a < 0)
        {
            log_error_stop("Hamiltonian::reroder_to: can't find orbit: ", orbit_tz_name(ob));
        }
        index_map[idx] = a;
    }
    {
        auto temp = index_map;
        std::sort(temp.begin(), temp.end());
        for (int idx = 0; idx < temp.size(); ++idx)
        {
            if (temp[idx] != idx)
            {
                log_error_stop("Hamiltonian::reroder_to: orbits not match");
            }
        }
    }
    Hamiltonian ham;
    ham.jbasis = JBasisSet(orbits, jbasis.get_hbar_omega());
    ham.core = core;
    ham.zero_body = zero_body;
    ham.allocate_j2b(has_onebody());
    if (has_onebody())
    {
        for (int ch_idx = 0; ch_idx < ham.jbasis.j1b_channel_number(); ++ch_idx)
        {
            const auto &ch = ham.jbasis.j1b_channel(ch_idx);
            if (ch.empty())
                continue;
            const auto N = ch.size();
            for (int bra = 0; bra < N; ++bra)
            {
                const int a = ch[bra];
                for (int ket = bra; ket < N; ++ket)
                {
                    const int b = ch[ket];
                    const int aidx = index_map[a];
                    const int bidx = index_map[b];
                    const double v = get_j1b(aidx, bidx);
                    ham.ch_j1b_vmat[ch_idx](bra, ket) = v;
                    ham.ch_j1b_vmat[ch_idx](ket, bra) = v;
                }
            }
        }
    }
    for (int ch_idx = 0; ch_idx < ham.jbasis.j2b_channel_number(); ++ch_idx)
    {
        const auto &ch = ham.jbasis.j2b_channel(ch_idx);
        if (ch.empty())
            continue;
        const auto N = ch.size();
        for (int ab_idx = 0; ab_idx < N; ++ab_idx)
        {
            const auto [a, b] = ch[ab_idx];
            for (int cd_idx = ab_idx; cd_idx < N; ++cd_idx)
            {
                const auto [c, d] = ch[cd_idx];
                const int aidx = index_map[a];
                const int bidx = index_map[b];
                const int cidx = index_map[c];
                const int didx = index_map[d];
                const double v = get_jvmat(aidx, bidx, cidx, didx, ch.J);
                ham.ch_j2b_vmat[ch_idx](ab_idx, cd_idx) = v;
                ham.ch_j2b_vmat[ch_idx](cd_idx, ab_idx) = v;
            }
        }
    }
    return ham;
}

void Hamiltonian::write_snt(const std::string &fname) const
{
    std::FILE *fp = std::fopen(fname.c_str(), "w");
    if (fp == nullptr)
        log_error_stop("failed to open file: ", fname);
    std::fprintf(fp, "! MBPT effective intearction\n");
    std::fprintf(fp, "! generated with code MBPT@0.382\n");
    std::fprintf(fp, "!\n");
    std::fprintf(fp, "! model space\n");
    auto [p_ob_num, n_ob_num] = jbasis.pn_orbit_number();
    std::fprintf(fp, "%4d%4d  %4d%4d\n", p_ob_num, n_ob_num, core.getZ(), core.getN());
    std::vector<int> index_map(jbasis.orbit_number());
    int p_idx = 0, n_idx = p_ob_num;
    for (int a = 0; a < jbasis.orbit_number(); ++a)
    {
        const Orbit &ob = jbasis.orbit(a);
        if (is_proton(ob))
        {
            ++p_idx;
            index_map[a] = p_idx;
            std::fprintf(fp, "%4d  %4d%4d%4d%4d  !%4d = %s\n", p_idx, ob.n, ob.l, ob.j, ob.tz, p_idx,
                         orbit_tz_name(ob).c_str());
        }
    }
    for (int a = 0; a < jbasis.orbit_number(); ++a)
    {
        const Orbit &ob = jbasis.orbit(a);
        if (is_neutron(ob))
        {
            ++n_idx;
            index_map[a] = n_idx;
            std::fprintf(fp, "%4d  %4d%4d%4d%4d  !%4d = %s\n", n_idx, ob.n, ob.l, ob.j, ob.tz, n_idx,
                         orbit_tz_name(ob).c_str());
        }
    }
    std::fprintf(fp, "! intearction\n");
    std::fprintf(fp, "! num, method=,  hbar_omega\n");
    std::fprintf(fp, "!  i  j    <i|H(1b)|j>\n");
    if (!has_onebody())
    {
        std::fprintf(fp, "%6ld%4d\n", jbasis.orbit_number(), 0);
        for (int a = 0; a < jbasis.orbit_number(); ++a)
        {
            double e = jbasis.orbit(a).energy;
            std::fprintf(fp, "%3d %3d%16.8f\n", index_map[a], index_map[a], e);
        }
    }
    else
    {
        std::fprintf(fp, "%6ld%4d\n", j1b_vmat_number(), 0);
        Eigen::MatrixXd h1 = Eigen::MatrixXd::Zero(jbasis.orbit_number(), jbasis.orbit_number());
        for (int channel_index = 0; channel_index < jbasis.j1b_channel_number(); ++channel_index)
        {
            const auto &ch = jbasis.j1b_channel(channel_index);
            if (ch.empty())
                continue;
            const int ch_size = ch.size();
            for (int a_idx = 0; a_idx < ch_size; ++a_idx)
            {
                int a = ch[a_idx];
                for (int c_idx = a_idx; c_idx < ch_size; ++c_idx)
                {
                    int c = ch[c_idx];
                    double v = ch_j1b_vmat[channel_index](a_idx, c_idx);
                    h1(a, c) = v;
                    h1(c, a) = v;
                }
            }
        }
        for (int a = 0; a < jbasis.orbit_number(); ++a)
        {
            double v = h1(a, a);
            std::fprintf(fp, "%3d %3d%16.8f\n", index_map[a], index_map[a], v);
        }
        for (int a = 0; a < jbasis.orbit_number(); ++a)
        {
            const auto &oa = jbasis.orbit(a);
            for (int c = a + 1; c < jbasis.orbit_number(); ++c)
            {
                const auto &oc = jbasis.orbit(c);
                if (!check_symmetry_1b_jptz(oa, oc))
                    continue;
                double v = h1(a, c);
                std::fprintf(fp, "%3d %3d%16.8f\n", index_map[a], index_map[c], v);
            }
        }
    }
    std::fprintf(fp, "! TBME\n");
    int TBME_number = j2b_vmat_number();
    std::fprintf(fp, "%11d%4d%4d%10.6f\n", TBME_number, 0, core.getA() + 2, 0.);
    for (int Tz : {-2, 0, 2})
    {
        for (int P : {0, 1})
        {
            for (int J = 0; J <= jbasis.max_j(); ++J)
            {
                const int channel_index = TwoBodyStates_J::channel_index(P, Tz, J);
                const auto &ch = jbasis.get_2b_channel(P, Tz, J);
                if (ch.empty())
                    continue;
                const int ch_size = ch.size();
                for (int ab_idx = 0; ab_idx < ch_size; ++ab_idx)
                {
                    auto [a, b] = ch[ab_idx];
                    a = index_map[a];
                    b = index_map[b];
                    for (int cd_idx = ab_idx; cd_idx < ch_size; ++cd_idx)
                    {
                        auto [c, d] = ch[cd_idx];
                        c = index_map[c];
                        d = index_map[d];
                        std::fprintf(fp, "%3d %3d %3d %3d %4d%18.8f\n", a, b, c, d, J,
                                     ch_j2b_vmat[channel_index](ab_idx, cd_idx));
                    }
                }
            }
        }
    }
    std::fclose(fp);
    log_info("finished writing to snt file: ", fname);
}

// xuzc start
void Hamiltonian::write_snt_m(const std::string &fname) const
{
    std::FILE *fp = std::fopen(fname.c_str(), "w");
    if (fp == nullptr)
        log_error_stop("failed to open file: ", fname);
    std::fprintf(fp, "! MBPT effective interaction in m-scheme\n");
    std::fprintf(fp, "! generated with code MBPT@0.382\n");
    std::fprintf(fp, "!\n");
    std::fprintf(fp, "! model space\n");

    auto [p_ob_num, n_ob_num] = mbasis.pn_orbit_number();
    std::fprintf(fp, "%4d%4d  %4d%4d\n", p_ob_num, n_ob_num, core.getZ(), core.getN());

    std::vector<int> index_map(mbasis.m_orbit_number());
    int p_idx = 0, n_idx = p_ob_num;
    for (int a = 0; a < mbasis.m_orbit_number(); ++a)
    {
        const Orbit &ob = mbasis.morbit(a);
        if (is_proton(ob))
        {
            ++p_idx;
            index_map[a] = p_idx;
            std::fprintf(fp, "%4d  %4d%4d%4d%4d  !%4d%4d%4d = %s\n", p_idx, ob.n, ob.l, ob.j, ob.tz, ob.index, ob.m, n_idx,
                         orbit_tz_name(ob).c_str());
        }
    }
    for (int a = 0; a < mbasis.m_orbit_number(); ++a)
    {
        const Orbit &ob = mbasis.morbit(a);
        if (is_neutron(ob))
        {
            ++n_idx;
            index_map[a] = n_idx;
            std::fprintf(fp, "%4d  %4d%4d%4d%4d  !%4d%4d%4d = %s\n", n_idx, ob.n, ob.l, ob.j, ob.tz, ob.index, ob.m, n_idx,
                         orbit_tz_name(ob).c_str());
        }
    }

    std::fprintf(fp, "! intearction\n");
    std::fprintf(fp, "! num, method=,  hbar_omega\n");
    std::fprintf(fp, "!  i  j    <i|H(1b)|j>\n");

    // 输出单体矩阵元
    if (!ch_m1b_vmat.empty())
    {
        std::fprintf(fp, "%6ld%4d\n", mbasis.m_orbit_number(), 0);
        for (int a = 0; a < mbasis.m_orbit_number(); ++a)
        {
            const auto &oa = mbasis.morbit(a);
            for (int c = 0; c < mbasis.m_orbit_number(); ++c)
            {
                const auto &oc = mbasis.morbit(c);
                if (a > c)
                    continue;
                double v = get_m1b(a, c);
                if (v == 0) continue;
                std::fprintf(fp, "%3d %3d%16.8f\n", index_map[a], index_map[c], v);
            }
        }
    }
    // for (int ch_idx = 0; ch_idx < mbasis.m1b_channel_number(); ++ch_idx)
    // {
    //     const auto &ch = mbasis.m1b_channel(ch_idx);
    //     const auto ch_size = ch.size();
        
    //     for (int ia = 0; ia < ch_size; ++ia)
    //     {
    //         const int a = ch[ia];
    //         const int a_jidx = mbasis.morbit(a).index;
    //         for (int ib = 0; ib < ch_size; ++ib)
    //         {
    //             const int b = ch[ib];
    //             const int b_jidx = mbasis.morbit(b).index;
    //             ch_m1b_vmat[ch_idx](ia, ib) = get_j1b(a_jidx, b_jidx);
    //         }
    //     }
    // }

    std::fprintf(fp, "! TBME in m-scheme\n");
    int TBME_number = 0;

    // 计算总矩阵元数量
    for (int ch_idx = 0; ch_idx < mbasis.m2b_channel_number(); ++ch_idx)
    {
        const auto &ch = mbasis.m2b_channel(ch_idx);
        TBME_number += ch.size() * ch.size();
    }

    std::fprintf(fp, "%11d%4d%4d%10.6f\n", TBME_number, 0, core.getA() + 2, 0.);

    // 输出双体矩阵元
    for (int ch_idx = 0; ch_idx < mbasis.m2b_channel_number(); ++ch_idx)
    {
        const auto &ch = mbasis.m2b_channel(ch_idx);
        if (ch.empty())
            continue;
        const int ch_size = ch.size();
        // const int J = ch.J; // J 代表总角动量投影
        for (int ab_idx = 0; ab_idx < ch_size; ++ab_idx)
        {
            auto [a, b] = ch[ab_idx];
            a = index_map[a];
            b = index_map[b];
            for (int cd_idx = 0; cd_idx < ch_size; ++cd_idx)
            {
                auto [c, d] = ch[cd_idx];
                c = index_map[c];
                d = index_map[d];
                double v = ch_m2b_vmat[ch_idx](ab_idx, cd_idx);
                std::fprintf(fp, "%3d %3d %3d %3d %18.8f\n", a, b, c, d, v);
            }
        }
    }

    std::fclose(fp);
    log_info("finished writing to snt_m file: ", fname);
}


// trans the proton hole neutron particle interaction into pp space interaction
// [1] (3.43)
// xuzc
void Hamiltonian::single_hole_to_PP(bool is_p)
{
    log_info("start change particle hole interaction to PP interaction");
    // setup H_helper
    Hamiltonian H_helper;
    H_helper.core = core;
    H_helper.jbasis = jbasis;
    H_helper.mbasis = mbasis;
    H_helper.ch_j1b_vmat = ch_j1b_vmat;
    H_helper.ch_j2b_vmat = ch_j2b_vmat;
    H_helper.rmat_bra = rmat_bra;
    H_helper.rmat_ket = rmat_ket;
    H_helper.rmat_bra_label = rmat_bra_label;
    H_helper.rmat_ket_label = rmat_ket_label;
    H_helper.ch_j2b_rmat = ch_j2b_rmat;
    H_helper.diag_mvmat = diag_mvmat;
    H_helper.sgex_mvmat = sgex_mvmat;
    H_helper.ch_m1b_vmat = ch_m1b_vmat;
    H_helper.ch_m2b_vmat = ch_m2b_vmat;

    // calculate the m-scheme matrix element (3.43)
    auto [p_ob_num, n_ob_num] = mbasis.pn_orbit_number();
    std::vector<int> index_map(mbasis.m_orbit_number());
    int p_idx = 0, n_idx = p_ob_num;
    for (int a = 0; a < mbasis.m_orbit_number(); ++a)
    {
        const Orbit &ob = mbasis.morbit(a);
        if (is_proton(ob))
        {
            ++p_idx;
            index_map[a] = p_idx;
        }
    }
    for (int a = 0; a < mbasis.m_orbit_number(); ++a)
    {
        const Orbit &ob = mbasis.morbit(a);
        if (is_neutron(ob))
        {
            ++n_idx;
            index_map[a] = n_idx;
        }
    }
    // log_info(index_map);
    // 在SM中顺序是对的，在GSM中不对。if index_map(a) <= p_ob_num, is the proton orbit, start from 1.
    // (3.43) 后面的dagger tilde不用管了，只需要看前面的V和h的下标，其中包含了所需要的变换。
    double BE_change = 0;
    // calculate the only proton part, third and fourth part of (3.43)
    if (is_p)
    {
        for (int a = 0; a < mbasis.m_orbit_number(); ++a)
        {
            for (int c = 0; c < mbasis.m_orbit_number(); ++c)
            {
                if (index_map[a] <= p_ob_num && index_map[c] > p_ob_num ) continue;
                if (index_map[a] > p_ob_num && index_map[c] <= p_ob_num ) continue;

                const auto &oa = mbasis.morbit(a);
                const auto &oc = mbasis.morbit(c);
                if (!check_symmetry_1b_jmptz(oa, oc)) continue;// only for one body calculation
                const auto label_a = mbasis.m1b_channel_label(a);
                const auto label_c = mbasis.m1b_channel_label(c);
                // ch_m1b_vmat[label_a.index](label_a.position, label_c.position) 这个就是要重新赋予值的量

                // log_info("check00 a: ",a," c: ",c);
                
                //third part of (3.43)
                if (index_map[a] <= p_ob_num && index_map[c] <= p_ob_num )
                {
                    // h^{p}_{\beta\alpha}
                    double val = H_helper.get_m1b(c,a);
                    BE_change+=val;// part1
                    // log_info("a,c: ", oa.j, ",", oc.j);
                    double val1 = 0;
                    for (int b = 0; b < mbasis.m_orbit_number(); ++b)
                    {
                        if (index_map[b] > p_ob_num) continue;
                // log_info("check01 a: ",a," b: ",b," c: ",c);
                    // log_info("check01 a: ",a," c: ",c," b: ",b);
                        const auto &ob = mbasis.morbit(b);
                        Orbit oaa = oa;
                        Orbit obb = ob;
                        Orbit occ = oc;
                        // oaa.m = -oa.m;
                        // obb.m = -ob.m;
                        // occ.m = -oc.m;
                        int index_a = mbasis.find_m_orbit(oaa);
                        int index_b = mbasis.find_m_orbit(obb);
                        int index_c = mbasis.find_m_orbit(occ);

                        val += H_helper.get_mvmat(index_c,index_b,index_a,index_b);
                        // val1 += H_helper.get_mvmat(c,b,a,b);
                    // log_info("val1: ", val1, " add(cbab): ", H_helper.get_mvmat(c,b,a,b));
                        // val += H_helper.get_mvmat(b,c,b,a);
                        for (int d = 0; d < mbasis.m_orbit_number(); ++d)
                        {
                            if (index_map[d] > p_ob_num) continue;
                            if (a == c && b == d)
                            {
                                BE_change+= H_helper.get_mvmat(index_a,index_b,index_c,index_b);
                            }
                        }
                    }
                    ch_m1b_vmat[label_a.index](label_a.position, label_c.position) = -1*val;
                }

                // fourth part of (3.43)
                else if (index_map[a] > p_ob_num && index_map[c] > p_ob_num )
                {
                    // log_info("a,c: ", oa.j, ",", oc.j);

                    // double val1 = 0;
                    double val = H_helper.get_m1b(a,c);
                    
                    for (int b = 0; b < mbasis.m_orbit_number(); ++b)
                    {
                    // log_info("check01 a: ",a," b: ",b," c: ",c);
                        if (index_map[b] > p_ob_num) continue;
                        const auto &ob = mbasis.morbit(b);
                        Orbit oaa = oa;
                        Orbit obb = ob;
                        Orbit occ = oc;
                        // oaa.m = -oa.m;
                        // obb.m = -ob.m;
                        // occ.m = -oc.m;
                        int index_a = mbasis.find_m_orbit(oaa);
                        int index_b = mbasis.find_m_orbit(obb);
                        int index_c = mbasis.find_m_orbit(occ);
                        // 这里这样的计算是否足够？
                        val += H_helper.get_mvmat(index_b,index_a,index_b,index_c);
                        // val += H_helper.get_mvmat(a,b,c,b);
                        // val1 -= H_helper.get_mvmat(b,a,b,c);
                    // log_info("val1: ", val1, " add: ", H_helper.get_mvmat(b,a,b,c));
                    }
                    ch_m1b_vmat[label_a.index](label_a.position, label_c.position) = val;
                }
            }
        }
    }
    if (!is_p)
    {
        for (int a = 0; a < mbasis.m_orbit_number(); ++a)
        {
            for (int c = 0; c < mbasis.m_orbit_number(); ++c)
            {
                if (index_map[a] <= p_ob_num && index_map[c] > p_ob_num ) continue;
                if (index_map[a] > p_ob_num && index_map[c] <= p_ob_num ) continue;

                const auto &oa = mbasis.morbit(a);
                const auto &oc = mbasis.morbit(c);
                if (!check_symmetry_1b_jmptz(oa, oc)) continue;// only for one body calculation
                const auto label_a = mbasis.m1b_channel_label(a);
                const auto label_c = mbasis.m1b_channel_label(c);
                // ch_m1b_vmat[label_a.index](label_a.position, label_c.position) 这个就是要重新赋予值的量

                // log_info("check00 a: ",a," c: ",c);
                
                //third part of (3.43)
                if (index_map[a] > p_ob_num && index_map[c] > p_ob_num )
                {
                    // h^{p}_{\beta\alpha}
                    double val = H_helper.get_m1b(c,a);
                    BE_change+=val;// part1
                    // log_info("a,c: ", oa.j, ",", oc.j);
                    double val1 = 0;
                    for (int b = 0; b < mbasis.m_orbit_number(); ++b)
                    {
                        if (index_map[b] <= p_ob_num) continue;
                // log_info("check01 a: ",a," b: ",b," c: ",c);
                    // log_info("check01 a: ",a," c: ",c," b: ",b);
                        const auto &ob = mbasis.morbit(b);
                        Orbit oaa = oa;
                        Orbit obb = ob;
                        Orbit occ = oc;
                        // oaa.m = -oa.m;
                        // obb.m = -ob.m;
                        // occ.m = -oc.m;
                        int index_a = mbasis.find_m_orbit(oaa);
                        int index_b = mbasis.find_m_orbit(obb);
                        int index_c = mbasis.find_m_orbit(occ);

                        val += H_helper.get_mvmat(index_c,index_b,index_a,index_b);
                        // val1 += H_helper.get_mvmat(c,b,a,b);
                    // log_info("val1: ", val1, " add(cbab): ", H_helper.get_mvmat(c,b,a,b));
                        // val += H_helper.get_mvmat(b,c,b,a);
                        for (int d = 0; d < mbasis.m_orbit_number(); ++d)
                        {
                            if (index_map[d] <= p_ob_num) continue;
                            if (a == c && b == d)
                            {
                                BE_change+= H_helper.get_mvmat(index_a,index_b,index_c,index_b);
                            }
                        }
                    }
                    ch_m1b_vmat[label_a.index](label_a.position, label_c.position) = -1*val;
                }

                // fourth part of (3.43)
                else if (index_map[a] <= p_ob_num && index_map[c] <= p_ob_num )
                {
                    // log_info("a,c: ", oa.j, ",", oc.j);

                    // double val1 = 0;
                    double val = H_helper.get_m1b(a,c);
                    
                    for (int b = 0; b < mbasis.m_orbit_number(); ++b)
                    {
                    // log_info("check01 a: ",a," b: ",b," c: ",c);
                        if (index_map[b] <= p_ob_num) continue;
                        const auto &ob = mbasis.morbit(b);
                        Orbit oaa = oa;
                        Orbit obb = ob;
                        Orbit occ = oc;
                        // oaa.m = -oa.m;
                        // obb.m = -ob.m;
                        // occ.m = -oc.m;
                        int index_a = mbasis.find_m_orbit(oaa);
                        int index_b = mbasis.find_m_orbit(obb);
                        int index_c = mbasis.find_m_orbit(occ);
                        // 这里这样的计算是否足够？
                        val += H_helper.get_mvmat(index_b,index_a,index_b,index_c);
                        // val += H_helper.get_mvmat(a,b,c,b);
                        // val1 -= H_helper.get_mvmat(b,a,b,c);
                    // log_info("val1: ", val1, " add: ", H_helper.get_mvmat(b,a,b,c));
                    }
                    ch_m1b_vmat[label_a.index](label_a.position, label_c.position) = val;
                }
            }
        }
    }
    log_info("BE_change is ", BE_change);

    log_info("finish ph to pp 1 body");
}




// calc_jvmat: which use the m-scheme to calculate the two-body matrix elements of the j-scheme
// xuzc 
// Ref[1] (1.34)

double Hamiltonian::calc_jvmat(int a, int b, int c, int d, int J) const
{
    const auto &oa = jbasis.orbit(a);
    const auto &ob = jbasis.orbit(b);
    const auto &oc = jbasis.orbit(c);
    const auto &od = jbasis.orbit(d);

    if (!check_symmetry_2b_ptz(oa, ob, oc, od))
        return 0;
    
    const int ja = oa.j;
    const int jb = ob.j;
    const int jc = oc.j;
    const int jd = od.j;

    const int tza = oa.tz;
    const int tzb = ob.tz;
    const int tzc = oc.tz;
    const int tzd = od.tz;

    if (!can_couple(ja, jb, 2 * J) || !can_couple(jc, jd, 2 * J))
        return 0;

    if (a == b && isodd(J))
        return 0;
    if (c == d && isodd(J))
        return 0;

    int phase = 1;
    if (a > b)
    {
        std::swap(a, b);
        phase *= iphase((oa.j + ob.j) / 2 - J + 1);
    }
    if (c > d)
    {
        std::swap(c, d);
        phase *= iphase((oc.j + od.j) / 2 - J + 1);
    }
    double phase1 = 1;

    if (a==b) phase1*=sqrt_2;
    if (c==d) phase1*=sqrt_2;
    // if (a == b) phase1 /= sqrt_2;
    // if (c == d) phase1 /= sqrt_2;

    double jv = 0.0;
    // 遍历m- scheme矩阵元
    for (int ch_idx = 0; ch_idx < mbasis.m2b_channel_number(); ++ch_idx)
    {
        const auto &ch = mbasis.m2b_channel(ch_idx);
        if (ch.empty())
            continue;
        const int ch_size = ch.size();
        // const int J = ch.J; // J 代表总角动量投影
        for (int ab_idx = 0; ab_idx < ch_size; ++ab_idx)
        {
            auto [aa, bb] = ch[ab_idx];
            const auto &oaa = mbasis.morbit(aa);
            const auto &obb = mbasis.morbit(bb);
            int tzaa = oaa.tz;
            int tzbb = obb.tz;
            const auto &ch_ab = jbasis.j2b_channel_of(a,b,J);
            // channel的parity 轨道的角动量
            if(ch_ab.Parity != ch.Parity) continue;
            // j对应
            if (oaa.j != ja || obb.j != jb) continue;
            // tz要对应
            if (tza + tzb != tzaa + tzbb) continue;
            for (int cd_idx = 0; cd_idx < ch_size; ++cd_idx)
            {
                auto [cc, dd] = ch[cd_idx];
                const auto &occ = mbasis.morbit(cc);
                const auto &odd = mbasis.morbit(dd);
                int tzcc = occ.tz;
                int tzdd = odd.tz;
                const auto &ch_cd = jbasis.j2b_channel_of(c,d,J);
                if(ch_cd.Parity != ch.Parity) continue;
                if (occ.j != jc || odd.j != jd) continue;
                if (tzc + tzd != tzcc + tzdd) continue; 
                double cg_ab = CG(ja, jb, 2 * J, oaa.m, obb.m, oaa.m + obb.m);
                double cg_cd = CG(jc, jd, 2 * J, occ.m, odd.m, occ.m + odd.m);

                double mv = ch_m2b_vmat[ch_idx](ab_idx, cd_idx);
                jv += cg_ab * cg_cd * mv;

            }
        }
    }

    

    return jv / phase * phase1/ (2*J+1); // 应用相位因子逆变换
}



// calc_jvmat: which use the m-scheme to calculate the two-body matrix elements of the j-scheme
// xuzc Aug4,2025 Use (1.34) to do it
// Ref[1] (1.34)

void Hamiltonian::convert_m_to_j_scheme(bool use_JJ_pn)
{
    log_info("start convert_m_to_j_scheme");
    // setup H_helper
    Hamiltonian H_helper;
    H_helper.core = core;
    H_helper.jbasis = jbasis;
    H_helper.mbasis = mbasis;
    H_helper.ch_j1b_vmat = ch_j1b_vmat;
    H_helper.ch_j2b_vmat = ch_j2b_vmat;
    H_helper.rmat_bra = rmat_bra;
    H_helper.rmat_ket = rmat_ket;
    H_helper.rmat_bra_label = rmat_bra_label;
    H_helper.rmat_ket_label = rmat_ket_label;
    H_helper.ch_j2b_rmat = ch_j2b_rmat;
    H_helper.diag_mvmat = diag_mvmat;
    H_helper.sgex_mvmat = sgex_mvmat;
    H_helper.ch_m1b_vmat = ch_m1b_vmat;
    H_helper.ch_m2b_vmat = ch_m2b_vmat;


    ch_j1b_vmat.resize(jbasis.j1b_channel_number());
    for (int ch_idx = 0; ch_idx < jbasis.j1b_channel_number(); ++ch_idx)
    {
        const auto &ch = jbasis.j1b_channel(ch_idx);
        if (ch.empty())
            continue;
        const auto ch_size = ch.size();
        ch_j1b_vmat[ch_idx] = Eigen::MatrixXd::Zero(ch_size, ch_size);
        for (int bra = 0; bra < ch_size; ++bra)
        {
            const int a = ch[bra];
    // log_info("a; ",a);
            for (int ket = 0; ket < ch_size; ++ket)
            {
                const int b = ch[ket];
    // log_info("a; ",b);
                const int idx_a = jbasis.orbit(a).index; // lb = la
                const int idx_b = jbasis.orbit(b).index; // lb = la
                double h = 0;
                for (int xx = 0; xx < mbasis.m_orbit_number(); ++xx)
                {
                    const auto &oxx = mbasis.morbit(xx);
                    if (oxx.index != idx_a) continue;
                    for (int yy = 0; yy < mbasis.m_orbit_number(); ++yy)
                    {
                        const auto &oyy = mbasis.morbit(yy);
                        if (oyy.index != idx_b) continue;
    // log_info("xx; ",xx);
    // log_info("yy; ",yy);
                        h = get_m1b(xx,yy);
    // log_info("h; ",h);
                        break;
                    }
                break;
                }
    // log_info("ch_j1b_vmat01; ",h);
                ch_j1b_vmat[ch_idx](bra, ket) = h;
    // log_info("ch_j1b_vmat02; ",h);
            }
        }
    }
    log_info("finish 1b J convert_m_to_j_scheme");

    // 1. 单体矩阵元转换 (从 m-scheme 到 j-scheme)
    // ch_j1b_vmat.resize(jbasis.j1b_channel_number());
    
    // for (int ob_idx = 0; ob_idx < jbasis.orbit_number(); ++ob_idx)
    // {
    //     const auto &oa = jbasis.orbit(ob_idx);
    //     const auto &ch = jbasis.j1b_channel_of(ob_idx);
        
    //     // const auto &ch = jbasis.j1b_channel(ch_idx);
    //     if (ch.empty()) continue;
    //     const auto ch_size = ch.size();
    //     auto ch_idx = jbasis.j1b_channel_label(ob_idx).index;
    //     ch_j1b_vmat[ch_idx] = Eigen::MatrixXd::Zero(ch_size, ch_size);
        
    //     // log_info("j-scheme orbit");  
    //     // for (int ia = 0; ia < ch_size; ++ia)
    //     // {
    //     //     log_info(ch.j);        
    //     //     log_info(ch[ia]);        
    //     // }

    //     for (int xx = 0; xx < mbasis.m_orbit_number(); ++xx)
    //     {
    //         const auto &oxx = mbasis.morbit(xx);
    //         if (oxx.m == 1) log_info("     j: ",oxx.j, "    index: ",oxx.index);
    //     }
    //     log_info("chm:", chm);  
    //     // const auto &chm = jbasis.j1b_channel_of(ob_idx);
    //     const auto &ch1 = mbasis.m1b_channel_of(chm-1);
    //     // log_info("m-scheme orbit");  
    //     const auto ch1_size = ch1.size();

    //     double v = get_m1b(chm-1, chm-1);
    //     for (int ia = 0; ia < ch_size; ++ia)
    //     {
    //         for (int ib = 0; ib < ch_size; ++ib)
    //         {
                
    //         }
    //     }
    // }

    if (use_JJ_pn)
    {
        log_info("ph to pp for proton neutron interaction.");
        for (int Tz : {0})
        {
            for (int P : {0, 1})
            {
                for (int J = 0; J <= jbasis.max_j(); ++J)
                {
                    const int ch_idx = TwoBodyStates_J::channel_index(P, Tz, J);
                    const auto &ch = jbasis.get_2b_channel(P, Tz, J);
                    if (ch.empty())
                        continue;
                    const int ch_size = ch.size();
                    for (int ab_idx = 0; ab_idx < ch_size; ++ab_idx)
                    {
                        auto [a, b] = ch[ab_idx];

                        const auto &oa = jbasis.orbit(a);
                        const auto &ob = jbasis.orbit(b);
                        for (int cd_idx = ab_idx; cd_idx < ch_size; ++cd_idx)
                        {
                            auto [c, d] = ch[cd_idx];
                            const auto &oc = jbasis.orbit(c);
                            const auto &od = jbasis.orbit(d);
                            double v = 0;
                            // JJ is J' in (9.25) of Suhon book
                            for (int JJ = 0; JJ <= jbasis.max_j(); ++JJ)
                            {
                                double sixj = wigner_6j(oa.j, ob.j, 2 * J, oc.j, od.j, 2*JJ);
                                v-= (2*JJ+1) * H_helper.get_jvmat(a,d,c,b,JJ) * sixj;
                                // log_info("a: ",a,"  b: ",b,"  c: ",c,"  d: ",d,"  J: ",JJ, "   ",H_helper.get_jvmat(a,d,c,b,JJ));
                                // log_info("2*JJ+1: ",(2*JJ+1),"  sixj: ",sixj,"  val: ", (-1) * (2*JJ+1) * H_helper.get_jvmat(a,d,c,b,JJ) * sixj);
                            }
                            // log_info("a: ",a,"  b: ",b,"  c: ",c,"  d: ",d,"  J: ",J, "  v: ",v);

                            ch_j2b_vmat[ch_idx](ab_idx, cd_idx) = v;
                            ch_j2b_vmat[ch_idx](cd_idx, ab_idx) = v;

                        }
                    }
                }
            }
        }
    }
}


//xuzc

void Hamiltonian::write_Oslo(const std::string &sp_file, const std::string &int_file) const
{
    const double hbar_omega = jbasis.get_hbar_omega();
    HarmonicOscillator ho(hbar_omega);
    std::FILE *fp = std::fopen(sp_file.c_str(), "w");
    if (fp == nullptr)
        log_error_stop("write_Oslo: can't open file: ", sp_file);
    std::fprintf(fp, "   ----> Oscillator parameters, Model space and single-particle data\n");
    std::fprintf(fp, "Mass number A of chosen nucleus (important for CoM corrections): %10d\n", 0);
    std::fprintf(fp, "Oscillator length and energy: %12.6E  %12.6E\n", ho.characteristic_length(), hbar_omega);
    std::fprintf(fp, " Min and max value of partial wave ang. mom%12d%12d\n", 0, jbasis.max_j());
    std::fprintf(fp, "value of relative orb mom or cm orb mom,  l or L= %12d\n", 2 * jbasis.max_l());
    std::fprintf(fp, " Max value of relative n:%12d\n", jbasis.max_n());
    std::fprintf(fp, " Max value of 2*n + l+ cm 2*N +L for large space:%12d\n", 2 * jbasis.max_2n_l());
    std::fprintf(fp, " Max value of 2*n + l+ cm 2*N +L for model space:%12d\n", 2 * jbasis.max_2n_l());
    std::fprintf(fp, " Total number of single-particle orbits%12lu\n", jbasis.orbit_number());
    std::fprintf(
        fp, "Legend:         n     l     2j   tz    2n+l  HO-energy     evalence     particle/hole  inside/outside\n");
    for (int i = 0; i < jbasis.orbit_number(); ++i)
    {
        const Orbit &ob = jbasis.orbit(i);
        const int nshell = 2 * ob.n + ob.l;
        const double eho = (nshell + 1.5) * hbar_omega;
        std::fprintf(fp, "Number:%4d%6d%6d%6d%6d%6d  %14.6E%14.6E  particle    inside\n", ob.index + 1, ob.n, ob.l,
                     ob.j, ob.tz, nshell, eho, 0.);
    }
    std::fclose(fp);
    fp = std::fopen(int_file.c_str(), "w");
    if (fp == nullptr)
        log_error_stop("write_Oslo: can't open file: ", int_file);
    int pp_num, pn_num, nn_num, total_num;
    jbasis.Oslo_j2b_vmat_number(pp_num, pn_num, nn_num, total_num);
    std::fprintf(fp, "   ----> Interaction part         \n");
    std::fprintf(fp, "Nucleon-Nucleon interaction model: none\n");
    std::fprintf(fp, "Type of calculation:none\n");
    std::fprintf(fp, "Number and value of starting energies:%4d\n", 1);
    std::fprintf(fp, "%13.6E\n", 0.);
    std::fprintf(fp, "Total number of twobody matx elements:%15d%15d%15d%15d\n", total_num, pp_num, pn_num, nn_num);
    std::fprintf(fp, "Matrix elements with the following legend, NOTE no hbar_omega/A for Hcom, p_ip_j and r_ir_j\n");
    std::fprintf(
        fp,
        "  Tz Par  2J   a   b   c   d          <ab|V|cd>        <ab|Hcom|cd>     <ab|r_ir_j|cd>   <ab|p_ip_j|cd>\n");
    for (int Tz : {-2, 0, 2})
    {
        for (int P : {0, 1})
        {
            for (int J = 0; J <= jbasis.max_j(); ++J)
            {
                const int ch_idx = TwoBodyStates_J::channel_index(P, Tz, J);
                const auto &ch = jbasis.j2b_channel(ch_idx);
                if (ch.empty())
                    continue;
                const int ch_size = ch.size();
                log_info("write_Oslo channel: ", Tz, ",", P, ",", J);
                for (int ab_idx = 0; ab_idx < ch_size; ++ab_idx)
                {
                    const auto [a, b] = ch[ab_idx];
                    const Orbit &oba = jbasis.orbit(a);
                    const Orbit &obb = jbasis.orbit(b);
                    for (int cd_idx = ab_idx; cd_idx < ch_size; ++cd_idx)
                    {
                        const auto [c, d] = ch[cd_idx];
                        const double norm = jbasis.norm(a, b) * jbasis.norm(c, d);
                        const Orbit &obc = jbasis.orbit(c);
                        const Orbit &obd = jbasis.orbit(d);
                        auto [hcom, rirj, pipj] = ho.num_Oslo(oba, obb, obc, obd, J);
                        hcom = hcom * norm;
                        rirj = rirj * norm;
                        pipj = pipj * norm;
                        double v = ch_j2b_vmat[ch_idx](ab_idx, cd_idx);
                        std::fprintf(fp, "%4d%4d%4d%4d%4d%4d%4d      %16.6E %16.6E %16.6E %16.6E\n", Tz / 2, P, 2 * J,
                                     a + 1, b + 1, c + 1, d + 1, v, hcom, rirj, pipj);
                    }
                }
            }
        }
    }
    std::fclose(fp);
    log_info("finished writing to Oslo file: ", sp_file, " and ", int_file);
}

void Hamiltonian::write_Oslopack(const std::string &int_file) const
{
    const double hbar_omega = jbasis.get_hbar_omega();
    const int Emax = jbasis.max_2n_l();
    const int orbit_num = jbasis.orbit_number();
    std::ofstream fp(int_file, std::ios::binary);
    if (!fp.is_open())
        log_error_stop("write_Oslopack: can't open file: ", int_file);
    fp.write(oslopack_header, 8 * sizeof(char));
    fp.write(reinterpret_cast<const char *>(&hbar_omega), sizeof(double));
    fp.write(reinterpret_cast<const char *>(&orbit_num), sizeof(int));
    for (int a = 0; a < orbit_num; ++a)
    {
        const Orbit &ob = jbasis.orbit(a);
        fp.write(reinterpret_cast<const char *>(&ob.n), sizeof(int));
        fp.write(reinterpret_cast<const char *>(&ob.l), sizeof(int));
        fp.write(reinterpret_cast<const char *>(&ob.j), sizeof(int));
        fp.write(reinterpret_cast<const char *>(&ob.tz), sizeof(int));
        fp.write(reinterpret_cast<const char *>(&ob.energy), sizeof(double));
    }
    const int tbme_number = j2b_vmat_number();
    fp.write(reinterpret_cast<const char *>(&tbme_number), sizeof(int));
    HarmonicOscillator ho(hbar_omega);
    ho.prepare_moshinsky(Emax);
    for (int Tz : {-2, 0, 2})
    {
        for (int P : {0, 1})
        {
            for (int J = 0; J <= jbasis.max_j(); ++J)
            {
                const int ch_idx = TwoBodyStates_J::channel_index(P, Tz, J);
                const auto &ch = jbasis.j2b_channel(ch_idx);
                if (ch.empty())
                    continue;
                const int ch_size = ch.size();
                log_info("write_Oslopack channel: ", Tz, ",", P, ",", J);
                for (int ab_idx = 0; ab_idx < ch_size; ++ab_idx)
                {
                    const auto [a, b] = ch[ab_idx];
                    const Orbit &oba = jbasis.orbit(a);
                    const Orbit &obb = jbasis.orbit(b);
                    for (int cd_idx = ab_idx; cd_idx < ch_size; ++cd_idx)
                    {
                        const auto [c, d] = ch[cd_idx];
                        const double norm = jbasis.norm(a, b) * jbasis.norm(c, d);
                        const Orbit &obc = jbasis.orbit(c);
                        const Orbit &obd = jbasis.orbit(d);
                        const auto [hcom, rirj, pipj] = ho.num_Oslo(oba, obb, obc, obd, J);
                        const double v = ch_j2b_vmat[ch_idx](ab_idx, cd_idx);
                        OsloPack::Item item;
                        item.J = J;
                        item.a = a;
                        item.b = b;
                        item.c = c;
                        item.d = d;
                        item.dummy = 0;
                        item.v = v;
                        item.hcom = hcom * norm;
                        item.rirj = rirj * norm;
                        item.pipj = pipj * norm;
                        fp.write(reinterpret_cast<const char *>(&item), sizeof(OsloPack::Item));
                    }
                }
            }
        }
    }
    log_info("finished writing to Oslopack file: ", int_file);
}

void Hamiltonian::write_minipack(const std::string &int_file) const
{
    const double hbar_omega = jbasis.get_hbar_omega();
    HarmonicOscillator ho(hbar_omega);
    std::ofstream fp(int_file, std::ios::binary);
    if (!fp.is_open())
        log_error_stop("write_minipack: can't open file: ", int_file);
    fp.write(minipack_header, 8 * sizeof(char));
    fp.write(reinterpret_cast<const char *>(&hbar_omega), sizeof(double));
    const int Emax = jbasis.max_2n_l();
    ho.prepare_moshinsky(Emax);
    fp.write(reinterpret_cast<const char *>(&Emax), sizeof(int));
    const int tbme_number = j2b_vmat_number();
    fp.write(reinterpret_cast<const char *>(&tbme_number), sizeof(int));
    for (int Tz : {-2, 0, 2})
    {
        for (int P : {0, 1})
        {
            for (int J = 0; J <= jbasis.max_j(); ++J)
            {
                const int ch_idx = TwoBodyStates_J::channel_index(P, Tz, J);
                const auto &ch = jbasis.j2b_channel(ch_idx);
                if (ch.empty())
                    continue;
                const int ch_size = ch.size();
                log_info("write_minipack channel: ", Tz, ",", P, ",", J);
                for (int ab_idx = 0; ab_idx < ch_size; ++ab_idx)
                {
                    const auto [a, b] = ch[ab_idx];
                    const Orbit &oba = jbasis.orbit(a);
                    const Orbit &obb = jbasis.orbit(b);
                    for (int cd_idx = ab_idx; cd_idx < ch_size; ++cd_idx)
                    {
                        const auto [c, d] = ch[cd_idx];
                        const Orbit &obc = jbasis.orbit(c);
                        const Orbit &obd = jbasis.orbit(d);
                        const float v = ch_j2b_vmat[ch_idx](ab_idx, cd_idx);
                        fp.write(reinterpret_cast<const char *>(&v), sizeof(float));
                        if (ho.k1k2_is_zero(oba, obb, obc, obd))
                            continue;
                        const double norm = jbasis.norm(a, b) * jbasis.norm(c, d);
                        const auto [hcom, rirj, pipj] = ho.num_Oslo(oba, obb, obc, obd, J);
                        const float f_hcom = hcom * norm;
                        const float f_pipj = pipj * norm;
                        fp.write(reinterpret_cast<const char *>(&f_hcom), sizeof(float));
                        fp.write(reinterpret_cast<const char *>(&f_pipj), sizeof(float));
                    }
                }
            }
        }
    }
    log_info("finished writing to minipack file: ", int_file);
}

void Hamiltonian::write_GSM(std::string gsm_dir) const
{
    if (gsm_dir.back() != '/')
    {
        gsm_dir += '/';
    }
    if (!std::filesystem::exists(gsm_dir))
    {
        std::filesystem::create_directories(gsm_dir);
    }
    std::string p1b_file = gsm_dir + "OBMEs_proton_fit.dat";
    std::string n1b_file = gsm_dir + "OBMEs_neutron_fit.dat";
    std::string pp2b_file = gsm_dir + "TBMEs_pp_fit";
    std::string nn2b_file = gsm_dir + "TBMEs_nn_fit";
    std::string pn2b_file = gsm_dir + "TBMEs_pn_fit";
    std::ofstream fp1b(p1b_file);
    std::ofstream fn1b(n1b_file);
    std::ofstream fpp2b(pp2b_file);
    std::ofstream fnn2b(nn2b_file);
    std::ofstream fpn2b(pn2b_file);
    fp1b << std::setprecision(8);
    fn1b << std::setprecision(8);
    fpp2b << std::setprecision(8);
    fnn2b << std::setprecision(8);
    fpn2b << std::setprecision(8);
    auto pole_name = [](Orbit ob)
    {
        ob.n = 0;
        return gsm_name(ob);
    };
    if (has_onebody())
    {
        for (int ch_idx = 0; ch_idx < jbasis.j1b_channel_number(); ++ch_idx)
        {
            const auto &ch = jbasis.j1b_channel(ch_idx);
            if (ch.empty())
                continue;
            const int ch_size = ch.size();
            for (int a_idx = 0; a_idx < ch_size; ++a_idx)
            {
                const int a = ch[a_idx];
                const auto &oa = jbasis.orbit(a);
                for (int c_idx = 0; c_idx < ch_size; ++c_idx)
                {
                    const int c = ch[c_idx];
                    const auto &oc = jbasis.orbit(c);
                    const z64 v = ch_j1b_vmat[ch_idx](a_idx, c_idx);
                    if (is_proton(jbasis.orbit(a)))
                    {
                        fp1b << pole_name(oa) << " " << pole_name(oc) << " " << v << std::endl;
                    }
                    else
                    {
                        fn1b << pole_name(oa) << " " << pole_name(oc) << " " << v << std::endl;
                    }
                }
            }
        }
    }
    else
    {
        for (const auto &ob : jbasis.get_orbits())
        {
            const z64 v = z64(ob.energy, ob.ienergy);
            if (is_proton(ob))
            {
                fp1b << pole_name(ob) << " " << pole_name(ob) << " " << v << std::endl;
            }
            else
            {
                fn1b << pole_name(ob) << " " << pole_name(ob) << " " << v << std::endl;
            }
        }
    }
    for (int ch_idx = 0; ch_idx < jbasis.j2b_channel_number(); ++ch_idx)
    {
        const auto &ch = jbasis.j2b_channel(ch_idx);
        if (ch.empty())
            continue;
        const int J = ch.J;
        const int ch_size = ch.size();
        for (int ab_idx = 0; ab_idx < ch_size; ++ab_idx)
        {
            const auto [a, b] = ch[ab_idx];
            const auto &oa = jbasis.orbit(a);
            const auto &ob = jbasis.orbit(b);
            auto a_name = pole_name(oa);
            auto b_name = pole_name(ob);
            const bool is_pp = is_proton(oa) && is_proton(ob);
            const bool is_nn = is_neutron(oa) && is_neutron(ob);
            const bool is_np_ab = is_neutron(oa) && is_proton(ob);
            const int phase_ab = [&]()
            {
                if (is_np_ab)
                {
                    std::swap(a_name, b_name);
                    return iphase((oa.j + ob.j) / 2 - J + 1);
                }
                return 1;
            }();
            for (int cd_idx = ab_idx; cd_idx < ch_size; ++cd_idx)
            {
                const auto [c, d] = ch[cd_idx];
                const auto &oc = jbasis.orbit(c);
                const auto &od = jbasis.orbit(d);
                auto c_name = pole_name(oc);
                auto d_name = pole_name(od);
                const bool is_np_cd = is_neutron(oc) && is_proton(od);
                const int phase_cd = [&]()
                {
                    if (is_np_cd)
                    {
                        std::swap(c_name, d_name);
                        return iphase((oc.j + od.j) / 2 - J + 1);
                    }
                    return 1;
                }();
                const z64 v = ch_j2b_vmat[ch_idx](ab_idx, cd_idx);
                if (is_pp)
                {
                    fpp2b << J << " " << a_name << " " << b_name << " " << c_name << " " << d_name << " " << v << '\n';
                }
                else if (is_nn)
                {
                    fnn2b << J << " " << a_name << " " << b_name << " " << c_name << " " << d_name << " " << v << '\n';
                }
                else
                {
                    const z64 tv = phase_ab * phase_cd * v;
                    fpn2b << J << " " << a_name << " " << b_name << " " << c_name << " " << d_name << " " << tv << '\n';
                }
            }
        }
    }
}

void Hamiltonian::dump(const std::string &fname) const
{
    std::ofstream fp(fname, std::ios::binary);
    if (!fp.is_open())
        log_error_stop("can't open file: ", fname);
    const double hbar_omega = jbasis.get_hbar_omega();
    const int orbit_num = jbasis.orbit_number();
    const int store_onebody = this->has_onebody();
    const int core_Z = core.getZ();
    const int core_N = core.getN();
    fp.write(rdump_header, 8 * sizeof(char));
    fp.write(reinterpret_cast<const char *>(&hbar_omega), sizeof(double));
    fp.write(reinterpret_cast<const char *>(&orbit_num), sizeof(int));
    fp.write(reinterpret_cast<const char *>(&store_onebody), sizeof(int));
    fp.write(reinterpret_cast<const char *>(&core_Z), sizeof(int));
    fp.write(reinterpret_cast<const char *>(&core_N), sizeof(int));
    for (int a = 0; a < orbit_num; ++a)
    {
        const Orbit &ob = jbasis.orbit(a);
        fp.write(reinterpret_cast<const char *>(&ob.n), sizeof(int));
        fp.write(reinterpret_cast<const char *>(&ob.l), sizeof(int));
        fp.write(reinterpret_cast<const char *>(&ob.j), sizeof(int));
        fp.write(reinterpret_cast<const char *>(&ob.tz), sizeof(int));
        fp.write(reinterpret_cast<const char *>(&ob.energy), sizeof(double));
    }
    fp.write(reinterpret_cast<const char *>(&zero_body), sizeof(double));
    if (has_onebody())
    {
        for (int ch_idx = 0; ch_idx < jbasis.j1b_channel_number(); ++ch_idx)
        {
            const auto &ch = jbasis.j1b_channel(ch_idx);
            if (ch.empty())
                continue;
            const int ch_size = ch.size();
            for (int bra = 0; bra < ch_size; ++bra)
            {
                for (int ket = bra; ket < ch_size; ++ket)
                {
                    double v = ch_j1b_vmat[ch_idx](bra, ket);
                    fp.write(reinterpret_cast<const char *>(&v), sizeof(double));
                }
            }
        }
    }
    for (int ch_idx = 0; ch_idx < jbasis.j2b_channel_number(); ++ch_idx)
    {
        const auto &ch = jbasis.j2b_channel(ch_idx);
        if (ch.empty())
            continue;
        const int ch_size = ch.size();
        for (int bra = 0; bra < ch_size; ++bra)
        {
            for (int ket = bra; ket < ch_size; ++ket)
            {
                double v = ch_j2b_vmat[ch_idx](bra, ket);
                fp.write(reinterpret_cast<const char *>(&v), sizeof(double));
            }
        }
    }
    fp.close();
    log_info("finished dumping to file: ", fname);
}

void Hamiltonian::load(const std::string &fname)
{
    std::ifstream fp(fname, std::ios::binary);
    if (!fp.is_open())
        log_error_stop("can't open file: ", fname);
    double hbar_omega;
    int orbit_num, store_onebody, core_Z, core_N;
    check_header(fp, rdump_header);
    fp.read(reinterpret_cast<char *>(&hbar_omega), sizeof(double));
    fp.read(reinterpret_cast<char *>(&orbit_num), sizeof(int));
    fp.read(reinterpret_cast<char *>(&store_onebody), sizeof(int));
    fp.read(reinterpret_cast<char *>(&core_Z), sizeof(int));
    fp.read(reinterpret_cast<char *>(&core_N), sizeof(int));
    core = Isotope(core_Z, core_N);
    std::vector<Orbit> j_orbits;
    for (int a = 0; a < orbit_num; ++a)
    {
        Orbit ob;
        fp.read(reinterpret_cast<char *>(&ob.n), sizeof(int));
        fp.read(reinterpret_cast<char *>(&ob.l), sizeof(int));
        fp.read(reinterpret_cast<char *>(&ob.j), sizeof(int));
        fp.read(reinterpret_cast<char *>(&ob.tz), sizeof(int));
        fp.read(reinterpret_cast<char *>(&ob.energy), sizeof(double));
        ob.index = a;
        ob.m = 0;
        j_orbits.push_back(ob);
    }
    jbasis = JBasisSet(j_orbits, hbar_omega);
    wigner_init(jbasis.max_j(), "Jmax", 9);
    fp.read(reinterpret_cast<char *>(&zero_body), sizeof(double));
    if (store_onebody)
    {
        ch_j1b_vmat.resize(jbasis.j1b_channel_number());
        for (int ch_idx = 0; ch_idx < jbasis.j1b_channel_number(); ++ch_idx)
        {
            const auto &ch = jbasis.j1b_channel(ch_idx);
            if (ch.empty())
                continue;
            const auto ch_size = ch.size();
            ch_j1b_vmat[ch_idx] = Eigen::MatrixXd::Zero(ch_size, ch_size);
            for (int bra = 0; bra < ch_size; ++bra)
            {
                for (int ket = bra; ket < ch_size; ++ket)
                {
                    double v;
                    fp.read(reinterpret_cast<char *>(&v), sizeof(double));
                    ch_j1b_vmat[ch_idx](bra, ket) = v;
                    ch_j1b_vmat[ch_idx](ket, bra) = v;
                }
            }
        }
    }
    ch_j2b_vmat.resize(jbasis.j2b_channel_number());
    for (int ch_idx = 0; ch_idx < jbasis.j2b_channel_number(); ++ch_idx)
    {
        const auto &ch = jbasis.j2b_channel(ch_idx);
        if (ch.empty())
            continue;
        const auto ch_size = ch.size();
        ch_j2b_vmat[ch_idx] = Eigen::MatrixXd::Zero(ch_size, ch_size);
        for (int bra = 0; bra < ch_size; ++bra)
        {
            for (int ket = bra; ket < ch_size; ++ket)
            {
                double v;
                fp.read(reinterpret_cast<char *>(&v), sizeof(double));
                ch_j2b_vmat[ch_idx](bra, ket) = v;
                ch_j2b_vmat[ch_idx](ket, bra) = v;
            }
        }
    }
    fp.close();
    log_info("finished loading from file: ", fname);
}

void Hamiltonian::init_mscheme()
{
    mbasis = MBasisSet(jbasis);
    ch_m1b_vmat.resize(mbasis.m1b_channel_number());
    for (int ch_idx = 0; ch_idx < mbasis.m1b_channel_number(); ++ch_idx)
    {
        const auto &ch = mbasis.m1b_channel(ch_idx);
        if (ch.empty()) continue;
        const auto ch_size = ch.size();
        //xuzc
        // for (int ia = 0; ia < ch_size; ++ia)
        // {
        //     log_info(ch[ia]);    
        //     log_info(ch.parity,ch.tz,ch.m);    
        // }
        // log_info("ch_size of m: ", ch_size);

        ch_m1b_vmat[ch_idx] = Eigen::MatrixXd::Zero(ch_size, ch_size);
        for (int ia = 0; ia < ch_size; ++ia)
        {
            const int a = ch[ia];
            const int a_jidx = mbasis.morbit(a).index;
            for (int ib = 0; ib < ch_size; ++ib)
            {
                const int b = ch[ib];
                const int b_jidx = mbasis.morbit(b).index;
                ch_m1b_vmat[ch_idx](ia, ib) = get_j1b(a_jidx, b_jidx);
            }
        }
    }
    ch_m2b_vmat.resize(mbasis.m2b_channel_number());
#pragma omp parallel for schedule(dynamic)
    for (int ch_idx = 0; ch_idx < mbasis.m2b_channel_number(); ++ch_idx)
    {
        const auto &ch = mbasis.m2b_channel(ch_idx);
        const auto ch_size = ch.size();
        ch_m2b_vmat[ch_idx] = Eigen::MatrixXd::Zero(ch_size, ch_size);
        for (int ab_idx = 0; ab_idx < ch_size; ++ab_idx)
        {
            const auto [a, b] = ch[ab_idx];
            for (int cd_idx = ab_idx; cd_idx < ch_size; ++cd_idx)
            {
                const auto [c, d] = ch[cd_idx];
                const double v = calc_mvmat(a, b, c, d);
                ch_m2b_vmat[ch_idx](ab_idx, cd_idx) = v;
                ch_m2b_vmat[ch_idx](cd_idx, ab_idx) = v;
            }
        }
    }

    // initialize diagonal elements
    diag_mvmat.resize(mbasis.m_orbit_number());
    for (int a = 0; a < mbasis.m_orbit_number(); ++a)
    {
        diag_mvmat[a].v_1b = mbasis.morbit(a).energy;
        diag_mvmat[a].v_2b.resize(mbasis.m_orbit_number());
        for (int b = 0; b < mbasis.m_orbit_number(); ++b)
        {
            diag_mvmat[a].v_2b[b] = get_mvmat(a, b, a, b);
        }
    }
    // initialize single-excitation matrix elements
    sgex_mvmat.resize(mbasis.m1b_channel_number());
    for (int ch_index = 0; ch_index < sgex_mvmat.size(); ++ch_index)
    {
        const auto &ch = mbasis.m1b_channel(ch_index);
        const std::size_t ch_size = ch.size();
        sgex_mvmat[ch_index].resize(ch_size * ch_size);
        for (auto a : ch)
        {
            auto lba = mbasis.m1b_channel_label(a);
            for (auto b : ch)
            {
                auto lbb = mbasis.m1b_channel_label(b);
                std::size_t ab_index = lba.position * ch_size + lbb.position;
                sgex_mvmat[ch_index][ab_index].v_1b = 0;
                sgex_mvmat[ch_index][ab_index].v_2b.resize(mbasis.m_orbit_number());
                for (int k = 0; k < mbasis.m_orbit_number(); ++k)
                {
                    sgex_mvmat[ch_index][ab_index].v_2b[k] = get_mvmat(a, k, b, k);
                }
            }
        }
    }
}

double Hamiltonian::calc_mvmat(int a, int b, int c, int d) const
{
    if (a == b || c == d)
        return 0; // pauli exclusion principle
    const auto &oa = mbasis.morbit(a);
    const auto &ob = mbasis.morbit(b);
    const auto &oc = mbasis.morbit(c);
    const auto &od = mbasis.morbit(d);
    if (!check_symmetry_2b_mptz(oa, ob, oc, od))
        return 0;
    const int ja = oa.j;
    const int jb = ob.j;
    const int jc = oc.j;
    const int jd = od.j;
    const int jmin = std::max(std::abs(ja - jb), std::abs(jc - jd)) / 2;
    const int jmax = std::min(ja + jb, jc + jd) / 2;
    if (jmin > jmax)
        return 0;

    const int ma = oa.m;
    const int mb = ob.m;
    const int mc = oc.m;
    const int md = od.m;
    a = oa.index;
    b = ob.index;
    c = oc.index;
    d = od.index;

    bool ab_swaped = false, cd_swaped = false;
    if (a > b)
    {
        std::swap(a, b);
        ab_swaped = true;
    }
    if (c > d)
    {
        std::swap(c, d);
        cd_swaped = true;
    }

    double mv = 0;
    for (int j = jmin; j <= jmax; ++j)
    {
        double phase = 1;
        if (a == b)
        {
            if (isodd(j))
                continue;
            phase *= sqrt_2;
        }
        if (c == d)
        {
            if (isodd(j))
                continue;
            phase *= sqrt_2;
        }
        phase *= ab_swaped ? iphase((ja + jb) / 2 - j + 1) : 1;
        phase *= cd_swaped ? iphase((jc + jd) / 2 - j + 1) : 1;
        const double jv = phase * find_j2b_vmat(a, b, c, d, j);
        mv += jv * CG(ja, jb, 2 * j, ma, mb, ma + mb) * CG(jc, jd, 2 * j, mc, md, mc + md);
    }
    return mv;
}







double Hamiltonian::get_m1b(int a, int b) const
{
    const auto &oa = mbasis.morbit(a);
    const auto &ob = mbasis.morbit(b);
    if (!check_symmetry_1b_jmptz(oa, ob))
        return 0;
    const auto label_a = mbasis.m1b_channel_label(a);
    const auto label_b = mbasis.m1b_channel_label(b);
    const auto &vmat = ch_m1b_vmat[label_a.index];
    return vmat(label_a.position, label_b.position);
}

double Hamiltonian::get_mvmat(int a, int b, int c, int d) const
{
    if (a == b || c == d)
        return 0; // pauli exclusion principle
    const auto &oa = mbasis.morbit(a);
    const auto &ob = mbasis.morbit(b);
    const auto &oc = mbasis.morbit(c);
    const auto &od = mbasis.morbit(d);
    if (!check_symmetry_2b_mptz(oa, ob, oc, od))
        return 0;
    int phase = 1;
    if (a > b)
    {
        std::swap(a, b);
        phase *= -1;
    }
    if (c > d)
    {
        std::swap(c, d);
        phase *= -1;
    }
    return phase * find_m2b_vmat(a, b, c, d);
}

double Hamiltonian::get_j1b(int a, int b) const
{
    const auto &oa = jbasis.orbit(a);
    const auto &ob = jbasis.orbit(b);
    if (!check_symmetry_1b_jptz(oa, ob))
        return 0;
    if (!has_onebody())
    {
        return a == b ? jbasis.orbit(a).energy : 0;
    }
    const auto label_a = jbasis.j1b_channel_label(a);
    const auto label_b = jbasis.j1b_channel_label(b);
    const auto &vmat = ch_j1b_vmat[label_a.index];
    return vmat(label_a.position, label_b.position);
}

double Hamiltonian::get_jvmat(int a, int b, int c, int d, int J) const
{
    const auto &oa = jbasis.orbit(a);
    const auto &ob = jbasis.orbit(b);
    const auto &oc = jbasis.orbit(c);
    const auto &od = jbasis.orbit(d);
    if (!check_symmetry_2b_ptz(oa, ob, oc, od))
        return 0;
    if (!can_couple(oa.j, ob.j, 2 * J))
        return 0;
    if (!can_couple(oc.j, od.j, 2 * J))
        return 0;
    if (a == b && isodd(J))
        return 0;
    if (c == d && isodd(J))
        return 0;

    int phase = 1;
    if (a > b)
    {
        std::swap(a, b);
        phase *= iphase((oa.j + ob.j) / 2 - J + 1);
    }
    if (c > d)
    {
        std::swap(c, d);
        phase *= iphase((oc.j + od.j) / 2 - J + 1);
    }
    return phase * find_j2b_vmat(a, b, c, d, J);
}

void Hamiltonian::set_jvmat(int a, int b, int c, int d, int J, double v)
{
    const auto &oa = jbasis.orbit(a);
    const auto &ob = jbasis.orbit(b);
    const auto &oc = jbasis.orbit(c);
    const auto &od = jbasis.orbit(d);
    if (!check_symmetry_2b_ptz(oa, ob, oc, od))
        return;
    if (!can_couple(oa.j, ob.j, 2 * J))
        return;
    if (!can_couple(oc.j, od.j, 2 * J))
        return;
    if (a == b && isodd(J))
        return;
    if (c == d && isodd(J))
        return;

    int phase = 1;
    if (a > b)
    {
        std::swap(a, b);
        phase *= iphase((oa.j + ob.j) / 2 - J + 1);
    }
    if (c > d)
    {
        std::swap(c, d);
        phase *= iphase((oc.j + od.j) / 2 - J + 1);
    }
    const auto [index, bra, ket] = jbasis.jvmat_index(a, b, c, d, J);
    ch_j2b_vmat[index](bra, ket) = phase * v;
    ch_j2b_vmat[index](ket, bra) = phase * v;
}

double Hamiltonian::get_jvmat_unnorm(int a, int b, int c, int d, int J) const
{
    const auto &oa = jbasis.orbit(a);
    const auto &ob = jbasis.orbit(b);
    const auto &oc = jbasis.orbit(c);
    const auto &od = jbasis.orbit(d);
    if (!check_symmetry_2b_ptz(oa, ob, oc, od))
        return 0;
    if (!can_couple(oa.j, ob.j, 2 * J))
        return 0;
    if (!can_couple(oc.j, od.j, 2 * J))
        return 0;
    if (a == b && isodd(J))
        return 0;
    if (c == d && isodd(J))
        return 0;

    double phase = 1;
    if (a > b)
    {
        std::swap(a, b);
        phase *= iphase((oa.j + ob.j) / 2 - J + 1);
    }
    else if (a == b)
    {
        phase = phase * sqrt_2;
    }
    if (c > d)
    {
        std::swap(c, d);
        phase *= iphase((oc.j + od.j) / 2 - J + 1);
    }
    else if (c == d)
    {
        phase = phase * sqrt_2;
    }
    return phase * find_j2b_vmat(a, b, c, d, J);
}

void Hamiltonian::build_recouple_matrix()
{
    log_info("pre calculating recouple matrix element...");
    const auto orbit_number = jbasis.orbit_number();
    const int jmax = jbasis.max_j();
    rmat_bra.init_with_jmax(jmax);
    rmat_ket.init_with_jmax(jmax);
    for (int a = 0; a < orbit_number; ++a)
    {
        const auto &oba = jbasis.orbit(a);
        const int ja = oba.j;
        for (int b = 0; b < orbit_number; ++b)
        {
            const auto &obb = jbasis.orbit(b);
            const int jb = obb.j;
            const int XTz = oba.tz - obb.tz;
            const int P = isodd(oba.l + obb.l);
            for (int J = std::abs(ja - jb) / 2; J <= (ja + jb) / 2; ++J)
            {
                rmat_ket.get_channel(P, XTz, J).emplace_back(a, b);
                if (a > b)
                    continue;
                rmat_bra.get_channel(P, XTz, J).emplace_back(a, b);
            }
        }
    }
    rmat_bra_label.resize(orbit_number * orbit_number * (jmax + 1));
    rmat_ket_label.resize(orbit_number * orbit_number * (jmax + 1));
    for (int ch_idx = 0; ch_idx < jbasis.j2b_channel_number(); ++ch_idx)
    {
        const auto &ch_bra = rmat_bra.channels[ch_idx];
        const int J = ch_bra.J;
        for (int pos = 0; pos < ch_bra.size(); ++pos)
        {
            const auto [a, b] = ch_bra[pos];
            rmat_bra_label[jbasis.twobody_index(a, b, J)] = Channel_label{ch_idx, pos};
        }
        const auto &ch_ket = rmat_ket.channels[ch_idx];
        for (int pos = 0; pos < ch_ket.size(); ++pos)
        {
            const auto [a, b] = ch_ket[pos];
            rmat_ket_label[jbasis.twobody_index(a, b, J)] = Channel_label{ch_idx, pos};
        }
    }

    ch_j2b_rmat.resize(jbasis.j2b_channel_number());
    for (int ch_idx = 0; ch_idx < jbasis.j2b_channel_number(); ++ch_idx)
    {
        const auto &ch_bra = rmat_bra.channels[ch_idx];
        const auto &ch_ket = rmat_ket.channels[ch_idx];
        const auto N_bra = ch_bra.size();
        const auto N_ket = ch_ket.size();
        ch_j2b_rmat[ch_idx] = Eigen::MatrixXd::Zero(N_bra, N_ket);
    }

#pragma omp parallel for schedule(dynamic)
    for (int index = 0; index < jbasis.j2b_channel_number(); ++index)
    {
        const auto &ch_bra = rmat_bra.channels[index];
        if (ch_bra.empty())
            continue;
        const auto &ch_ket = rmat_ket.channels[index];
        const int N_bra = ch_bra.size();
        const int N_ket = ch_ket.size();
        const int J = ch_bra.J;
        for (int ab_idx = 0; ab_idx < N_bra; ++ab_idx)
        {
            const auto [a, b] = ch_bra[ab_idx];
            const auto &oa = jbasis.orbit(a);
            const auto &ob = jbasis.orbit(b);
            for (int cd_idx = 0; cd_idx < N_ket; ++cd_idx)
            {
                const auto [c, d] = ch_ket[cd_idx];
                const auto &oc = jbasis.orbit(c);
                const auto &od = jbasis.orbit(d);
                const int jt_min = std::max(std::abs(oa.j - od.j), std::abs(ob.j - oc.j)) / 2;
                const int jt_max = std::min(oa.j + od.j, ob.j + oc.j) / 2;
                double r = 0;
                for (int jt = jt_min; jt <= jt_max; ++jt)
                {
                    const double sixj = wigner_6j(oa.j, ob.j, 2 * J, oc.j, od.j, 2 * jt);
                    r += sixj * (2 * jt + 1) * get_jvmat_unnorm(d, a, b, c, jt);
                }
                ch_j2b_rmat[index](ab_idx, cd_idx) = -r;
            }
        }
    }
}

double Hamiltonian::get_recouple_jvmat(int a, int b, int c, int d, int J) const
{
    const auto &oa = jbasis.orbit(a);
    const auto &ob = jbasis.orbit(b);
    const auto &oc = jbasis.orbit(c);
    const auto &od = jbasis.orbit(d);
    if (!check_symmetry_2b_ptz(od, oa, ob, oc))
        return 0;
    if (!can_couple(oa.j, ob.j, 2 * J))
        return 0;
    if (!can_couple(oc.j, od.j, 2 * J))
        return 0;
    int phase = 1;
    if (a > b)
    {
        std::swap(a, b);
        std::swap(c, d);
        phase *= iphase((oa.j + ob.j + oc.j + od.j) / 2);
    }
    return phase * find_j2b_rmat(a, b, c, d, J);
}

double Hamiltonian::get_2bmonopole(int a, int b, int c, int d) const
{
    const auto &oa = jbasis.orbit(a);
    const auto &ob = jbasis.orbit(b);
    const auto &oc = jbasis.orbit(c);
    const auto &od = jbasis.orbit(d);
    if (!check_symmetry_2b_ptz(oa, ob, oc, od))
        return 0;
    double sum = 0.;
    int j_min = std::max(std::abs(oa.j - ob.j), std::abs(oc.j - od.j)) / 2;
    int j_max = std::min(oa.j + ob.j, oc.j + od.j) / 2;
    for (int J = j_min; J <= j_max; ++J)
    {
        sum += (2 * J + 1) * get_jvmat(a, b, c, d, J);
    }
    sum = sum / jbasis.norm(a, b) / jbasis.norm(c, d);
    return sum;
}

} // end namespace nucleus