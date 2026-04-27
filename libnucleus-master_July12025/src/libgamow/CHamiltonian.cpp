#include "CHamiltonian.hpp"

namespace nucleus
{

void CHamiltonian::setup(InteractionReader &reader)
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
}

void CHamiltonian::setup(CplxInteractionReader &reader)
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
                if (item.vr != 0. || item.vi != 0.)
                    log_warn("1b interaction is not JPTz symmetric: ", item.a, ",", item.b, ",", z64(item.vr, item.vi));
                continue;
            }
            auto [index, bra, ket] = jbasis.h1b_index(item.a, item.b);
            ch_j1b_vmat[index](bra, ket) = z64(item.vr, item.vi);
            ch_j1b_vmat[index](ket, bra) = z64(item.vr, item.vi);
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
        ch_j2b_vmat[index](bra, ket) = double(phase) * z64(item.vr, item.vi);
        ch_j2b_vmat[index](ket, bra) = double(phase) * z64(item.vr, item.vi);
    }
}

void CHamiltonian::write_snt(const std::string &fname) const
{
    std::FILE *fp = std::fopen(fname.c_str(), "w");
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
            z64 e = jbasis.orbit(a).energy;
            std::fprintf(fp, "%3d %3d%16.8f%16.8f\n", index_map[a], index_map[a], e.real(), e.imag());
        }
    }
    else
    {
        std::fprintf(fp, "%6ld%4d\n", j1b_vmat_number(), 0);
        Eigen::MatrixXcd h1 = Eigen::MatrixXcd::Zero(jbasis.orbit_number(), jbasis.orbit_number());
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
                    z64 v = ch_j1b_vmat[channel_index](a_idx, c_idx);
                    h1(a, c) = v;
                    h1(c, a) = v;
                }
            }
        }
        for (int a = 0; a < jbasis.orbit_number(); ++a)
        {
            z64 v = h1(a, a);
            std::fprintf(fp, "%3d %3d%16.8f%16.8f\n", index_map[a], index_map[a], v.real(), v.imag());
        }
        for (int a = 0; a < jbasis.orbit_number(); ++a)
        {
            const auto &oa = jbasis.orbit(a);
            for (int c = a + 1; c < jbasis.orbit_number(); ++c)
            {
                const auto &oc = jbasis.orbit(c);
                if (!check_symmetry_1b_jptz(oa, oc))
                    continue;
                z64 v = h1(a, c);
                std::fprintf(fp, "%3d %3d%16.8f%16.8f\n", index_map[a], index_map[c], v.real(), v.imag());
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
                        z64 v = ch_j2b_vmat[channel_index](ab_idx, cd_idx);
                        std::fprintf(fp, "%3d %3d %3d %3d %4d%18.8f%18.8f\n", a, b, c, d, J, v.real(), v.imag());
                    }
                }
            }
        }
    }
    std::fclose(fp);
    log_info("finished writing to snt file: ", fname);
}

void CHamiltonian::write_GSM(std::string gsm_dir) const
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
                        fp1b << gsm_name(oa) << " " << gsm_name(oc) << " " << v << std::endl;
                    }
                    else
                    {
                        fn1b << gsm_name(oa) << " " << gsm_name(oc) << " " << v << std::endl;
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
                fp1b << gsm_name(ob) << " " << gsm_name(ob) << " " << v << std::endl;
            }
            else
            {
                fn1b << gsm_name(ob) << " " << gsm_name(ob) << " " << v << std::endl;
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
            auto a_name = gsm_name(oa);
            auto b_name = gsm_name(ob);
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
                auto c_name = gsm_name(oc);
                auto d_name = gsm_name(od);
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

void CHamiltonian::allocate_j2b(bool has_onebody)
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
            ch_j1b_vmat[ch_idx] = Eigen::MatrixXcd::Zero(N, N);
        }
    }
    ch_j2b_vmat.resize(jbasis.j2b_channel_number());
    for (int index = 0; index < jbasis.j2b_channel_number(); ++index)
    {
        const auto &ch = jbasis.j2b_channel(index);
        const auto N = ch.size();
        ch_j2b_vmat[index] = Eigen::MatrixXcd::Zero(N, N);
    }
}

CHamiltonian CHamiltonian::reroder_to(const std::vector<Orbit> &orbits) const
{
    if (orbits.size() != jbasis.orbit_number())
    {
        log_error_stop("CHamiltonian::reroder_to: orbits.size() != jbasis.orbit_number()");
    }
    std::vector<int> index_map(jbasis.orbit_number());
    for (int idx = 0; idx < orbits.size(); ++idx)
    {
        const auto &ob = orbits[idx];
        const int a = find_j_orbit(jbasis.get_orbits(), ob);
        if (a < 0)
        {
            log_error_stop("CHamiltonian::reroder_to: can't find orbit: ", orbit_tz_name(ob));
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
                log_error_stop("CHamiltonian::reroder_to: orbits not match");
            }
        }
    }
    CHamiltonian ham;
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
                    const z64 v = get_j1b(aidx, bidx);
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
                const z64 v = get_jvmat(aidx, bidx, cidx, didx, ch.J);
                ham.ch_j2b_vmat[ch_idx](ab_idx, cd_idx) = v;
                ham.ch_j2b_vmat[ch_idx](cd_idx, ab_idx) = v;
            }
        }
    }
    return ham;
}

void CHamiltonian::dump(const std::string &fname) const
{
    std::ofstream fp(fname, std::ios::binary);
    if (!fp.is_open())
        log_info("failed to open file: ", fname);
    const double hbar_omega = jbasis.get_hbar_omega();
    const int orbit_num = jbasis.orbit_number();
    const int store_onebody = this->has_onebody();
    const int core_Z = core.getZ();
    const int core_N = core.getN();
    fp.write("chamdump", 8 * sizeof(char));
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
        fp.write(reinterpret_cast<const char *>(&ob.ienergy), sizeof(double));
    }
    fp.write(reinterpret_cast<const char *>(&zero_body), sizeof(z64));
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
                    const z64 v = ch_j1b_vmat[ch_idx](bra, ket);
                    fp.write(reinterpret_cast<const char *>(&v), sizeof(z64));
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
                const z64 v = ch_j2b_vmat[ch_idx](bra, ket);
                fp.write(reinterpret_cast<const char *>(&v), sizeof(z64));
            }
        }
    }
    fp.close();
    log_info("finished dumping to file: ", fname);
}

void CHamiltonian::load(const std::string &fname)
{
    std::ifstream fp(fname, std::ios::binary);
    if (!fp.is_open())
        log_info("failed to open file: ", fname);
    double hbar_omega;
    int orbit_num, store_onebody, core_Z, core_N;
    char header[8];
    fp.read(header, 8 * sizeof(char));
    const auto header_view = std::string_view(header, 8);
    if (header_view != "chamdump")
        log_error_stop("CHamiltonian::load: invalid file format ", header_view);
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
        fp.read(reinterpret_cast<char *>(&ob.ienergy), sizeof(double));
        ob.index = a;
        ob.m = 0;
        j_orbits.push_back(ob);
    }
    jbasis = JBasisSet(j_orbits, hbar_omega);
    wigner_init(jbasis.max_j(), "Jmax", 9);
    fp.read(reinterpret_cast<char *>(&zero_body), sizeof(z64));
    if (store_onebody)
    {
        ch_j1b_vmat.resize(jbasis.j1b_channel_number());
        for (int ch_idx = 0; ch_idx < jbasis.j1b_channel_number(); ++ch_idx)
        {
            const auto &ch = jbasis.j1b_channel(ch_idx);
            if (ch.empty())
                continue;
            const auto ch_size = ch.size();
            ch_j1b_vmat[ch_idx] = Eigen::MatrixXcd::Zero(ch_size, ch_size);
            for (int bra = 0; bra < ch_size; ++bra)
            {
                for (int ket = bra; ket < ch_size; ++ket)
                {
                    z64 v;
                    fp.read(reinterpret_cast<char *>(&v), sizeof(z64));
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
        ch_j2b_vmat[ch_idx] = Eigen::MatrixXcd::Zero(ch_size, ch_size);
        for (int bra = 0; bra < ch_size; ++bra)
        {
            for (int ket = bra; ket < ch_size; ++ket)
            {
                z64 v;
                fp.read(reinterpret_cast<char *>(&v), sizeof(z64));
                ch_j2b_vmat[ch_idx](bra, ket) = v;
                ch_j2b_vmat[ch_idx](ket, bra) = v;
            }
        }
    }
    fp.close();
    log_info("finished loading from file: ", fname);
}

void CHamiltonian::init_mscheme()
{
    mbasis = MBasisSet(jbasis);
    ch_m1b_vmat.resize(mbasis.m1b_channel_number());
    // log_info("channel num: ",mbasis.m1b_channel_number());
    for (int ch_idx = 0; ch_idx < mbasis.m1b_channel_number(); ++ch_idx)
    {
        const auto &ch = mbasis.m1b_channel(ch_idx);
        if (ch.empty()) continue;
        const auto ch_size = ch.size();
    // log_info("channel size: ",ch_size);
        ch_m1b_vmat[ch_idx] = Eigen::MatrixXcd::Zero(ch_size, ch_size);
        // for (const int a : ch)
        // {
        //     const int a_jidx = mbasis.morbit(a).index;
        //     for (const int b : ch)
        //     {
        //         const int b_jidx = mbasis.morbit(b).index;
        //         ch_m1b_vmat[ch_idx](a, b) = get_j1b(a_jidx, b_jidx);
        //     }
        // }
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
    // log_info("check000 ok");
    ch_m2b_vmat.resize(mbasis.m2b_channel_number());
    // log_info("channel num: ",mbasis.m2b_channel_number());
#pragma omp parallel for schedule(dynamic)
    for (int ch_idx = 0; ch_idx < mbasis.m2b_channel_number(); ++ch_idx)
    {
        const auto &ch = mbasis.m2b_channel(ch_idx);
        if (ch.empty()) continue;
        const auto ch_size = ch.size();
        ch_m2b_vmat[ch_idx] = Eigen::MatrixXcd::Zero(ch_size, ch_size);
        for (int ab_idx = 0; ab_idx < ch_size; ++ab_idx)
        {
            const auto [a, b] = ch[ab_idx];
            for (int cd_idx = 0; cd_idx < ch_size; ++cd_idx)
            {
                const auto [c, d] = ch[cd_idx];
                const z64 v = calc_mvmat(a, b, c, d);
                // log_info("a: ",a,"  b: ",b,"  c: ",c,"  d: ",d,"  v: ",v);
                ch_m2b_vmat[ch_idx](ab_idx, cd_idx) = v;
                ch_m2b_vmat[ch_idx](cd_idx, ab_idx) = v;
            }
        }
    }
    // log_info("check002 ok");
    // exit(0);
}


//xuzc start

// trans the proton hole neutron particle interaction into pp space interaction
// [1] (3.43)
void CHamiltonian::single_hole_to_PP(bool is_p)
{
    log_info("start change particle hole interaction to PP interaction");
    // setup H_helper
    CHamiltonian H_helper;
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
    z64 BE_change = 0;
    // calculate the only proton part, third and fourth part of (3.43)
    if (is_p)
    {
        log_info("Trans proton hole to particle");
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

                // log_info("check00 a: ",a," c: ",c," oam: ",oa.m," ocm: ",oc.m);
                
                //third part of (3.43)
                if (index_map[a] <= p_ob_num && index_map[c] <= p_ob_num )
                {
                    // h^{p}_{\beta\alpha}
                    z64 val = H_helper.get_m1b(c,a);
                    BE_change+=val;// part1
                    // log_info("a,c: ", oa.j, ",", oc.j);
                    z64 val1 = 0;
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
                    z64 val = H_helper.get_m1b(a,c);
                    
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
        log_info("Trans neutron hole to particle");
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

                // log_info("check00 a: ",a," c: ",c," oam: ",oa.m," ocm: ",oc.m);
                
                //third part of (3.43)
                //现在只要中子
                if (index_map[a] > p_ob_num && index_map[c] > p_ob_num )
                {
                    // h^{p}_{\beta\alpha}
                    z64 val = H_helper.get_m1b(c,a);
                    BE_change+=val;// part1
                    // log_info("a,c: ", oa.j, ",", oc.j);
                    z64 val1 = 0;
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
                    z64 val = H_helper.get_m1b(a,c);
                    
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
// xuzc Aug4,2025 Use (1.34) to do it
// Ref[1] (1.34)

void CHamiltonian::convert_m_to_j_scheme(bool use_JJ_pn)
{
    log_info("start change particle hole interaction to PP interaction");
    // setup H_helper
    CHamiltonian H_helper;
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
    H_helper.ch_m1b_vmat = ch_m1b_vmat;
    H_helper.ch_m2b_vmat = ch_m2b_vmat;

    

    // change 1 b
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
            for (int ket = 0; ket < ch_size; ++ket)
            {
                const int b = ch[ket];
                const int idx_a = jbasis.orbit(a).index; // lb = la
                const int idx_b = jbasis.orbit(b).index; // lb = la
                z64 h = 0;
                for (int xx = 0; xx < mbasis.m_orbit_number(); ++xx)
                {
                    const auto &oxx = mbasis.morbit(xx);
                    if (oxx.index != idx_a) continue;
                    for (int yy = 0; yy < mbasis.m_orbit_number(); ++yy)
                    {
                        const auto &oyy = mbasis.morbit(yy);
                        if (oyy.index != idx_b) continue;
                        h = get_m1b(xx,yy);
                        break;
                    }
                break;
                }
                ch_j1b_vmat[ch_idx](bra, ket) = h;
            }
        }
    }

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
                    // log_info("check000");
                    if (ch.empty())
                        continue;
                    // log_info("check001");
                    const int ch_size = ch.size();
                    for (int ab_idx = 0; ab_idx < ch_size; ++ab_idx)
                    {
                        auto [a, b] = ch[ab_idx];

                        const auto &oa = jbasis.orbit(a);
                        const auto &ob = jbasis.orbit(b);
                    // log_info("is_neutron(oa): ",is_neutron(oa));
                    // log_info("is_neutron(ob): ",is_neutron(ob));
                    //     if (is_neutron(oa)) continue;
                    //     if (is_proton(ob)) continue;
                    // log_info("check002");
                        for (int cd_idx = ab_idx; cd_idx < ch_size; ++cd_idx)
                        {
                            auto [c, d] = ch[cd_idx];
                            const auto &oc = jbasis.orbit(c);
                            const auto &od = jbasis.orbit(d);
                            z64 v = 0;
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



//xuzc end

z64 CHamiltonian::calc_mvmat(int a, int b, int c, int d) const
{
    if (a == b && c == d)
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

    z64 mv = 0;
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
        const z64 jv = phase * find_j2b_vmat(a, b, c, d, j);
        mv += jv * CG(ja, jb, 2 * j, ma, mb, ma + mb) * CG(jc, jd, 2 * j, mc, md, mc + md);
    }
    return mv;
}

z64 CHamiltonian::get_m1b(int a, int b) const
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

z64 CHamiltonian::get_mvmat(int a, int b, int c, int d) const
{
    if (a == b && c == d)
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
    return double(phase) * find_m2b_vmat(a, b, c, d);
}

z64 CHamiltonian::get_j1b(int a, int b) const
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

z64 CHamiltonian::get_jvmat(int a, int b, int c, int d, int J) const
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
    return double(phase) * find_j2b_vmat(a, b, c, d, J);
}

void CHamiltonian::set_jvmat(int a, int b, int c, int d, int J, z64 v)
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
    ch_j2b_vmat[index](bra, ket) = double(phase) * v;
    ch_j2b_vmat[index](ket, bra) = double(phase) * v;
}

z64 CHamiltonian::get_jvmat_unnorm(int a, int b, int c, int d, int J) const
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

void CHamiltonian::build_recouple_matrix()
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
                if (a > b) // bra only allow a <= b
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
        ch_j2b_rmat[ch_idx] = Eigen::MatrixXcd::Zero(N_bra, N_ket);
    }

#pragma omp parallel for schedule(dynamic)
    for (int index = 0; index < jbasis.j2b_channel_number(); ++index)
    {
        const auto &ch_bra = rmat_bra.channels[index];
        if (ch_bra.empty())
            continue;
        const auto &ch_ket = rmat_ket.channels[index];
        const auto N_bra = ch_bra.size();
        const auto N_ket = ch_ket.size();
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
                z64 r = 0;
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

z64 CHamiltonian::get_recouple_jvmat(int a, int b, int c, int d, int J) const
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
        phase = iphase((oa.j + ob.j + oc.j + od.j) / 2);
    }
    return phase * find_j2b_rmat(a, b, c, d, J);
}

z64 CHamiltonian::get_2bmonopole(int a, int b, int c, int d) const
{
    const auto &oa = jbasis.orbit(a);
    const auto &ob = jbasis.orbit(b);
    const auto &oc = jbasis.orbit(c);
    const auto &od = jbasis.orbit(d);
    if (!check_symmetry_2b_ptz(oa, ob, oc, od))
        return 0;
    z64 sum = 0.;
    int j_min = std::max(std::abs(oa.j - ob.j), std::abs(oc.j - od.j)) / 2;
    int j_max = std::min(oa.j + ob.j, oc.j + od.j) / 2;
    for (int J = j_min; J <= j_max; ++J)
    {
        sum += double(2 * J + 1) * get_jvmat(a, b, c, d, J);
    }
    sum = sum / jbasis.norm(a, b) / jbasis.norm(c, d);
    return sum;
}

} // end namespace nucleus