#include "HamiltonianReader.hpp"

namespace nucleus
{

GHFReader::GHFReader(const std::string &spfile, const std::string &intfile)
{
    std::ifstream fp_sp(spfile);
    if (!fp_sp.is_open())
    {
        log_error_stop("failed to open single particle file: ", spfile);
    }
    int orbit_number = 0;
    std::string line;
    std::getline(fp_sp, line);
    orbit_number = std::stoi(split(line, " ", true).front());
    for (int i = 0; i < orbit_number; ++i)
    {
        int index, n, l, dj, tz;
        double er, ei;
        fp_sp >> line >> index >> n >> l >> dj >> tz >> er >> ei;
        fp_sp.ignore(1024, '\n');
        j_orbits.push_back(Orbit{index - 1, n, l, dj, dj, tz, er, ei});
    }
    fp_sp.close();
    fp_int = std::ifstream(intfile);
    if (!fp_int.is_open())
    {
        log_error_stop("failed to open interaction file: ", intfile);
    }
}

KshellSntReader::KshellSntReader(const std::string &fname, int valence_mass, double hbar_omega) : hbar_omega(hbar_omega)
{
    fp = std::ifstream(fname);
    if (!fp.is_open())
    {
        log_error_stop("failed to open snt file: ", fname);
    }
    std::string line = get_useful_line(fp);
    auto nums = split(line, " ", true);
    int Np = std::stoi(nums[0]);      // proton orbit number
    int Nn = std::stoi(nums[1]);      // neutron orbit number
    int core_np = std::stoi(nums[2]); // core proton number
    int core_nn = std::stoi(nums[3]); // core neutron number
    core = Isotope(core_np, core_nn);
    for (int i = 0; i < Nn + Np; ++i)
    {
        Orbit ob;
        fp >> ob.index >> ob.n >> ob.l >> ob.j >> ob.tz;
        ob.index -= 1; // c++ indeces starts from 0
        ob.m = 0;
        j_orbits.push_back(ob);
        fp.ignore(1024, '\n');
    }
    line = get_useful_line(fp);
    nums = split(line, " ", true);
    const int obme_number = std::stoi(nums[0]); // one-body matrix elements
    if (obme_number > j_orbits.size())
    {
        has_off_diag_1b = true;
    }
    for (int i = 0; i < obme_number; ++i)
    {
        int a, b;
        double v;
        fp >> a >> b >> v;
        a = a - 1;
        b = b - 1;
        h1b.emplace_back(V1bItem{a, b, v});
        if (a == b)
        {
            j_orbits[a].energy = v;
            j_orbits[a].ienergy = 0.;
        }
        fp.ignore(1024, '\n');
    }
    h1b_iter = h1b.cbegin();
    line = get_useful_line(fp);
    nums = split(line, " ", true);
    tbme_number = std::stoi(nums[0]); // interaction lines;
    mass_scale = 1.0;
    int methods2 = std::stoi(nums[1]); // see kshell's README for details
    if (methods2 != 0)
    {
        int A0 = std::stoi(nums[2]);
        double mass_dependence_factor = std::stod(nums[3]);
        double mass = core_np + core_nn + valence_mass;
        mass_scale = std::pow(mass / double(A0), mass_dependence_factor);
    }
    tbme_idx = 0;
}

OsloReader::OsloReader(const std::string &sp_file, const std::string &int_file, int A, double beta)
    : A(A), beta(beta), ho(0.0)
{
    std::ifstream fp_sp(sp_file);
    if (!fp_sp.is_open())
    {
        log_error_stop("failed to open single particle file: ", sp_file);
    }
    skip_lines(fp_sp, 2);
    std::string line;
    std::getline(fp_sp, line);
    auto nums = split(line, " ", true);
    hbar_omega = std::stod(nums.back()); // hbar omega
    ho.set_hw(hbar_omega);
    skip_lines(fp_sp, 7);

    std::vector<Orbit> j_orbits;
    while (std::getline(fp_sp, line))
    {
        if (line.empty())
            break;
        nums = split(line, " ", true);
        Orbit ob;
        ob.index = std::stoi(nums[1]) - 1; // c++ indeces starts from 0
        ob.n = std::stoi(nums[2]);
        ob.l = std::stoi(nums[3]);
        ob.j = std::stoi(nums[4]);
        ob.tz = std::stoi(nums[5]);
        // int phonon_number = std::stoi(nums[6]);
        ob.energy = std::stod(nums[7]);
        ob.energy = (1. + (beta - 1.) / A) * ob.energy;
        ob.ienergy = 0.;
        j_orbits.push_back(ob);
    }
    fp_sp.close();
    basis = JBasisSet(j_orbits, hbar_omega);

    // 计算完并存下来 h1b
    for (int ch_idx = 0; ch_idx < basis.j1b_channel_number(); ++ch_idx)
    {
        const auto &ch = basis.j1b_channel(ch_idx);
        if (ch.empty())
            continue;
        const auto ch_size = ch.size();
        for (int bra = 0; bra < ch_size; ++bra)
        {
            int a = ch[bra];
            for (int ket = bra; ket < ch_size; ++ket)
            {
                int b = ch[ket];
                int na = basis.orbit(a).n;
                int nb = basis.orbit(b).n;
                int la = basis.orbit(a).l; // lb = la
                double t = hbar_omega * ho.numEk(na, nb, la);
                double u = hbar_omega * ho.numVho(na, nb, la);
                double h = (1. - (1. - beta) / A) * t + beta / A * u;
                h1b.push_back(V1bItem{a, b, h});
            }
        }
    }
    h1b_iter = h1b.cbegin();

    // open interaction file
    fp_int = std::ifstream(int_file);
    if (!fp_int.is_open())
    {
        log_error_stop("failed to open interaction file: ", int_file);
    }
    skip_lines(fp_int, 5);
    std::getline(fp_int, line);
    nums = split(line, " ", true);
    tbme_number = std::stoi(nums[nums.size() - 4]);
    skip_lines(fp_int, 2);
    pos = 0;
}

BareOsloReader::BareOsloReader(const double hw, const int Emax, const std::string &int_file) : ho(hw)
{
    hbar_omega = hw;
    basis = ho.make_ho_basis(Emax);
    // open interaction file
    fp_int.open(int_file);
    if (!fp_int.is_open())
    {
        log_error_stop("failed to open interaction file: ", int_file);
    }
    skip_lines(fp_int, 5);
    std::string line;
    std::getline(fp_int, line);
    auto nums = split(line, " ", true);
    tbme_number = std::stoi(nums[nums.size() - 4]);
    skip_lines(fp_int, 2);
    pos = 0;
}

void OsloPack::make_pack(const double hw, const int Nmax, const std::string &txtfname, const std::string &binfname)
{
    std::ifstream fp_txt(txtfname);
    if (!fp_txt.is_open())
    {
        log_error_stop("failed to open interaction file: ", txtfname);
    }
    skip_lines(fp_txt, 5);
    std::string line;
    std::getline(fp_txt, line);
    auto nums = split(line, " ", true);
    const int tbme_number = std::stoi(nums[nums.size() - 4]);
    skip_lines(fp_txt, 2);

    HarmonicOscillator ho(hw);
    JBasisSet jbasis = ho.make_ho_basis(Nmax, "Oslo");
    const int orbit_num = jbasis.orbit_number();

    std::ofstream fp_bin(binfname, std::ios::binary);
    fp_bin.write("oslopack", 8 * sizeof(char));
    fp_bin.write(reinterpret_cast<const char *>(&hw), sizeof(double));
    fp_bin.write(reinterpret_cast<const char *>(&orbit_num), sizeof(int));
    for (int a = 0; a < orbit_num; ++a)
    {
        const Orbit &ob = jbasis.orbit(a);
        fp_bin.write(reinterpret_cast<const char *>(&ob.n), sizeof(int));
        fp_bin.write(reinterpret_cast<const char *>(&ob.l), sizeof(int));
        fp_bin.write(reinterpret_cast<const char *>(&ob.j), sizeof(int));
        fp_bin.write(reinterpret_cast<const char *>(&ob.tz), sizeof(int));
        fp_bin.write(reinterpret_cast<const char *>(&ob.energy), sizeof(double));
    }
    fp_bin.write(reinterpret_cast<const char *>(&tbme_number), sizeof(int));
    for (int i = 0; i < tbme_number; ++i)
    {
        int tz, parity, J, a, b, c, d;
        float v, hcom, rirj, pipj;
        fp_txt >> tz >> parity >> J >> a >> b >> c >> d >> v >> hcom >> rirj >> pipj;
        Item item;
        item.J = J / 2;
        item.a = a - 1;
        item.b = b - 1;
        item.c = c - 1;
        item.d = d - 1;
        item.dummy = 0;
        item.v = v;
        item.hcom = hcom;
        item.rirj = rirj;
        item.pipj = pipj;
        fp_bin.write(reinterpret_cast<const char *>(&item), sizeof(Item));
    }
    fp_txt.close();
    fp_bin.close();
    log_info("finished writing ", binfname);
}

OsloPack::Reader::Reader(const std::string &int_file, int A, double beta) : A(A), beta(beta)
{
    // open interaction file
    fp_int = std::ifstream(int_file, std::ios::binary);
    if (!fp_int.is_open())
    {
        log_error_stop("failed to open interaction file: ", int_file);
    }
    char header[8];
    fp_int.read(header, 8 * sizeof(char));
    const auto header_view = std::string_view(header, 8);
    if (header_view != "oslopack")
    {
        log_error_stop("invalid oslopack file: ", int_file);
    }
    fp_int.read(reinterpret_cast<char *>(&hbar_omega), sizeof(double));
    int orbit_num;
    fp_int.read(reinterpret_cast<char *>(&orbit_num), sizeof(int));
    std::vector<Orbit> j_orbits;
    for (int a = 0; a < orbit_num; ++a)
    {
        Orbit ob;
        fp_int.read(reinterpret_cast<char *>(&ob.n), sizeof(int));
        fp_int.read(reinterpret_cast<char *>(&ob.l), sizeof(int));
        fp_int.read(reinterpret_cast<char *>(&ob.j), sizeof(int));
        fp_int.read(reinterpret_cast<char *>(&ob.tz), sizeof(int));
        fp_int.read(reinterpret_cast<char *>(&ob.energy), sizeof(double));
        ob.index = a;
        ob.m = 0;
        ob.ienergy = 0.;
        j_orbits.push_back(ob);
    }
    basis = JBasisSet(j_orbits, hbar_omega);
    HarmonicOscillator ho(hbar_omega);
    // 计算完并存下来 h1b
    for (int ch_idx = 0; ch_idx < basis.j1b_channel_number(); ++ch_idx)
    {
        const auto &ch = basis.j1b_channel(ch_idx);
        if (ch.empty())
            continue;
        const auto ch_size = ch.size();
        for (int bra = 0; bra < ch_size; ++bra)
        {
            int a = ch[bra];
            for (int ket = bra; ket < ch_size; ++ket)
            {
                int b = ch[ket];
                int na = basis.orbit(a).n;
                int nb = basis.orbit(b).n;
                int la = basis.orbit(a).l; // lb = la
                double t = hbar_omega * ho.numEk(na, nb, la);
                double u = hbar_omega * ho.numVho(na, nb, la);
                double h = (1. - (1. - beta) / A) * t + beta / A * u;
                h1b.push_back(V1bItem{a, b, h});
            }
        }
    }
    h1b_iter = h1b.cbegin();
    fp_int.read(reinterpret_cast<char *>(&tbme_number), sizeof(int));
    pos = 0;
}

CplxGHFReader::CplxGHFReader(const std::string &spfile, const std::string &intfile)
{
    std::ifstream fp_sp(spfile);
    if (!fp_sp.is_open())
    {
        log_error_stop("failed to open single particle file: ", spfile);
    }
    int orbit_number = 0;
    std::string line;
    std::getline(fp_sp, line);
    orbit_number = std::stoi(split(line, " ", true).front());
    for (int i = 0; i < orbit_number; ++i)
    {
        int index, n, l, dj, tz;
        double er, ei;
        fp_sp >> line >> index >> n >> l >> dj >> tz >> er >> ei;
        fp_sp.ignore(1024, '\n');
        j_orbits.push_back(Orbit{index - 1, n, l, dj, dj, tz, er, ei});
    }
    fp_sp.close();
    fp_int = std::ifstream(intfile);
    if (!fp_int.is_open())
    {
        log_error_stop("failed to open interaction file: ", intfile);
    }
}

FgmbptReader::FgmbptReader(const std::string &spfile, const std::string &intfile)
{
    fp_sp = std::ifstream(spfile);
    if (!fp_sp.is_open())
    {
        log_error_stop("failed to open single particle file: ", spfile);
    }
    int orbit_number = 0;
    fp_sp >> orbit_number;
    std::vector<Orbit> j_orbits;
    for (int i = 0; i < orbit_number; ++i)
    {
        int index, temp, n, l, j, tz;
        double er, ei;
        fp_sp >> index >> temp >> temp >> temp >> n >> l >> j >> tz >> er >> ei;
        if (j == 1) // 凑合用吧，这玩意儿太奇怪了
            n += 1;
        j_orbits.push_back(Orbit{index - 1, n, l, j, j, tz, er, ei});
    }
    std::sort(j_orbits.begin(), j_orbits.end(), [](const Orbit &a, const Orbit &b) { return a.index < b.index; });
    basis = JBasisSet(j_orbits);
    num_1b = (basis.orbit_number() * (basis.orbit_number() + 1)) / 2;
    log_info("number of 1b matrix elements: ", num_1b);

    fp_int = std::ifstream(intfile);
    if (!fp_int.is_open())
    {
        log_error_stop("failed to open interaction file: ", intfile);
    }
    fp_int >> num_2b;
    log_info("number of 2b matrix elements: ", num_2b);
    pos_1b = 0;
    pos_2b = 0;
}

} // end namespace nucleus