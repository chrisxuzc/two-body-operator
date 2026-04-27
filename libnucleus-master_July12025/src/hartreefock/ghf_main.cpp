#include "GamowHartreeFock.hpp"

using namespace std;
using namespace nucleus;
namespace fs = std::filesystem;

vector<pair<Orbit, int>> get_reference(const inifile &ini);
vector<GamowContour> get_contour(const inifile &ini);

int main(int argc, char const *argv[])
{
    log_init(LogLevel::Info);
    string config_file = "config/ghf.ini";
    if (argc > 1)
    {
        config_file = argv[1];
    }
    log_info("using config file: ", config_file);
    const int thread_number = omp_get_num_procs();
    omp_set_num_threads(thread_number);
    log_info("using ", thread_number, " threads");
    const auto ini = inifile(config_file);
    if (!ini.good())
        log_error_stop(ini.error());
    const auto &sec = ini.section("hamiltonian");
    const string fmt = lowercase(sec.get_string("int_format"));
    const string sp_file = sec.get_string("sp_file");
    const string int_file = sec.get_string("int_file");
    const string fmt3b = lowercase(sec.get_string("3b_format"));
    const string tbme_file = sec.get_string("3b_file");
    const int E3max = sec.get_int("E3max");
    const string tbme_file_param = lowercase(sec.get_string("3b_file_param"));

    const string isotope_str = sec.get_string("isotope");
    const Isotope target = Isotope(isotope_str);
    if (!target.valid())
        log_error_stop("invalid target isotope: ", isotope_str);
    const double lawson_beta = sec.get_double("lawson_beta");

    const auto &ghf_sec = ini.section("ghf");
    const string hf_type = lowercase(ghf_sec.get_string("hf_type"));
    const bool basis_only = ghf_sec.get_bool("basis_only");
    const string output_type = lowercase(ghf_sec.get_string("output_type"));
    const string output_file = ghf_sec.get_string("output_file");
    const fs::path out_dir = fs::path(output_file).parent_path();
    if (!fs::exists(out_dir))
        fs::create_directories(out_dir);

    const auto reference = get_reference(ini);
    int ref_Z = 0, ref_N = 0;
    for (const auto &[ob, num] : reference)
    {
        if (ob.tz == -1)
            ref_Z += num;
        else
            ref_N += num;
    }
    Isotope ref_iso = Isotope(ref_Z, ref_N);
    log_info("HartreeFock reference isotope: ", ref_iso.name());
    const auto contour_list = get_contour(ini);

    log_info("reading interaction data...");
    Hamiltonian H;
    if (fmt == "oslo")
    {
        OsloReader reader(sp_file, int_file, target.getA(), lawson_beta);
        H.setup(reader);
    }
    else if (fmt == "me2j")
    {
        const double hbar_omega = sec.get_double("hbar_omega");
        const int fEmax = sec.get_int("fEmax");
        H.read_me2j(int_file, hbar_omega, fEmax);
        if (sec.has_key("Emax"))
        {
            const int Emax = sec.get_int("Emax");
            H.truncate(Emax);
        }
        H.add_Trel(target.getA(), lawson_beta);
    }
    else if (fmt == "minipack")
    {
        H.read_minipack(int_file, target.getA(), lawson_beta);
    }
    else
    {
        log_error_stop("unsupport interaction format: ", fmt);
    }

    if (sec.has_key("Emax"))
    {
        const int Emax = sec.get_int("Emax");
        H.truncate(Emax);
    }

    wigner_init(H.get_jbasis().max_j(), "Jmax", 9);

    if (fmt3b.empty() || fmt3b == "none")
    {
        log_info("no three-body interaction");
    }
    else
    {
        log_info("reading three-body interaction data...");
        int fEmax = H.get_jbasis().max_2n_l();
        int fE3max = E3max;
        if (!tbme_file_param.empty() && tbme_file_param != "none")
        {
            auto nums = split(tbme_file_param, ",");
            if (nums.size() == 1)
                fE3max = std::stoi(nums[0]);
            else if (nums.size() == 2)
            {
                fEmax = std::stoi(nums[0]);
                fE3max = std::stoi(nums[1]);
            }
            else
            {
                log_error_stop("invalid 3b_file_param: ", tbme_file_param);
            }
        }
        H.read_no2b(E3max, basis_only, fmt3b, tbme_file, fEmax, fE3max);
    }

    log_info("solving Hartree-Fock...");
    HartreeFock hf(&H, reference);
    hf.solve();
    hf.print_orbits(10 + ref_iso.getA() / 2);
    log_info("Hartree-Fock energy = ", hf.eHF(), "MeV");

    if (hf_type == "hf" || hf_type == "hartreefock")
    {
        if (basis_only)
        {
            return 0;
        }
        hf.transform(H);
        if (output_type == "snt")
            H.write_snt(output_file);
        else if (output_type == "dump")
            H.dump(output_file);
        else
        {
            log_warn("unsupport output type: ", output_type, ", use dump");
            H.dump(output_file);
        }
    }
    else
    {
        log_info("solving Gamow-Hartree-Fock...");
        GamowHartreeFock ghf(target.getA(), &hf, contour_list);
        ghf.solve();
        log_info("Gamow-Hartree-Fock energy = ", ghf.eGHF(), "MeV");
        if (basis_only)
            return 0;
        CHamiltonian cH = ghf.transformed_Hamiltonian();
        if (output_type == "snt")
            cH.write_snt(output_file);
        else if (output_type == "dump")
            cH.dump(output_file);
        else
        {
            log_warn("unsupport output type: ", output_type, ", use dump");
            cH.dump(output_file);
        }
    }
}

vector<pair<Orbit, int>> get_reference(const inifile &ini)
{
    vector<pair<Orbit, int>> ret;
    int count = 0;
    for (const auto &[key, value] : ini.section("ghf.reference"))
    {
        if (count == 0)
        {
            auto iso = Isotope(key);
            if (!iso.valid())
                log_error_stop("get_reference: first item is not a valid Isotope: ", key);
            if (iso.getA() != std::stoi(value))
                log_warn("warning: nucleon number is different with given Isotope");
            auto orbits = parse_core_orbits(key);
            for (const auto &ob : orbits)
            {
                ret.emplace_back(ob, ob.j + 1);
            }
        }
        else
        {
            Orbit ob = parse_tz_orbit(key);
            int num = std::stoi(value);
            if (num < 0 || num > ob.j + 1)
            {
                log_error_stop("invalid particle number in orbit: ", key);
            }
            ret.emplace_back(ob, num);
        }
        ++count;
    }
    return ret;
}

vector<GamowContour> get_contour(const inifile &ini)
{
    vector<GamowContour> ret;
    for (const auto &[channel, line] : ini.section("ghf.contour"))
    {
        Orbit ob = parse_channel(channel);
        GamowContour contour;
        contour.l = ob.l;
        contour.j = ob.j;
        contour.tz = ob.tz;
        // parse like (0.44,-0.17)/10->(0.88,0.0)/10->(4.0,0.0)/10
        vector<string> points = split(line, "->", true);
        if (points.size() != 3)
        {
            log_error_stop("invalid contour line: ", line);
        }
        for (int i = 0; i < 3; ++i)
        {
            vector<string> parts = split(points[i], "/", true);
            if (parts.size() != 2)
            {
                log_error_stop("invalid contour point: ", points[i]);
            }
            contour.number[i] = std::stoi(parts[1]);
            string point = parts[0].substr(1, parts[0].size() - 2);
            vector<string> nums = split(point, ",", true);
            double re = std::stod(nums[0]);
            double im = std::stod(nums[1]);
            contour.points[i] = std::complex<double>(re, im);
        }
        ret.push_back(contour);
    }
    return ret;
}
