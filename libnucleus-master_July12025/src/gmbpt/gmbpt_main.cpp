#include "GamowHartreeFock.hpp"
#include "cs_mbpt.hpp"
#include "gmbpt.hpp"
#include "mbpt.hpp"

using namespace std;
using namespace nucleus;
namespace fs = std::filesystem;

void load_data(const inifile &ini, CHamiltonian &cH, std::vector<COperator> &ops, string out_dir);

int main(int argc, char const *argv[])
{
    log_init(LogLevel::Info);
    string config_file = "config/gmbpt.ini";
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
    GMBPT_configs config;
    const auto &sec = ini.section("gmbpt");
    config.set_order(sec.get_string("order"));
    config.use_pade = false;
    config.shift_1b = sec.get_double("shift1b");
    config.shift_2b = sec.get_double("shift2b");
    string out_dir = sec.get_string("output_dir");
    if (out_dir.back() != '/')
        out_dir += "/";
    if (!fs::exists(out_dir))
        fs::create_directories(out_dir);
    string core_str = sec.get_string("core");
    string valence_space = sec.get_string("valence_space");
    string pole_orbits = sec.get_string("pole_orbits");
    config.core_orbits = parse_core_orbits(core_str);
    config.valence_orbits = parse_orbit_order(valence_space);
    config.pole_orbits = parse_orbit_order(pole_orbits);

    CHamiltonian cH;
    vector<COperator> ops;
    load_data(ini, cH, ops, out_dir);

    config.follow_order(cH.get_jbasis());

    cH.build_recouple_matrix();
    GMBPT gmbpt(&cH, config);

    for (auto &op : ops)
    {
        gmbpt.add_operator(std::move(op));
    }
    // for (auto &op : gmbpt.bare_ops1)
    // {
    //     op.save_IMSRG(out_dir + "add_op_HO_trans_HF_"+ op.name() + "_1b.dat","");
    // }
    // exit(0);
    log_info("solving effective single-particle energy...");
    gmbpt.solve1b_EKK();

    log_info("solving effective interaction...");
    gmbpt.solve2b_EKK();

    CHamiltonian vsH = gmbpt.get_valence_space_Hamiltonian();
    vsH.write_GSM(out_dir + "gsm_PN/");
    vsH.write_snt(out_dir + core_str + "_A" + "_bf.snt");

    //xuzc
    log_info("start trans to m-scheme");
    vsH.init_mscheme();
    log_info("m-scheme ok");
    vsH.single_hole_to_PP(false);//转换m-scheme下的矩阵元 单体的 ;true for proton hole
    log_info("m-scheme one-body ok");
    vsH.convert_m_to_j_scheme(true);// 将单体从m转为j 两体部分见suhon （9.24）只转换PN ;true for proton hole
    log_info("j-scheme ok");
    vsH.write_GSM(out_dir + "gsm_PP/");
    vsH.write_snt(out_dir + core_str + "_A" + "_af.snt");

    log_info("solving effective operators");
    gmbpt.eff_operators(out_dir);
    return 0;
}

vector<pair<Orbit, int>> get_reference(const inifile &ini);
vector<GamowContour> get_contour(const inifile &ini);

void load_data(const inifile &ini, CHamiltonian &cH, std::vector<COperator> &ops, string out_dir)
{
    const auto &sec = ini.section("hamiltonian");
    const string fmt = lowercase(sec.get_string("int_format"));
    const string sp_file = sec.get_string("sp_file");
    const string int_file = sec.get_string("int_file");
    log_info("reading interaction data...");
    if (fmt == "dump" || fmt == "ghf")
    {
        if (fmt == "dump")
            cH.load(int_file);
        else
        {
            CplxGHFReader reader(sp_file, int_file);
            cH.setup(reader);
        }
        for (const auto &[name, file] : ini.section("operator"))
        {
            COperator op(cH.get_jbasis());
            op.load_GHF(file, name);
            ops.emplace_back(std::move(op));
        }
        return;
    }
    const string fmt3b = lowercase(sec.get_string("3b_format"));
    const string tbme_file = sec.get_string("3b_file");
    const int E3max = sec.get_int("E3max");
    const string tbme_file_param = lowercase(sec.get_string("3b_file_param"));
    const string isotope_str = sec.get_string("isotope");
    const Isotope target = Isotope(isotope_str);
    if (!target.valid())
        log_error_stop("invalid target isotope: ", isotope_str);
    const double lawson_beta = sec.get_double("lawson_beta");

    const auto reference = get_reference(ini);
    // log_info(reference);
    int ref_Z = 0, ref_N = 0;
    for (const auto &[ob, num] : reference)
    {
        if (ob.tz == -1)
            ref_Z += num;
        else
            ref_N += num;
        // log_info(ob.tz,"  ",num);
    }
    log_info(ref_Z, ref_N);
    Isotope ref_iso = Isotope(ref_Z, ref_N);
    log_info("HartreeFock reference isotope: ", ref_iso.name());
    const auto contour_list = get_contour(ini);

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
        H.read_no2b(E3max, false, fmt3b, tbme_file, fEmax, fE3max);
    }
    log_info("solving Hartree-Fock...");

    HartreeFock hf(&H, reference);
    hf.solve();
    hf.print_orbits(10 + ref_iso.getA() / 2);
    log_info("Hartree-Fock energy = ", hf.eHF(), "MeV");
    GamowHartreeFock ghf(target.getA(), &hf, contour_list);
    ghf.solve();
    cH = ghf.transformed_Hamiltonian();
    log_info("set up operator in ho basis");
    const auto &opnames = ini.section("operator").get_string("inner");
    if (!(opnames.empty() || lowercase(opnames) == "none"))
    {
        for (const auto &name : split(opnames, ",", true))
        {
            Operator op(H.get_jbasis());
            
            op.setup_HO(name);
            op.save_IMSRG_bare(out_dir + "HO"+ op.name() + "_1b.dat","");
            // exit(0);
            COperator cop = ghf.transformed_Operator(op);
            
            cop.save_IMSRG(out_dir + "HO_trans_HF_"+ op.name() + "_1b.dat","");
            ops.emplace_back(std::move(cop));
            log_info("transformed_Operator: ", name);
            log_info("rme_convention: ", static_cast<int>(cop.convention()));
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
            // log_info(key);
            for (const auto &ob : orbits)
            {
                ret.emplace_back(ob, ob.j + 1);
                // log_info(ob.j + 1);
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
        // parse like (0.44,-0.17)/10--(0.88,0.0)/10--(4.0,0.0)/10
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
