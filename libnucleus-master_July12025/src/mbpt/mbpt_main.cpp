#include "HartreeFock.hpp"
#include "Operator.hpp"
#include "cs_mbpt.hpp"
#include "matrixfunc.hpp"
#include "mbpt.hpp"
#include <omp.h>

using namespace nucleus;
using namespace std;
namespace fs = std::filesystem;

Isotope load_data(const inifile &ini, Hamiltonian &H, std::vector<Operator> &ops, string out_dir);

int main(int argc, char const *argv[])
{
    log_init(LogLevel::Info);
    string config_file = "config/mbpt.ini";
    if (argc > 1)
    {
        config_file = argv[1];
    }
    log_info("using config file: ", config_file);
    const int thread_number = omp_get_num_procs();
    omp_set_num_threads(thread_number);
    log_info("using ", thread_number, " threads");
    auto ini = inifile(config_file);
    if (!ini.good())
        log_error_stop(ini.error());
    MBPT_configs config;
    const auto &sec = ini.section("mbpt");
    config.set_order(sec.get_string("order"));
    config.use_pade = sec.get_bool("pade");
    config.shift_1b = sec.get_double("shift1b");
    config.shift_2b = sec.get_double("shift2b");
    string out_dir = sec.get_string("output_dir");
    if (out_dir.back() != '/')
        out_dir += "/";
    if (!fs::exists(out_dir))
        fs::create_directories(out_dir);
    string core_str = sec.get_string("core");
    string valence_space = sec.get_string("valence_space");
    config.core_orbits = parse_core_orbits(core_str);
    config.valence_orbits = parse_orbit_order(valence_space);

    Hamiltonian H;
    vector<Operator> ops;
    auto target = load_data(ini, H, ops, out_dir);
    // log_info("##########################################");
    // H.write_snt(out_dir + core_str + "_A" + std::to_string(target.getA()) + "_before.snt");//xuzc
    // exit(0);
    H.build_recouple_matrix();
    {
        log_info("claculating core energy...");
        CSMBPT csmbpt(&H, config.core_orbits);
        const double mp2 = csmbpt.canonical_mp2();
        const double mp3 = csmbpt.canonical_mp3();
        log_info("canonical MP2 = ", mp2, "MeV");
        log_info("canonical MP3 = ", mp3, "MeV");
    }

    MBPT mbpt(&H, config);

    for (auto &op : ops)
    {
        mbpt.add_operator(std::move(op));
    }
    // for (auto &op : mbpt.bare_ops1)
    // {
    //     op.save_IMSRG(out_dir + "add_op_HO_trans_HF_"+ op.name() + "_1b.dat","");
    // }
    // exit(0);
    log_info("solving effective single particle energy...");
    mbpt.solve1b_EKK();

    log_info("solving effective two-body interaction...");
    mbpt.solve2b_EKK();
    Hamiltonian vsH = mbpt.get_valence_space_Hamiltonian();
    vsH.write_GSM(out_dir + "gsm_PN/");
    vsH.write_snt(out_dir + core_str + "_A" + std::to_string(target.getA()) + "pn.snt");
    //xuzc
    log_info("start trans to m-scheme");
    vsH.init_mscheme();
    // bool is_proton = true;
    vsH.single_hole_to_PP(false);//转换m-scheme下的矩阵元 单体的

    vsH.convert_m_to_j_scheme(true);// 将单体从m转为j 两体部分见suhon （9.24）只转换PN
    vsH.write_snt_m(out_dir + core_str + "_A" + std::to_string(target.getA()) + "_m.snt");
    vsH.write_snt(out_dir + core_str + "_A" + std::to_string(target.getA()) + "_pp.snt");
    vsH.write_GSM(out_dir + "gsm_PP/");

    // vsH.convert_m_to_j_scheme();//转回j
    // vsH.write_snt(out_dir + core_str + "_A" + std::to_string(target.getA()) + "_af_1.snt");
    // vsH.write_GSM(out_dir + "gsm_MM4_PN/");
    // vsH.write_snt_m(out_dir + core_str + "_A" + std::to_string(target.getA()) + "_m_4.snt");

 

    // vsH.PH_to_PP_pn(false);//pn单独再做一下，理论上3和1相同
    // vsH.write_snt(out_dir + core_str + "_A" + std::to_string(target.getA()) + "_af_3.snt");


    log_info("finish trans to m-scheme and reconstruct j-scheme");

    log_info("solving effective operators");
    mbpt.eff_operators(out_dir);
    return 0;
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

Isotope load_data(const inifile &ini, Hamiltonian &H, std::vector<Operator> &ops, string out_dir)
{
    const auto &sec = ini.section("hamiltonian");
    const string iso_name = sec.get_string("isotope");
    const Isotope target = Isotope(iso_name);
    if (!target.valid())
        log_error_stop("invalid isotope: ", iso_name);
    const string fmt = lowercase(sec.get_string("int_format"));
    const string sp_file = sec.get_string("sp_file");
    const string int_file = sec.get_string("int_file");
    log_info("reading interaction data...");
    if (fmt == "dump")
    {
        H.load(int_file);
        for (const auto &[name, file] : ini.section("operator"))
        {
            Operator op;
            op.load_snt(file);
            ops.emplace_back(std::move(op));
        }
        return target;
    }
    else if (fmt == "ghf")
    {
        GHFReader reader(sp_file, int_file);
        H.setup(reader);
        for (const auto &[name, file] : ini.section("operator"))
        {
            Operator op;
            op.load_snt(file);
            ops.emplace_back(std::move(op));
        }
        return target;
    }
    const string fmt3b = lowercase(sec.get_string("3b_format"));
    const string tbme_file = sec.get_string("3b_file");
    const int E3max = sec.get_int("E3max");
    const string tbme_file_param = lowercase(sec.get_string("3b_file_param"));
    const double lawson_beta = sec.get_double("lawson_beta");

    const auto reference = get_reference(ini);
    int ref_Z = 0, ref_N = 0;
    for (const auto &[ob, num] : reference)
    {
        if (ob.tz == -1)
            ref_Z += num;
        else
            ref_N += num;
    }
    log_info(ref_Z, ref_N);
    Isotope ref_iso = Isotope(ref_Z, ref_N);
    log_info("HartreeFock reference isotope: ", ref_iso.name());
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

    string op_str = ini.section("operator").get_string("inner");
    if (!(op_str.empty() || lowercase(op_str) == "none"))
    {
        auto operators = split(op_str, ",", true);
        for (const auto &name : operators)
        {
            Operator op(H.get_jbasis());
            op.setup_HO(name);
            ops.emplace_back(std::move(op));
        }
    }

    HartreeFock hf(&H, reference);
    hf.solve();
    hf.print_orbits(10 + ref_iso.getA() / 2);
    log_info("Hartree-Fock energy = ", hf.eHF(), "MeV");
    hf.transform(H);
    for (auto &op : ops)
    {
        op.save_IMSRG(out_dir + "HO"+ op.name() + "_1b.dat","");
        // op.save_IMSRG_bare("HO"+ op.name() + "_1b.dat","");
        hf.transform(op);
        op.save_IMSRG(out_dir + "HO_trans_HF_"+ op.name() + "_1b.dat","");
    }
    // exit(0);
    return target;
}
