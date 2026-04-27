#include "gmbpt.hpp"

using namespace std;
using namespace nucleus;
namespace fs = std::filesystem;

int main(int argc, char const *argv[])
{
    auto args = argparser("Many-Body Perturbation Theory");
    args.add_help_option()
        .add_option<int>("-v", "--verbose", "set log level to debug", 2)
        .add_option("", "--pade", "use Pade approximation")
        .add_named_argument<string>("order", "MBPT order")
        .add_named_argument<double>("shift1b", "one-body shift")
        .add_named_argument<double>("shift2b", "two-body shift")
        .add_named_argument<string>("int_format", "interaction file format")
        .add_named_argument<string>("sp_file", "single particle file")
        .add_named_argument<string>("int_file", "interaction file")
        .add_named_argument<string>("output_dir", "output directory")
        .add_named_argument<string>("isotope", "isotope")
        .add_named_argument<string>("core", "core orbits")
        .add_named_argument<string>("valence_space", "valence space")
        .add_named_argument<string>("pole_orbits", "pole orbits")
        .add_named_argument<string>("operators", "operator names and files:\nname1=file1,name2=file2,...")
        .parse(argc, argv);

    LogLevel level = static_cast<LogLevel>(args.get_option<int>("--verbose"));
    log_init(level);
    const int thread_number = omp_get_num_procs();
    // const int thread_number = 4;
    omp_set_num_threads(thread_number);
    log_info("using ", thread_number, " threads");

    GMBPT_configs config;
    config.set_order(args.get_argument<string>("order"));
    config.use_pade = args.has_option("--pade");
    config.shift_1b = args.get_argument<double>("shift1b");
    config.shift_2b = args.get_argument<double>("shift2b");
    string fmt = lowercase(args.get_argument<string>("int_format"));
    string sp_file = args.get_argument<string>("sp_file");
    string int_file = args.get_argument<string>("int_file");
    string out_dir = args.get_argument<string>("output_dir");
    string operators = args.get_argument<string>("operators");
    if (out_dir.back() != '/')
        out_dir += "/";
    if (!std::filesystem::exists(out_dir))
        std::filesystem::create_directories(out_dir);
    string valence_space = args.get_argument<string>("valence_space");
    string core_str = args.get_argument<string>("core");
    config.valence_orbits = parse_orbit_order(valence_space);
    config.core_orbits = parse_core_orbits(core_str);
    string pole_orbits = args.get_argument<string>("pole_orbits");
    config.pole_orbits = parse_orbit_order(pole_orbits);

    log_info("reading interaction data...");
    CHamiltonian H;
    if (fmt == "ghf")
    {
        CplxGHFReader reader(sp_file, int_file);
        H.setup(reader);
    }
    else if (fmt == "dump")
    {
        H.load(int_file);
    }
    wigner_init(H.get_jbasis().max_j(), "Jmax", 9);
    config.follow_order(H.get_jbasis());

    H.build_recouple_matrix();

    GMBPT gmbpt(&H, config);

    log_info("load operators");
    if (!operators.empty())
    {
        auto items = split(operators, ",", true);
        for (auto &item : items)
        {
            auto sp = split(item, "=", true);
            if (sp.size() != 2)
            {
                log_error_stop("invalid operator: ", item);
            }
            string op_name = sp[0];
            string op_file = sp[1];
            COperator op(H.get_jbasis());
            op.load_GHF(op_file, op_name);
            gmbpt.add_operator(std::move(op));
        }
    }

    log_info("solving effective single-particle energy...");
    gmbpt.solve1b_EKK();

    log_info("solving effective interaction...");
    gmbpt.solve2b_EKK();

    CHamiltonian vsH = gmbpt.get_valence_space_Hamiltonian();
    vsH.write_GSM(out_dir + "gsm/");

    log_info("solving effective operators");
    gmbpt.eff_operators(out_dir);
    return 0;
}
