#include "fci.hpp"

using namespace std;
using namespace nucleus;

CI_truncation get_truncation(const inifile &ini);
std::vector<std::pair<int, int>> parse_states(const std::string &states);

int main(int argc, char const *argv[])
{
    log_init(LogLevel::Info);
    string config_file = "config/fci.ini";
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
    {
        log_error_stop(ini.error());
    }
    const string int_file = ini.get_string("int_file");
    const int proton_number = ini.get_int("proton_number");
    const int neutron_number = ini.get_int("neutron_number");
    const string states = ini.get_string("states");
    const int max_iter = ini.get_int("max_iter");

    CI_truncation trunc = get_truncation(ini);

    KshellSntReader reader(int_file, proton_number + neutron_number);
    Hamiltonian H;
    H.setup(reader);
    // H.add_empirical_Hcom(proton_number + neutron_number, 10); // 目前有问题
    H.init_mscheme();
    log_info("calculating ", Isotope(H.get_core(), proton_number, neutron_number).name());

    const auto compute_states = parse_states(states);
    for (const auto &[state_number, parity] : compute_states)
    {
        CI_truncation local_trunc = trunc;
        local_trunc.parity_trunc.parity = parity;
        CIspace cispace(&H, proton_number, neutron_number, local_trunc);
        simpleFCI fci(std::move(cispace));
        fci.lanczos_otf(state_number, max_iter);
        fci.compute_J_otf();
        fci.print_states();
    }
    log_info("done");
}

std::vector<std::pair<int, int>> parse_states(const std::string &states)
{
    std::vector<std::pair<int, int>> res;
    auto states_str = split(states, ",", true);
    const regex state_pattern(R"((\d+)([+-]?))");
    for (const auto &s : states_str)
    {
        smatch match;
        if (regex_match(s, match, state_pattern))
        {
            int num = std::stoi(match[1]);
            if (match[2] == "+")
            {
                res.emplace_back(num, 0);
            }
            else if (match[2] == "-")
            {
                res.emplace_back(num, 1);
            }
            else
            {
                res.emplace_back(num, 0);
                res.emplace_back(num, 1);
            }
        }
        else
        {
            log_error_stop("invalid state: ", s);
        }
    }
    return res;
}

CI_truncation get_truncation(const inifile &ini)
{
    CI_truncation trunc;
    for (const auto &[key, value] : ini.section("truncation"))
    {
        if (key == "hw")
        {
            trunc.hw_trunc.hw = std::stoi(value);
            continue;
        }
        auto keys = split(key, ",", true);
        auto vals = split(value, ",", true);
        CI_truncation::ph_truncation ph_trunc;
        if (vals.size() == 1)
        {
            ph_trunc.min_num = 0;
            ph_trunc.max_num = std::stoi(vals[0]);
        }
        else if (vals.size() == 2)
        {
            ph_trunc.min_num = std::stoi(vals[0]);
            ph_trunc.max_num = std::stoi(vals[1]);
        }
        else
        {
            log_error_stop("invalid truncation key-value pair: ", key, " = ", value);
        }
        for (const auto &k : keys)
        {
            ph_trunc.j_indeces.push_back(std::stoi(k));
        }
        trunc.ph_truncs.push_back(ph_trunc);
    }
    return trunc;
}