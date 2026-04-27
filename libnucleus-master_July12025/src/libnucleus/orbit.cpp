#include "orbit.hpp"

namespace nucleus
{

int find_m_orbit(const std::vector<Orbit> &orbit_list, const Orbit &ob)
{
    for (int i = 0; i < orbit_list.size(); ++i)
    {
        if (ob.n == orbit_list[i].n && ob.l == orbit_list[i].l && ob.j == orbit_list[i].j &&
            ob.tz == orbit_list[i].tz && ob.m == orbit_list[i].m)
            return i;
    }
    return -1;
}

int find_j_orbit(const std::vector<Orbit> &orbit_list, const Orbit &ob)
{
    for (int i = 0; i < orbit_list.size(); ++i)
    {
        if (ob.n == orbit_list[i].n && ob.l == orbit_list[i].l && ob.j == orbit_list[i].j && ob.tz == orbit_list[i].tz)
            return i;
    }
    return -1;
}

std::vector<int> find_ch_orbits(const std::vector<Orbit> &orbit_list, const Orbit &ob)
{
    std::vector<int> ans;
    for (int i = 0; i < orbit_list.size(); ++i)
    {
        const auto &tob = orbit_list[i];
        if (ob.l == tob.l && ob.j == tob.j && ob.tz == tob.tz)
            ans.push_back(i);
    }
    return ans;
}

std::string channel_name(int j, int parity, int tz)
{
    std::string line = tz == -1 ? "p(" : "n(";
    int l = (j + 1) / 2;
    if (isodd(l) != parity)
        l -= 1;
    char lname = l >= 13 ? 'x' : g_orbit_name_table[l];
    line += lname + std::to_string(j) + "/2)";
    return line;
};

std::string orbit_name(const Orbit &ob)
{
    return std::to_string(ob.n) + g_orbit_name_table[std::min(ob.l, 13)] + std::to_string(ob.j) + "/2";
}

std::string orbit_tz_name(const Orbit &ob)
{
    std::string name = is_proton(ob) ? "p(" : "n(";
    name += orbit_name(ob) + ")";
    return name;
}

std::string orbit_fill_name(const Orbit &ob, int filled_number)
{
    if (filled_number <= 0 || filled_number > ob.j + 1)
    {
        log_error_stop("invalid filled number: ", filled_number, ", for orbit: ", orbit_tz_name(ob));
    }
    if (filled_number == ob.j + 1)
    {
        return orbit_tz_name(ob);
    }
    return std::to_string(filled_number) + orbit_tz_name(ob);
}

std::string gsm_name(const Orbit &ob)
{
    static constexpr char gsm_orbit_name_char[] = "spdfghijklmnoqrtuvwxyzabceABCDEFGHIJKLMNOPQRSTUVWXYZ";
    if (ob.l < 0 || ob.l >= 52)
    {
        log_error_stop("invalid orbit: ", orbit_tz_name(ob));
    }
    std::string name = std::to_string(ob.n) + gsm_orbit_name_char[ob.l] + std::to_string(ob.j) + "/2";
    return name;
}

Orbit parse_channel(const std::string &line)
{
    static const std::regex re_channel_name(R"(([pn])\(([d-s])(\d+)/2\))");
    std::smatch sm;
    Orbit ob;
    if (!std::regex_match(line, sm, re_channel_name))
    {
        log_error_stop("unrecognized channel name: ", line);
    }
    else
    {
        char pn = std::string(sm[1]).back();
        if (pn == 'p')
            ob.tz = -1;
        else
            ob.tz = 1;
        char name = std::string(sm[2]).back();
        ob.j = std::stoi(sm[3]);
        auto pos = std::string(g_orbit_name_table).find(name);
        if (pos == std::string::npos || pos == 13)
        {
            log_error_stop("unrecognized channel name: ", line);
        }
        else
        {
            ob.l = pos;
        }
    }
    ob.index = 0;
    ob.n = 0;
    ob.m = 0;
    ob.energy = 0.;
    ob.ienergy = 0.;
    return ob;
}

Orbit parse_orbit(const std::string &line)
{
    static const std::regex re_orbit_name(R"((\d+?)([d-s])(\d+)/2)");
    std::smatch sm;
    Orbit ob;
    if (!std::regex_match(line, sm, re_orbit_name))
    {
        log_error_stop("unrecognized orbit name: ", line);
    }
    else
    {
        ob.n = std::stoi(sm[1]);
        char name = std::string(sm[2]).back();
        ob.j = std::stoi(sm[3]);
        auto pos = std::string(g_orbit_name_table).find(name);
        if (pos == std::string::npos || pos == 13)
        {
            log_error_stop("unrecognized orbit name: ", line);
        }
        else
        {
            ob.l = pos;
        }
    }
    ob.index = 0;
    ob.tz = 0;
    ob.m = 0;
    ob.energy = 0.;
    ob.ienergy = 0.;
    return ob;
}

std::vector<Orbit> parse_tz_orbit_range(const std::string &line)
{
    static const std::regex re_tz_name(R"(([pn])\((\d+-)?(\d+)([d-s])(\d+)/2\))");
    std::smatch sm;
    std::vector<Orbit> obs;
    if (!std::regex_match(line, sm, re_tz_name))
    {
        log_error_stop("unrecognized orbit name: ", line);
    }
    else
    {
        Orbit ob;
        char pn = std::string(sm[1]).back();
        if (pn == 'p')
            ob.tz = -1;
        else
            ob.tz = 1;

        int end_n = std::stoi(sm[3]);
        int start_n = end_n;
        if (sm[2].matched)
        {
            std::string s = sm[2];
            s = s.substr(0, s.size() - 1);
            start_n = std::stoi(s);
        }
        char name = std::string(sm[4]).back();
        ob.j = std::stoi(sm[5]);
        auto pos = std::string(g_orbit_name_table).find(name);
        if (pos == std::string::npos || pos == 13)
        {
            log_error_stop("unrecognized orbit name: ", line);
        }
        else
        {
            ob.l = pos;
        }
        ob.index = 0;
        ob.m = 0;
        ob.energy = 0.;
        ob.ienergy = 0.;
        if (start_n > end_n)
        {
            log_error_stop("invalid orbit range: ", line);
        }
        for (int n = start_n; n <= end_n; ++n)
        {
            ob.n = n;
            obs.push_back(ob);
        }
    }
    return obs;
}

Orbit parse_tz_orbit(const std::string &line)
{
    static const std::regex re_tz_name(R"(([pn])\((\d+?)([d-s])(\d+)/2\))");
    std::smatch sm;
    Orbit ob;
    if (!std::regex_match(line, sm, re_tz_name))
    {
        log_error_stop("unrecognized orbit name: ", line);
    }
    else
    {
        char pn = std::string(sm[1]).back();
        if (pn == 'p')
            ob.tz = -1;
        else
            ob.tz = 1;
        ob.n = std::stoi(sm[2]);
        char name = std::string(sm[3]).back();
        ob.j = std::stoi(sm[4]);
        auto pos = std::string(g_orbit_name_table).find(name);
        if (pos == std::string::npos || pos == 13)
        {
            log_error_stop("unrecognized orbit name: ", line);
        }
        else
        {
            ob.l = pos;
        }
    }
    ob.index = 0;
    ob.m = 0;
    ob.energy = 0.;
    ob.ienergy = 0.;
    return ob;
}

std::pair<Orbit, int> parse_fill_orbit(const std::string &line)
{
    static const std::regex re_fill_name(R"((\d+)?([pn])\((\d)([d-s])(\d+)/2\))");
    std::smatch sm;
    Orbit ob;
    int filled_number = 0;
    if (!std::regex_match(line, sm, re_fill_name))
    {
        log_error_stop("unrecognized orbit name: ", line);
    }
    else
    {
        std::string fill_number_str = sm[1];
        char pn = std::string(sm[2]).back();
        if (pn == 'p')
            ob.tz = -1;
        else
            ob.tz = 1;
        ob.n = std::stoi(sm[3]);
        char name = std::string(sm[4]).back();
        ob.j = std::stoi(sm[5]);
        auto pos = std::string(g_orbit_name_table).find(name);
        if (pos == std::string::npos || pos == 13)
        {
            log_error_stop("unrecognized orbit name: ", line);
        }
        else
        {
            ob.l = pos;
        }
        if (fill_number_str.empty())
        {
            filled_number = ob.j + 1;
        }
        else
        {
            filled_number = std::stoi(fill_number_str);
            if (filled_number <= 0 || filled_number > ob.j + 1)
            {
                log_error_stop("invalid filled number: ", filled_number, ", for orbit: ", orbit_tz_name(ob));
            }
        }
    }
    ob.index = 0;
    ob.m = 0;
    ob.energy = 0.;
    ob.ienergy = 0.;
    return std::make_pair(ob, filled_number);
}

std::vector<Orbit> p_shell_order()
{
    std::vector<Orbit> obs;
    for (int idx = 1; idx <= 2; ++idx)
    {
        obs.push_back(parse_orbit(shell_model_order[idx]));
    }
    return obs;
}
std::vector<Orbit> sd_shell_order()
{
    std::vector<Orbit> obs;
    for (int idx = 3; idx <= 5; ++idx)
    {
        obs.push_back(parse_orbit(shell_model_order[idx]));
    }
    return obs;
}
std::vector<Orbit> pf_shell_order()
{
    std::vector<Orbit> obs;
    for (int idx = 6; idx <= 9; ++idx)
    {
        obs.push_back(parse_orbit(shell_model_order[idx]));
    }
    return obs;
}
std::vector<Orbit> sdpf_shell_order()
{
    std::vector<Orbit> obs;
    for (int idx = 3; idx <= 9; ++idx)
    {
        obs.push_back(parse_orbit(shell_model_order[idx]));
    }
    return obs;
}
std::vector<Orbit> pfg_shell_order()
{
    std::vector<Orbit> obs;
    for (int idx = 6; idx <= 10; ++idx)
    {
        obs.push_back(parse_orbit(shell_model_order[idx]));
    }
    return obs;
}

std::vector<Orbit> parse_orbit_order(const std::string &line)
{
    static const std::regex shell_abbr_regex(R"(([pn])\(@([a-z]+)\))");
    std::vector<Orbit> ans;
    for (std::string word : split(line, ",", true))
    {
        if (word.size() < 3)
        {
            log_error_stop("unrecognized orbit: ", word);
        }
        else if (word[2] == '@')
        {
            std::smatch sm;
            if (!std::regex_match(word, sm, shell_abbr_regex))
            {
                log_error_stop("unrecognized shell abbr: ", word);
            }
            char pn = std::string(sm[1]).back();
            int tz = -1;
            if (pn == 'n')
                tz = 1;
            std::string shell = sm[2];
            std::vector<Orbit> shell_obs;
            if (shell == "p")
                shell_obs = p_shell_order();
            else if (shell == "sd")
                shell_obs = sd_shell_order();
            else if (shell == "pf")
                shell_obs = pf_shell_order();
            else if (shell == "sdpf")
                shell_obs = sdpf_shell_order();
            else if (shell == "pfg")
                shell_obs = pfg_shell_order();
            else
                log_error_stop("unrecognized shell abbr: ", word);
            for (auto &ob : shell_obs)
            {
                ob.tz = tz;
            }
            ans.insert(ans.end(), shell_obs.begin(), shell_obs.end());
        }
        else
        {
            auto obs = parse_tz_orbit_range(word);
            ans.insert(ans.end(), obs.begin(), obs.end());
        }
    }
    return ans;
}

std::vector<Orbit> core_orbits(Isotope core)
{
    static constexpr int subshell_number[] = {2, 6, 8, 14, 16, 20, 28, 32, 38, 40, 50};
    const int Z = core.getZ();
    const int N = core.getN();
    const int last_number = *std::rbegin(subshell_number);
    if (Z > last_number || N > last_number)
    {
        log_error_stop("core ", core.name(), " is not support yet, you can add it in 'orbit.cpp'.");
    }
    int z_idx = -1, n_idx = -1;
    for (int i = 0; i < sizeof(subshell_number) / sizeof(int); ++i)
    {
        if (Z == subshell_number[i])
        {
            z_idx = i;
        }
        if (N == subshell_number[i])
        {
            n_idx = i;
        }
    }
    
    if (z_idx == -1 || n_idx == -1)
    {
        log_error_stop("core ", core.name(), " is not a closed shell isotope");
    }
    std::vector<Orbit> obs;
    for (int i = 0; i <= z_idx; ++i)
    {
        Orbit ob = parse_orbit(shell_model_order[i]);
        ob.tz = -1;
        obs.push_back(ob);
    }
    for (int i = 0; i <= n_idx; ++i)
    {
        Orbit ob = parse_orbit(shell_model_order[i]);
        ob.tz = 1;
        obs.push_back(ob);
    }
    return obs;
}

std::vector<Orbit> parse_core_orbits(const std::string &line)
{
    auto pos = line.find_first_of(',');

    if (pos == std::string::npos)
    {
        return core_orbits(Isotope(line));
    }
    Isotope iso = Isotope(line.substr(0, pos));
    auto iso_orbits = core_orbits(iso);
    auto rest_orbits = parse_orbit_order(line.substr(pos + 1));
    iso_orbits.insert(iso_orbits.end(), rest_orbits.begin(), rest_orbits.end());
    return iso_orbits;
}

} // end namespace nucleus