#include "Operator.hpp"
#include "util.hpp"
#include <unordered_set>

using namespace nucleus;

struct Kshell_TD_head
{
    int J1;
    int J2;
    int left_state;
    int right_state;
    int num;
};

Kshell_TD_head search_td_head(std::ifstream &fp);

int main(int argc, char const *argv[])
{
    auto args = argparser("calculate transition with kshell TBTD");
    args.add_sc_option(
            "-h", "--help", "show this help message",
            [&args]()
            {
                args.print_help();
                std::cout << "\nExample:\n";
                std::cout
                    << "ktransit -l 0 -r 2,4,6 opfile=./result/E2_1b.dat,./result/E2_2b.dat logfile=log_Ne24.txt\n";
            })
        .add_option<std::string>("-l", "--left", "left state(s)", "")
        .add_option<std::string>("-r", "--right", "right state(s)", "")
        .add_named_argument<std::string>("opfile", "operator file,\nif one body and two body are in different "
                                                   "file,\nuse ',' to split, for example \"E2.1b,E2.2b\"")
        .add_named_argument<std::string>("logfile", "kshell transit log file")
        .parse(argc, argv);
    auto &log = Logger::instance();
    log.init(LogLevel::Info);
    auto left = args.get_option_string("--left");
    auto right = args.get_option_string("--right");
    auto opfile = args.get_argument_string("opfile");
    auto logfile = args.get_argument_string("logfile");
    bool all_left = left.empty();
    bool all_right = right.empty();
    std::unordered_set<int> left_states, right_states;
    if (!all_left)
    {
        auto nums = split(left, ",", true);
        for (const auto &s : nums)
        {
            left_states.emplace(std::stoi(s));
        }
    }
    if (!all_right)
    {
        auto nums = split(right, ",", true);
        for (const auto &s : nums)
        {
            right_states.emplace(std::stoi(s));
        }
    }
    all_left = all_left | left_states.empty();
    all_right = all_right | right_states.empty();

    auto valid_left = [all_left, &left_states](int state) { return all_left || left_states.count(state); };
    auto valid_right = [all_right, &right_states](int state) { return all_right || right_states.count(state); };

    std::string op1b, op2b;
    auto sp_op = split(opfile, ",", true);
    if (sp_op.empty())
    {
        log_error_stop("invalid opfile: ", opfile);
    }
    else if (sp_op.size() == 1)
    {
        op1b = sp_op[0];
    }
    else
    {
        op1b = sp_op[0];
        op2b = sp_op[1];
    }
    Operator op;
    op.load_IMSRG(op1b, op2b);

    std::ifstream fp(logfile);
    if (!fp.good())
    {
        log_error_stop("failed to open logfile: ", logfile);
    }

    Kshell_TD_head hd = search_td_head(fp);
    std::string line;

    while (hd.num != 0)
    {
        double op1b = 0, op2b = 0;
        if (!valid_left(hd.left_state) || !valid_right(hd.right_state))
        {
            skip_lines(fp, hd.num - 5);
            hd = search_td_head(fp);
            continue;
        }
        log_info(hd.J1, "/2(", hd.left_state, ")<->", hd.J2, "/2(", hd.right_state, ")");
        for (int idx = 0; idx < hd.num; ++idx)
        {
            int i, j, rank, wi, wj;
            double v;
            fp >> line >> i >> j >> line >> rank >> line >> wi >> wj >> line >> v;
            if (rank != op.rankJ())
            {
                continue;
            }
            i = i - 1;
            j = j - 1;
            if (op.is_scalar())
                v = v * std::sqrt(op.orbit(i).j + 1);
            op1b += v * op.get_1b(i, j);
        }
        hd = search_td_head(fp);
        log_info(hd.J1, "/2(", hd.left_state, ")<->", hd.J2, "/2(", hd.right_state, ")");
        if (!op.has_twobody())
        {
            skip_lines(fp, hd.num - 5);
        }
        else
        {
            for (int idx = 0; idx < hd.num; ++idx)
            {
                int i, j, k, l, Jij, Jkl, rank, wi, wj;
                double v;

                fp >> line >> i >> j >> k >> l >> line >> Jij >> Jkl >> rank >> line >> wi >> wj >> line >> v;
                i = i - 1;
                j = j - 1;
                k = k - 1;
                l = l - 1;
                if (rank != op.rankJ())
                {
                    continue;
                }
                if (op.is_scalar())
                    v = v * std::sqrt(2 * Jij + 1);
                op2b += v * op.get_2b(i, j, k, l, Jij, Jkl);
            }
        }
        log_info("op1b = ", op1b);
        log_info("op2b = ", op2b);
        log_info("op = ", op1b + op2b);
        hd = search_td_head(fp);
    }
    return 0;
}

Kshell_TD_head search_td_head(std::ifstream &fp)
{
    static const std::regex pattern(R"(w.f. *J1= *(\d+)/2\( *(\d+)\) *J2= *(\d+)/2\( *(\d+)\))");
    std::string line;
    std::smatch sm;
    while (std::getline(fp, line))
    {
        if (!std::regex_search(line, sm, pattern))
        {
            continue;
        }
        Kshell_TD_head hd;
        hd.J1 = std::stoi(sm[1]);
        hd.left_state = std::stoi(sm[2]);
        hd.J2 = std::stoi(sm[3]);
        hd.right_state = std::stoi(sm[4]);
        std::getline(fp, line);
        hd.num = std::stoi(split(line, " ", true).back());
        return hd;
    }
    return Kshell_TD_head{0, 0, 0, 0, 0};
}