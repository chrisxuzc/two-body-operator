#include "util.hpp"
#include <stdio.h>

std::string get_shell_output(const char *cmd)
{
    std::string result;
    char buffer[1024];
    FILE *fp = _popen(cmd, "r");
    if (fp != nullptr)
    {
        while (std::fgets(buffer, sizeof(buffer), fp) != nullptr)
        {
            result += buffer;
        }
        _pclose(fp);
        fp = nullptr;
    }
    return result;
}

const std::string weiming_template = R"(
#!/bin/bash
#SBATCH -o job.%j.%N.out
#SBATCH --partition=C032M0128G
#SBATCH --qos=low
#SBATCH -J kshell
#SBATCH --nodes=node_placeholder
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=32
# export OMP_NUM_THREADS=32
# export OMP_STACKSIZE=1g
# ulimit -s unlimited
{})";

int main(int argc, char const *argv[])
{
    auto args = util::argparser("add sbatch header for shell scripts");
    args.add_sc_option("-h", "--help", "show this help message", [&args]() { args.print_help(); })
        .add_option<int>("-n", "--nodes", "node number", 1)
        .add_option<int>("-t", "--threads", "threads for each node", -1)
        .add_argument<std::string>("file", "script filename")
        .parse(argc, argv);

    return 0;
}
