#include "Hamiltonian.hpp"
#include "HamiltonianReader.hpp"
#include <filesystem>
#include <omp.h>

using namespace std;
using namespace nucleus;
namespace fs = std::filesystem;

int main(int argc, char const *argv[])
{
    log_init(LogLevel::Info);
    const int thread_number = omp_get_num_procs();
    omp_set_num_threads(thread_number);
    log_info("using ", thread_number, " threads");
    auto args = argparser("Converter boost 3b binary file to 3bpack");
    args.set_program_name("pack3b")
        .add_help_option()
        .add_named_argument<std::string>("2b_file", "input 2b file (minipack)")
        .add_named_argument<int>("E3max", "3b truncation parameter")
        .add_named_argument<std::string>("fmt3b", "three-body file format: boost/me3j/no2b")
        .add_named_argument<std::string>("3b_file", "input three-body interaction file")
        .add_named_argument<std::string>("3b_param", "three-body interaction file parameters")
        .add_named_argument<std::string>("output", "output 3bpack file")
        .parse(argc, argv);
    fs::path output = args.get_argument_string("output");
    if (!fs::exists(output.parent_path()))
    {
        fs::create_directories(output.parent_path());
    }

    Hamiltonian H;
    string int_file = args.get_argument_string("2b_file");
    H.read_minipack(int_file, 16, 0.0); // 程序仅为了转换三体，后面两个参数不影响
    string fmt3b = lowercase(args.get_argument_string("fmt3b"));
    string tb_file = args.get_argument_string("3b_file");
    string tbme_file_param = lowercase(args.get_argument_string("3b_param"));
    int E3max = args.get_argument<int>("E3max");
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
    H.read_no2b(E3max, false, fmt3b, tb_file, fEmax, fE3max);
    H.dump_no2b(output);
}