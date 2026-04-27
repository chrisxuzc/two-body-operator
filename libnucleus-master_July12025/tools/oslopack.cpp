#include "Hamiltonian.hpp"
#include "HamiltonianReader.hpp"

using namespace std;
using namespace nucleus;

int main(int argc, char const *argv[])
{
    log_init(LogLevel::Info);
    auto args = argparser("Converter formats of Oslo, me2j, Oslopack, minipack");
    args.set_program_name("oslopack")
        .add_help_option()
        .add_option<double>("", "--hw", "hbar omega", 16.0)
        .add_option<int>("-N", "--Nmax", "Nmax", 12)
        .add_option<std::string>("-f", "--format", "convert format, example me2j:Oslo", "me2j:Oslo")
        .add_argument<std::string>("input", "input file name")
        .add_argument<std::string>("output", "output file name")
        .parse(argc, argv);

    const double hw = args.get_option<double>("--hw");
    const int Nmax = args.get_option<int>("--Nmax");
    std::string convert = args.get_option<std::string>("--format");
    std::string input_file = args.get_argument_string("input");
    std::string output_file = args.get_argument_string("output");

    auto convert_list = split(convert, ":", true);
    if (convert_list.size() != 2)
    {
        log_error_stop("invalid convert format: ", convert);
    }
    std::string from = lowercase(convert_list[0]);
    std::string to = lowercase(convert_list[1]);

    log_info("convert from ", from, " to ", to);
    if (from == "me2j")
    {
        Hamiltonian H;
        H.read_me2j(input_file, hw, Nmax);
        if (to == "oslo")
        {
            auto temp = std::filesystem::path(output_file);
            auto base = (temp.parent_path() / temp.stem()).string();
            H.write_Oslo(base + "_orb.dat", base + ".dat");
        }
        else if (to == "oslopack" || to == "pack")
        {
            H.write_Oslopack(output_file);
        }
        else if (to == "minipack" || to == "mini")
        {
            H.write_minipack(output_file);
        }
        else
        {
            log_error_stop("invalid convert format: ", convert);
        }
    }
    else if (from == "oslo")
    {
        if (to == "oslopack" || to == "pack")
        {
            OsloPack::make_pack(hw, Nmax, input_file, output_file);
        }
        else
        {
            Hamiltonian H;
            BareOsloReader reader(hw, Nmax, input_file);
            H.setup(reader);
            if (to == "me2j")
                H.write_me2j(output_file);
            else if (to == "minipack" || to == "mini")
                H.write_minipack(output_file);
            else
                log_error_stop("invalid convert format: ", convert);
        }
    }
    else
    {
        log_error_stop("convert from ", from, " is not supported");
    }
    return 0;
}
