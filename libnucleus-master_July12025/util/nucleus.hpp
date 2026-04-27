#pragma once
#ifndef UTIL_NUCLEUS_HPP
#define UTIL_NUCLEUS_HPP

#include <regex>
#include <string>

namespace util
{

constexpr const char *elements_data[] = {
    "n",  "H",  "He", "Li", "Be", "B",  "C",  "N",  "O",  "F",  "Ne", "Na", "Mg", "Al", "Si", "P",  "S",
    "Cl", "Ar", "K",  "Ca", "Sc", "Ti", "V",  "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn", "Ga", "Ge", "As",
    "Se", "Br", "Kr", "Rb", "Sr", "Y",  "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd", "In", "Sn",
    "Sb", "Te", "I",  "Xe", "Cs", "Ba", "La", "Ce", "Pr", "Nd", "Pm", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho",
    "Er", "Tm", "Yb", "Lu", "Hf", "Ta", "W",  "Re", "Os", "Ir", "Pt", "Au", "Hg", "Tl", "Pb", "Bi", "Po",
    "At", "Rn", "Fr", "Ra", "Ac", "Th", "Pa", "U",  "Np", "Pu", "Am", "Cm", "Bk", "Cf", "Es", "Fm", "Md",
    "No", "Lr", "Rf", "Db", "Sg", "Bh", "Hs", "Mt", "Ds", "Rg", "Cn", "Nh", "Fl", "Mc", "Lv", "Ts", "Og"};

class Isotope
{
  private:
    int Z;
    int N;

  public:
    Isotope() : Z(0), N(0) {}
    Isotope(int z, int n) : Z(z), N(n) {}
    Isotope(const std::string &name)
    {
        std::regex pattern("([A-Z][a-z]*)(\\d{1,3})");
        std::smatch isotope_match;
        if (!std::regex_search(name, isotope_match, pattern))
        {
            Z = -1;
            N = -1;
            return;
        }
        std::string sym = isotope_match[1];
        Z = 0;
        for (int i = 0; i <= 118; ++i)
        {
            if (sym == elements_data[i])
            {
                Z = i;
                break;
            }
        }
        N = std::stoi(isotope_match[2]) - Z;
    }
    Isotope(const Isotope &core, int z, int n) : Z(core.Z + z), N(core.N + n) {}
    Isotope(const std::string &core, int z, int n) : Isotope(Isotope(core), z, n) {}

    friend bool operator==(Isotope a, Isotope b) { return a.Z == b.Z && a.N == b.N; }

    bool valid() const { return Z >= 0 && Z <= 118 && N >= 0; }

    std::string name() const
    {
        if (Z < 0 || Z > 118)
        {
            return "None";
        }
        std::string iso_name = elements_data[Z];
        iso_name += std::to_string(getA());
        return iso_name;
    }

    int getA() const { return N + Z; }
    int getZ() const { return Z; }
    int getN() const { return N; }
};

} // end namespace util

#endif // UTIL_NUCLEUS_HPP