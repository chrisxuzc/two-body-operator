#pragma once
#ifndef ME3J_HPP
#define ME3J_HPP

#include <string>

namespace me3j
{

// I don't want to make it so complex,
// but there are something wrong if I include <armadillo> into the `nucleus` library.
class me3j_threebody
{
private:
  class me3j_impl;
  me3j_impl *impl;

public:
  me3j_threebody(int Emax, int E3max, double hbar_omega);
  ~me3j_threebody();
  double GetME(int Jab_in, int Jde_in, int J2, int tab_in, int tde_in, int T2, int i, int j, int k, int l, int m,
               int n) const;
  double GetME_pn(int Jab_in, int Jde_in, int J2, int i, int j, int k, int l, int m, int n) const;

  friend void read_me3j_txt(std::string fname, me3j_threebody &threebody, int Emax, int E2max, int E3max);
  friend void read_me3j_gzip(std::string fname, me3j_threebody &threebody, int Emax, int E2max, int E3max);

  friend me3j_threebody read_me3j(std::string fname, int Emax, int E3max, double hbar_omega);
};

me3j_threebody read_me3j(std::string fname, int Emax, int E3max, double hbar_omega);
void read_me3j_txt(std::string fname, me3j_threebody &threebody, int Emax, int E2max, int E3max);
void read_me3j_gzip(std::string fname, me3j_threebody &threebody, int Emax, int E2max, int E3max);

class me3j_no2b
{
private:
  class no2b_impl;
  no2b_impl *impl;

public:
  me3j_no2b(int Emax, int E3max, double hbar_omega);
  ~me3j_no2b();
  double GetME_pn(int J, int i, int j, int k, int l, int m, int n) const;
  double GetME(int J, int tab, int tde, int T2, int a, int b, int c, int d, int e, int f) const;

  friend void read_me3j_no2b_txt(std::string fname, me3j_no2b &no2b, int Emax, int E2max, int E3max);
  friend void read_me3j_no2b_gzip(std::string fname, me3j_no2b &no2b, int Emax, int E2max, int E3max);
  friend void read_Miyagi_no2b_txt(std::string fname, me3j_no2b &no2b, int Emax, int E2max, int E3max);
  friend me3j_no2b read_no2b(std::string fname, int Emax, int E3max, double hbar_omega);
};

me3j_no2b read_no2b(std::string fname, int Emax, int E3max, double hbar_omega);
void read_Miyagi_no2b_txt(std::string fname, me3j_no2b &no2b, int Emax, int E2max, int E3max);
void read_me3j_no2b_txt(std::string fname, me3j_no2b &no2b, int Emax, int E2max, int E3max);
void read_me3j_no2b_gzip(std::string fname, me3j_no2b &no2b, int Emax, int E2max, int E3max);

} // namespace me3j

#endif // ME3J_HPP
