#pragma once
#ifndef GHF_MULTI_PACK_H
#define GHF_MULTI_PACK_H

#include "tb_basis_state.h"
#include "tb_common.h"
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>

namespace ghf
{

using std::string;
using std::vector;

class Multi_Pack
{
  public:
    double LEC_C1;
    double LEC_C3;
    double LEC_C4;
    double LEC_CD;
    double LEC_CE;
    double LEC_gA;
    double hbar_omega;
    int regulator_pow;
    int Cut_Lambda;
    int E_max;
    int flag_const = 1;

    SMatrix_Ch vec_S, vec_Tz_S;
    SMatrix_Ch vec_flag_S, vec_flag_Tz_S; // sparse matrix for vec
    SMatrix_Ch vec_A_S, vec_B_S, vec_flag_A_S, vec_flag_B_S;
    vector<vector<vector<double>>> vec;
    vector<vector<vector<int>>> vec_flag;

    TripleP TP;
    SingleP SP;
    // int Hbar_Omega;
    double EPS = 0.0000001;
    int _A;
    Multi_Pack() : _A(0){};
};

class ThreeBodyME
{
  public:
    ThreeBodyME(SingleP &SP_x, TripleP &TP_x, SMatrix_Ch &vec_x, SMatrix_Ch &vec_flag_x, int &E3max_cut)
        : SP(SP_x), TP(TP_x), vec_S(vec_x), vec_flag_S(vec_flag_x), E3max(E3max_cut)
    {}
    SingleP &SP;
    TripleP &TP;
    SMatrix_Ch &vec_S, &vec_flag_S;
    int &E3max;

    const static int ABC = 0;
    const static int BCA = 1;
    const static int CAB = 2;
    const static int ACB = 3;
    const static int BAC = 4;
    const static int CBA = 5;

    double get_vec_pn(int J2, int J2ab, int J2de, int a, int b, int c, int d, int e, int f);
    double AccessME(int J2, int J2ab_in, int J2de_in, int T2, int T2ab_in, int T2de_in, int a_in, int b_in, int c_in,
                    int d_in, int e_in, int f_in);
    int SortOrbits(int a_in, int b_in, int c_in, int &a, int &b, int &c);
    double Rec_Coeff(int rec_case, int j2a, int j2b, int j2c, int J2ab_in, int J2ab, int J2);
    double phase(int i);

  private:
    int Tri(int &j2a, int &j2b, int &j2c);
};

} // end namespace ghf

#endif // GHF_MULTI_PACK_H
