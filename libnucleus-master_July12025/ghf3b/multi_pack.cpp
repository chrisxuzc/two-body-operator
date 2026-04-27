#include "multi_pack.h"
#include "util.hpp"
#include <fstream>
#include <iostream>
#include <math.h>
#include <string>
#include <vector>

namespace ghf
{

double ThreeBodyME::get_vec_pn(int J2, int J2ab, int J2de, int a, int b, int c, int d, int e, int f)
{
    int t2z_a = SP.state_Tz[a].tz_2;
    int t2z_b = SP.state_Tz[b].tz_2;
    int t2z_c = SP.state_Tz[c].tz_2;
    int t2z_d = SP.state_Tz[d].tz_2;
    int t2z_e = SP.state_Tz[e].tz_2;
    int t2z_f = SP.state_Tz[f].tz_2;
    int T2ab_z = t2z_a + t2z_b;
    int T2de_z = t2z_d + t2z_e;
    int T2z = T2ab_z + t2z_c;

    double mat = 0.0;
    // T to Tz
    // for (int T2 = std::abs(T2z); T2 <= 3; T2 += 2)
    // {
    //     for (int T2ab = std::abs(T2ab_z); T2ab <= 2; T2ab += 2)
    //     {
    //         double W_x = util::CG(T2ab, 1, T2, T2ab_z, t2z_c, T2z);
    //         W_x *= util::CGspin(t2z_a, t2z_b, T2ab / 2);
    //         if (W_x == 0.0)
    //             continue;
    //         for (int T2de = std::abs(T2de_z); T2de <= 2; T2de += 2)
    //         {
    //             double W_y = util::CG(T2de, 1, T2, T2de_z, t2z_f, T2z);
    //             W_y *= util::CGspin(t2z_d, t2z_e, T2de / 2);
    //             if (W_y == 0.0)
    //                 continue;
    //             mat += W_x * W_y * AccessME(J2, J2ab, J2de, T2, T2ab, T2de, a, b, c, d, e, f);
    //         }
    //     }
    // }
    for (int T2ab = std::abs(T2ab_z); T2ab <= 2; T2ab += 2)
    {
        for (int T2 = std::abs(T2z); T2 <= (T2ab + 1); T2 += 2)
        {
            const double W_x = util::CG3spin(t2z_a, t2z_b, t2z_c, T2ab / 2, T2);
            if (W_x == 0.0)
                continue;
            for (int T2de = std::abs(T2de_z); T2de <= 2; T2de += 2)
            {
                const double W_y = util::CG3spin(t2z_d, t2z_e, t2z_f, T2de / 2, T2);
                if (W_y == 0.0)
                    continue;
                mat += W_x * W_y * AccessME(J2, J2ab, J2de, T2, T2ab, T2de, a, b, c, d, e, f);
            }
        }
    }
    return mat;
}

double ThreeBodyME::AccessME(int J2, int J2ab_in, int J2de_in, int T2, int T2ab_in, int T2de_in, int a_in, int b_in,
                             int c_in, int d_in, int e_in, int f_in)
{
    int a, b, c, d, e, f;
    int abc_case = SortOrbits(a_in, b_in, c_in, a, b, c);
    int def_case = SortOrbits(d_in, e_in, f_in, d, e, f);

    if (d > a || (d == a && e > b) || (d == a && e == b && f > c))
    {
        std::swap(a, d);
        std::swap(b, e);
        std::swap(c, f);
        std::swap(J2ab_in, J2de_in);
        std::swap(T2ab_in, T2de_in);
        std::swap(abc_case, def_case);
    }
    int j2a = SP.state[a].j_2;
    int j2b = SP.state[b].j_2;
    int j2c = SP.state[c].j_2;
    int j2d = SP.state[d].j_2;
    int j2e = SP.state[e].j_2;
    int j2f = SP.state[f].j_2;
    int J2ab_min = std::abs(j2a - j2b);
    int J2de_min = std::abs(j2d - j2e);
    int J2ab_max = j2a + j2b;
    int J2de_max = j2d + j2e;
    int T2ab_min = (T2 == 3) ? 2 : 0;
    int T2de_min = (T2 == 3) ? 2 : 0;
    int T2ab_max = 2;
    int T2de_max = 2;
    int ch = TP.FindC_not_exit(J2, T2);
    double mat = 0.0;
    for (int J2ab = J2ab_min; J2ab <= J2ab_max; J2ab += 2)
    {
        //    std::cout<<"a:"<<a<<"\tb:"<<b<<"\tc:"<<c<<"\td:"<<d<<"\te:"<<e<<"\tf:"<<f<<"\tj2a:"<<j2a<<"\tj2b:"<<j2b<<"\tj2c:"<<j2c<<"\tJ2ab_in:"<<J2ab_in<<"\tJ2ab:"<<J2ab<<"\tJ2:"<<J2<<std::endl;
        double Cj_abc = Rec_Coeff(abc_case, j2a, j2b, j2c, J2ab_in, J2ab, J2);
        if (abc_case / 3 != def_case / 3)
            Cj_abc *= -1;
        for (int J2de = J2de_min; J2de <= J2de_max; J2de += 2)
        {
            double Cj_def = Rec_Coeff(def_case, j2d, j2e, j2f, J2de_in, J2de, J2);
            int J2_min = std::max(std::abs(J2ab - j2c), std::abs(J2de - j2f));
            int J2_max = std::min(J2ab + j2c, J2de + j2f);
            // if (J2_min > J2_max) continue;
            if (J2 >= J2_min && J2 <= J2_max && std::abs(Cj_abc * Cj_def) != 0.0)
            {
                for (int T2ab = T2ab_min; T2ab <= T2ab_max; T2ab += 2)
                {
                    double Ct_abc = Rec_Coeff(abc_case, 1, 1, 1, T2ab_in, T2ab, T2);
                    for (int T2de = T2de_min; T2de <= T2de_max; T2de += 2)
                    {
                        double Ct_def = Rec_Coeff(def_case, 1, 1, 1, T2de_in, T2de, T2);
                        if (std::abs(Ct_abc * Ct_def) == 0.0)
                            continue;
                        int x = TP.FindTP_not_exit(ch, J2ab, T2ab, a, b, c);
                        int y = TP.FindTP_not_exit(ch, J2de, T2de, d, e, f);
                        //          cout<< "val(ch, x, y):"<<x<<"\t" <<y<<endl;
                        if (x < 0 || y < 0 || vec_flag_S.val(ch, x, y) != 1)
                            continue;
                        mat += Cj_abc * Cj_def * Ct_abc * Ct_def * vec_S.val(ch, x, y);
                        //          cout<< "vec_S.val(ch, x, y):"<<vec_S.val(ch, x, y)<<endl;
                    }
                }
            }
        }
    }
    return mat;
}

//*******************************************************************
/// Rearrange orbits (abc) so that a>=b>=c
/// and return an int which reflects the required reshuffling
/// - 0: (abc)_in -> (abc)
/// - 1: (bca)_in -> (abc)
/// - 2: (cab)_in -> (abc)
/// - 3: (acb)_in -> (abc)  -- odd permutation
/// - 4: (bac)_in -> (abc)  -- odd permutation
/// - 5: (cba)_in -> (abc)  -- odd permutation
//*******************************************************************

int ThreeBodyME::SortOrbits(int a_in, int b_in, int c_in, int &a, int &b, int &c)
{
    // a_in -= a_in%2;
    // b_in -= b_in%2;
    // c_in -= c_in%2;
    a_in = std::floor(a_in / 2.0);
    b_in = std::floor(b_in / 2.0);
    c_in = std::floor(c_in / 2.0);
    a = a_in;
    b = b_in;
    c = c_in;
    if (a < b)
        std::swap(a, b);
    if (b < c)
        std::swap(b, c);
    if (a < b)
        std::swap(a, b);

    int rec_case;
    if (a_in == a)
        rec_case = (b_in == b) ? ABC : ACB;
    else if (a_in == b)
        rec_case = (b_in == a) ? BAC : BCA;
    else
        rec_case = (b_in == a) ? CAB : CBA;

    return rec_case;
}

//*******************************************************************
/// Coefficients for recoupling three body matrix elements
//*******************************************************************

// czh 2021/4/21
double ThreeBodyME::Rec_Coeff(int rec_case, int j2a, int j2b, int j2c, int J2ab_in, int J2ab, int J2)
{
    if (std::abs(j2a - j2b) > J2ab || j2a + j2b < J2ab)
        return 0;
    if (std::abs(j2c - J2) > J2ab || j2c + J2 < J2ab)
        return 0;
    switch (rec_case)
    {
        case ABC: return (J2ab == J2ab_in) ? 1 : 0;
        case BCA:
            return phase(j2b + j2c + J2ab_in + 2) * sqrt((J2ab_in + 1) * (J2ab + 1)) *
                   util::wigner_6j(j2a, j2b, J2ab, j2c, J2, J2ab_in);
        case CAB:
            return phase(j2a + j2b - J2ab + 2) * sqrt((J2ab_in + 1) * (J2ab + 1)) *
                   util::wigner_6j(j2b, j2a, J2ab, j2c, J2, J2ab_in);

        case ACB:
            return phase(j2b + j2c + J2ab_in - J2ab) * sqrt((J2ab_in + 1) * (J2ab + 1)) *
                   util::wigner_6j(j2b, j2a, J2ab, j2c, J2, J2ab_in);

        case BAC: return (J2ab == J2ab_in) ? phase(j2a + j2b - J2ab) : 0;
        case CBA: return -sqrt((J2ab_in + 1) * (J2ab + 1)) * util::wigner_6j(j2a, j2b, J2ab, j2c, J2, J2ab_in);
        default: return 0;
    }
}

// czh 2021/4/21
double ThreeBodyME::phase(int i)
{
    int a = i % 4;
    if (a == 0)
        return 1;
    else if (a == 2)
        return -1;
    else
    {
        cout << "Wrong at Norm_Ord::phase" << endl;
        exit(0);
    }
}

} // end namespace ghf
