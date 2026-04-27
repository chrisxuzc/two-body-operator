#include "mbpt.hpp"

namespace nucleus
{

void MBPT::get1bp_diag(int a, MatEle_t &ans)
{
    ans.fill(0.);
    MatEle_t s2, s3;
    MatEle_t t2, t3, t4, t5, t6, t7, t8, t9, t10, t11, t12, t13, t14, t15, t16, t17, t18, t19, t20, t21;
    const int c = a;
    diag_1bp_2(a, c, t2);
    diag_1bp_3(a, c, t3);
    for (int i = 0; i < NE; ++i)
    {
        s2[i] = t2[i] + t3[i];
    }
    if (sbox_order == 3)
    {
        diag_1bp_4(a, c, t4);
        diag_1bp_5(a, c, t5);
        diag_1bp_6(a, c, t6);
        diag_1bp_7(a, c, t7);
        diag_1bp_8(a, c, t8);
        diag_1bp_9(a, c, t9);
        diag_1bp_10(a, c, t10);
        diag_1bp_11(a, c, t11);
        diag_1bp_12(a, c, t12);
        diag_1bp_13(a, c, t13);
        diag_1bp_14(a, c, t14);
        diag_1bp_15(a, c, t15);
        diag_1bp_16(a, c, t16);
        diag_1bp_17(a, c, t17);
        diag_1bp_18(a, c, t18);
        diag_1bp_19(a, c, t19);
        diag_1bp_20(a, c, t20);
        diag_1bp_21(a, c, t21);
        for (int i = 0; i < NE; ++i)
        {
            s3[i] = t4[i] + t5[i] + t6[i] + t7[i] + t8[i] + t9[i] + t10[i] + t11[i] + t12[i] + t13[i] + t14[i] +
                    t15[i] + t16[i] + t17[i] + t18[i] + t19[i] + t20[i] + t21[i];
        }
    }
    for (int i = 0; i < NE; ++i)
    {
        if (use_pade)
        {
            double b = s3[i] / s2[i];
            ans[i] = s2[i] / (1. - b);
            if (i == NE / 4)
            {
                log_info("(s2, s3) ~ (", s2[i], ",", s3[i], ")");
            }
        }
        else
        {
            ans[i] = s2[i] + s3[i];
        }
    }
}

void MBPT::get1bp_diag_split(int a, MatEle_t &s2, MatEle_t &s3)
{
    MatEle_t t2, t3, t4, t5, t6, t7, t8, t9, t10, t11, t12, t13, t14, t15, t16, t17, t18, t19, t20, t21;
    const int c = a;
    diag_1bp_2(a, c, t2);
    diag_1bp_3(a, c, t3);
    for (int i = 0; i < NE; ++i)
    {
        s2[i] = t2[i] + t3[i];
    }
    if (sbox_order == 3)
    {
        diag_1bp_4(a, c, t4);
        diag_1bp_5(a, c, t5);
        diag_1bp_6(a, c, t6);
        diag_1bp_7(a, c, t7);
        diag_1bp_8(a, c, t8);
        diag_1bp_9(a, c, t9);
        diag_1bp_10(a, c, t10);
        diag_1bp_11(a, c, t11);
        diag_1bp_12(a, c, t12);
        diag_1bp_13(a, c, t13);
        diag_1bp_14(a, c, t14);
        diag_1bp_15(a, c, t15);
        diag_1bp_16(a, c, t16);
        diag_1bp_17(a, c, t17);
        diag_1bp_18(a, c, t18);
        diag_1bp_19(a, c, t19);
        diag_1bp_20(a, c, t20);
        diag_1bp_21(a, c, t21);
        for (int i = 0; i < NE; ++i)
        {
            s3[i] = t4[i] + t5[i] + t6[i] + t7[i] + t8[i] + t9[i] + t10[i] + t11[i] + t12[i] + t13[i] + t14[i] +
                    t15[i] + t16[i] + t17[i] + t18[i] + t19[i] + t20[i] + t21[i];
        }
    }
}

void MBPT::get1bh_diag(int a, MatEle_t &ans)
{
    ans.fill(0.);
    MatEle_t s2, s3;
    MatEle_t t2, t3, t4, t5, t6, t7, t8, t9, t10, t11, t12, t13, t14, t15, t16, t17, t18, t19, t20, t21;
    const int c = a;
    diag_1bh_2(a, c, t2);
    diag_1bh_3(a, c, t3);
    for (int i = 0; i < NE; ++i)
    {
        s2[i] = t2[i] + t3[i];
    }
    if (sbox_order == 3)
    {
        diag_1bh_4(a, c, t4);
        diag_1bh_5(a, c, t5);
        diag_1bh_6(a, c, t6);
        diag_1bh_7(a, c, t7);
        diag_1bh_8(a, c, t8);
        diag_1bh_9(a, c, t9);
        diag_1bh_10(a, c, t10);
        diag_1bh_11(a, c, t11);
        diag_1bh_12(a, c, t12);
        diag_1bh_13(a, c, t13);
        diag_1bh_14(a, c, t14);
        diag_1bh_15(a, c, t15);
        diag_1bh_16(a, c, t16);
        diag_1bh_17(a, c, t17);
        diag_1bh_18(a, c, t18);
        diag_1bh_19(a, c, t19);
        diag_1bh_20(a, c, t20);
        diag_1bh_21(a, c, t21);
        log_verbose("t2 = ", t2[0], ",", t2[NE / 2]);
        log_verbose("t3 = ", t3[0], ",", t3[NE / 2]);
        log_verbose("t4 = ", t4[0], ",", t4[NE / 2]);
        log_verbose("t5 = ", t5[0], ",", t5[NE / 2]);
        log_verbose("t6 = ", t6[0], ",", t6[NE / 2]);
        log_verbose("t7 = ", t7[0], ",", t7[NE / 2]);
        log_verbose("t8 = ", t8[0], ",", t8[NE / 2]);
        log_verbose("t9 = ", t9[0], ",", t9[NE / 2]);
        log_verbose("t10 = ", t10[0], ",", t10[NE / 2]);
        log_verbose("t11 = ", t11[0], ",", t11[NE / 2]);
        log_verbose("t12 = ", t12[0], ",", t12[NE / 2]);
        log_verbose("t13 = ", t13[0], ",", t13[NE / 2]);
        log_verbose("t14 = ", t14[0], ",", t14[NE / 2]);
        log_verbose("t15 = ", t15[0], ",", t15[NE / 2]);
        log_verbose("t16 = ", t16[0], ",", t16[NE / 2]);
        log_verbose("t17 = ", t17[0], ",", t17[NE / 2]);
        log_verbose("t18 = ", t18[0], ",", t18[NE / 2]);
        log_verbose("t19 = ", t19[0], ",", t19[NE / 2]);
        log_verbose("t20 = ", t20[0], ",", t20[NE / 2]);
        log_verbose("t21 = ", t21[0], ",", t21[NE / 2]);
        for (int i = 0; i < NE; ++i)
        {
            s3[i] = t4[i] + t5[i] + t6[i] + t7[i] + t8[i] + t9[i] + t10[i] + t11[i] + t12[i] + t13[i] + t14[i] +
                    t15[i] + t16[i] + t17[i] + t18[i] + t19[i] + t20[i] + t21[i];
        }
    }
    for (int i = 0; i < NE; ++i)
    {
        if (use_pade)
        // if (false)
        {
            double b = s3[i] / s2[i];
            // ans[i] = (s0 + s2[i] - s0 * b) / (1. - b) - s0;
            ans[i] = s2[i] / (1. - b);
            if (i == NE / 4)
            {
                log_info("(s2, s3) ~ (", s2[i], ",", s3[i], ")");
            }
        }
        else
        {
            ans[i] = s2[i] + s3[i];
        }
        ans[i] = -ans[i];
    }
}

void MBPT::get1bh_diag_split(int a, MatEle_t &s2, MatEle_t &s3)
{
    MatEle_t t2, t3, t4, t5, t6, t7, t8, t9, t10, t11, t12, t13, t14, t15, t16, t17, t18, t19, t20, t21;
    const int c = a;
    diag_1bh_2(a, c, t2);
    diag_1bh_3(a, c, t3);
    for (int i = 0; i < NE; ++i)
    {
        s2[i] = t2[i] + t3[i];
        s2[i] = -s2[i];
    }
    if (sbox_order == 3)
    {
        diag_1bh_4(a, c, t4);
        diag_1bh_5(a, c, t5);
        diag_1bh_6(a, c, t6);
        diag_1bh_7(a, c, t7);
        diag_1bh_8(a, c, t8);
        diag_1bh_9(a, c, t9);
        diag_1bh_10(a, c, t10);
        diag_1bh_11(a, c, t11);
        diag_1bh_12(a, c, t12);
        diag_1bh_13(a, c, t13);
        diag_1bh_14(a, c, t14);
        diag_1bh_15(a, c, t15);
        diag_1bh_16(a, c, t16);
        diag_1bh_17(a, c, t17);
        diag_1bh_18(a, c, t18);
        diag_1bh_19(a, c, t19);
        diag_1bh_20(a, c, t20);
        diag_1bh_21(a, c, t21);
        for (int i = 0; i < NE; ++i)
        {
            s3[i] = t4[i] + t5[i] + t6[i] + t7[i] + t8[i] + t9[i] + t10[i] + t11[i] + t12[i] + t13[i] + t14[i] +
                    t15[i] + t16[i] + t17[i] + t18[i] + t19[i] + t20[i] + t21[i];
            s3[i] = -s3[i];
        }
    }
}

void MBPT::get2B_diagrams(int tz, int parity, int J, std::array<Eigen::MatrixXd, NE> &qbox)
{
    const auto &channel = vs_basis.get_2b_channel(parity, tz, J);
    const int N = channel.size();
    MatEle_t first, second, third;
    qbox.fill(Eigen::MatrixXd::Zero(N, N));
    for (int cd_idx = 0; cd_idx < N; ++cd_idx)
    {
        const auto [vc, vd] = channel[cd_idx];
        const int c = map_vs_to_total[vc];
        const int d = map_vs_to_total[vd];
        for (int i = 0; i < NE / 2; ++i)
        {
            e2b[2 * i] = mesh2b[i];
            e2b[2 * i + 1] = e2b[2 * i] + dw;
        }
        for (int ab_idx = cd_idx; ab_idx < N; ++ab_idx)
        {
            const auto [va, vb] = channel[ab_idx];
            const int a = map_vs_to_total[va];
            const int b = map_vs_to_total[vb];
            const double norm = vs_basis.norm(a, b) * vs_basis.norm(c, d);
            // first order
            diag_2bpp_first(a, b, c, d, J, first);
            // second order
            diag_2bpp_second(a, b, c, d, J, second);

            third.fill(0.0);
            // third order
            if (qbox_order == 3)
            {
                diag_2bpp_third(a, b, c, d, J, third);
            }
            for (int i = 0; i < NE; ++i)
            {
                qbox[i](ab_idx, cd_idx) = norm * (first[i] + second[i] + third[i]);
                qbox[i](cd_idx, ab_idx) = qbox[i](ab_idx, cd_idx);
            }
        }
    }
}

void MBPT::precalculate_1B_to_2B()
{
    if (!diag1b_to_2b_map.empty())
        return;
    diag1b_to_2b_map.resize(vs_basis.orbit_number());
    log_info("pre-calculating 1b-to-2b diagrams...");
    for (int va = 0; va < vs_basis.orbit_number(); ++va)
    {
        const int a = map_vs_to_total[va];
        diag1b_to_2b_map[va].resize(vs_basis.orbit_number());
        for (int i = 0; i < NE / 2; ++i)
        {
            e1b[2 * i] = mesh2b[i] - ev[a];
            e1b[2 * i + 1] = e1b[2 * i] + dw;
        }
#pragma omp parallel for schedule(dynamic)
        for (int vb = 0; vb < vs_basis.orbit_number(); ++vb)
        {
            const int b = map_vs_to_total[vb];
            MatEle_t diag2, diag3;
            if (is_particle(b))
            {
                get1bp_diag_split(b, diag2, diag3);
            }
            else
            {
                get1bh_diag_split(b, diag2, diag3);
            }
            diag1b_to_2b_map[va][vb] = std::make_tuple(diag2, diag3);
        }
    }
}

void MBPT::get1B_diagrams_to_2B(int tz, int parity, int J, std::array<Eigen::MatrixXd, NE> &sbox)
{
    const auto &channel = vs_basis.get_2b_channel(parity, tz, J);
    const int N = channel.size();
    sbox.fill(Eigen::MatrixXd::Zero(N, N));
    for (int cd_idx = 0; cd_idx < N; ++cd_idx)
    {
        const auto [vc, vd] = channel[cd_idx];
        const auto [d1_s2, d1_s3] = diag1b_to_2b_map[vc][vd];
        const auto [d2_s2, d2_s3] = diag1b_to_2b_map[vd][vc];
        for (int i = 0; i < NE; ++i)
        {
            sbox[i](cd_idx, cd_idx) = d1_s2[i] + d1_s3[i] + d2_s2[i] + d2_s3[i];
        }
    }
}

void MBPT::get2B_diagrams_all(int tz, int parity, int J, std::array<Eigen::MatrixXd, NE> &sbox,
                              std::array<Eigen::MatrixXd, NE> &qbox)
{
    const auto &channel = vs_basis.get_2b_channel(parity, tz, J);
    if (channel.empty())
        return;
    const int N = channel.size();
    MatEle_t first, second, third;
    std::array<Eigen::MatrixXd, NE> s2, s3, q1, q2, q3;
    sbox.fill(Eigen::MatrixXd::Zero(N, N));
    s2.fill(Eigen::MatrixXd::Zero(N, N));
    s3.fill(Eigen::MatrixXd::Zero(N, N));
    qbox.fill(Eigen::MatrixXd::Zero(N, N));
    q1.fill(Eigen::MatrixXd::Zero(N, N));
    q2.fill(Eigen::MatrixXd::Zero(N, N));
    q3.fill(Eigen::MatrixXd::Zero(N, N));
    for (int cd_idx = 0; cd_idx < N; ++cd_idx)
    {
        const auto [vc, vd] = channel[cd_idx];
        const auto [diag1_s2, diag1_s3] = diag1b_to_2b_map[vc][vd];
        const auto [diag2_s2, diag2_s3] = diag1b_to_2b_map[vd][vc];
        for (int i = 0; i < NE; ++i)
        {
            s2[i](cd_idx, cd_idx) = diag1_s2[i] + diag2_s2[i];
            s3[i](cd_idx, cd_idx) = diag1_s3[i] + diag2_s3[i];
        }
    }
    for (int cd_idx = 0; cd_idx < N; ++cd_idx)
    {
        const auto [vc, vd] = channel[cd_idx];
        const int c = map_vs_to_total[vc];
        const int d = map_vs_to_total[vd];
        for (int i = 0; i < NE / 2; ++i)
        {
            e2b[2 * i] = mesh2b[i];
            e2b[2 * i + 1] = e2b[2 * i] + dw;
        }
        // 目前的情况，一个channel里面的particle-hole类型是一样的
        const bool is_particle_channel = is_particle(c) && is_particle(d);
        const bool is_hole_channel = is_hole(c) && is_hole(d);
        for (int ab_idx = cd_idx; ab_idx < N; ++ab_idx)
        {
            const auto [va, vb] = channel[ab_idx];
            const int a = map_vs_to_total[va];
            const int b = map_vs_to_total[vb];
            const double norm = vs_basis.norm(va, vb) * vs_basis.norm(vc, vd);
            // first and second order
            if (is_particle_channel)
            {
                diag_2bpp_first(a, b, c, d, J, first);
                diag_2bpp_second(a, b, c, d, J, second);
            }
            else if (is_hole_channel)
            {
                diag_2bhh_first(a, b, c, d, J, first);
                diag_2bhh_second(a, b, c, d, J, second);
            }
            else
            {
                diag_2bhp_first(a, b, c, d, J, first);
                diag_2bhp_second(a, b, c, d, J, second);
            }

            third.fill(0.0);
            // third order
            if (qbox_order == 3)
            {
                if (is_particle_channel)
                {
                    diag_2bpp_third(a, b, c, d, J, third);
                }
                else if (is_hole_channel)
                {
                    diag_2bhh_third(a, b, c, d, J, third);
                }
                else
                {
                    diag_2bhp_third(a, b, c, d, J, third);
                }
            }
            for (int i = 0; i < NE; ++i)
            {
                q1[i](ab_idx, cd_idx) = norm * first[i];
                q2[i](ab_idx, cd_idx) = norm * second[i];
                q3[i](ab_idx, cd_idx) = norm * third[i];
                q1[i](cd_idx, ab_idx) = q1[i](ab_idx, cd_idx);
                q2[i](cd_idx, ab_idx) = q2[i](ab_idx, cd_idx);
                q3[i](cd_idx, ab_idx) = q3[i](ab_idx, cd_idx);
            }
            log_debug("a = ", a, ", b = ", b, ", c = ", c, ", d = ", d, ", J = ", J);
            log_debug("first = ", first[0], ", second = ", second[0], ", third = ", third[0]);
            log_debug("first = ", first[NE / 2], ", second = ", second[NE / 2], ", third = ", third[NE / 2]);
        }
    }
    for (int i = 0; i < NE; ++i)
    {
        if (use_pade)
        {
            q2[i] += s2[i];
            q3[i] += s3[i];
            Eigen::MatrixXd bs = s2[i].inverse() * s3[i];
            sbox[i] = s2[i] * (Eigen::MatrixXd::Identity(N, N) - bs).inverse();
            Eigen::MatrixXd bq = q2[i].inverse() * q3[i];
            qbox[i] = q1[i] + q2[i] * (Eigen::MatrixXd::Identity(N, N) - bq).inverse();
            if (i == NE / 4)
            {
                log_info("(s2, s3) ~ (", s2[i].mean(), ",", s3[i].mean(), ")");
                log_info("(q1,q2,q3) ~ (", q1[i].mean(), ",", q2[i].mean(), ",", q3[i].mean(), ")");
            }
            qbox[i] -= sbox[i];
        }
        else
        {
            sbox[i] = s2[i] + s3[i];
            qbox[i] = q1[i] + q2[i] + q3[i];
        }
    }
}

} // end namespace nucleus