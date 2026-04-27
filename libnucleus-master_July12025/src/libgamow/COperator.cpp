#include "COperator.hpp"
#include "HarmonicOscillator.hpp"

namespace nucleus
{

COperator::OperatorType COperator::parse_type(std::string name)
{
    static const std::regex re_El = std::regex(R"(E(\d+))");
    static const std::regex re_Ml = std::regex(R"(M(\d+))");
    static const std::regex re_EFF = std::regex(R"(E(\d)FF(\d+))");
    static const std::regex re_ERR = std::regex(R"(E(\d)RR(\d+))");
    name = uppercase(name);
    if (name == "FM" || name == "FERMI")
    {
        return OperatorType{0, 1, 1};
    }
    if (name == "GT" || name == "GAMOWTELLER")
    {
        return OperatorType{1, 1, 1};
    }
    std::smatch sm;
    if (std::regex_match(name, sm, re_El))
    {
        int lambda = std::stoi(sm[1]);
        return OperatorType{lambda, 0, iphase(lambda)};
    }
    if (std::regex_match(name, sm, re_Ml))
    {
        int lambda = std::stoi(sm[1]);
        return OperatorType{lambda, 0, iphase(lambda + 1)};
    }
    if (std::regex_match(name, sm, re_EFF)) // 尝试匹配输入的name
    {
        const int lambda = std::stoi(sm[1]); // 提取第一个括号内匹配的数字(\d)，即\lambda
        return OperatorType{lambda, 0, iphase(lambda)};
    }
    if (std::regex_match(name, sm, re_ERR)) // 尝试匹配输入的name
    {
        const int lambda = std::stoi(sm[1]); // 提取第一个括号内匹配的数字(\d)，即\lambda
        return OperatorType{lambda, 0, iphase(lambda)};
    }
    return OperatorType{-1, -1, -1};
}

void COperator::reserve_2b()
{
    for (int Jab = 0; Jab <= jbasis.max_j(); ++Jab)
    {
        for (int Pab : {0, 1})
        {
            for (int Tzab : {-2, 0, 2})
            {
                int ab_idx = TwoBodyStates_J::channel_index(Pab, Tzab, Jab);
                auto ab_size = jbasis.j2b_channel(ab_idx).size();
                if (ab_size == 0)
                    continue;
                int Pcd = isodd(m_parity + iphase(Pab));
                for (int Tzcd = std::max(-2, Tzab - 2 * m_rankT); Tzcd <= std::min(2, Tzab + 2 * m_rankT); Tzcd += 2)
                {
                    for (int Jcd = std::max(0, Jab - m_rankJ); Jcd <= std::min(jbasis.max_j(), Jab + m_rankJ); ++Jcd)
                    {
                        int cd_idx = TwoBodyStates_J::channel_index(Pcd, Tzcd, Jcd);
                        auto cd_size = jbasis.j2b_channel(cd_idx).size();
                        if (cd_size == 0)
                            continue;
                        uint32_t tag = (uint32_t(ab_idx) << 16) | uint32_t(cd_idx);
                        m_op2b[tag] = Eigen::MatrixXcd::Zero(ab_size, cd_size);
                    }
                }
            }
        }
    }
}

void COperator::load_GHF(const std::string &fname, const std::string &op_name)
{
    if (jbasis.empty())
    {
        log_error_stop("COperator::load_GHF must init orbits first");
    }
    rme_convention = WignerEckartConvention::Edmonds;
    m_name = op_name;
    auto type = parse_type(op_name);
    if (type.rankJ == -1)
    {
        log_error_stop("unsupport operator: ", op_name);
    }
    m_rankJ = type.rankJ;
    m_rankT = type.rankT;
    m_parity = type.parity;
    m_op0b = 0.;
    std::ifstream fp(fname);
    if (!fp.is_open())
    {
        log_error_stop("failed to open operator file: ", fname);
    }
    std::string line;
    while (!fp.eof())
    {
        int a, c;
        double vr, vi;
        fp >> a >> c >> vr >> vi;
        if (fp.fail())
            break;
        a = a - 1;
        c = c - 1;
        if (!check_symmetry_1b(a, c))
        {
            log_warn("operator element not satisfied symmetry: ", orbit_tz_name(orbit(a)), "<->",
                     orbit_tz_name(orbit(c)), ", vr = ", vr);
        }
        else
        {
            m_op1b(a, c) = std::complex(vr, vi);
        }
    }
    fp.close();
}

void COperator::load_IMSRG(const std::string &op1b, const std::string &op2b)
{
    std::ifstream fp;
    fp.open(op1b);
    if (!fp.good())
    {
        log_error_stop("failed to open op1b file: ", op1b);
    }
    static const std::regex re_El = std::regex(R"(E(\d+))");
    static const std::regex re_Ml = std::regex(R"(M(\d+))");

    std::string line;
    while (std::getline(fp, line))
    {
        if (line.find("Rank_J") != std::string::npos)
        {
            m_rankJ = std::stoi(split(line, " ", true).back());
        }
        else if (line.find("Rank_T") != std::string::npos)
        {
            m_rankT = std::stoi(split(line, " ", true).back());
        }
        else if (line.find("Parity") != std::string::npos)
        {
            m_parity = std::stoi(split(line, " ", true).back());
        }
        else if (line.find("index") != std::string::npos)
        {
            break;
        }
        else
        {
            std::smatch sm;
            line = uppercase(line);
            if (std::regex_search(line, sm, re_El))
            {
                m_name = sm[0];
            }
            else if (std::regex_search(line, sm, re_Ml))
            {
                m_name = sm[0];
            }
            else if (line.find("FM") != std::string::npos || line.find("FERMI") != std::string::npos)
            {
                m_name = "FM";
            }
            else if (line.find("GT") != std::string::npos || line.find("GAMOWTELLER") != std::string::npos)
            {
                m_name = "GT";
            }
            else
            {
                m_name = "unknown";
            }
        }
    }
    auto op_type = parse_type(m_name);
    if (op_type.rankJ != -1 && (op_type.rankJ != m_rankJ || op_type.rankT != m_rankT || op_type.parity != m_parity))
    {
        log_warn("Maybe something wrong in op1b file: ", op1b);
        log_warn("COperator name is: ", m_name, ", but (rankJ, rankT, parity) = (", m_rankJ, ", ", m_rankT, ", ",
                 m_parity, ")");
    }
    std::vector<Orbit> j_orbits;
    while (std::getline(fp, line))
    {
        auto nums = split(line, " ", true);
        if (nums.back().back() != '1')
        {
            break;
        }
        Orbit ob;
        ob.index = std::stoi(nums[1]) - 1;
        ob.n = std::stoi(nums[2]);
        ob.l = std::stoi(nums[3]);
        ob.j = std::stoi(nums[4]);
        ob.tz = std::stoi(nums[5]);
        ob.m = 0;
        ob.energy = 0.0;
        j_orbits.push_back(ob);
    }
    jbasis = JBasisSet(j_orbits);
    this->reserve_1b();

    auto file_pos = fp.tellg();
    while (std::getline(fp, line))
    {
        if (line.front() != '!')
            break;
        file_pos = fp.tellg();
    }
    if (line.size() > 10)
    {
        fp.seekg(file_pos);
    }
    else
    {
        int rankJ = std::stoi(line);
        if (rankJ != m_rankJ)
            log_warn("rankJ mismatch in op1b file");
    }
    while (!fp.eof())
    {
        int a, b;
        double v;
        fp >> a >> b >> v;
        a = a - 1;
        b = b - 1;
        if (fp.fail())
        {
            break;
        }
        if (!check_symmetry_1b(a, b))
        {
            log_warn("operator element not satisfied symmetry: ", orbit_tz_name(orbit(a)), "<->",
                     orbit_tz_name(orbit(b)), ", v = ", v);
        }
        else
        {
            m_op1b(a, b) = v;
        }
        fp.ignore(1024, '\n');
    }
    fp.close();

    // two-body part
    if (op2b.empty())
        return;
    fp.open(op2b);
    if (!fp.good())
    {
        log_error_stop("failed open op2b file: ", op2b);
    }

    file_pos = fp.tellg();
    while (std::getline(fp, line))
    {
        if (line.front() != '!')
            break;
        file_pos = fp.tellg();
    }
    if (line.size() > 10)
    {
        fp.seekg(file_pos);
    }
    else
    {
        int rankJ = std::stoi(line);
        if (rankJ != m_rankJ)
            log_warn("rankJ mismatch in op2b file");
    }
    this->reserve_2b();
    while (!fp.eof())
    {
        int a, b, c, d, Jab, Jcd;
        double v;
        fp >> a >> b >> c >> d >> Jab >> Jcd >> v;
        if (fp.fail())
        {
            break;
        }
        fp.ignore(1024, '\n');
        a = a - 1;
        b = b - 1;
        c = c - 1;
        d = d - 1;
        int phase = 1;
        if (a > b)
        {
            int ja = orbit(a).j;
            int jb = orbit(b).j;
            phase = phase * iphase((ja + jb) / 2 - Jab + 1);
            std::swap(a, b);
        }
        if (c > d)
        {
            int jc = orbit(c).j;
            int jd = orbit(d).j;
            phase = phase * iphase((jc + jd) / 2 - Jcd + 1);
            std::swap(c, d);
        }
        if (!check_symmetry_2b(a, b, c, d, Jab, Jcd))
        {
            log_warn("operator element not satisfied symmetry:");
            log_warn("(", orbit_tz_name(orbit(a)), ",", orbit_tz_name(orbit(b)), ",", Jab, ")<->(",
                     orbit_tz_name(orbit(c)), ",", orbit_tz_name(orbit(d)), ",", Jcd, "), v = ", phase * v);
        }
        else
        {
            auto bra = jbasis.j2b_channel_label(a, b, Jab);
            auto ket = jbasis.j2b_channel_label(c, d, Jcd);
            uint32_t tag = (uint32_t(bra.index) << 16) | uint32_t(ket.index);
            auto pos = m_op2b.find(tag);
            if (pos == m_op2b.end())
            {
                log_error_stop("operator two-body part not find.");
            }
            pos->second(bra.position, ket.position) = phase * v;
        }
    }
    rme_convention = WignerEckartConvention::Edmonds;
    m_op0b = 0.0;
}

void COperator::save_IMSRG(const std::string &op1b, const std::string &op2b) const
{
    std::FILE *fp = std::fopen(op1b.c_str(), "w");
    if (fp == nullptr)
    {
        log_error_stop("failed to open file: ", op1b);
    }
    std::fprintf(fp, "!  One-body matrix elements for tensor operator: %s generated with GMBPT@0.382\n",
                 name().c_str());
    std::fprintf(fp, "!  Rank_J : %2d\n", rankJ());
    std::fprintf(fp, "!  Rank_T : %2d\n", rankT());
    std::fprintf(fp, "!  Parity : %+2d\n", parity());
    std::fprintf(fp, "!  Zero body term: (%12.6g,%12.6g)\n", m_op0b.real(), m_op0b.imag());
    std::fprintf(fp, "!  index   n   l   2j   2tz\n");
    for (int i = 0; i < jbasis.orbit_number(); ++i)
    {
        const auto &ob = jbasis.orbit(i);
        std::fprintf(fp, "!  %4d%5d%4d%4d%7d\n", i + 1, ob.n, ob.l, ob.j, ob.tz);
    }
    std::fprintf(fp, "!\n!  a   b   < a || Op || b >\n");
    for (int a = 0; a < jbasis.orbit_number(); ++a)
    {
        for (int c = 0; c < jbasis.orbit_number(); ++c)
        {
            if (!check_symmetry_1b(a, c))
                continue;
            std::fprintf(fp, "%4d %4d %16.9f%16.9f\n", a + 1, c + 1, m_op1b(a, c).real(), m_op1b(a, c).imag());
        }
    }
    std::fclose(fp);
    if (has_twobody())
    {
        log_warn("save_IMSRG for two-body is not implemented");
    }
}


// void COperator::save_IMSRG_bare(const std::string &op1b, const std::string &op2b) const
// {
//     std::FILE *fp = std::fopen(op1b.c_str(), "w");
//     if (fp == nullptr)
//     {
//         log_error_stop("failed to open file: ", op1b);
//     }
//     std::fprintf(fp, "!  One-body matrix elements for tensor operator: %s generated with GMBPT@0.382\n",
//                  name().c_str());
//     std::fprintf(fp, "!  Rank_J : %2d\n", rankJ());
//     std::fprintf(fp, "!  Rank_T : %2d\n", rankT());
//     std::fprintf(fp, "!  Parity : %+2d\n", parity());
//     std::fprintf(fp, "!  Zero body term: (%12.6g,%12.6g)\n", m_op0b.real(), m_op0b.imag());
//     std::fprintf(fp, "!  index   n   l   2j   2tz\n");
//     for (int i = 0; i < jbasis.orbit_number(); ++i)
//     {
//         const auto &ob = jbasis.orbit(i);
//         std::fprintf(fp, "!  %4d%5d%4d%4d%7d\n", i + 1, ob.n, ob.l, ob.j, ob.tz);
//     }
//     std::fprintf(fp, "!\n!  a   b   < a || Op || b >\n");
//     for (int a = 0; a < jbasis.orbit_number(); ++a)
//     {
//         for (int c = 0; c < jbasis.orbit_number(); ++c)
//         {
//             if (!check_symmetry_1b(a, c))
//                 continue;
//             const auto &oa = jbasis.orbit(a);
//             const auto &oc = jbasis.orbit(c);
//             const double phase = iphase((oc.j - oa.j) / 2 + 2) * std::sqrt(2 * 2 + 1);
//             std::fprintf(fp, "%4d %4d %16.9f%16.9f\n", a + 1, c + 1, phase * m_op1b(a, c).real(), phase * m_op1b(a, c).imag());
//         }
//     }
//     std::fclose(fp);
//     if (has_twobody())
//     {
//         log_warn("save_IMSRG for two-body is not implemented");
//     }
// }

void COperator::load_snt(const std::string &fname)
{
    std::ifstream fp(fname);
    if (!fp.good())
    {
        log_error_stop("failed to open operator file: ", fname);
    }
    static const std::regex re_El = std::regex(R"(E(\d+))");
    static const std::regex re_Ml = std::regex(R"(M(\d+))");

    std::string line;
    while (std::getline(fp, line))
    {
        if (line.find("Rank_J") != std::string::npos)
        {
            m_rankJ = std::stoi(split(line, " ", true).back());
        }
        else if (line.find("Rank_T") != std::string::npos)
        {
            m_rankT = std::stoi(split(line, " ", true).back());
        }
        else if (line.find("Parity") != std::string::npos)
        {
            m_parity = std::stoi(split(line, " ", true).back());
        }
        else if (line.find("index") != std::string::npos)
        {
            break;
        }
        else
        {
            std::smatch sm;
            line = uppercase(line);
            if (std::regex_search(line, sm, re_El))
            {
                m_name = sm[0];
            }
            else if (std::regex_search(line, sm, re_Ml))
            {
                m_name = sm[0];
            }
            else if (line.find("FM") != std::string::npos || line.find("FERMI") != std::string::npos)
            {
                m_name = "FM";
            }
            else if (line.find("GT") != std::string::npos || line.find("GAMOWTELLER") != std::string::npos)
            {
                m_name = "GT";
            }
            else
            {
                m_name = "unknown";
            }
        }
    }
    auto op_type = parse_type(m_name);
    if (op_type.rankJ != -1 && (op_type.rankJ != m_rankJ || op_type.rankT != m_rankT || op_type.parity != m_parity))
    {
        log_warn("Maybe something wrong in operator file: ", fname);
        log_warn("COperator name is: ", m_name, ", but (rankJ, rankT, parity) = (", m_rankJ, ", ", m_rankT, ", ",
                 m_parity, ")");
    }
    std::vector<Orbit> j_orbits;
    while (std::getline(fp, line))
    {
        auto nums = split(line, " ", true);
        if (nums.back().back() != '1')
        {
            break;
        }
        Orbit ob;
        ob.index = std::stoi(nums[1]) - 1;
        ob.n = std::stoi(nums[2]);
        ob.l = std::stoi(nums[3]);
        ob.j = std::stoi(nums[4]);
        ob.tz = std::stoi(nums[5]);
        ob.m = 0;
        ob.energy = 0.0;
        j_orbits.push_back(ob);
    }
    jbasis = JBasisSet(j_orbits);
    this->reserve_1b();

    while (std::getline(fp, line))
    {
        if (line.front() != '!')
            break;
    }
    do
    {
        auto nums = split(line, " ", true);
        int a = std::stoi(nums[0]) - 1;
        int b = std::stoi(nums[1]) - 1;
        double v = std::stod(nums[2]);
        if (!check_symmetry_1b(a, b))
        {
            log_warn("operator element not satisfied symmetry: ", orbit_tz_name(orbit(a)), "<->",
                     orbit_tz_name(orbit(b)), ", v = ", v);
        }
        else
        {
            m_op1b(a, b) = v;
        }
        std::getline(fp, line);
    }
    while (fp.good() && line.front() != '!');
    if (fp.fail())
        return;

    this->reserve_2b();
    while (!fp.eof())
    {
        int a, b, c, d, Jab, Jcd;
        double v;
        fp >> a >> b >> c >> d >> Jab >> Jcd >> v;
        if (fp.fail())
        {
            break;
        }
        fp.ignore(1024, '\n');
        a = a - 1;
        b = b - 1;
        c = c - 1;
        d = d - 1;
        int phase = 1;
        if (a > b)
        {
            int ja = orbit(a).j;
            int jb = orbit(b).j;
            phase = phase * iphase((ja + jb) / 2 - Jab + 1);
            std::swap(a, b);
        }
        if (c > d)
        {
            int jc = orbit(c).j;
            int jd = orbit(d).j;
            phase = phase * iphase((jc + jd) / 2 - Jcd + 1);
            std::swap(c, d);
        }
        if (!check_symmetry_2b(a, b, c, d, Jab, Jcd))
        {
            log_warn("operator element not satisfied symmetry:");
            log_warn("(", orbit_tz_name(orbit(a)), ",", orbit_tz_name(orbit(b)), ",", Jab, ")<->(",
                     orbit_tz_name(orbit(c)), ",", orbit_tz_name(orbit(d)), ",", Jcd, "), v = ", phase * v);
        }
        else
        {
            auto bra = jbasis.j2b_channel_label(a, b, Jab);
            auto ket = jbasis.j2b_channel_label(c, d, Jcd);
            uint32_t tag = (uint32_t(bra.index) << 16) | uint32_t(ket.index);
            auto pos = m_op2b.find(tag);
            if (pos == m_op2b.end())
            {
                log_error_stop("operator two-body part not find.");
            }
            pos->second(bra.position, ket.position) = phase * v;
        }
    }
    rme_convention = WignerEckartConvention::Edmonds;
    m_op0b = 0.0;
}

void COperator::save_snt(const std::string &fname) const
{
    std::FILE *fp = std::fopen(fname.c_str(), "w");
    if (fp == nullptr)
    {
        log_error_stop("failed to open file: ", fname);
    }
    std::fprintf(fp, "!  One-body matrix elements for tensor operator: %s generated with GMBPT@0.382\n",
                 name().c_str());
    std::fprintf(fp, "!  Rank_J : %2d\n", rankJ());
    std::fprintf(fp, "!  Rank_T : %2d\n", rankT());
    std::fprintf(fp, "!  Parity : %+2d\n", parity());
    std::fprintf(fp, "!  Zero body term: (%12.6g,%12.6g)\n", m_op0b.real(), m_op0b.imag());
    std::fprintf(fp, "!  index   n   l   2j   2tz\n");
    for (int i = 0; i < jbasis.orbit_number(); ++i)
    {
        const auto &ob = jbasis.orbit(i);
        std::fprintf(fp, "!  %4d%5d%4d%4d%7d\n", i + 1, ob.n, ob.l, ob.j, ob.tz);
    }
    std::fprintf(fp, "!\n!  a   b   < a || Op || b >\n");
    for (int a = 0; a < jbasis.orbit_number(); ++a)
    {
        for (int c = 0; c < jbasis.orbit_number(); ++c)
        {
            if (!check_symmetry_1b(a, c))
                continue;
            std::fprintf(fp, "%4d %4d %16.9f%16.9f\n", a + 1, c + 1, m_op1b(a, c).real(), m_op1b(a, c).imag());
        }
    }
    if (!has_twobody())
        return;
    std::fprintf(fp, "!  a   b   c   d   Jab  Jcd   <ab Jab || Op || cd Jcd>\n");
    for (int Jab = 0; Jab <= jbasis.max_j(); ++Jab)
    {
        for (int Pab : {0, 1})
        {
            for (int Tzab : {-2, 0, 2})
            {
                int ab_idx = TwoBodyStates_J::channel_index(Pab, Tzab, Jab);
                const auto &ch_ab = jbasis.j2b_channel(ab_idx);
                if (ch_ab.empty())
                    continue;
                int Pcd = isodd(m_parity + iphase(Pab));
                for (int Tzcd = std::max(-2, Tzab - 2 * m_rankT); Tzcd <= std::min(2, Tzab + 2 * m_rankT); Tzcd += 2)
                {
                    for (int Jcd = std::max(0, Jab - m_rankJ); Jcd <= std::min(jbasis.max_j(), Jab + m_rankJ); ++Jcd)
                    {
                        int cd_idx = TwoBodyStates_J::channel_index(Pcd, Tzcd, Jcd);
                        const auto &ch_cd = jbasis.j2b_channel(cd_idx);
                        if (ch_cd.empty())
                            continue;
                        uint32_t tag = (uint32_t(ab_idx) << 16) | uint32_t(cd_idx);
                        for (auto [a, b] : ch_ab)
                        {
                            for (auto [c, d] : ch_cd)
                            {
                                z64 v = m_op2b.find(tag)->second(ab_idx, cd_idx);
                                std::fprintf(fp, "%4d%4d%4d%4d %5d%5d %18.9f%18.9f\n", a, b, c, d, Jab, Jcd, v.real(),
                                             v.imag());
                            }
                        }
                    }
                }
            }
        }
    }
}

void COperator::change_convention(WignerEckartConvention conv)
{
    if (this->rme_convention == conv)
        return;
    std::function<double(int, int, int)> trans_phase = [](int, int, int) { return 1.0; };

    log_info("Current convention:", static_cast<int>(rme_convention));
    log_info("Target convention:", static_cast<int>(conv));
    if (rme_convention == WignerEckartConvention::Edmonds && conv == WignerEckartConvention::Kuo)
    {
        trans_phase = [](int ji, int jf, int lambda)
        { return iphase((ji - jf) / 2 + lambda) / std::sqrt(2 * lambda + 1); };
    }
    else if (rme_convention == WignerEckartConvention::Kuo && conv == WignerEckartConvention::Edmonds)
    {
        trans_phase = [](int ji, int jf, int lambda)
        { return iphase((jf - ji) / 2 + lambda) * std::sqrt(2 * lambda + 1); };
    }
    for (int a = 0; a < jbasis.orbit_number(); ++a)
    {
        int ja = orbit(a).j;
        for (int b = 0; b < jbasis.orbit_number(); ++b)
        {
            if (!check_symmetry_1b(a, b))
                continue;
            int jb = orbit(b).j;
            m_op1b(a, b) = trans_phase(ja, jb, m_rankJ) * m_op1b(a, b);
            // log_info("change_convention with trans_phase:", trans_phase(ja, jb, m_rankJ));
        }
        // log_info("change_convention with trans_phase:", trans_phase(ja, jb, m_rankJ));
    }
    if (!m_op2b.empty())
    {
        // change op2b, to be implemented
        log_warn("change convention for 2b is no implemented!");
    }
}

void COperator::transform_in_place(const JBasisSet &new_basis, const std::vector<Eigen::MatrixXcd> &ch_Coeff)
{
    // 转换单体
    const int orbit_number = jbasis.orbit_number();
    Eigen::MatrixXcd C = Eigen::MatrixXcd::Zero(orbit_number, orbit_number);
    for (int ch_idx = 0; ch_idx < jbasis.j1b_channel_number(); ++ch_idx)
    {
        const auto &ch = jbasis.j1b_channel(ch_idx);
        if (ch.empty())
            continue;
        const auto N = ch.size();
        for (int ia = 0; ia < N; ++ia)
        {
            int a = ch[ia];
            for (int ic = 0; ic < N; ++ic)
            {
                int c = ch[ic];
                C(a, c) = ch_Coeff[ch_idx](ia, ic);
            }
        }
    }

    m_op1b = C.transpose() * m_op1b * C;
    if (has_twobody())
    {
        log_warn("transform for two-body operator is not implemented");
    }

    jbasis = new_basis;
}

} // end namespace nucleus