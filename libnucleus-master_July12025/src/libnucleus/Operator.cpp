#include "Operator.hpp"
#include "HarmonicOscillator.hpp"
#include "logger.hpp"
#include <gsl/gsl_integration.h>
#include <gsl/gsl_sf_result.h>
#include <gsl/gsl_sf_gamma.h>

namespace nucleus
{

Operator::OperatorType Operator::parse_type(std::string name)
{
    static const std::regex re_El = std::regex(R"(E(\d+))");
    static const std::regex re_EXl = std::regex(R"(EX(\d+))");
    static const std::regex re_Ml = std::regex(R"(M(\d+))");
    static const std::regex re_EFF = std::regex(R"(E(\d)FF(\d+))");
    static const std::regex re_ERR = std::regex(R"(E(\d)RR(\d+))");
    static const std::regex re_RR = std::regex(R"(RR(\d+))");
    static const std::regex re_RN = std::regex(R"(RN(\d+))");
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
    if (std::regex_match(name, sm, re_EXl)) // 尝试匹配输入的name
    {
        const int lambda = std::stoi(sm[1]); // 提取第一个括号内匹配的数字(\d)，即\lambda
        return OperatorType{lambda, 0, iphase(lambda)};
    }
    if (std::regex_match(name, sm, re_RR)) // 尝试匹配输入的name
    {
        const int lambda = 0; // 提取第一个括号内匹配的数字(\d)，即\lambda
        return OperatorType{0, 0, iphase(lambda)};
    }
    if (std::regex_match(name, sm, re_RN)) // 尝试匹配输入的name
    {
        const int lambda = 0; // 提取第一个括号内匹配的数字(\d)，即\lambda
        return OperatorType{0, 0, iphase(lambda)};
    }
    return OperatorType{-1, -1, -1};
}

void Operator::reserve_2b()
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
                int Pcd = m_parity > 0 ? Pab : 1 - Pab;
                for (int Tzcd = std::max(-2, Tzab - 2 * m_rankT); Tzcd <= std::min(2, Tzab + 2 * m_rankT); Tzcd += 2)
                {
                    for (int Jcd = std::max(0, Jab - m_rankJ); Jcd <= std::min(jbasis.max_j(), Jab + m_rankJ); ++Jcd)
                    {
                        int cd_idx = TwoBodyStates_J::channel_index(Pcd, Tzcd, Jcd);
                        auto cd_size = jbasis.j2b_channel(cd_idx).size();
                        if (cd_size == 0)
                            continue;
                        uint32_t tag = (uint32_t(ab_idx) << 16) | uint32_t(cd_idx);
                        m_op2b[tag] = Eigen::MatrixXd::Zero(ab_size, cd_size);
                    }
                }
            }
        }
    }
}

void Operator::setup_HO(std::string name)
{
    if (jbasis.empty())
        log_error_stop("Operator::setup_HO must init orbits first");
    static const std::regex re_El = std::regex(R"(E(\d))");
    static const std::regex re_EXl = std::regex(R"(EX(\d))");
    static const std::regex re_Ml = std::regex(R"(M(\d))");
    static const std::regex re_EFF = std::regex(R"(E(\d)FF(\d*\.?\d+))");
    static const std::regex re_ERR = std::regex(R"(E(\d)RR(\d*\.?\d+))");
    static const std::regex re_RR = std::regex(R"(RR(\d*\.?\d+))");
    static const std::regex re_RN = std::regex(R"(RN(\d*\.?\d+))");
    name = uppercase(name);
    if (name == "FM" || name == "FERMI")
    {
        setup_HO_Fermi();
        return;
    }
    if (name == "GT" || name == "GAMOWTELLER")
    {
        setup_HO_GamowTeller();
        return;
    }
    std::smatch sm;
    if (std::regex_match(name, sm, re_El))
    {
        const int lambda = std::stoi(sm[1]);
        setup_HO_El(lambda);
        return;
    }
    if (std::regex_match(name, sm, re_Ml))
    {
        const int lambda = std::stoi(sm[1]);
        setup_HO_Ml(lambda);
        return;
    }
    if (std::regex_match(name, sm, re_EFF)) // 尝试匹配输入的name
    {
        const int lambda = std::stoi(sm[1]); // 提取第一个括号内匹配的数字(\d)，即\lambda
        double q = std::stod(sm[2]) / 10.;   // 提取第二个括号内匹配的数字(\d+), 即q的值
        setup_HO_EFF(lambda, q);             // 调用setup_HO_EFF并传入提取的lambda和q值
        return;
    }
    if (std::regex_match(name, sm, re_ERR)) // 尝试匹配输入的name
    {
        const int lambda = std::stoi(sm[1]); // 提取第一个括号内匹配的数字(\d)，即\lambda
        double q = std::stod(sm[2]) / 10.;   // 提取第二个括号内匹配的数字(\d+), 即q的值
        setup_HO_ERR(lambda, q);             // 调用setup_HO_EFF并传入提取的lambda和q值
        return;
    }
    if (std::regex_match(name, sm, re_RR)) // 尝试匹配输入的name
    {
        double r = std::stod(sm[1]) / 10.;   // 提取第二个括号内匹配的数字(\d+), 即q的值
        setup_HO_RR(r);             // 调用setup_HO_EFF并传入提取的lambda和q值
        return;
    }
    if (std::regex_match(name, sm, re_RN)) // 尝试匹配输入的name
    {
        double r = std::stod(sm[1]) / 10.;   // 提取第二个括号内匹配的数字(\d+), 即q的值
        setup_HO_RN(r);             // 调用setup_HO_EFF并传入提取的lambda和q值
        return;
    }
    if (std::regex_match(name, sm, re_EXl)) // 尝试匹配输入的name
    {
        const int lambda = std::stoi(sm[1]);
        setup_HO_EXl(lambda);
        return;
    }
    log_error_stop("Operator::setup_HO not support operator: ", name);
}


  /// Returns a reduced electric multipole operator with units \f$ e\f$ fm\f$^{\lambda} \f$
  /// See Suhonen eq. (6.23)
  ///这其中和表格中的数字差2.59倍，其来源是这里的单位是$e\cdot fm^{Lambda}$  Suhonen Tab 6.3-6.5 表格中单位是$e\cdot b^{lambda}$ b是谐振子基长度，见(3.43)
void Operator::setup_HO_El(int lambda)
{
    if (jbasis.empty())
    {
        log_error_stop("Operator::setup_HO_El must init orbits first");
    }
    m_name = "E" + std::to_string(lambda);
    rme_convention = WignerEckartConvention::Edmonds;
    m_rankJ = lambda;
    m_rankT = 0;
    m_parity = iphase(lambda);
    m_op0b = 0.0;

    HarmonicOscillator ho(jbasis.get_hbar_omega());
    double b_lambda = std::pow(ho.characteristic_length(), lambda);
    for (int a = 0; a < jbasis.orbit_number(); ++a)
    {
        const Orbit &oa = orbit(a);
        if (is_neutron(oa)) // 中子无电磁跃迁
            continue;
        for (int b = a; b < jbasis.orbit_number(); ++b)
        {
            if (!check_symmetry_1b(a, b))
                continue;
            const Orbit &ob = orbit(b);
            double rint = b_lambda * ho.fast_radial_integral(oa.n, oa.l, ob.n, ob.l, lambda);
            double ele = iphase((ob.j-1) / 2 + lambda) * std::sqrt((oa.j + 1) * (ob.j + 1) * (2 * lambda + 1) / (4 * pi)) *
                         wigner_3j(oa.j, ob.j, 2 * lambda, 1, -1, 0) * rint;
            
            // // the phase here are from transfer the reduced matrix element from the Edmonds 约定 to Kuo 约定
            // double phase = iphase((oa.j - ob.j) / 2 + lambda) / std::sqrt(2 * lambda + 1);
            // ele = ele * phase;
            m_op1b(a, b) = ele;
            m_op1b(b, a) = iphase((oa.j - ob.j) / 2) * ele;
        }
    }
}

// 为了计算monopole transition，其和传统E0算符的区别在于在lambda为0后，其在积分的计算中为2 
// 公式见
// 
void Operator::setup_HO_EXl(int lambda)
{
    if (jbasis.empty())
    {
        log_error_stop("Operator::setup_HO_EXl must init orbits first");
    }
    m_name = "E" + std::to_string(lambda);
    rme_convention = WignerEckartConvention::Edmonds;
    m_rankJ = lambda;
    m_rankT = 0;
    m_parity = iphase(lambda);
    m_op0b = 0.0;

    HarmonicOscillator ho(jbasis.get_hbar_omega());
    double b_lambda = std::pow(ho.characteristic_length(), lambda);
    for (int a = 0; a < jbasis.orbit_number(); ++a)
    {
        const Orbit &oa = orbit(a);
        if (is_neutron(oa)) // 中子无电磁跃迁
            continue;
        for (int b = a; b < jbasis.orbit_number(); ++b)
        {
            if (!check_symmetry_1b(a, b))
                continue;
            const Orbit &ob = orbit(b);
            double rint = b_lambda * ho.fast_radial_integral(oa.n, oa.l, ob.n, ob.l, lambda+2);// 这里的lambda+2 是为了看到四级形变的变化
            double ele = iphase((ob.j-1) / 2 + lambda) * std::sqrt((oa.j + 1) * (ob.j + 1) * (2 * lambda + 1) / (4 * pi)) *
                         wigner_3j(oa.j, ob.j, 2 * lambda, 1, -1, 0) * rint;
            
            // // the phase here are from transfer the reduced matrix element from the Edmonds 约定 to Kuo 约定
            // double phase = iphase((oa.j - ob.j) / 2 + lambda) / std::sqrt(2 * lambda + 1);
            // ele = ele * phase;
            m_op1b(a, b) = ele;
            m_op1b(b, a) = iphase((oa.j - ob.j) / 2) * ele;
        }
    }
}

// g_{n_a\ell_a}(r) is harmonic oscillator radial wave functions suhonen (3.42), b is oscillator length (3.43)
double Gnl(int n, int l, double r, double b)
{
    double coeff = std::sqrt((2.0 * boost::math::tgamma(n + 1)) / (std::pow(b, 3) * boost::math::tgamma(n + l + 1.5)));
    double factor = std::pow(r / b, l) * std::exp(-r * r / (2 * b * b));
    double laguerre = gsl_sf_laguerre_n(n, l + 0.5, r * r / (b * b));
    return coeff * factor * laguerre;
}

struct RLabFFParams
{
    int na, la, nb, lb, L;
    double q, b;
};

double RLabFFIntegrand(double r, void *params)
{
    RLabFFParams *p = (RLabFFParams *)params;
    double ga = Gnl(p->na, p->la, r, p->b);
    double gb = Gnl(p->nb, p->lb, r, p->b);
    double bessel = gsl_sf_bessel_Jn(p->L, p->q * r);
    return ga * gb * bessel * std::pow(r, 2);
}

// qudrapole Form Factor
// \mathcal{R}}^{\lambda}_{ab} = \int_{0}^{\infty} dr g_{n_a\ell_a}(r)r^{2}g_{n_b\ell_b}(r)J_{2}(qr)
// where g_{n_a\ell_a}(r) is harmonic oscillator radial wave functions suhonen (3.42), J_{2}(x) (x=qr in this case, q is
// momenta transfer) is  Spherical Bessel Functions
double RLabFF(int L, int na, int la, int nb, int lb, double q, double b)
{
    gsl_integration_workspace *workspace = gsl_integration_workspace_alloc(1000);
    double result, error;

    RLabFFParams params = {na, la, nb, lb, L, q, b};
    gsl_function F;
    F.function = &RLabFFIntegrand;
    F.params = &params;

    gsl_integration_qagiu(&F, 0, 1e-4, 1e-7, 1000, workspace, &result, &error);
    gsl_integration_workspace_free(workspace);

    return result;
}

void Operator::setup_HO_EFF(int lambda, double q)
{
    if (jbasis.empty())
    {
        log_error_stop("Operator::setup_HO_EFF must init orbits first");
    }
    m_name = "E" + std::to_string(lambda) + "FF" + std::to_string(q);
    rme_convention = WignerEckartConvention::Edmonds;
    m_rankJ = lambda;
    m_rankT = 0;
    m_parity = iphase(lambda);
    m_op0b = 0.0;

    HarmonicOscillator ho(jbasis.get_hbar_omega());
    // double b_lambda = std::pow(ho.characteristic_length(), lambda);
    double b_lambda = ho.characteristic_length();
    for (int a = 0; a < jbasis.orbit_number(); ++a)
    {
        const Orbit &oa = orbit(a);
        if (is_neutron(oa)) // 中子无电磁跃迁
            continue;
        for (int b = a; b < jbasis.orbit_number(); ++b)
        {
            if (!check_symmetry_1b(a, b))
                continue;
            const Orbit &ob = orbit(b);
            double rint = RLabFF(lambda, oa.n, oa.l, ob.n, ob.l, q, b_lambda);
            double ele = iphase(ob.j / 2 + lambda) * std::sqrt((oa.j + 1) * (ob.j + 1) * (2 * lambda + 1) / (4 * pi)) *
                         wigner_3j(oa.j, ob.j, 2 * lambda, 1, -1, 0) * rint;
            m_op1b(a, b) = ele;
            m_op1b(b, a) = iphase((oa.j - ob.j) / 2) * ele;
        }
    }
}

double RLabRRIntegrand(double r, void *params)
{
    RLabFFParams *p = (RLabFFParams *)params;
    double ga = Gnl(p->na, p->la, r, p->b);
    double gb = Gnl(p->nb, p->lb, r, p->b);
    return ga * gb * std::pow(r, 2 + p->L);
}

// \mathcal{R}^{\lambda}_{ab} = \int_{0}^{\infty} dr g_{n_a\ell_a}(r)r^{2}g_{n_b\ell_b}(r)\delta (r-r_0)
// where g_{n_a\ell_a}(r) is harmonic oscillator radial wave functions suhonen (3.42), J_{2}(x) (x=qr in this case, q is
// momenta transfer) is  Spherical Bessel Functions
double RLabRR(int L, int na, int la, int nb, int lb, double q, double b) // 其中的q代表r_0
{
    gsl_integration_workspace *workspace = gsl_integration_workspace_alloc(1000);
    double result, error;

    RLabFFParams params = {na, la, nb, lb, L, q, b};
    gsl_function F;
    F.function = &RLabFFIntegrand;
    F.params = &params;

    gsl_integration_qagiu(&F, 0, 1e-5, 1e-5, 1000, workspace, &result, &error);
    gsl_integration_workspace_free(workspace);
    result = RLabRRIntegrand(q, &params); // 这里直接返回r=r_0时候积分对应的值。

    return result;
}

void Operator::setup_HO_ERR(int lambda, double r0)
{
    if (jbasis.empty())
    {
        log_error_stop("Operator::setup_HO_ERR must init orbits first");
    }
    m_name = "E" + std::to_string(lambda) + "RR" + std::to_string(r0);
    rme_convention = WignerEckartConvention::Edmonds;
    m_rankJ = lambda;
    m_rankT = 0;
    m_parity = iphase(lambda);
    m_op0b = 0.0;

    HarmonicOscillator ho(jbasis.get_hbar_omega());
    // double b_lambda = std::pow(ho.characteristic_length(), lambda);
    double b_lambda = ho.characteristic_length();
    for (int a = 0; a < jbasis.orbit_number(); ++a)
    {
        const Orbit &oa = orbit(a);
        if (is_neutron(oa)) // 中子无电磁跃迁
            continue;
        for (int b = a; b < jbasis.orbit_number(); ++b)
        {
            if (!check_symmetry_1b(a, b))
                continue;
            const Orbit &ob = orbit(b);
            double rint = RLabRR(lambda, oa.n, oa.l, ob.n, ob.l, r0, b_lambda);
            double ele = iphase(ob.j / 2 + lambda) * std::sqrt((oa.j + 1) * (ob.j + 1) * (2 * lambda + 1) / (4 * pi)) *
                         wigner_3j(oa.j, ob.j, 2 * lambda, 1, -1, 0) * rint;

            // // the phase here are from transfer the reduced matrix element from the Edmonds 约定 to Kuo 约定
            // double phase = iphase((oa.j - ob.j) / 2 + lambda) / std::sqrt(2 * lambda + 1);
            // ele = ele * phase;
            m_op1b(a, b) = ele;
            m_op1b(b, a) = iphase((oa.j - ob.j) / 2) * ele;
        }
    }
}



void Operator::setup_HO_RR(double r0)
{
    int lambda = 0;
    if (jbasis.empty())
    {
        log_error_stop("Operator::setup_HO_RR must init orbits first");
    }
    m_name =  "RR" + std::to_string(r0);
    rme_convention = WignerEckartConvention::Edmonds;
    m_rankJ = lambda;
    m_rankT = 0;
    m_parity = iphase(lambda);
    m_op0b = 0.0;

    HarmonicOscillator ho(jbasis.get_hbar_omega());
    // double b_lambda = std::pow(ho.characteristic_length(), lambda);
    double b_lambda = ho.characteristic_length();
    for (int a = 0; a < jbasis.orbit_number(); ++a)
    {
        const Orbit &oa = orbit(a);
        for (int b = a; b < jbasis.orbit_number(); ++b)
        {
            if (!check_symmetry_1b(a, b))
                continue;
            const Orbit &ob = orbit(b);
            double rint = RLabRR(lambda, oa.n, oa.l, ob.n, ob.l, r0, b_lambda);
            double ele = iphase(ob.j / 2 + lambda) * std::sqrt((oa.j + 1) * (ob.j + 1) * (2 * lambda + 1) / (4 * pi)) *
                         wigner_3j(oa.j, ob.j, 2 * lambda, 1, -1, 0) * rint;

            // // the phase here are from transfer the reduced matrix element from the Edmonds 约定 to Kuo 约定
            // double phase = iphase((oa.j - ob.j) / 2 + lambda) / std::sqrt(2 * lambda + 1);
            // ele = ele * phase;
            m_op1b(a, b) = ele;
            m_op1b(b, a) = iphase((oa.j - ob.j) / 2) * ele;
        }
    }
}

#define HBARC 197.3269718 // hc in MeV * fm
#define M_NUCLEON 938.9185 // average nucleon mass in MeV

double HO_Radial_psi(int n, int l, double hw, double r)
{
   double b = sqrt( (HBARC*HBARC) / (hw * M_NUCLEON) );
   double x = r/b;
   double Norm = 2*sqrt( gsl_sf_fact(n) * pow(2,n+l) / M_SQRTPI / gsl_sf_doublefact(2*n+2*l+1) / pow(b,3.0) );
   double L = gsl_sf_laguerre_n(n,l+0.5,x*x);
   double psi = Norm * pow(x,l) * exp(-x*x*0.5) * L;
   return psi;
}

void Operator::setup_HO_RN(double r0)
{
    int lambda = 0;
    if (jbasis.empty())
    {
        log_error_stop("Operator::setup_HO_RN must init orbits first");
    }
    m_name =  "RR" + std::to_string(r0);
    rme_convention = WignerEckartConvention::Edmonds;
    m_rankJ = lambda;
    m_rankT = 0;
    m_parity = iphase(lambda);
    m_op0b = 0.0;
    double fourpi = (4 * pi);

    HarmonicOscillator ho(jbasis.get_hbar_omega());
    // double b_lambda = std::pow(ho.characteristic_length(), lambda);
    double b_lambda = ho.characteristic_length();
    for (int a = 0; a < jbasis.orbit_number(); ++a)
    {
        const Orbit &oa = orbit(a);
        for (int b = a; b < jbasis.orbit_number(); ++b)
        {
            if (!check_symmetry_1b(a, b))
                continue;
            const Orbit &ob = orbit(b);
            double rint = HO_Radial_psi(oa.n, oa.l, jbasis.get_hbar_omega(), r0) * HO_Radial_psi(ob.n, ob.l, jbasis.get_hbar_omega(), r0)/fourpi;
            // double rint = RLabRR(lambda, oa.n, oa.l, ob.n, ob.l, r0, b_lambda)/fourpi;//见Nicolas code 4pi是球体积数
            // double ele = iphase(ob.j / 2 + lambda) * std::sqrt((oa.j + 1) * (ob.j + 1) * (2 * lambda + 1) / (4 * pi)) *
                        //  wigner_3j(oa.j, ob.j, 2 * lambda, 1, -1, 0) * rint;
            // std::cout << ele/rint << std::endl; 
            // // the phase here are from transfer the reduced matrix element from the Edmonds 约定 to Kuo 约定
            // double phase = iphase((oa.j - ob.j) / 2 + lambda) / std::sqrt(2 * lambda + 1);
            // ele = ele * phase;
            m_op1b(a, b) = rint;
            m_op1b(b, a) = iphase((oa.j - ob.j) / 2) * rint;
        }
    }
}


  /// Returns a reduced magnetic multipole operator with units \f$ \mu_{N}\f$ fm\f$ ^{\lambda-1} \f$
void Operator::setup_HO_Ml(int lambda)
{
    if (jbasis.empty())
        log_error_stop("Operator::setup_HO_Ml must init orbits first");
    m_name = "M" + std::to_string(lambda);
    rme_convention = WignerEckartConvention::Edmonds;
    m_rankJ = lambda;
    m_rankT = 0;
    m_parity = iphase(lambda + 1);
    m_op0b = 0.0;

    HarmonicOscillator ho(jbasis.get_hbar_omega());
    double b_lambda = std::pow(ho.characteristic_length(), lambda);
    for (int a = 0; a < jbasis.orbit_number(); ++a)
    {
        const Orbit &oa = orbit(a);
        double gl = is_proton(oa) ? 1.0 : 0.0;
        double gs = is_proton(oa) ? 5.586 : -3.826;
        for (int b = a; b < jbasis.orbit_number(); ++b)
        {
            if (!check_symmetry_1b(a, b))
                continue;
            const Orbit &ob = orbit(b);
            // if (is_neutron(oa) && is_neutron(ob))
            //     log_info(a,b,"neutron in M1");
            double rint = b_lambda * ho.fast_radial_integral(oa.n, oa.l, ob.n, ob.l, lambda - 1);
            double kappa =
                0.5 * (iphase(oa.l + (oa.j + 1) / 2) * (oa.j + 1) + iphase(ob.l + (ob.j + 1) / 2) * (ob.j + 1));
            double ele = iphase(ob.j / 2 + lambda) * std::sqrt((oa.j + 1) * (ob.j + 1) * (2 * lambda + 1) / (4 * pi)) *
                         wigner_3j(oa.j, ob.j, 2 * lambda, 1, -1, 0) * (lambda - kappa) *
                         (gl * (1 + kappa / (lambda + 1.)) - 0.5 * gs) * rint;
            m_op1b(a, b) = ele;
            m_op1b(b, a) = iphase((oa.j - ob.j) / 2) * ele;
            // if (is_neutron(oa) && is_neutron(ob)){
            //     log_info(a,b,"neutron in M1");
            //     log_info("rint",rint);
            //     log_info("kappa",kappa);
            //     log_info("gl",gl);
            //     log_info("gs",gs);
            //     log_info("ele",ele);}
        }
    }
}

void Operator::setup_HO_Fermi()
{
    if (jbasis.empty())
        log_error_stop("Operator::setup_HO_Fermi must init orbits first");
    m_name = "FM";
    rme_convention = WignerEckartConvention::Edmonds;
    m_rankT = 1;
    m_rankJ = 0;
    m_parity = 1;
    m_op0b = 0.0;

    for (int a = 0; a < jbasis.orbit_number(); ++a)
    {
        const Orbit &oa = orbit(a);
        for (int b = 0; b < jbasis.orbit_number(); ++b)
        {
            const Orbit &ob = orbit(b);
            double ele = 0;
            if (oa.n == ob.n && oa.l == ob.l && oa.j == ob.j && oa.tz != ob.tz)
                ele = sqrt(oa.j + 1.);
            else
                ele = 0;
            m_op1b(a, b) = ele;
        }
    }
}

void Operator::setup_HO_GamowTeller()
{
    if (jbasis.empty())
        log_error_stop("Operator::setup_HO_GamowTeller must init orbits first");
    m_name = "GT";
    rme_convention = WignerEckartConvention::Edmonds;
    m_rankT = 1;
    m_rankJ = 1;
    m_parity = 1;
    m_op0b = 0.0;
    HarmonicOscillator ho(jbasis.get_hbar_omega());

    for (int a = 0; a < jbasis.orbit_number(); ++a)
    {
        const Orbit &oa = orbit(a);
        for (int b = 0; b < jbasis.orbit_number(); ++b)
        {
            const Orbit &ob = orbit(b);
            double ele = 0;
            if (oa.n == ob.n && oa.l == ob.l && oa.tz != ob.tz)
                ele = iphase(oa.l + (oa.j + 3) / 2) * sqrt((oa.j + 1.) * (ob.j + 1.)) * sqrt(6.) *
                      wigner_6j(1, 1, 2, ob.j, oa.j, oa.l * 2);
            else
                ele = 0;
            m_op1b(a, b) = ele;
        }
    }
}

void Operator::load_GHF(const std::string &fname, const std::string &op_name)
{
    if (jbasis.empty())
    {
        log_error_stop("Operator::load_GHF must init orbits first");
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
    m_op0b = 0;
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
                     orbit_tz_name(orbit(c)), ", v = ", vr);
        }
        else
        {
            m_op1b(a, c) = vr;
        }
    }
    fp.close();
}

void Operator::load_IMSRG(const std::string &op1b, const std::string &op2b)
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
        log_warn("Operator name is: ", m_name, ", but (rankJ, rankT, parity) = (", m_rankJ, ", ", m_rankT, ", ",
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

void Operator::save_IMSRG(const std::string &op1b, const std::string &op2b) const
{
    std::FILE *fp = std::fopen(op1b.c_str(), "w");
    if (fp == nullptr)
    {
        log_error_stop("failed to open file: ", op1b);
    }
    std::fprintf(fp, "!  One-body matrix elements for tensor operator: %s generated with MBPT@0.382\n", name().c_str());
    std::fprintf(fp, "!  Rank_J : %2d\n", rankJ());
    std::fprintf(fp, "!  Rank_T : %2d\n", rankT());
    std::fprintf(fp, "!  Parity : %+2d\n", parity());
    std::fprintf(fp, "!  Zero body term: %12.6g\n", m_op0b);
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
            std::fprintf(fp, "%4d %4d %16.9f\n", a + 1, c + 1, m_op1b(a, c));
        }
    }
    std::fclose(fp);
    if (has_twobody())
    {
        log_warn("save_IMSRG for two-body is not implemented");
    }
}

void Operator::save_IMSRG_bare(const std::string &op1b, const std::string &op2b) const
{
    std::FILE *fp = std::fopen(op1b.c_str(), "w");
    if (fp == nullptr)
    {
        log_error_stop("failed to open file: ", op1b);
    }
    std::fprintf(fp, "!  One-body matrix elements for tensor operator: %s generated with MBPT@0.382\n", name().c_str());
    std::fprintf(fp, "!  Rank_J : %2d\n", rankJ());
    std::fprintf(fp, "!  Rank_T : %2d\n", rankT());
    std::fprintf(fp, "!  Parity : %+2d\n", parity());
    std::fprintf(fp, "!  Zero body term: %12.6g\n", m_op0b);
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
            const auto &oa = jbasis.orbit(a);
            const auto &oc = jbasis.orbit(c);
            const double phase = iphase((oc.j - oa.j) / 2 + 2) * std::sqrt(2 * 2 + 1);

            // std::fprintf(fp, "%4d %4d %16.9f\n", a + 1, c + 1, phase * m_op1b(a, c));
            std::fprintf(fp, "%4d %4d %16.9f\n", a + 1, c + 1, m_op1b(a, c));
        }
    }
    std::fclose(fp);
    if (has_twobody())
    {
        log_warn("save_IMSRG for two-body is not implemented");
    }
}

void Operator::load_snt(const std::string &fname)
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
        log_warn("Operator name is: ", m_name, ", but (rankJ, rankT, parity) = (", m_rankJ, ", ", m_rankT, ", ",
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

void Operator::save_snt(const std::string &fname) const
{
    std::FILE *fp = std::fopen(fname.c_str(), "w");
    if (fp == nullptr)
    {
        log_error_stop("failed to open file: ", fname);
    }
    std::fprintf(fp, "!  One-body matrix elements for tensor operator: %s generated with MBPT@0.382\n", name().c_str());
    std::fprintf(fp, "!  Rank_J : %2d\n", rankJ());
    std::fprintf(fp, "!  Rank_T : %2d\n", rankT());
    std::fprintf(fp, "!  Parity : %+2d\n", parity());
    std::fprintf(fp, "!  Zero body term: %12.6g\n", m_op0b);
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
            std::fprintf(fp, "%4d %4d %16.9f\n", a + 1, c + 1, m_op1b(a, c));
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
                                double v = m_op2b.find(tag)->second(ab_idx, cd_idx);
                                std::fprintf(fp, "%4d%4d%4d%4d %5d%5d %18.9f\n", a, b, c, d, Jab, Jcd, v);
                            }
                        }
                    }
                }
            }
        }
    }
}

void Operator::change_convention(WignerEckartConvention conv)
{
    if (this->rme_convention == conv)
        return;

    log_info("Current convention:", static_cast<int>(rme_convention));
    log_info("Target convention:", static_cast<int>(conv));
    std::function<double(int, int, int)> trans_phase = [](int, int, int) { return 1.0; };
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
    else
    {
        log_error_stop("unsupported convention change: ", static_cast<int>(rme_convention), " -> ",
                       static_cast<int>(conv));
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
    }

    if (!m_op2b.empty())
    {
        // change op2b, to be implemented
        log_warn("change convention for 2b is no implemented!");
    }
}

} // end namespace nucleus