#pragma once
#ifndef LIBNUCLEUS_HAMILTONIAN_READER_HPP
#define LIBNUCLEUS_HAMILTONIAN_READER_HPP

#include "HarmonicOscillator.hpp"
#include "basis.hpp"
#include "util.hpp"

namespace nucleus
{

struct InteractionReader
{
    struct V1bItem
    {
        int a, b;
        double v;
    };
    struct V2bItem
    {
        int a, b, c, d;
        int J;
        double v;
    };
    // for some interaction format, we need to calculate Trel
    virtual bool need_Trel() { return false; }
    virtual double zero_body() { return 0.; }
    // for most file format, it doesn't contains one-body terms
    virtual bool has_onebody() { return false; }
    virtual bool eof1b() { return true; };
    virtual V1bItem nextV1b() { return V1bItem{0, 0, 0.}; };
    virtual bool eof2b() = 0;
    virtual V2bItem nextV2b() = 0;
    virtual JBasisSet get_basis() = 0;
    virtual Isotope get_core() { return Isotope(0, 0); };
};

class GHFReader : public InteractionReader
{
  public:
    GHFReader(const std::string &spfile, const std::string &intfile);

    bool eof2b() override { return fp_int.eof(); }
    V2bItem nextV2b() override
    {
        V2bItem item;
        int a, b, c, d;
        int tz, parity, J;
        fp_int >> tz >> parity >> J >> a >> b >> c >> d >> item.v;
        item.a = a - 1;
        item.b = b - 1;
        item.c = c - 1;
        item.d = d - 1;
        item.J = J / 2;
        fp_int.ignore(1024, '\n');
        return item;
    }
    JBasisSet get_basis() override { return JBasisSet(j_orbits); }

  private:
    std::vector<Orbit> j_orbits;
    std::ifstream fp_int;
};

// kshell snt file reader
class KshellSntReader : public InteractionReader
{
  public:
    // 有的 kshell .snt 文件是质量依赖的，给定价空间核子数以正确读取
    KshellSntReader(const std::string &fname, int valence_mass, double hbar_omega = 0.0);

    bool has_onebody() override { return has_off_diag_1b; }
    bool eof1b() override { return h1b_iter == h1b.cend(); }
    V1bItem nextV1b() override
    {
        V1bItem item = *h1b_iter;
        ++h1b_iter;
        return item;
    }

    bool eof2b() override { return tbme_idx == tbme_number; }
    V2bItem nextV2b() override
    {
        V2bItem item;
        int a, b, c, d;
        fp >> a >> b >> c >> d >> item.J >> item.v;
        item.a = a - 1;
        item.b = b - 1;
        item.c = c - 1;
        item.d = d - 1;
        item.v = item.v * mass_scale;
        ++tbme_idx;
        return item;
    }
    Isotope get_core() override { return core; }
    JBasisSet get_basis() override { return JBasisSet(j_orbits, hbar_omega); }

  private:
    bool has_off_diag_1b = false;
    std::ifstream fp;
    std::vector<InteractionReader::V1bItem> h1b;
    std::vector<InteractionReader::V1bItem>::const_iterator h1b_iter;
    std::vector<Orbit> j_orbits;
    int tbme_idx;
    int tbme_number;
    double hbar_omega;
    Isotope core;
    double mass_scale;
};

class OsloReader : public InteractionReader
{
  public:
    // 同 OsloReader，但是单体的归单体，两体的归两体
    OsloReader(const std::string &sp_file, const std::string &int_file, int A, double beta);

    double zero_body() override { return -1.5 * beta * hbar_omega; }

    bool has_onebody() override { return true; }
    bool eof1b() override { return h1b_iter == h1b.cend(); }
    V1bItem nextV1b() override
    {
        V1bItem item = *h1b_iter;
        ++h1b_iter;
        return item;
    }

    bool eof2b() override { return pos == tbme_number; }
    V2bItem nextV2b() override
    {
        V2bItem item;
        int a, b, c, d, j, parity, tz;
        double e, h_com, rirj, pipj;
        fp_int >> tz >> parity >> j >> a >> b >> c >> d >> e >> h_com >> rirj >> pipj;
        item.a = a - 1;
        item.b = b - 1;
        item.c = c - 1;
        item.d = d - 1;
        item.J = j / 2;
        item.v = e + hbar_omega / A * (beta * h_com - pipj);
        ++pos;
        return item;
    }
    JBasisSet get_basis() override { return basis; }

  private:
    std::ifstream fp_int;
    JBasisSet basis;
    double A;
    double beta;
    double hbar_omega;
    int pos;
    int tbme_number;

    std::vector<InteractionReader::V1bItem> h1b;
    std::vector<InteractionReader::V1bItem>::const_iterator h1b_iter;
    HarmonicOscillator ho;
};

class BareOsloReader : public InteractionReader
{
  public:
    // 只读两体文件，单体项由 `HarmonicOscillator` 计算
    BareOsloReader(double hw, int Emax, const std::string &int_file);
    bool need_Trel() override { return true; }
    bool eof2b() override { return pos == tbme_number; }
    V2bItem nextV2b() override
    {
        V2bItem item;
        int a, b, c, d, j, parity, tz;
        double e, h_com, rirj, pipj;
        fp_int >> tz >> parity >> j >> a >> b >> c >> d >> e >> h_com >> rirj >> pipj;
        item.a = a - 1;
        item.b = b - 1;
        item.c = c - 1;
        item.d = d - 1;
        item.J = j / 2;
        item.v = e;
        ++pos;
        return item;
    }
    JBasisSet get_basis() override { return basis; }

  private:
    std::ifstream fp_int;
    JBasisSet basis;
    HarmonicOscillator ho;
    double hbar_omega;
    int pos;
    int tbme_number;
};

// 二进制打包的Oslo文件格式
class OsloPack
{
  public:
    struct Item
    {
        unsigned int J : 8;
        unsigned int a : 12;
        unsigned int b : 12;
        unsigned int c : 12;
        unsigned int d : 12;
        unsigned int dummy : 8;
        float v;
        float hcom;
        float rirj;
        float pipj;
    };
    // pack txt format Oslo file into binary
    static void make_pack(double hw, int Nmax, const std::string &txtfname, const std::string &binfname);

    // 读取打包的 Oslo 文件，结果同 `OsloReader`
    class Reader : public InteractionReader
    {
      public:
        Reader(const std::string &int_file, int A, double beta);
        double zero_body() override { return -1.5 * beta * hbar_omega; }
        bool has_onebody() override { return true; }
        bool eof1b() override { return h1b_iter == h1b.cend(); }
        V1bItem nextV1b() override
        {
            V1bItem item = *h1b_iter;
            ++h1b_iter;
            return item;
        }

        bool eof2b() override { return pos == tbme_number; }
        V2bItem nextV2b() override
        {
            V2bItem item;
            Item oslo_item;
            fp_int.read(reinterpret_cast<char *>(&oslo_item), sizeof(Item));
            item.a = oslo_item.a;
            item.b = oslo_item.b;
            item.c = oslo_item.c;
            item.d = oslo_item.d;
            item.J = oslo_item.J;
            double v = oslo_item.v;
            double hcom = oslo_item.hcom;
            double pipj = oslo_item.pipj;
            item.v = v + hbar_omega / A * (beta * hcom - pipj);
            ++pos;
            return item;
        }
        JBasisSet get_basis() override { return basis; }

      private:
        std::ifstream fp_int;
        JBasisSet basis;
        double A;
        double beta;
        double hbar_omega;
        int pos;
        int tbme_number;

        std::vector<InteractionReader::V1bItem> h1b;
        std::vector<InteractionReader::V1bItem>::const_iterator h1b_iter;
    };
};

struct CplxInteractionReader
{
    struct V1bItem
    {
        int a, b;
        double vr, vi;
    };
    struct V2bItem
    {
        int a, b, c, d;
        int J;
        double vr, vi;
    };
    virtual double zero_body() { return 0.; }
    // for most file format, it doesn't contains one-body terms
    virtual bool has_onebody() { return false; }
    virtual bool eof1b() { return true; };
    virtual V1bItem nextV1b() { return V1bItem{0, 0, 0.}; };
    virtual bool eof2b() = 0;
    virtual V2bItem nextV2b() = 0;
    virtual JBasisSet get_basis() = 0;
    virtual Isotope get_core() { return Isotope(0, 0); };
};

class CplxGHFReader : public CplxInteractionReader
{
  public:
    CplxGHFReader(const std::string &spfile, const std::string &intfile);

    bool eof2b() override { return fp_int.eof(); }
    V2bItem nextV2b() override
    {
        V2bItem item;
        int a, b, c, d;
        int tz, parity, J;
        fp_int >> tz >> parity >> J >> a >> b >> c >> d >> item.vr >> item.vi;
        item.a = a - 1;
        item.b = b - 1;
        item.c = c - 1;
        item.d = d - 1;
        item.J = J / 2;
        fp_int.ignore(1024, '\n');
        return item;
    }
    JBasisSet get_basis() override { return JBasisSet(j_orbits); }

  private:
    std::vector<Orbit> j_orbits;
    std::ifstream fp_int;
};

// Fortran code's output file
class FgmbptReader : public CplxInteractionReader
{
  public:
    FgmbptReader(const std::string &sp_file, const std::string &int_file);
    bool has_onebody() override { return true; }
    bool eof1b() override { return pos_1b == num_1b; }
    V1bItem nextV1b() override
    {
        V1bItem item;
        int a, b;
        fp_sp >> a >> b >> item.vr >> item.vi;
        item.a = a - 1;
        item.b = b - 1;
        ++pos_1b;
        return item;
    }
    bool eof2b() override { return pos_2b == num_2b; }
    V2bItem nextV2b() override
    {
        V2bItem item;
        int a, b, c, d;
        int J;
        fp_int >> a >> b >> c >> d >> J >> item.vr >> item.vi;
        item.a = a - 1;
        item.b = b - 1;
        item.c = c - 1;
        item.d = d - 1;
        item.J = J;
        ++pos_2b;
        return item;
    }
    JBasisSet get_basis() override { return basis; }

  private:
    JBasisSet basis;
    std::ifstream fp_sp;
    std::ifstream fp_int;
    int pos_1b, pos_2b;
    int num_1b, num_2b;
};

} // namespace nucleus

#endif // LIBNUCLEUS_HAMILTONIAN_READER_HPP