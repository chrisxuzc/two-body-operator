#include "me3j.hpp"
#include "NO2BME.hpp"
#include "ThreeBodyME.hpp"
#include "logger.hpp"
#include <boost/iostreams/copy.hpp>
#include <boost/iostreams/filter/gzip.hpp>
#include <boost/iostreams/filtering_stream.hpp>
#include <boost/iostreams/filtering_streambuf.hpp>
#include <filesystem>
#include <fstream>

using namespace std;
using namespace util;

#define LINESIZE 496

namespace me3j
{

class me3j_threebody::me3j_impl
{
public:
  me3j_impl(ModelSpace *ms, int E3max) : tbme(ms, E3max) {}
  ThreeBodyME tbme;
};

me3j_threebody::~me3j_threebody() { delete impl; }

me3j_threebody::me3j_threebody(int Emax, int E3max, double hbar_omega)
{
  ModelSpace *ms = new ModelSpace(Emax, "O16", "sd-shell");
  ms->SetHbarOmega(hbar_omega);
  ms->SetTargetMass(16);
  ms->SetE3max(E3max);
  impl = new me3j_impl(ms, E3max);
  impl->tbme.Allocate();
}

double me3j_threebody::GetME_pn(int Jab_in, int Jde_in, int J2, int i, int j, int k, int l, int m, int n) const
{
  return impl->tbme.GetME_pn(Jab_in, Jde_in, J2, i, j, k, l, m, n);
}

double me3j_threebody::GetME(int Jab_in, int Jde_in, int J2, int tab_in, int tde_in, int T2, int i, int j, int k, int l,
                             int m, int n) const
{
  return impl->tbme.GetME(Jab_in, Jde_in, J2, tab_in, tde_in, T2, i, j, k, l, m, n);
}

/// Read me3j format three-body matrix elements. Pass in E1max, E2max, E3max for the file, so that it can be properly
/// interpreted. The modelspace truncation doesn't need to coincide with the file truncation. For example, you could
/// have an emax=10 modelspace and read from an emax=14 file, and the matrix elements with emax>10 would be ignored.
template <class Stream>
void Read_Darmstadt_3body_from_stream(Stream &infile, ThreeBodyME &ThreeBody, int E1max, int E2max, int E3max)
{
  bool goodstate = true;
  if (!infile.good())
  {
    log_error_stop("Read_Darmstadt_3body_from_stream: input stream is not good. Exiting.");
  }
  ModelSpace *modelspace = ThreeBody.GetModelSpace();
  int e1max = modelspace->GetEmax();
  int e2max = modelspace->GetE2max(); // not used yet
  int e3max = modelspace->GetE3max();
  int lmax3 = modelspace->GetLmax3();
  log_info("Reading 3body file. emax limits for file: ", E1max, " ", E2max, " ", E3max, "  for modelspace: ", e1max,
           " ", e2max, " ", e3max);

  vector<int> orbits_remap(0);
  int lmax = E1max; // haven't yet implemented the lmax truncation for 3body. Should be easy.

  for (int e = 0; e <= min(E1max, e1max); ++e)
  {
    int lmin = e % 2;
    for (int l = lmin; l <= min(e, lmax); l += 2)
    {
      int n = (e - l) / 2;
      int twojMin = abs(2 * l - 1);
      int twojMax = 2 * l + 1;
      for (int twoj = twojMin; twoj <= twojMax; twoj += 2)
      {
        orbits_remap.push_back(modelspace->GetOrbitIndex(n, l, twoj, -1));
      }
    }
  }
  int nljmax = orbits_remap.size();

  // skip the first line
  char line[LINESIZE];
  infile.getline(line, LINESIZE);

  // begin giant nested loops
  size_t nread = 0;
  size_t nkept = 0;
  for (int nlj1 = 0; nlj1 < nljmax; ++nlj1)
  {
    int a = orbits_remap[nlj1];
    Orbit &oa = modelspace->GetOrbit(a);
    int ea = 2 * oa.n + oa.l;
    if (ea > E1max)
      break;
    if (ea > e1max)
      break;
    if (ea > e3max)
      break;

    for (int nlj2 = 0; nlj2 <= nlj1; ++nlj2)
    {
      int b = orbits_remap[nlj2];
      Orbit &ob = modelspace->GetOrbit(b);
      int eb = 2 * ob.n + ob.l;
      if ((ea + eb) > E2max)
        break;

      for (int nlj3 = 0; nlj3 <= nlj2; ++nlj3)
      {
        int c = orbits_remap[nlj3];
        Orbit &oc = modelspace->GetOrbit(c);
        int ec = 2 * oc.n + oc.l;
        if ((ea + eb + ec) > E3max)
          break;

        // Get J limits for bra <abc|
        int JabMax = (oa.j2 + ob.j2) / 2;
        int JabMin = abs(oa.j2 - ob.j2) / 2;

        int twoJCMindownbra;
        if (abs(oa.j2 - ob.j2) > oc.j2)
          twoJCMindownbra = abs(oa.j2 - ob.j2) - oc.j2;
        else if (oc.j2 < (oa.j2 + ob.j2))
          twoJCMindownbra = 1;
        else
          twoJCMindownbra = oc.j2 - oa.j2 - ob.j2;
        int twoJCMaxupbra = oa.j2 + ob.j2 + oc.j2;

        // now loop over possible ket orbits
        for (int nnlj1 = 0; nnlj1 <= nlj1; ++nnlj1)
        {
          int d = orbits_remap[nnlj1];
          Orbit &od = modelspace->GetOrbit(d);
          int ed = 2 * od.n + od.l;

          for (int nnlj2 = 0; nnlj2 <= ((nlj1 == nnlj1) ? nlj2 : nnlj1); ++nnlj2)
          {
            int e = orbits_remap[nnlj2];
            Orbit &oe = modelspace->GetOrbit(e);
            int ee = 2 * oe.n + oe.l;

            int nnlj3Max = (nlj1 == nnlj1 and nlj2 == nnlj2) ? nlj3 : nnlj2;
            for (int nnlj3 = 0; nnlj3 <= nnlj3Max; ++nnlj3)
            {
              int f = orbits_remap[nnlj3];
              Orbit &of = modelspace->GetOrbit(f);
              int ef = 2 * of.n + of.l;
              if ((ed + ee + ef) > E3max)
                break;
              // check parity
              if ((oa.l + ob.l + oc.l + od.l + oe.l + of.l) % 2 != 0)
                continue;

              // Get J limits for ket |def>
              int JJabMax = (od.j2 + oe.j2) / 2;
              int JJabMin = abs(od.j2 - oe.j2) / 2;

              int twoJCMindownket;
              if (abs(od.j2 - oe.j2) > of.j2)
                twoJCMindownket = abs(od.j2 - oe.j2) - of.j2;
              else if (of.j2 < (od.j2 + oe.j2))
                twoJCMindownket = 1;
              else
                twoJCMindownket = of.j2 - od.j2 - oe.j2;

              int twoJCMaxupket = od.j2 + oe.j2 + of.j2;

              int twoJCMindown = max(twoJCMindownbra, twoJCMindownket);
              int twoJCMaxup = min(twoJCMaxupbra, twoJCMaxupket);
              if (twoJCMindown > twoJCMaxup)
                continue;

              // inner loops
              for (int Jab = JabMin; Jab <= JabMax; Jab++)
              {
                for (int JJab = JJabMin; JJab <= JJabMax; JJab++)
                {
                  // summation bounds for twoJC
                  int twoJCMin = max(abs(2 * Jab - oc.j2), abs(2 * JJab - of.j2));
                  int twoJCMax = min(2 * Jab + oc.j2, 2 * JJab + of.j2);

                  // read all the ME for this range of J,T into block
                  if (twoJCMin > twoJCMax)
                    continue;
                  size_t blocksize = ((twoJCMax - twoJCMin) / 2 + 1) * 5;
                  //   cout << "constructing block of size " << blocksize << "  =5* ((" << twoJCMax << " - " << twoJCMin
                  //        << ")/2+1)" << endl;
                  vector<float> block(blocksize, 0);
                  for (size_t iblock = 0; iblock < blocksize; iblock++)
                    infile >> block[iblock];
                  nread += blocksize;
                  //   cout << "Done making block" << endl;

// parallelize in the J loop because they can't interfere with each other
#pragma omp parallel for schedule(dynamic, 1) num_threads(2)
                  for (int twoJC = twoJCMin; twoJC <= twoJCMax; twoJC += 2)
                  {
                    for (int tab = 0; tab <= 1; tab++) // the total isospin loop can be replaced by i+=5
                    {
                      for (int ttab = 0; ttab <= 1; ttab++)
                      {
                        // summation bounds
                        int twoTMin = 1; // twoTMin can just be used as 1
                        int twoTMax = min(2 * tab + 1, 2 * ttab + 1);

                        for (int twoT = twoTMin; twoT <= twoTMax; twoT += 2)
                        {
                          //   double V;
                          //   float V = 0;
                          //   infile >> V;
                          float V = block[5 * (twoJC - twoJCMin) / 2 + 2 * tab + ttab + (twoT - 1) / 2];
                          //                    ++nread;
                          bool autozero = false;
                          if (oa.l > lmax3 or ob.l > lmax3 or oc.l > lmax3 or od.l > lmax3 or oe.l > lmax3 or
                              of.l > lmax3)
                            V = 0;

                          //   if (a == 20 and b == 0 and c == 0 and d == 2 and e == 2 and f == 0)
                          //   {
                          //     cout << "Jab,JJab,J2 = " << Jab << "," << JJab << "," << twoJC
                          //          << "  tab,ttab,twoT = " << tab << "," << ttab << "," << twoT
                          //          << "  V = " << setprecision(7) << V << endl;
                          //   }

                          if (a == b and (tab + Jab) % 2 == 0)
                            autozero = true;
                          if (d == e and (ttab + JJab) % 2 == 0)
                            autozero = true;
                          if (a == b and a == c and twoT == 3 and oa.j2 < 3)
                            autozero = true;
                          if (d == e and d == f and twoT == 3 and od.j2 < 3)
                            autozero = true;

                          if (ea <= e1max and eb <= e1max and ec <= e1max and ed <= e1max and ee <= e1max and
                              ef <= e1max and (ea + eb + ec <= e3max) and (ed + ee + ef <= e3max))
                          {
#pragma omp atomic
                            ++nkept;
                          }

                          if (not autozero)
                          {
                            // double V0 = ThreeBody.GetME(Jab, JJab, twoJC, tab, ttab, twoT, a, b, c, d, e, f);
                            // V0 = ThreeBody.GetME(Jab, JJab, twoJC, tab, ttab, twoT, a, b, c, d, e, f);
                            if (ea <= e1max and eb <= e1max and ec <= e1max and ed <= e1max and ee <= e1max and
                                ef <= e1max and (ea + eb + ec <= e3max) and (ed + ee + ef <= e3max))
                            {
                              //   cout << a << " " << b << " " << c << " " << d << " " << e << " " << f << " " << Jab
                              //   << " "
                              //        << JJab << " " << twoJC << " " << tab << " " << ttab << " " << twoT << " " << V
                              //        << endl;
                              ThreeBody.SetME(Jab, JJab, twoJC, tab, ttab, twoT, a, b, c, d, e, f, V);
                            }
                          }

                          if (autozero)
                          {
                            if (abs(V) > 1e-6 and ea <= e1max and eb <= e1max and ec <= e1max)
                            {
                              log_warn("read_me3j: V should be zero, but is ", V);
                              goodstate = false;
                            }
                          }
                        } // twoT
                      }   // ttab
                    }     // tab
                  }       // twoJ
                  if (not goodstate or not infile.good())
                  {
                    log_error_stop("read_me3j: something wrong");
                  }
                } // JJab
              }   // Jab
            }
          }
        }
      }
    }
  }
  log_info("Read in ", nread, " float (", nread * sizeof(float) / 1024. / 1024. / 1024, " GB)");
  log_info("Stored ", nkept, " float (", nkept * sizeof(float) / 1024. / 1024. / 1024, " GB)");
}

void read_me3j_txt_impl(std::string fname, ThreeBodyME &threebody, int Emax, int E2max, int E3max)
{
  std::ifstream infile(fname);
  if (!infile.good())
  {
    log_error_stop("Failed to open file: ", fname);
  }
  Read_Darmstadt_3body_from_stream(infile, threebody, Emax, E2max, E3max);
}

void read_me3j_gzip_impl(std::string fname, ThreeBodyME &threebody, int Emax, int E2max, int E3max)
{
  std::ifstream infile(fname, ios_base::in | ios_base::binary);
  if (!infile.good())
  {
    log_error_stop("Failed to open file: ", fname);
  }
  boost::iostreams::filtering_istream zipstream;
  zipstream.push(boost::iostreams::gzip_decompressor());
  zipstream.push(infile);
  Read_Darmstadt_3body_from_stream(zipstream, threebody, Emax, E2max, E3max);
}

void read_me3j_txt(std::string fname, me3j_threebody &threebody, int Emax, int E2max, int E3max)
{
  read_me3j_txt_impl(fname, threebody.impl->tbme, Emax, E2max, E3max);
}

void read_me3j_gzip(std::string fname, me3j_threebody &threebody, int Emax, int E2max, int E3max)
{
  read_me3j_gzip_impl(fname, threebody.impl->tbme, Emax, E2max, E3max);
}

me3j_threebody read_me3j(std::string fname, int Emax, int E3max, double hbar_omega)
{
  me3j_threebody threebody(Emax, E3max, hbar_omega);
  auto ext = std::filesystem::path(fname).extension();
  if (ext == ".me3j")
  {
    read_me3j_txt(fname, threebody, Emax, 2 * Emax, E3max);
  }
  else if (ext == ".gz")
  {
    read_me3j_gzip(fname, threebody, Emax, 2 * Emax, E3max);
  }
  else
  {
    log_warn("Assuming ", fname, " is a me3j txt file");
    read_me3j_txt(fname, threebody, Emax, 2 * Emax, E3max);
  }
  return threebody;
}

class me3j_no2b::no2b_impl
{
public:
  no2b_impl(ModelSpace *ms, int E3max) : no2bme(ms, E3max) {}
  NO2BME no2bme;
};

me3j_no2b::~me3j_no2b() { delete impl; }

me3j_no2b::me3j_no2b(int Emax, int E3max, double hbar_omega)
{
  ModelSpace *ms = new ModelSpace(Emax, "O16", "sd-shell");
  ms->SetHbarOmega(hbar_omega);
  ms->SetTargetMass(16);
  ms->SetE3max(E3max);
  impl = new no2b_impl(ms, E3max);
  impl->no2bme.Allocate();
}

double me3j_no2b::GetME_pn(int J, int i, int j, int k, int l, int m, int n) const
{
  return impl->no2bme.GetME_pn(J, i, j, k, l, m, n);
}

double me3j_no2b::GetME(int J, int tab, int tde, int T2, int a, int b, int c, int d, int e, int f) const
{
  return impl->no2bme.GetME(J, tab, tde, T2, a, b, c, d, e, f);
}

/// Read me3j format NO2B three-body matrix elements. Pass in E1max, E2max, E3max for the file, so that it can be
/// properly interpreted. The modelspace truncation doesn't need to coincide with the file truncation. For example, you
/// could have an emax=10 modelspace and read from an emax=14 file, and the matrix elements with emax>10 would be
/// ignored.
template <class Stream>
void Read_NO2B_Darmstadt_3body_from_stream(Stream &infile, NO2BME &no2b, int E1max, int E2max, int E3max)
{
  if (!infile.good())
  {
    log_error_stop("Read_NO2B_Darmstadt_3body_from_stream: input stream is not good. Exiting.");
  }
  bool goodstate = true;
  ModelSpace *modelspace = no2b.GetModelSpace();
  int e1max = modelspace->GetEmax();
  int e2max = modelspace->GetE2max(); // not used yet
  int e3max = modelspace->GetE3max();
  int lmax3 = E1max;
  log_info("Reading 3body file. emax limits for file: ", E1max, " ", E2max, " ", E3max, "  for modelspace: ", e1max,
           " ", e2max, " ", e3max);
  vector<int> orbits_remap(0);
  int lmax = E1max; // haven't yet implemented the lmax truncation for 3body. Should be easy.
  for (int e = 0; e <= E1max; ++e)
  {
    int lmin = e % 2;
    for (int l = lmin; l <= e; l += 2)
    {
      int n = (e - l) / 2;
      int twojMin = abs(2 * l - 1);
      int twojMax = 2 * l + 1;
      for (int twoj = twojMin; twoj <= twojMax; twoj += 2)
      {
        orbits_remap.push_back(modelspace->GetOrbitIndex(n, l, twoj, -1));
      }
    }
  }
  int nljmax = orbits_remap.size();

  vector<Orbit> forb;
  forb.resize((E1max + 1) * (E1max + 2));
  for (int N = 0; N <= E1max; ++N)
  {
    for (int l = N; l >= 0; l -= 2)
    {
      int n = (N - l) / 2;
      for (int j2 = 2 * l + 1; j2 >= 2 * l - 1 and j2 > 0; j2 -= 2)
      {
        for (int tz2 : {-1, 1})
        {
          int indx = (2 * n + l) * (2 * n + l + 3) + 1 - j2 + (tz2 + 1) / 2;
          forb[indx] = Orbit(n, l, j2, tz2, 0.0, 0, indx);
        }
      }
    }
  }

  // skip the first line
  char line[LINESIZE];
  infile.getline(line, LINESIZE);

  unsigned long int nread = 0;
  unsigned long int nkept = 0;
  size_t size_orb = modelspace->Orbits.size();
  for (int nlj1 = 0; nlj1 < nljmax; ++nlj1)
  {
    int a = orbits_remap[nlj1];
    Orbit &oa = forb[a];
    int ea = 2 * oa.n + oa.l;
    if (ea > E1max)
      break;
    if (ea > e1max)
      break;
    if (ea > e3max)
      break;

    for (int nlj2 = 0; nlj2 <= nlj1; ++nlj2)
    {
      int b = orbits_remap[nlj2];
      Orbit &ob = forb[b];
      int eb = 2 * ob.n + ob.l;
      if ((ea + eb) > E2max)
        break;

      int JabMax = (oa.j2 + ob.j2) / 2;
      int JabMin = abs(oa.j2 - ob.j2) / 2;

      for (int nlj3 = 0; nlj3 < nljmax; ++nlj3)
      {
        int c = orbits_remap[nlj3];
        Orbit &oc = forb[c];
        int ec = 2 * oc.n + oc.l;
        if ((ea + eb + ec) > E3max)
          break;

        // now loop over possible ket orbits
        for (int nnlj1 = 0; nnlj1 <= nlj1; ++nnlj1)
        {
          int d = orbits_remap[nnlj1];
          Orbit &od = forb[d];
          int ed = 2 * od.n + od.l;
          if (ed > E1max or ed > e1max or ed > e3max)
            break;
          for (int nnlj2 = 0; nnlj2 <= nnlj1; ++nnlj2)
          {
            int e = orbits_remap[nnlj2];
            Orbit &oe = forb[e];
            int ee = 2 * oe.n + oe.l;
            // if ( (ed+ee)>E2max or (ed+ee)>e2max or (ed+ee)>e3max) break;
            if ((ed + ee) > E2max)
              break;
            // Get J limits for |de>
            int JdeMax = (od.j2 + oe.j2) / 2;
            int JdeMin = abs(od.j2 - oe.j2) / 2;

            int J12_max = min(JabMax, JdeMax);
            int J12_min = max(JabMin, JdeMin);

            for (int nnlj3 = 0; nnlj3 < nljmax; ++nnlj3)
            {
              int f = orbits_remap[nnlj3];
              Orbit &of = forb[f];
              int ef = 2 * of.n + of.l;
              // if ( (ed+ee+ef)>E3max or (ed+ee+ef)>e3max ) break;
              if ((ed + ee + ef) > E3max)
                break;
              // check parity
              if (((oa.l + ob.l + oc.l + od.l + oe.l + of.l) % 2 != 0) or oc.l != of.l or oc.j2 != of.j2)
                continue;

              // inner loops
              for (int J12 = J12_min; J12 <= J12_max; J12++)
              {
                vector<NO2BME_type> block(5, 0.0);
                for (int iblock = 0; iblock < 5; iblock++)
                  infile >> block[iblock];

                nread += 5;
                // if (ea>e1max and eb>e1max and ec>e1max and ed>e1max and ee>e1max and ef>e1max
                //           and (ea+eb+ec>e3max) and (ed+ee+ef>e3max) and (ea+ec)>e2max and (eb+ec)>e2max
                //           and (ed+ef)>e2max and (ee+ef)>e2max ) continue;
                for (int tab = 0; tab <= 1; tab++) // the total isospin loop can be replaced by i+=5
                {
                  for (int tde = 0; tde <= 1; tde++)
                  {
                    // summation bounds
                    // int twoTMin = 1;
                    const int twoTMax = min(2 * tab + 1, 2 * tde + 1);
                    // twoTMin can just be used as 1, twoT means T2_123 and T2_abc=T2_def
                    for (int twoT = 1; twoT <= twoTMax; twoT += 2)
                    {
                      NO2BME_type V = block[2 * tab + tde + (twoT - 1) / 2];

                      bool autozero = false;
                      if (oa.l > lmax3 or ob.l > lmax3 or oc.l > lmax3 or od.l > lmax3 or oe.l > lmax3 or of.l > lmax3)
                        V = 0;
                      // cout<<nlj1+1<<" "<<nlj2+1<<" "<<nlj3+1<<" "<<tab<<" "<<nnlj1+1<<" "<<nnlj2+1<<" "<<nnlj3+1<<"
                      // "<<tde<<" "<<J12<<" "<<twoT<<endl;

                      if ((a == b and (tab + J12) % 2 == 0) or (d == e and (tde + J12) % 2 == 0) or
                          (a == b and a == c and twoT == 3 and oa.j2 < 3) or
                          (d == e and d == f and twoT == 3 and od.j2 < 3))
                        autozero = true;

                      if (ea <= e1max and eb <= e1max and ec <= e1max and ed <= e1max and ee <= e1max and
                          ef <= e1max and (ea + eb + ec <= e3max) and (ed + ee + ef <= e3max) and (ea + ec) <= e2max and
                          (eb + ec) <= e2max and (ed + ef) <= e2max and (ee + ef) <= e2max)
                      {
                        if (not autozero)
                        {
                          no2b.SetME(J12, tab, tde, twoT, a, b, c, d, e, f, V);
                          ++nkept;
                        }
                      }

                      if (autozero and (abs(V) > 1e-6 and ea <= e1max and eb <= e1max and ec <= e1max) and
                          (ea + ec) <= e2max and (eb + ec) <= e2max)
                      {
                        log_warn("read_me3j_no2b: V should be zero, but is ", V);
                        goodstate = false;
                      }
                    } // twoT
                  }   // tde
                }     // tab
                if (not goodstate or not infile.good())
                {
                  log_error_stop("read_me3j_no2b: somthing wrong");
                }
              }
            } // f
          }   // e
        }     // d
      }       // c
    }         // b
  }           // a
  log_info("Read in ", nread, " float (", nread * sizeof(float) / 1024. / 1024. / 1024, " GB)");
  log_info("Stored ", nkept, " float (", nkept * sizeof(float) / 1024. / 1024. / 1024, " GB)");
}

void Read_Miyagi_NO2B_3body_txt(std::string fname, NO2BME &no2b, int E1max, int E2max, int E3max)
{
  std::ifstream infile(fname);
  if (!infile.good())
  {
    log_error_stop("Read_Miyagi_NO2B_3body_txt: failed to open file ", fname);
  }
  ModelSpace *modelspace = no2b.GetModelSpace();
  int e1max = modelspace->GetEmax();
  int e2max = modelspace->GetE2max(); // not used yet
  int e3max = modelspace->GetE3max();
  int lmax3 = modelspace->GetLmax3();
  log_info("Reading 3body file. emax limits for file: ", E1max, " ", E2max, " ", E3max, "  for modelspace: ", e1max,
           " ", e2max, " ", e3max);

  vector<int> orbits_remap;
  int lmax = E1max; // haven't yet implemented the lmax truncation for 3body. Should be easy.

  for (int e = 0; e <= min(E1max, e1max); ++e)
  {
    int lmin = e % 2;
    for (int l = lmin; l <= min(e, lmax); l += 2)
    {
      int n = (e - l) / 2;
      int twojMin = abs(2 * l - 1);
      int twojMax = 2 * l + 1;
      for (int twoj = twojMin; twoj <= twojMax; twoj += 2)
      {
        orbits_remap.push_back(modelspace->GetOrbitIndex(n, l, twoj, -1));
      }
    }
  }
  // int nljmax = orbits_remap.size();

  char line[LINESIZE];
  infile.getline(line, LINESIZE); // skip the first line

  int i1, i2, i3, t12, i4, i5, i6, t45, J, twoT123;
  // here J == J12 == J45, because we only need the 3-body matrix element with J12==J45 during normal ordering
  NO2BME_type V;
  while (infile >> i1 >> i2 >> i3 >> t12 >> i4 >> i5 >> i6 >> t45 >> J >> twoT123 >> V)
  {
    if (abs(V) < 1e-5)
      continue;
    int a, b, c, d, e, f;
    a = orbits_remap[i1 - 1];
    b = orbits_remap[i2 - 1];
    c = orbits_remap[i3 - 1];
    d = orbits_remap[i4 - 1];
    e = orbits_remap[i5 - 1];
    f = orbits_remap[i6 - 1];
    Orbit &oa = modelspace->GetOrbit(a);
    Orbit &ob = modelspace->GetOrbit(b);
    Orbit &oc = modelspace->GetOrbit(c);
    Orbit &od = modelspace->GetOrbit(d);
    Orbit &oe = modelspace->GetOrbit(e);
    Orbit &of = modelspace->GetOrbit(f);
    int ea = 2 * oa.n + oa.l;
    int eb = 2 * ob.n + ob.l;
    int ec = 2 * oc.n + oc.l;
    if (ea > e1max or (ea + eb) > e2max or (ea + eb + ec) > e3max)
      continue;
    int ed = 2 * od.n + od.l;
    int ee = 2 * oe.n + oe.l;
    int ef = 2 * of.n + of.l;
    if (ed > e1max or (ed + ee) > e2max or (ed + ee + ef) > e3max)
      continue;
    if (oa.l > lmax3 or ob.l > lmax3 or oc.l > lmax3 or od.l > lmax3 or oe.l > lmax3 or of.l > lmax3)
      continue;

    bool autozero = false;

    if ((a == b and (t12 + J) % 2 == 0) or (d == e and (t45 + J) % 2 == 0) or
        (a == b and a == c and twoT123 == 3 and oa.j2 < 3) or (d == e and d == f and twoT123 == 3 and od.j2 < 3))
      autozero = true;

    if (autozero and abs(V) > 1e-6 and ea <= e1max and eb <= e1max and ec <= e1max)
    {
      log_error_stop("Read_Miyagi_NO2B_3body_txt: V should be zero, but is ", V);
    }
    no2b.SetME(J, t12, t45, twoT123, a, b, c, d, e, f, V);
  }
}

void read_me3j_no2b_txt_impl(std::string fname, NO2BME &no2bme, int Emax, int E2max, int E3max)
{
  std::ifstream infile(fname);
  if (!infile.good())
  {
    log_error_stop("Failed to open file: ", fname);
  }
  Read_NO2B_Darmstadt_3body_from_stream(infile, no2bme, Emax, E2max, E3max);
}

void read_me3j_no2b_gzip_impl(std::string fname, NO2BME &no2bme, int Emax, int E2max, int E3max)
{
  std::ifstream infile(fname, ios_base::in | ios_base::binary);
  if (!infile.good())
  {
    log_error_stop("Failed to open file: ", fname);
  }
  boost::iostreams::filtering_istream zipstream;
  zipstream.push(boost::iostreams::gzip_decompressor());
  zipstream.push(infile);
  Read_NO2B_Darmstadt_3body_from_stream(zipstream, no2bme, Emax, E2max, E3max);
}

void read_me3j_no2b_txt(std::string fname, me3j_no2b &no2b, int Emax, int E2max, int E3max)
{
  read_me3j_no2b_txt_impl(fname, no2b.impl->no2bme, Emax, E2max, E3max);
}

void read_me3j_no2b_gzip(std::string fname, me3j_no2b &no2b, int Emax, int E2max, int E3max)
{
  read_me3j_no2b_gzip_impl(fname, no2b.impl->no2bme, Emax, E2max, E3max);
}

void read_Miyagi_no2b_txt(std::string fname, me3j_no2b &no2b, int Emax, int E2max, int E3max)
{
  Read_Miyagi_NO2B_3body_txt(fname, no2b.impl->no2bme, Emax, E2max, E3max);
}

me3j_no2b read_no2b(std::string fname, int Emax, int E3max, double hbar_omega)
{
  me3j_no2b no2b(Emax, E3max, hbar_omega);
  auto ext = std::filesystem::path(fname).extension();
  if (ext == ".txt")
  {
    read_Miyagi_no2b_txt(fname, no2b, Emax, 2 * Emax, E3max);
  }
  else if (ext == ".me3j")
  {
    read_me3j_no2b_txt(fname, no2b, Emax, 2 * Emax, E3max);
  }
  else if (ext == ".gz")
  {
    read_me3j_no2b_gzip(fname, no2b, Emax, 2 * Emax, E3max);
  }
  else
  {
    log_warn("Assuming ", fname, " is a me3j-no2b txt file");
    read_me3j_no2b_txt(fname, no2b, Emax, 2 * Emax, E3max);
  }
  return no2b;
}

} // end namespace me3j