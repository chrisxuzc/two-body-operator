#include "NO2BME.hpp"
#include "AngMom.hpp"
#include "logger.hpp"

using util::log_info;

NO2BME::~NO2BME() {}
NO2BME::NO2BME() : modelspace(nullptr), E3max(0), total_dimension(0) {}
NO2BME::NO2BME(ModelSpace *ms) : modelspace(ms), E3max(ms->E3max), total_dimension(0) {}
NO2BME::NO2BME(ModelSpace *ms, int e3max) : modelspace(ms), E3max(e3max), total_dimension(0) {}

void NO2BME::Allocate()
{
  MatEl.clear();
  OrbitIndex.clear();
  E3max = modelspace->GetE3max();
  int norbits = modelspace->GetNumberOrbits();
  log_info("Begin AllocateNO2B() with E3max = ", E3max, " norbits = ", norbits);
  size_t nvectors = 0;
  size_t nindex = 0;
  int lmax = 500 * norbits; // maybe do something with this later...

  for (int a = 0; a < norbits; a += 2)
  {
    Orbit &oa = modelspace->GetOrbit(a);
    int ea = 2 * oa.n + oa.l;
    if (ea > E3max)
      break;
    vector<vector<vector<vector<vector<size_t>>>>> vecb;
    for (int b = 0; b <= a; b += 2)
    {
      if (oa.l > lmax)
        break;
      Orbit &ob = modelspace->GetOrbit(b);
      int eb = 2 * ob.n + ob.l;
      if ((ea + eb) > E3max)
        break;

      int Jab_min = abs(oa.j2 - ob.j2) / 2;
      int Jab_max = (oa.j2 + ob.j2) / 2;
      vector<vector<vector<vector<size_t>>>> vecc;
      for (int c = 0; c < norbits; c += 2)
      {
        if (ob.l > lmax)
          break;
        Orbit &oc = modelspace->GetOrbit(c);
        int ec = 2 * oc.n + oc.l;
        if ((ea + eb + ec) > E3max)
          break;
        vector<vector<vector<size_t>>> vecd;
        for (int d = 0; d <= a; d += 2)
        {
          if (oc.l > lmax)
            break;
          Orbit &od = modelspace->GetOrbit(d);
          int ed = 2 * od.n + od.l;
          vector<vector<size_t>> vece;
          for (int e = 0; e <= d; e += 2)
          {
            if (od.l > lmax)
              break;
            Orbit &oe = modelspace->GetOrbit(e);
            int ee = 2 * oe.n + oe.l;
            vector<size_t> vecf;
            int Jde_min = abs(od.j2 - oe.j2) / 2;
            int Jde_max = (od.j2 + oe.j2) / 2;
            for (int f = 0; f < norbits; f += 2)
            {
              if (oe.l > lmax)
                break;
              Orbit &of = modelspace->GetOrbit(f);

              int ef = 2 * of.n + of.l;
              if ((ed + ee + ef) > E3max)
                break;
              if ((oa.l + ob.l + oc.l + od.l + oe.l + of.l) % 2 > 0 or of.l > lmax or (of.j2 != oc.j2 or of.l != oc.l))
              {
                vecf.emplace_back(-1);
                ++nindex;
                continue;
              }
              vecf.emplace_back(total_dimension);

              int J12_max = min(Jab_max, Jde_max);
              int J12_min = max(Jab_min, Jde_min);
              for (int J12 = J12_min; J12 <= J12_max; ++J12)
              {
                total_dimension += 5;
              }
              ++nindex;

            } // f
            vece.emplace_back(vecf);
            ++nvectors;
          } // e
          vecd.emplace_back(vece);
          ++nvectors;
        } // d
        vecc.emplace_back(vecd);
        ++nvectors;
      } // c
      vecb.emplace_back(vecc);
      ++nvectors;
    } // b
    //   MatEl.emplace_back( vecb );
    OrbitIndex.emplace_back(vecb);
    ++nvectors;
  } // a
  MatEl.resize(total_dimension, 0.0);
  MatEl.shrink_to_fit();
  log_info("allocated ", total_dimension, " NO2B three body matrix elements ",
           total_dimension * sizeof(NO2BME_type) / 1024. / 1024., " MB");
  log_info("allocated ", nvectors, " vectors ", nvectors * sizeof(vector<size_t>) / 1024. / 1024., " MB");
  log_info("allocated ", nindex, " indices ", nindex * sizeof(size_t) / 1024. / 1024., " MB");
}

int NO2BME::SortOrbits(int a_in, int b_in, int c_in, int &a, int &b, int &c) const
{
  a_in -= a_in % 2;
  b_in -= b_in % 2;
  c_in -= c_in % 2;

  c = c_in;
  if (a_in < b_in)
  {
    a = b_in;
    b = a_in;
    return 4;
  }

  a = a_in;
  b = b_in;
  return 0;
}

//*******************************************************************
/// Coefficients for recoupling three body matrix elements
//*******************************************************************
double NO2BME::RecouplingCoefficient(int recoupling_case, double ja, double jb, int Jab) const
{
  switch (recoupling_case)
  {
    case 0: return 1;
    case 4: return modelspace->phase(ja + jb - Jab);
    default: return 0;
  }
}

pair<size_t, double> NO2BME::AccessME(int J12, int tab_in, int tde_in, int T2, int a_in, int b_in, int c_in, int d_in,
                                      int e_in, int f_in) const
{
  pair<size_t, double> elements;
  // Re-order so that a>=b, d>=e
  int a, b, c, d, e, f;
  int abc_recoupling_case = SortOrbits(a_in, b_in, c_in, a, b, c);
  int def_recoupling_case = SortOrbits(d_in, e_in, f_in, d, e, f);
  int tab = tab_in;
  int tde = tde_in;

  // if (d > a)
  if (d > a || (d == a && e > b))
  {
    swap(a, d);
    swap(b, e);
    swap(c, f);
    swap(tab, tde);
    swap(abc_recoupling_case, def_recoupling_case);
  }

  Orbit &oa = modelspace->GetOrbit(a);
  Orbit &ob = modelspace->GetOrbit(b);
  Orbit &oc = modelspace->GetOrbit(c);
  Orbit &od = modelspace->GetOrbit(d);
  Orbit &oe = modelspace->GetOrbit(e);
  Orbit &of = modelspace->GetOrbit(f);
  // if (of.j2!=oc.j2 or of.l!=oc.l) return elements;
  if (2 * (oa.n + ob.n + oc.n) + oa.l + ob.l + oc.l > E3max)
    return elements;
  if (2 * (od.n + oe.n + of.n) + od.l + oe.l + of.l > E3max)
    return elements;

  double ja = oa.j2 * 0.5;
  double jb = ob.j2 * 0.5;
  double jd = od.j2 * 0.5;
  double je = oe.j2 * 0.5;

  int J12_min = max(abs(ja - jb), abs(jd - je));
  int J_index = (J12 - J12_min) * 5;

  auto &indx = OrbitIndex.at(a / 2).at(b / 2).at(c / 2).at(d / 2).at(e / 2).at(f / 2);
  if (indx > MatEl.size())
    log_info("AAAAHHH indx = ", indx, "  but MatEl.size() = ", MatEl.size());

  double Cj_abc = RecouplingCoefficient(abc_recoupling_case, ja, jb, J12);
  // Pick up a -1 for odd permutations
  if (abc_recoupling_case > 2)
    Cj_abc *= -1;

  double Cj_def = RecouplingCoefficient(def_recoupling_case, jd, je, J12);
  // Pick up a -1 for odd permutations
  if (def_recoupling_case > 2)
    Cj_def *= -1;

  double Ct_abc = RecouplingCoefficient(abc_recoupling_case, 0.5, 0.5, tab);
  double Ct_def = RecouplingCoefficient(def_recoupling_case, 0.5, 0.5, tde);

  int Tindex = 2 * tab + tde + (T2 - 1) / 2;

  elements = make_pair(indx + J_index + Tindex, Cj_abc * Cj_def * Ct_abc * Ct_def);

  return elements;
}

// J=Jab=Jde
void NO2BME::SetME(int J, int tab, int tde, int T2, int a, int b, int c, int d, int e, int f, NO2BME_type V)
{
  auto elements = AccessME(J, tab, tde, T2, a, b, c, d, e, f);
  double me = 0;

  me += MatEl.at(elements.first) * elements.second;
  MatEl.at(elements.first) += (V - me) * elements.second;
}

// J=Jab=Jde
NO2BME_type NO2BME::GetME(int J, int tab, int tde, int T2, int a, int b, int c, int d, int e, int f) const
{
  auto elements = AccessME(J, tab, tde, T2, a, b, c, d, e, f);
  double me = MatEl.at(elements.first) * elements.second;
  return me;
}

// J=Jab=Jde
NO2BME_type NO2BME::GetME_pn(int J, int a, int b, int c, int d, int e, int f) const
{
  double tza = modelspace->GetOrbit(a).tz2 * 0.5;
  double tzb = modelspace->GetOrbit(b).tz2 * 0.5;
  double tzc = modelspace->GetOrbit(c).tz2 * 0.5;
  double tzd = modelspace->GetOrbit(d).tz2 * 0.5;
  double tze = modelspace->GetOrbit(e).tz2 * 0.5;
  double tzf = modelspace->GetOrbit(f).tz2 * 0.5;

  double Vpn = 0;
  // int Tmin = min( abs(tza+tzb+tzc), abs(tzd+tze+tzf) );
  for (int tab = abs(tza + tzb); tab <= 1; ++tab)
  {
    // CG calculates the Clebsch-Gordan coefficient
    double CG1 = AngMom::CG(0.5, tza, 0.5, tzb, tab, tza + tzb);
    for (int tde = abs(tzd + tze); tde <= 1; ++tde)
    {
      double CG2 = AngMom::CG(0.5, tzd, 0.5, tze, tde, tzd + tze);
      if (CG1 * CG2 == 0)
        continue;
      // for (int T=1; T<=3; T+=2)
      for (int T = 1; T <= min(2 * tab + 1, 2 * tde + 1); T += 2)
      {
        double CG3 = AngMom::CG(tab, tza + tzb, 0.5, tzc, T / 2., tza + tzb + tzc);
        double CG4 = AngMom::CG(tde, tzd + tze, 0.5, tzf, T / 2., tzd + tze + tzf);
        if (CG3 * CG4 == 0)
          continue;
        Vpn += CG1 * CG2 * CG3 * CG4 * GetME(J, tab, tde, T, a, b, c, d, e, f);
      }
    }
  }
  return Vpn;
}
