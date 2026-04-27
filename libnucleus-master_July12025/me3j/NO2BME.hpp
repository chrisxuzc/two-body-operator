#pragma once
#ifndef NO2BME_HPP
#define NO2BME_HPP

#include "ModelSpace.hpp"

typedef float NO2BME_type;

class NO2BME
{
public:
  ModelSpace *modelspace;
  // this is to store NO2B 3NF produced by Miyagi program
  vector<NO2BME_type> MatEl;
  vector<vector<vector<vector<vector<vector<size_t>>>>>> OrbitIndex;

  int E3max;
  size_t total_dimension;

  ~NO2BME();
  NO2BME();
  NO2BME(ModelSpace *);
  NO2BME(ModelSpace *ms, int e3max);

  void Allocate();

  void SetModelSpace(ModelSpace *ms) { modelspace = ms; };
  ModelSpace *GetModelSpace() { return modelspace; };

  //// NO2B three body setter and getter
  int SortOrbits(int a_in, int b_in, int c_in, int &a, int &b, int &c) const;
  double RecouplingCoefficient(int recoupling_case, double ja, double jb, int Jab) const;
  pair<size_t, double> AccessME(int J12, int tab_in, int tde_in, int T2, int a_in, int b_in, int c_in, int d_in,
                                int e_in, int f_in) const;
  void SetME(int J, int tab_in, int tde_in, int T2, int a_in, int b_in, int c_in, int d_in, int e_in, int f_in,
             NO2BME_type V);
  NO2BME_type GetME(int J, int tab_in, int tde_in, int T2, int a_in, int b_in, int c_in, int d_in, int e_in,
                    int f_in) const;
  NO2BME_type GetME_pn(int J, int a, int b, int c, int d, int e, int f) const;

  void SetE3max(int e) { E3max = e; };
  int GetE3max() { return E3max; };

  void Erase(); // set all three-body terms to zero
  void Deallocate();

  size_t size() { return total_dimension * sizeof(NO2BME_type); };

  void WriteBinary(ofstream &);
  void ReadBinary(ifstream &);
};

#endif // NO2BME_HPP
