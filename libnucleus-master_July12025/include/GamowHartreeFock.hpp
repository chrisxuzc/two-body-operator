#pragma once
#ifndef LIBNUCLEUS_GAMOW_HARTREEFOCK_HPP
#define LIBNUCLEUS_GAMOW_HARTREEFOCK_HPP

#include "CHamiltonian.hpp"
#include "COperator.hpp"
#include "HartreeFock.hpp"
#include <unordered_set>
namespace nucleus
{

struct GamowContour
{
    int l;
    int j;
    int tz;
    int number[3];
    z64 points[3];
};

class GamowHartreeFock
{
  private:
    int A;
    HartreeFock *hf;
    std::vector<GamowContour> contours;
    std::vector<Eigen::MatrixXd> ch_Upipj;

    std::unordered_set<int> contour_indices;
    // 注意，这里的`Coeff`和`wavefunction`并不一样，这是因为这里的`Coeff`是服务于谐振子基到ghf基转换的
    // 而 Hartree-Fock 里面的 `C(ho,hf)` 和波函数是一样的
    std::unordered_map<int, Eigen::MatrixXcd> contour_Coeff; // C(ho,ghf)
    std::unordered_map<int, Eigen::MatrixXcd> contour_wf;    // wavefunction(k,ghf)
    std::unordered_map<int, Eigen::MatrixXcd> contour_h0;    // H0(k,k')
    std::unordered_map<int, Eigen::MatrixXcd> contour_Ueff;  // Ueff(k,k')
    std::unordered_map<int, Eigen::MatrixXcd> contour_no1b;  // Vno1b(k,k')
    JBasisSet gbasis;

    void build_pipjno1b();

    z64 k1k2_no1b(z64 k1, z64 k2, int ch_idx);

    std::vector<int> find_peaks(const Eigen::VectorXcd &energies);

  public:
    GamowHartreeFock(int A, HartreeFock *hf, std::vector<GamowContour> cts) : A(A), hf(hf), contours(std::move(cts)) {}

    void solve();

    z64 eGHF() const;

    CHamiltonian transformed_Hamiltonian() const;
    COperator transformed_Operator(Operator &op) const;
};

} // end namespace nucleus

#endif // LIBNUCLEUS_GAMOW_HARTREEFOCK_HPP