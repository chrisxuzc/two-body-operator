#pragma once
#ifndef LIBNUCLEUS_HARTREEFOCK_HPP
#define LIBNUCLEUS_HARTREEFOCK_HPP

#include "Hamiltonian.hpp"
#include "Operator.hpp"
#include "basis.hpp"
#include "orbit.hpp"
#include "util.hpp"
#include <eigen3/Eigen/Core>
#include <eigen3/Eigen/Dense>
#include <eigen3/Eigen/Eigen>

namespace nucleus
{

class HartreeFock
{
  public:
    friend class GamowHartreeFock;
    HartreeFock(const Hamiltonian *h, const std::vector<Orbit> &filled_orbits);
    HartreeFock(const Hamiltonian *h, const std::vector<std::pair<Orbit, int>> &filled_orbits);

    void solve()
    {
        BuildVmono();
        int count = 0;
        while (delta_energy > 1e-10 && count < 1000)
        {
            ++count;
            updateDensity();
            updateFock();
            diagonalize();
        }
        updateDensity();
        updateFock();
        log_info("Hartree-Fock converge after ", count, " iterations");
        log_info("delta-energy = ", delta_energy, "MeV");
    }

    // 虽然是 get basis，但并不包含基转换信息
    // 返回一个 JbasisSet 主要是为了记录单粒子能的
    JBasisSet get_hf_basis() const;

    void BuildVmono();
    void updateDensity();
    void updateFock();
    void diagonalize();

    double eHF() const;

    void print() const;
    // 一般打印30条，更高的轨道我们也不关心
    void print_orbits(int num = 30) const;

    void clear();

    // 获取 Hartree-Fock 基下的哈密顿量，不会有三体部分
    Hamiltonian transformed_Hamiltonian() const;
    // 转换到 Hartree-Fock 基，若原哈密顿量有三体部分，转换后会删除三体部分
    void transform(Hamiltonian &H) const;

    // 转换算符到 Hartree-Fock 基
    // 自行保证算符与哈密顿量的基是一致的，否者行为未定义
    void transform(Operator &op) const;

  private:
    const Hamiltonian *H;
    int channel_number;
    double delta_energy = 100;
    std::vector<Eigen::VectorXd> ch_energy;
    std::vector<Eigen::MatrixXd> ch_h0;
    std::vector<Eigen::MatrixXd> ch_Ueff; // only twobody interaction part
    std::vector<Eigen::MatrixXd> ch_no1b; // threebody interaction part
    std::vector<Eigen::MatrixXd> ch_density;
    std::vector<Eigen::MatrixXd> ch_Coeff;
    std::vector<double> ch_filled; // filled number of each channel
    std::vector<std::vector<Eigen::MatrixXd>> ch_Vmono;
};

} // end namespace nucleus

#endif // LIBNUCLEUS_HARTREEFOCK_HPP