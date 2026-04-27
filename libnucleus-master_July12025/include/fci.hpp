#pragma once
#ifndef LIBNUCLEUS_FCI_HPP
#define LIBNUCLEUS_FCI_HPP

#include "fci_util.hpp"
#include "parallel_hashmap/phmap.h"
#include <eigen3/Eigen/Core>
#include <eigen3/Eigen/Dense>
#include <eigen3/Eigen/Sparse>

namespace nucleus
{

// nuclear shell model
class simpleFCI
{
  public:
    static constexpr double delta_energy = 1e-6;
    simpleFCI(CIspace cispace) : space(std::move(cispace)) { configs = space.build_configurations(); }

    int proton_number() const { return space.proton_number(); }
    int neutron_number() const { return space.neutron_number(); }

    void brute_force(int eigenvalue_number);

    // lanczos using sparse matrix
    void lanczos(int eigenvalue_number, int max_iter);
    // lanczos using on-the-fly matrix-vector multiplication
    void lanczos_otf(int eigenvalue_number, int max_iter);

    void otf_mv(const Eigen::VectorXd &v, Eigen::VectorXd &w) const;

    void compute_J();
    void compute_J_otf();

    void print_states() const;

    CIspace space;
    std::vector<Det> configs;
    Eigen::VectorXd eigen_vals;
    Eigen::MatrixXd eigen_vecs;
    std::vector<double> Jsquare;

    flat_map<Det, int> config_map;
};

} // end namespace nucleus

#endif // LIBNUCLEUS_FCI_HPP