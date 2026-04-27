#pragma once
#ifndef LIBNUCLEUS_MATRIX_FUNC_HPP
#define LIBNUCLEUS_MATRIX_FUNC_HPP

#include <eigen3/Eigen/Core>
#include <eigen3/Eigen/Dense>
#include <eigen3/Eigen/Eigen>
#include <unordered_map>

namespace nucleus
{

std::pair<Eigen::VectorXcd, Eigen::MatrixXcd> solve_complex_symmetry(const Eigen::MatrixXcd &A);

// 返回具有相同特征值，且近似于原矩阵的对称矩阵
// 如果原矩阵有复本征值，那么会产生错误
Eigen::MatrixXd make_symmetry(const Eigen::MatrixXd &A);

// 返回具有相同特征值，且近似于原矩阵的复对称矩阵
Eigen::MatrixXcd make_symmetry(const Eigen::MatrixXcd &A);

auto sorted_solver(const Eigen::MatrixXd &A) -> std::pair<Eigen::VectorXd, Eigen::MatrixXd>;
auto sorted_solver(const Eigen::MatrixXcd &A) -> std::pair<Eigen::VectorXcd, Eigen::MatrixXcd>;

Eigen::MatrixXcd matrix_sqrt_triangular(const Eigen::MatrixXcd &A);
Eigen::MatrixXcd mat_sqrt(const Eigen::MatrixXcd &A);

// 假设 `f` 是均匀格点上的函数值
// 返回一个多项式的系数，使得多项式在格点上的值与 `f` 相同
// 这里，我们假定 `n / 2` 是原点，`n` 是格点数
std::vector<double> polynomial_interpolation(const double *f, int n);

// 已知多项式的系数，求其 Pade 近似
// c: 多项式系数
// m: 分子的阶数
// n: 分母的阶数
// 返回值：first 是分子的系数，second 是分母的系数（分母的第一项为 1）
auto pade(std::vector<double> &c, int m, int n) -> std::pair<std::vector<double>, std::vector<double>>;

template <typename T>
T eval_poly(const std::vector<T> &coeff, T x)
{
    if (coeff.empty())
    {
        return 0.0;
    }
    T y = 0.0;
    for (int i = coeff.size() - 1; i >= 0; --i)
    {
        y = y * x + coeff[i];
    }
    return y;
}

} // end namespace nucleus

#endif // LIBNUCLEUS_MATRIX_FUNC_HPP