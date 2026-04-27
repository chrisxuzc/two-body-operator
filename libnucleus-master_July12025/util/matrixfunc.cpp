#include "matrixfunc.hpp"
#include "util.hpp"

namespace nucleus
{

std::pair<Eigen::VectorXcd, Eigen::MatrixXcd> solve_complex_symmetry(const Eigen::MatrixXcd &A)
{
    Eigen::ComplexEigenSolver<Eigen::MatrixXcd> solver(A);
    Eigen::VectorXcd vals = solver.eigenvalues();
    Eigen::MatrixXcd vecs = solver.eigenvectors();
    for (int j = 0; j < vecs.cols(); ++j)
    {
        const std::complex<double> norm2 = (vecs.col(j).transpose() * vecs.col(j)).value();
        const std::complex<double> norm = std::sqrt(norm2);
        for (int i = 0; i < vecs.rows(); ++i)
        {
            vecs(i, j) = vecs(i, j) / norm;
        }
    }
    // sort eigen values
    std::vector<int> val_order(vals.size());
    std::iota(val_order.begin(), val_order.end(), 0);
    std::stable_sort(val_order.begin(), val_order.end(),
                     [&vals](int a, int b) { return vals[a].real() < vals[b].real(); });
    Eigen::VectorXcd s_vals = vals;
    Eigen::MatrixXcd s_vecs = vecs;
    for (int i = 0; i < vals.size(); ++i)
    {
        s_vals(i) = vals(val_order[i]);
        s_vecs.col(i) = vecs.col(val_order[i]);
    }
    return std::make_pair(s_vals, s_vecs);
}

// copy from eigen/unsupported/Eigen/MatrixFunctions
Eigen::MatrixXcd matrix_sqrt_triangular(const Eigen::MatrixXcd &A)
{
    eigen_assert(A.rows() == A.cols());
    Eigen::MatrixXcd sqrt_A = Eigen::MatrixXcd::Zero(A.rows(), A.cols());
    for (Eigen::MatrixXcd::Index i = 0; i < A.rows(); ++i)
    {
        sqrt_A.coeffRef(i, i) = std::sqrt(A.coeff(i, i));
    }
    for (Eigen::MatrixXcd::Index j = 1; j < A.cols(); ++j)
    {
        for (Eigen::MatrixXcd::Index i = j - 1; i >= 0; --i)
        {
            std::complex<double> sum = 0;
            for (Eigen::MatrixXcd::Index k = i + 1; k < j; ++k)
            {
                sum += sqrt_A.coeff(i, k) * sqrt_A.coeff(k, j);
            }
            sqrt_A.coeffRef(i, j) = (A.coeff(i, j) - sum) / (sqrt_A.coeff(i, i) + sqrt_A.coeff(j, j));
        }
    }
    return sqrt_A;
}

Eigen::MatrixXcd mat_sqrt(const Eigen::MatrixXcd &A)
{
    Eigen::ComplexSchur<Eigen::MatrixXcd> schur(A);
    const Eigen::MatrixXcd &U = schur.matrixU();
    const Eigen::MatrixXcd &T = schur.matrixT();
    Eigen::MatrixXcd sqrt_T = matrix_sqrt_triangular(T);
    return U * sqrt_T * U.adjoint();
}

Eigen::MatrixXd make_symmetry(const Eigen::MatrixXd &A)
{
    Eigen::EigenSolver<Eigen::MatrixXd> solver(A);
    const Eigen::VectorXcd &vals = solver.eigenvalues();
    Eigen::MatrixXcd vecs = solver.eigenvectors();
    Eigen::MatrixXcd T = vecs * vecs.transpose();
    Eigen::MatrixXcd U = mat_sqrt(T).inverse();
    Eigen::MatrixXcd V = U * vecs;
    Eigen::MatrixXcd H_sym = V * vals.asDiagonal() * V.transpose();
    return H_sym.real();
}

auto sorted_solver(const Eigen::MatrixXcd &A) -> std::pair<Eigen::VectorXcd, Eigen::MatrixXcd>
{
    const int n = A.rows();
    Eigen::ComplexEigenSolver<Eigen::MatrixXcd> solver(A);
    Eigen::VectorXcd vals = solver.eigenvalues();
    Eigen::MatrixXcd vecs = solver.eigenvectors();
    for (Eigen::MatrixXcd::Index j = 0; j < vecs.cols(); ++j)
    {
        std::complex<double> max_val = 0.0;
        for (Eigen::MatrixXcd::Index i = 0; i < vecs.rows(); ++i)
        {
            if (std::abs(vecs(i, j)) > std::abs(max_val))
            {
                max_val = vecs(i, j);
            }
        }
        const std::complex<double> phase = max_val / std::abs(max_val);
        vecs.col(j) = vecs.col(j) / phase;
    }
    std::vector<int> index(n);
    std::iota(index.begin(), index.end(), 0);
    std::stable_sort(index.begin(), index.end(), [&vals](int i, int j) { return vals(i).real() < vals(j).real(); });
    Eigen::VectorXcd sorted_vec(n);
    Eigen::MatrixXcd sorted_mat(n, n);
    for (int i = 0; i < n; ++i)
    {
        sorted_vec(i) = vals(index[i]);
        sorted_mat.col(i) = vecs.col(index[i]);
    }
    return std::make_pair(sorted_vec, sorted_mat);
}

Eigen::MatrixXcd make_symmetry(const Eigen::MatrixXcd &A)
{
    auto [vals, vecs] = sorted_solver(A);
    Eigen::MatrixXcd T = vecs * vecs.transpose();
    Eigen::MatrixXcd U = mat_sqrt(T);
    Eigen::MatrixXcd V = U.inverse() * vecs;
    Eigen::MatrixXcd H_sym = V * vals.asDiagonal() * V.transpose();
    return H_sym;
}

auto sorted_solver(const Eigen::MatrixXd &A) -> std::pair<Eigen::VectorXd, Eigen::MatrixXd>
{
    const int n = A.rows();
    Eigen::EigenSolver<Eigen::MatrixXd> solver(A);
    auto vals = solver.eigenvalues();
    auto V = solver.eigenvectors();
    std::vector<int> index(n);
    std::iota(index.begin(), index.end(), 0);
    std::stable_sort(index.begin(), index.end(), [&vals](int i, int j) { return vals(i).real() < vals(j).real(); });
    for (int i = 0; i < n; ++i)
    {
        if (std::abs(vals(i).imag()) > 1e-10)
        {
            log_error_stop("sorted_solver: complex eigenvalues");
        }
    }
    Eigen::VectorXd sorted_vec(n);
    Eigen::MatrixXd sorted_mat(n, n);
    for (int i = 0; i < n; ++i)
    {
        sorted_vec(i) = vals(index[i]).real();
        sorted_mat.col(i) = V.col(index[i]).real();
    }
    return std::make_pair(sorted_vec, sorted_mat);
}

std::vector<double> polynomial_interpolation(const double *f, int n)
{
    Eigen::MatrixXd A(n, n);
    for (int i = 0; i < n; ++i)
    {
        A(i, 0) = 1.0;
        int x = i - n / 2;
        for (int j = 1; j < n; ++j)
        {
            A(i, j) = A(i, j - 1) * x;
        }
    }
    Eigen::VectorXd b(n);
    for (int i = 0; i < n; ++i)
    {
        b(i) = f[i];
    }
    Eigen::VectorXd c = A.colPivHouseholderQr().solve(b);
    std::vector<double> c_vec(n);
    for (int i = 0; i < n; ++i)
    {
        c_vec[i] = c(i);
    }
    return c_vec;
}

auto pade(std::vector<double> &c, int m, int n) -> std::pair<std::vector<double>, std::vector<double>>
{
    if (m + n + 1 > c.size())
    {
        log_error_stop("pade: m + n + 1 > c.size()");
    }
    Eigen::MatrixXd Cmat(n, n);
    for (int i = 0; i < n; ++i)
    {
        for (int j = 0; j < n; ++j)
        {
            int idx = m - n + i + j + 1;
            if (idx < 0)
            {
                Cmat(i, j) = 0.0;
            }
            else
            {
                Cmat(i, j) = c[idx];
            }
        }
    }
    Eigen::VectorXd tb(n), mc(n);
    for (int i = 0; i < n; ++i)
    {
        mc(i) = -c[m + i + 1];
    }
    tb = Cmat.colPivHouseholderQr().solve(mc);
    tb.reverseInPlace();
    std::vector<double> b(n + 1);
    b[0] = 1.0;
    for (int i = 0; i < n; ++i)
    {
        b[i + 1] = tb(i);
    }
    std::vector<double> a(m + 1);
    for (int i = 0; i <= m; ++i)
    {
        int lastb = std::min(i, n);
        a[i] = 0.0;
        for (int j = 0; j <= lastb; ++j)
        {
            a[i] += c[i - j] * b[j];
        }
    }
    return std::make_pair(a, b);
}

} // end namespace nucleus