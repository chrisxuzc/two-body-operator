#include "fci.hpp"
#include "linesplit.hpp"

namespace nucleus
{

void simpleFCI::brute_force(int eigenvalue_number)
{
    log_info("configuration size = ", configs.size());
    if (configs.size() > std::numeric_limits<int32_t>::max())
    {
        log_error_stop("configuration size is too large");
    }
    int csize = configs.size();
    eigenvalue_number = std::min(eigenvalue_number, csize);
    Eigen::MatrixXd A = Eigen::MatrixXd::Zero(csize, csize);
    for (int i = 0; i < csize; ++i)
    {
        for (int j = i; j < csize; ++j)
        {
            double v = space.Hmat(configs[i], configs[j]);
            A(i, j) = v;
            if (i != j)
            {
                A(j, i) = v;
            }
        }
    }
    Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> sv(A);
    eigen_vals = sv.eigenvalues().head(eigenvalue_number);
    eigen_vecs = sv.eigenvectors().leftCols(eigenvalue_number);
}

void simpleFCI::lanczos(int eigenvalue_number, int max_iter)
{
    log_info("solving simpleFCI with lanczos, configuration size = ", configs.size());
    if (configs.size() > std::numeric_limits<int32_t>::max())
    {
        log_error_stop("configuration size is too large");
    }
    const int csize = configs.size();
    max_iter = std::min(max_iter, csize);
    eigenvalue_number = std::min(eigenvalue_number, csize);
    std::vector<Eigen::Triplet<double>> tp;
    const int num_threads = get_current_thread_number();
    std::vector<std::vector<Eigen::Triplet<double>>> tp_array(num_threads);

    // 手动均衡负载
    auto lsp = LineSplit<int>(csize, num_threads, LineSplitType::InvTriangular);
#pragma omp parallel for schedule(static)
    for (int thread_id = 0; thread_id < num_threads; ++thread_id)
    {
        for (int i = lsp.offset(thread_id); i < lsp.offset(thread_id + 1); ++i)
        {
            tp_array[thread_id].emplace_back(i, i, space.Hmat0(configs[i]));
            for (int j = i + 1; j < csize; ++j)
            {
                double v = space.Hmat(configs[i], configs[j]);
                if (v != 0)
                {
                    tp_array[thread_id].emplace_back(i, j, v);
                }
            }
        }
    }

    for (int i = 0; i < num_threads; ++i)
    {
        tp.insert(tp.end(), tp_array[i].begin(), tp_array[i].end());
        tp_array[i].clear();
        tp_array[i].shrink_to_fit();
    }

    Eigen::SparseMatrix<double> H_upper(csize, csize);
    H_upper.setFromTriplets(tp.cbegin(), tp.cend());
    tp.clear();
    tp.shrink_to_fit();
    H_upper.makeCompressed();
    auto H = H_upper.selfadjointView<Eigen::Upper>();
    log_info("sparse matrix used about ", H_upper.nonZeros() * (sizeof(double) + sizeof(int)) / 1e6, " MB memory");

    std::vector<double> alpha;
    std::vector<double> beta;
    std::vector<Eigen::VectorXd> V;
    int k = 1;
    Eigen::VectorXd vk = Eigen::VectorXd::Random(csize);
    vk.normalize();
    Eigen::VectorXd wk = H * vk;
    double ak = wk.dot(vk);
    double bk = 0;
    alpha.push_back(ak);
    V.push_back(vk);
    double old_energy = std::numeric_limits<double>::max();
    while (k < max_iter)
    {
        // orthogonalization
        for (int i = k - 1; i >= 0; --i)
        {
            double ovlp = wk.dot(V[i]);
            wk -= ovlp * V[i];
        }
        ++k;
        bk = wk.norm();
        vk = wk / bk;
        wk = H * vk;
        ak = wk.dot(vk);
        alpha.push_back(ak);
        beta.push_back(bk);
        V.push_back(vk);
        if (k >= eigenvalue_number)
        {
            Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> solver(k);
            solver.computeFromTridiagonal(Eigen::VectorXd::Map(alpha.data(), alpha.size()),
                                          Eigen::VectorXd::Map(beta.data(), beta.size()));
            Eigen::MatrixXd vecs = solver.eigenvectors();
            Eigen::VectorXd vals = solver.eigenvalues();
            if (std::abs(old_energy - vals(eigenvalue_number - 1)) <= delta_energy || k == csize)
            {
                eigen_vals = vals.head(eigenvalue_number);
                eigen_vecs = Eigen::MatrixXd::Zero(csize, eigenvalue_number);
                for (int i = 0; i < eigenvalue_number; ++i)
                {
                    for (int j = 0; j < k; ++j)
                    {
                        eigen_vecs.col(i) += V[j] * vecs(j, i);
                    }
                }
                log_info("Lanczos converged after ", k, " iterations");
                return;
            }
            else
            {
                old_energy = vals(eigenvalue_number - 1);
                log_info(k, " iter, E = ", vals.head(eigenvalue_number).transpose());
            }
        }
    }
    if (k >= max_iter)
    {
        log_info("warning: Lanczos iterator over ", max_iter, " times");
    }
}

void simpleFCI::lanczos_otf(int eigenvalue_number, int max_iter)
{
    log_info("solving simpleFCI with lanczos, configuration size = ", configs.size());
    if (configs.size() > std::numeric_limits<int32_t>::max())
    {
        log_error_stop("configuration size is too large");
    }
    const int csize = configs.size();
    max_iter = std::min(max_iter, csize);
    eigenvalue_number = std::min(eigenvalue_number, csize);
    for (int i = 0; i < csize; ++i)
    {
        config_map[configs[i]] = i;
    }

    std::vector<double> alpha;
    std::vector<double> beta;
    std::vector<Eigen::VectorXd> V;
    int k = 1;
    Eigen::VectorXd vk = Eigen::VectorXd::Random(csize);
    vk.normalize();
    Eigen::VectorXd wk(csize);
    otf_mv(vk, wk);
    double ak = wk.dot(vk);
    double bk = 0;
    alpha.push_back(ak);
    V.push_back(vk);
    double old_energy = std::numeric_limits<double>::max();
    while (k < max_iter)
    {
        // orthogonalization
        for (int i = k - 1; i >= 0; --i)
        {
            double ovlp = wk.dot(V[i]);
            wk -= ovlp * V[i];
        }
        ++k;
        bk = wk.norm();
        vk = wk / bk;
        otf_mv(vk, wk);
        ak = wk.dot(vk);
        alpha.push_back(ak);
        beta.push_back(bk);
        V.push_back(vk);
        if (k >= eigenvalue_number)
        {
            Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> solver(k);
            solver.computeFromTridiagonal(Eigen::VectorXd::Map(alpha.data(), alpha.size()),
                                          Eigen::VectorXd::Map(beta.data(), beta.size()));
            Eigen::MatrixXd vecs = solver.eigenvectors();
            Eigen::VectorXd vals = solver.eigenvalues();
            if (std::abs(old_energy - vals(eigenvalue_number - 1)) <= delta_energy || k == csize)
            {
                eigen_vals = vals.head(eigenvalue_number);
                eigen_vecs = Eigen::MatrixXd::Zero(csize, eigenvalue_number);
                for (int i = 0; i < eigenvalue_number; ++i)
                {
                    for (int j = 0; j < k; ++j)
                    {
                        eigen_vecs.col(i) += V[j] * vecs(j, i);
                    }
                }
                log_info("Lanczos converged after ", k, " iterations");
                return;
            }
            else
            {
                old_energy = vals(eigenvalue_number - 1);
                log_info(k, " iter, E = ", vals.head(eigenvalue_number).transpose());
            }
        }
    }
    if (k >= max_iter)
    {
        log_info("warning: Lanczos iterator over ", max_iter, " times");
    }
}

void simpleFCI::otf_mv(const Eigen::VectorXd &v, Eigen::VectorXd &w) const
{
    const int csize = configs.size();
    const int m_orbit_number = space.m_orbit_number();
#pragma omp parallel for schedule(static)
    for (int i = 0; i < csize; ++i)
    {
        const Det Di = configs[i];
        w(i) = space.Hmat0(Di) * v(i);
        for (int a = 0; a < m_orbit_number; ++a)
        {
            if (!Di[a])
                continue;
            // one-body
            for (const int b : space.mbasis.m1b_channel_of(a))
            {
                if (Di[b])
                    continue;
                Det Dj = Di;
                Dj.set(a, false);
                Dj.set(b, true);
                auto it = config_map.find(Dj);
                if (it != config_map.end())
                {
                    w(i) += space.Hmat1(Di & Dj, a, b) * v(it->second);
                }
            }
            // two-body
            for (int b = a + 1; b < m_orbit_number; ++b)
            {
                if (!Di[b])
                    continue;
                for (const auto [c, d] : space.mbasis.m2b_channel_of(a, b))
                {
                    if (Di[c] || Di[d])
                        continue;
                    Det Dj = Di;
                    Dj.set(a, false);
                    Dj.set(b, false);
                    Dj.set(c, true);
                    Dj.set(d, true);
                    auto it = config_map.find(Dj);
                    if (it != config_map.end())
                    {
                        w(i) += space.Hmat2(Di & Dj, a, b, c, d) * v(it->second);
                    }
                }
            }
        }
    }
}

void simpleFCI::compute_J()
{
    const int csize = configs.size();
    const int eigenvalue_number = eigen_vals.size();
    double *J2 = new double[eigenvalue_number];
    memset(J2, 0, eigenvalue_number * sizeof(double));
#pragma omp parallel for reduction(+ : J2[:eigenvalue_number])
    for (int i = 0; i < csize; ++i)
    {
        double local_J2 = space.J2mat0(configs[i]) / 2.;
        for (int k = 0; k < eigenvalue_number; ++k)
        {
            J2[k] += eigen_vecs(i, k) * eigen_vecs(i, k) * local_J2;
        }
        for (int j = i + 1; j < csize; ++j)
        {
            double local_J2 = space.J2mat2(configs[i], configs[j]);
            if (local_J2 != 0)
            {
                for (int k = 0; k < eigenvalue_number; ++k)
                {
                    J2[k] += eigen_vecs(i, k) * eigen_vecs(j, k) * local_J2;
                }
            }
        }
    }
    Jsquare.resize(eigenvalue_number);
    for (int k = 0; k < eigenvalue_number; ++k)
    {
        Jsquare[k] = 2 * J2[k];
    }
    delete[] J2;
}

void simpleFCI::compute_J_otf()
{
    const int csize = configs.size();
    const int eigenvalue_number = eigen_vals.size();
    const int m_orbit_number = space.m_orbit_number();
    double *J2 = new double[eigenvalue_number];
    memset(J2, 0, eigenvalue_number * sizeof(double));
#pragma omp parallel for reduction(+ : J2[:eigenvalue_number])
    for (int i = 0; i < csize; ++i)
    {
        const Det Di = configs[i];
        double J2ii = space.J2mat0(configs[i]);
        for (int k = 0; k < eigenvalue_number; ++k)
        {
            J2[k] += eigen_vecs(i, k) * eigen_vecs(i, k) * J2ii;
        }
        for (int a = 0; a < m_orbit_number; ++a)
        {
            if (!Di[a])
                continue;
            int64_t ja = space.mbasis.morbit(a).j;
            int64_t ma = space.mbasis.morbit(a).m;
            for (int b = a + 1; b < m_orbit_number; ++b)
            {
                if (!Di[b])
                    continue;
                int64_t jb = space.mbasis.morbit(b).j;
                int64_t mb = space.mbasis.morbit(b).m;
                int c = a + 1;
                int d = b - 1;
                if (c != d && !Di[c] && !Di[d])
                {
                    double J2ij = std::sqrt(((ja - ma) * (ja + ma + 2) * (jb + mb) * (jb - mb + 2)) / 16);
                    Det Dj = Di;
                    Dj.set(a, false);
                    Dj.set(b, false);
                    Dj.set(c, true);
                    Dj.set(d, true);
                    auto it = config_map.find(Dj);
                    if (it != config_map.end())
                    {
                        const int j = it->second;
                        for (int k = 0; k < eigenvalue_number; ++k)
                        {
                            J2[k] += eigen_vecs(i, k) * eigen_vecs(j, k) * J2ij;
                        }
                    }
                }
                c = a - 1;
                d = b + 1;
                if (c >= 0 && d < m_orbit_number && !Di[c] && !Di[d])
                {
                    double J2ij = std::sqrt(((ja + ma) * (ja - ma + 2) * (jb - mb) * (jb + mb + 2)) / 16);
                    Det Dj = Di;
                    Dj.set(a, false);
                    Dj.set(b, false);
                    Dj.set(c, true);
                    Dj.set(d, true);
                    auto it = config_map.find(Dj);
                    if (it != config_map.end())
                    {
                        const int j = it->second;
                        for (int k = 0; k < eigenvalue_number; ++k)
                        {
                            J2[k] += eigen_vecs(i, k) * eigen_vecs(j, k) * J2ij;
                        }
                    }
                }
            }
        }
    }
    Jsquare.resize(eigenvalue_number);
    for (int k = 0; k < eigenvalue_number; ++k)
    {
        Jsquare[k] = J2[k];
    }
    delete[] J2;
}

void simpleFCI::print_states() const
{
    Eigen::VectorXd excite_energy = eigen_vals;
    for (int i = 0; i < eigen_vals.size(); ++i)
    {
        excite_energy(i) -= eigen_vals(0);
    }
    std::printf(" N     E(MeV)    Ex(MeV)    Jp\n");
    for (int i = 0; i < eigen_vals.size(); ++i)
    {
        if (Jsquare.empty())
        {
            std::printf("%2d %10.4f %10.4f\n", i, eigen_vals(i), excite_energy(i));
        }
        else
        {
            double J = std::sqrt(4 * Jsquare[i] + 1) - 1;
            std::printf("%2d %10.4f %10.4f %4.1f%c\n", i, eigen_vals(i), excite_energy(i), J / 2,
                        space.trunc.parity_trunc.parity == 0 ? '+' : '-');
        }
    }
}

} // end namespace nucleus