#pragma once
#ifndef LIBNUCLEUS_UTIL_HPP
#define LIBNUCLEUS_UTIL_HPP

#include "WignerSymbol.hpp"
#include "argparse.hpp"
#include "inifile.hpp"
#include "logger.hpp"
#include "mymath.hpp"
#include "nucleus.hpp"
#include "random.hpp"
#include "stringfunc.hpp"
#include "timer.hpp"
#include <bitset>
#include <complex>
#include <filesystem>
#include <omp.h>
#include <parallel_hashmap/phmap.h>
#include <shared_mutex>

namespace nucleus
{

using namespace util;

using z32 = std::complex<float>;
using z64 = std::complex<double>;

template <typename K, typename V, std::size_t N = 4>
using parallel_map =
    phmap::parallel_flat_hash_map<K, V, phmap::priv::hash_default_hash<K>, phmap::priv::hash_default_eq<K>,
                                  std::allocator<std::pair<std::add_const_t<K>, V>>, N, std::shared_mutex>;

template <typename K, typename V>
using flat_map = phmap::flat_hash_map<K, V, phmap::priv::hash_default_hash<K>, phmap::priv::hash_default_eq<K>,
                                      std::allocator<std::pair<std::add_const_t<K>, V>>>;

inline int get_current_thread_number()
{
    int thread_number = 1;
#pragma omp parallel
    {
#pragma omp single
        thread_number = omp_get_num_threads();
    }
    return thread_number;
}

} // end namespace nucleus

#endif // LIBNUCLEUS_UTIL_HPP