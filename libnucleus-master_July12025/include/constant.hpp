#pragma once
#ifndef LIBNUCLEUS_CONSTANTS_HPP
#define LIBNUCLEUS_CONSTANTS_HPP

#include <cstddef>

namespace nucleus
{

constexpr double pi = 3.14159265358979323846;
constexpr double sqrt_pi = 1.772453850905516027298;
constexpr double sqrt_2 = 1.41421356237309504880;
constexpr double h_si = 6.62607004e-34;                   // m^2 kg / s
constexpr double e_si = 1.602176634e-19;                  // C
constexpr double c_si = 299792458.0;                      // m / s
constexpr double hbar_si = h_si / (2 * pi);               // J s
constexpr double hbarc_si = hbar_si * c_si;               // J m
constexpr double hbar = hbar_si / (e_si * 1e6 * 1e-21);   // MeV zs
constexpr double hbarc = hbarc_si / (e_si * 1e6 * 1e-15); // MeV fm
constexpr double mac2 = 938.919;                          // MeV
// 1 zs = 10^-21 s

} // end namespace nucleus

#endif // LIBNUCLEUS_CONSTANTS_HPP