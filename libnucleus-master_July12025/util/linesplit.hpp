#pragma once
#ifndef UTIL_LINE_SPLIT_HPP
#define UTIL_LINE_SPLIT_HPP

#include <algorithm>
#include <cmath>
#include <iostream>
#include <numeric>
#include <vector>

namespace util
{

enum class LineSplitType
{
    Linear,
    Triangular,
    InvTriangular
};

template <typename Ti>
class LineSplit
{
  public:
    static_assert(std::is_integral_v<Ti>, "LineSplit should have integer element type");
    LineSplit(Ti length, Ti parts, LineSplitType type)
    {
        if (length < 0 || parts <= 0)
        {
            std::cerr << "length and parts should be positive" << std::endl;
            std::exit(-1);
        }
        switch (type)
        {
            case LineSplitType::Linear:
            {
                linear_split(length, parts);
                break;
            }
            case LineSplitType::Triangular:
            {
                triangular_split(length, parts);
                break;
            }
            case LineSplitType::InvTriangular:
            {
                inv_triangular_split(length, parts);
            }
            default: break;
        }
    }
    Ti size(Ti idx) const { return m_sizes[idx]; }
    Ti offset(Ti idx) const { return m_offsets[idx]; }

    // interface to MPI
    Ti *sizes_ptr() { return m_sizes.data(); }
    Ti *offsets_ptr() { return m_offsets.data(); }

  private:
    Ti m_parts;
    std::vector<Ti> m_sizes;
    std::vector<Ti> m_offsets;

    void linear_split(Ti length, Ti parts)
    {
        m_parts = parts;
        m_sizes.resize(m_parts, 0);
        m_offsets.resize(m_parts + 1, 0);
        std::fill(m_sizes.begin(), m_sizes.begin() + length % m_parts, length / m_parts + 1);
        std::fill(m_sizes.begin() + length % m_parts, m_sizes.end(), length / m_parts);
        std::partial_sum(m_sizes.begin(), m_sizes.end(), m_offsets.begin() + 1);
    }

    void triangular_split(Ti length, Ti parts)
    {
        m_parts = parts;
        m_sizes.resize(m_parts, 0);
        m_offsets.resize(m_parts + 1, 0);
        for (Ti i = 1; i <= m_parts; ++i)
        {
            m_offsets[i] = length * std::sqrt(double(i) / double(m_parts));
        }
        // 虽然应该不会有误差，但是还是预防一下吧
        m_offsets[m_parts] = length;
        std::adjacent_difference(m_offsets.begin() + 1, m_offsets.end(), m_sizes.begin());
    }

    void inv_triangular_split(Ti length, Ti parts)
    {
        m_parts = parts;
        m_sizes.resize(m_parts, 0);
        m_offsets.resize(m_parts + 1, 0);
        for (Ti i = 1; i <= m_parts; ++i)
        {
            m_offsets[i] = length - length * std::sqrt(double(m_parts - i) / double(m_parts));
        }
        m_offsets[m_parts] = length;
        std::adjacent_difference(m_offsets.begin() + 1, m_offsets.end(), m_sizes.begin());
    }
};

} // end namespace util

#endif // UTIL_LINE_SPLIT_HPP