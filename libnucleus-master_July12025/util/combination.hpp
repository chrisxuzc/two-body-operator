#pragma once
#ifndef UTIL_COMBINATION_HPP
#define UTIL_COMBINATION_HPP

#include <vector>

namespace util
{

// 将 `n` 个小球放入 `capacities.size()` 个容器内，每个容器的容量由 `capacities` 数组指定
// 生成所有可能的放置方式，返回的每个 `std::vector<int>` 表示每个容器放入的数目
std::vector<std::vector<int>> partition(int n, const std::vector<int> &capacities);

} // end namespace util

#endif // UTIL_COMBINATION_HPP