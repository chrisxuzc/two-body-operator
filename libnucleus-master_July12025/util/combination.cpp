#include "combination.hpp"
#include <functional>

std::vector<std::vector<int>> partition(int n, const std::vector<int> &capacities)
{
    std::vector<std::vector<int>> result;
    auto next = std::function<void(int, int, std::vector<int>)>();
    // n: 当前剩余的小球数
    // pos: 当前的容器位置
    // line 已经分配的容器内小球数目
    next = [&result, &next, &capacities](int n, int pos, const std::vector<int> &line)
    {
        // 最后一个容器
        if (pos == capacities.size() - 1)
        {
            if (n <= capacities.back())
            {
                auto xline = line;
                xline.push_back(n);
                result.push_back(xline);
            }
        }
        else
        {
            // 对当前容器，放入所有可能的情况
            for (int i = 0; i <= std::min(n, capacities[pos]); ++i)
            {
                auto xline = line;
                xline.push_back(i);
                next(n - i, pos + 1, xline);
            }
        }
    };
    std::vector<int> line;
    line.reserve(capacities.size());
    next(n, 0, line);
    return result;
}