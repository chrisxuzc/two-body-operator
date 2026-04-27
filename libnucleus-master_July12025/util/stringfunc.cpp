#include "stringfunc.hpp"
#include "logger.hpp"
#include <fstream>
#include <iostream>

namespace util
{

std::vector<std::string> split(const std::string &line, const std::string &sep, bool skip_empty)
{
    std::vector<std::string> result;
    if (sep.empty())
    {
        for (char ch : line)
        {
            result.emplace_back(1, ch);
        }
        return result;
    }
    std::size_t pos1, pos2;
    pos1 = 0;
    pos2 = line.find(sep);
    while (pos2 != std::string::npos)
    {
        if (!skip_empty || pos2 != pos1)
            result.push_back(line.substr(pos1, pos2 - pos1));
        pos1 = pos2 + sep.size();
        pos2 = line.find(sep, pos1);
    }
    if (pos1 != line.size())
        result.push_back(line.substr(pos1));
    return result;
}

std::string strip(const std::string &line, char c)
{
    if (line.empty())
        return "";
    auto p1 = line.find_first_not_of(c);
    if (p1 == std::string::npos)
        return "";
    auto p2 = line.find_last_not_of(c);
    return line.substr(p1, p2 + 1 - p1);
}

std::string get_useful_line(std::istream &fp, const std::string &comments)
{
    std::string line;
    std::getline(fp, line);
    line = strip(line);
    while (line.substr(0, comments.size()) == comments)
    {
        std::getline(fp, line);
        line = strip(line);
    }
    return line;
}

void skip_comment_line(std::istream &fp, char comment)
{
    std::string line;
    while (true)
    {
        int ch = fp.get();
        while (ch == ' ')
            ch = fp.get();
        if (ch == comment)
        {
            std::getline(fp, line);
            continue;
        }
        else
        {
            fp.putback(ch);
            break;
        }
    }
}

void skip_lines(std::istream &fp, int num)
{
    std::string line;
    for (int i = 0; i < num; ++i)
        std::getline(fp, line);
}

std::string lowercase(std::string line)
{
    for (auto &c : line)
    {
        c = std::tolower(c);
    }
    return line;
}

std::string uppercase(std::string line)
{
    for (auto &c : line)
    {
        c = std::toupper(c);
    }
    return line;
}

std::string human_read(int64_t n)
{
    if (n < 1000)
        return std::to_string(n);
    if (n < 1000'000)
        return std::to_string(n / 1000) + "K";
    if (n < 1000'000'000)
        return std::to_string(n / 1000'000) + "M";
    if (n < 1000'000'000'000)
        return std::to_string(n / 1000'000'000) + "G";
    if (n < 1000'000'000'000'000)
        return std::to_string(n / 1000'000'000'000) + "T";
    return std::to_string(n / 1000'000'000'000'000) + "P";
}

} // end namespace util