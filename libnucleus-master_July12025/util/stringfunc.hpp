#pragma once
#ifndef UTIL_STRING_FUNC_HPP
#define UTIL_STRING_FUNC_HPP

#include "nucleus.hpp"
#include <cstdint>
#include <string>
#include <vector>

// 字符串处理相关的函数，之前一直放在`util.h`里面，不太好，现在独立出来

namespace util
{

// split string with `sep`
std::vector<std::string> split(const std::string &line, const std::string &sep, bool skip_empty = true);

// strip chars `c` of a string
std::string strip(const std::string &line, char c = ' ');

// get a line from file, if the line starts with `comments`,
// skip the line and get next
std::string get_useful_line(std::istream &fp, const std::string &comments = "!");

void skip_comment_line(std::istream &fp, char comment = '!');

void skip_lines(std::istream &fp, int num);

// convert a string to lowercase
std::string lowercase(std::string line);
// convert a string to uppercase
std::string uppercase(std::string line);

// get the core isotope of a kshell snt file
Isotope get_core(const std::string &snt_file);

std::string human_read(int64_t n);

} // end namespace util

#endif // UTIL_STRING_FUNC_HPP