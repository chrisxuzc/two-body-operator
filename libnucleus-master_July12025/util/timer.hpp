#pragma once
#ifndef UTIL_TIMER_HPP
#define UTIL_TIMER_HPP

#include <chrono>
#include <string>

namespace util
{

#ifdef _WIN64

class Timer
{
  public:
    using timer_clock = std::chrono::high_resolution_clock;

    Timer() { update(); }
    void update() { _start = timer_clock::now(); }
    long long get_time_ns() const
    {
        return std::chrono::duration_cast<std::chrono::nanoseconds>(timer_clock::now() - _start).count();
    }

    long long get_time_us() const
    {
        return std::chrono::duration_cast<std::chrono::microseconds>(timer_clock::now() - _start).count();
    }

    double get_time_ms() const { return get_time_us() * 1e-3; }
    double get_time_s() const { return get_time_us() * 1e-6; }

  private:
    std::chrono::time_point<timer_clock> _start;
};

#endif

// it seems that the chrono library does not work in linux
// this is not the final solution, but I need the time now.
#ifdef __linux__
#include <sys/time.h>

class Timer
{
  public:
    Timer() { update(); }

    void update() { gettimeofday(&_start, nullptr); }
    double get_time_us() const
    {
        timeval _now;
        gettimeofday(&_now, nullptr);
        return (_now.tv_sec - _start.tv_sec) * 1e6 + (_now.tv_usec - _start.tv_usec);
    }

    double get_time_ms() const { return get_time_us() * 1e-3; }
    double get_time_s() const { return get_time_us() * 1e-6; }

  private:
    timeval _start;
};
#endif

} // namespace util

#endif // UTIL_TIMER_HPP