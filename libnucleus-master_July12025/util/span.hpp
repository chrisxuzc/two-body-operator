#pragma once
#ifndef UTIL_SPAN_HPP
#define UTIL_SPAN_HPP

namespace util
{

template <typename T>
class span
{
  public:
    span() : m_data(nullptr), m_size(0) {}
    span(T *data, size_t size) : m_data(data), m_size(size) {}
    span(T *begin, T *end) : m_data(begin), m_size(end - begin) {}

    T *data() const { return m_data; }
    size_t size() const { return m_size; }
    bool empty() const { return m_size == 0; }

    T &operator[](size_t i) { return m_data[i]; }
    const T &operator[](size_t i) const { return m_data[i]; }

    T *begin() const { return m_data; }
    T *end() const { return m_data + m_size; }

    const T *cbegin() const { return m_data; }
    const T *cend() const { return m_data + m_size; }

  private:
    T *m_data;
    size_t m_size;
};

} // end namespace util

#endif // UTIL_SPAN_HPP