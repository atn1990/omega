#pragma once

// Util.h
//   Shared types, bit/digit utilities, and standard library specializations.

#include <boost/dynamic_bitset.hpp>
#include <boost/functional/hash.hpp>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <format>
#include <functional>
#include <iterator>
#include <limits>
#include <ranges>
#include <string>
#include <tuple>
#include <utility>

namespace std {

template <typename T, typename U>
struct hash<std::pair<T, U>> {
  inline size_t operator()(const std::pair<T, U>& p) const {
    size_t seed = 0;

    boost::hash_combine(seed, p.first);
    boost::hash_combine(seed, p.second);

    return seed;
  }
};

template <typename T, typename U, typename V>
struct hash<std::tuple<T, U, V>> {
  inline size_t operator()(const std::tuple<T, U, V>& p) const {
    size_t seed = 0;

    boost::hash_combine(seed, std::get<0>(p));
    boost::hash_combine(seed, std::get<1>(p));
    boost::hash_combine(seed, std::get<2>(p));

    return seed;
  }
};

}  // namespace std

namespace omega {

using int_type = uint64_t;
using int_pair = std::pair<int_type, int_type>;
using int_triple = std::tuple<int_type, int_type, int_type>;

// The upper and lower (k-1) bits of k-bit numbers define the source and target
// of de Bruijn map, respectively
constexpr int_type source(int_type x) {
  return x >> 1;
}

constexpr int_type target(int_type x, unsigned k) {
  static constexpr auto digits = std::numeric_limits<int_type>::digits;
  return k >= digits ? x : x & ((int_type{1} << k) - 1);
}

// Return the i-th least significant bit of n
constexpr int_type get_bit(int_type n, unsigned i) {
  static constexpr auto digits = std::numeric_limits<int_type>::digits;
  return i >= digits ? int_type{0} : (n >> i) & 0x1;
}

// one-step transition map for ECA: the i-th bit of rule
constexpr int_type map_bit(int_type rule, unsigned i) {
  return get_bit(rule, i);
}

// combine three bits into one number
constexpr int_type compose_3(int_type x1, int_type x2, int_type x3) {
  return ((x1 & 0x1) << 2) | ((x2 & 0x1) << 1) | (x3 & 0x1);
}

inline size_t decimal_digits(int_type n) {
  return n > 1 ? static_cast<int>(std::floor(std::log10(n)) + 1) : 1;
}

inline size_t binary_digits(int_type n) {
  return n > 1 ? static_cast<int>(std::floor(std::log2(n))) + 1 : 1;
}

// Range over the set-bit indices of a dynamic_bitset, for use in a
// range-based for loop: `for (auto i : dynamic_bitset_iterator(bs)) { ... }`.
class dynamic_bitset_iterator {
public:
  using size_type = boost::dynamic_bitset<>::size_type;

  explicit dynamic_bitset_iterator(const boost::dynamic_bitset<>& bs)
      : bs_(bs) {}
  explicit dynamic_bitset_iterator(boost::dynamic_bitset<>&&) = delete;

  class iterator {
  public:
    using iterator_category = std::input_iterator_tag;
    using value_type = size_type;
    using difference_type = std::ptrdiff_t;
    using pointer = const size_type*;
    using reference = size_type;

    iterator() = default;
    iterator(const boost::dynamic_bitset<>& bs, size_type pos)
        : bs_(&bs), pos_(pos) {}

    size_type operator*() const {
      return pos_;
    }

    iterator& operator++() {
      pos_ = bs_->find_next(pos_);
      return *this;
    }

    iterator operator++(int) {
      iterator tmp = *this;
      ++(*this);
      return tmp;
    }

    bool operator==(const iterator& other) const {
      return bs_ == other.bs_ && pos_ == other.pos_;
    }
    bool operator!=(const iterator& other) const {
      return !(*this == other);
    }

  private:
    const boost::dynamic_bitset<>* bs_ = nullptr;
    size_type pos_ = boost::dynamic_bitset<>::npos;
  };

  iterator begin() const {
    return iterator(bs_, bs_.find_first());
  }
  iterator end() const {
    return iterator(bs_, boost::dynamic_bitset<>::npos);
  }

private:
  const boost::dynamic_bitset<>& bs_;
};

static_assert(std::ranges::input_range<dynamic_bitset_iterator>);
static_assert(std::input_iterator<dynamic_bitset_iterator::iterator>);

// Constants
inline constexpr int TRIVIAL = -1;

enum class OutputType {
  Outfile = 0,
  Quiet,
  General,
  Debug,
};

enum class NodeType {
  None = 0,
  Initial,
  Final,
  Both,
  Final1,
  Final2,
};

}  // namespace omega

namespace std {

template <>
struct formatter<boost::dynamic_bitset<>> {
  constexpr auto parse(format_parse_context& ctx) {
    return ctx.begin();
  }

  auto format(const boost::dynamic_bitset<>& bs, format_context& ctx) const {
    string str;
    boost::to_string(bs, str);
    return format_to(ctx.out(), "{}", str);
  }
};

template <>
struct formatter<omega::NodeType> {
  constexpr auto parse(format_parse_context& ctx) {
    return ctx.begin();
  }

  auto format(const omega::NodeType& node, format_context& ctx) const {
    switch (node) {
      case omega::NodeType::None:
        return format_to(ctx.out(), "None");
      case omega::NodeType::Initial:
        return format_to(ctx.out(), "Initial");
      case omega::NodeType::Final:
        return format_to(ctx.out(), "Final");
      case omega::NodeType::Final1:
        return format_to(ctx.out(), "Final1");
      case omega::NodeType::Final2:
        return format_to(ctx.out(), "Final2");
      case omega::NodeType::Both:
        return format_to(ctx.out(), "Both");
      default:
        return format_to(ctx.out(), "Unknown");
    }
  }
};

}  // namespace std

// Verbosity level for debugging output.
extern int verbose;

extern std::string dotfile;
// extern size_t num_threads;
