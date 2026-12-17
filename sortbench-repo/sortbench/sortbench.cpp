// sortbench.cpp - radix vs comparison sorting, in one file.
//
//   Which input distributions and key types do radix sort, pdqsort and IPS4o
//   win on, and how much of that is cache misses and branch mispredictions
//   rather than comparison counts?
//
// This file is the whole experiment: six sorters, five input distributions,
// three key types, a correctness check against std::stable_sort, the timed
// harness, and the CSV writer. Everything is here on purpose, so it can be read
// end to end in half an hour and defended line by line.
//
// The structure, in the order it appears below:
//
//   1. small utilities        a seeded random generator, a checksum, a clock
//   2. the six sorters        each in its own namespace, same signature
//   3. the registry           name -> callable, so the harness can loop
//   4. input generation       five distributions x three key types
//   5. correctness            every sorter against std::stable_sort
//   6. hardware counters      optional, degrades to "none" when unavailable
//   7. the harness            warm-up, timed runs, shuffled order, validation
//   8. main                   argument parsing and the CSV
//
// Build (one line, no CMake):
//   g++ -O3 -std=c++17 -Wall -Wextra -pthread -Ithird_party sortbench.cpp -o sortbench
//
// Run:
//   ./sortbench --out results.csv          # about 15 minutes
//   ./sortbench --out results.csv --instances 3 --reps 3    # about 5 minutes
//
// Then: python3 analyze.py results.csv

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <string>
#include <type_traits>
#include <vector>

#include "pdqsort.h"  // vendored, unmodified: orlp/pdqsort at b1ef26a

#ifdef SORTBENCH_HAVE_IPS4O
#include "ips4o.hpp"  // vendored, unmodified: SaschaWitt/ips4o at 8d5a97b
#endif

// ===========================================================================
// 1. Small utilities
// ===========================================================================

// SplitMix64. We roll our own instead of using <random> because the standard
// distributions are implementation defined, and the same seed has to produce
// the same dataset on every machine and every compiler.
struct Rng {
  std::uint64_t s;
  explicit Rng(std::uint64_t seed) : s(seed) {}
  std::uint64_t next() {
    s += 0x9E3779B97F4A7C15ULL;
    std::uint64_t z = s;
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
  }
  // Uniform in [0, n), by multiply-shift. The bias is below 2^-64 * n.
  std::uint64_t below(std::uint64_t n) {
    return static_cast<std::uint64_t>((static_cast<__uint128_t>(next()) * n) >> 64);
  }
  double unit() { return static_cast<double>(next() >> 11) * (1.0 / 9007199254740992.0); }
};

// FNV-1a. Not a cryptographic hash: we only use it to prove that a sorted array
// is the same multiset of keys the reference sort produced.
static std::uint64_t fnv(const void* data, std::size_t n, std::uint64_t h = 0xCBF29CE484222325ULL) {
  const unsigned char* p = static_cast<const unsigned char*>(data);
  for (std::size_t i = 0; i < n; ++i) {
    h ^= p[i];
    h *= 0x100000001B3ULL;
  }
  return h;
}

// std::chrono::steady_clock is the portable monotonic clock, and the only clock
// this program uses. It is read exactly twice per timed run.
static std::int64_t now_ns() {
  return std::chrono::duration_cast<std::chrono::nanoseconds>(
             std::chrono::steady_clock::now().time_since_epoch())
      .count();
}

// ===========================================================================
// 2. The six sorters
//    Every one is callable as sort(T* first, T* last) over [first, last).
// ===========================================================================

namespace sb {

// Insertion sort, used as the small-array cutoff by three of the sorters below
// so that "cutoff" means the same thing everywhere.
template <class T>
void insertion_sort(T* a, T* b) {
  for (T* i = a + 1; i < b; ++i) {
    T v = *i;
    T* j = i;
    while (j > a && v < *(j - 1)) {
      *j = *(j - 1);
      --j;
    }
    *j = v;
  }
}

// ---- 2a. std::sort: the baseline everybody actually uses -------------------
namespace stdsort {
template <class T>
void sort(T* a, T* b) {
  std::sort(a, b);
}
}  // namespace stdsort

// ---- 2b. introsort, written out ------------------------------------------
// Median-of-three quicksort, insertion sort below 16 elements, and heapsort
// when the recursion gets too deep. This is the shape of libstdc++'s std::sort,
// written out so each part can be pointed at.
namespace introsort {
constexpr std::ptrdiff_t kCutoff = 16;

template <class T>
void sift_down(T* a, std::ptrdiff_t root, std::ptrdiff_t n) {
  for (;;) {
    std::ptrdiff_t child = 2 * root + 1;
    if (child >= n) return;
    if (child + 1 < n && a[child] < a[child + 1]) ++child;
    if (!(a[root] < a[child])) return;
    std::swap(a[root], a[child]);
    root = child;
  }
}

// The O(n log n) escape hatch: without it, a crafted input drives quicksort to
// O(n^2).
template <class T>
void heapsort(T* a, T* b) {
  const std::ptrdiff_t n = b - a;
  for (std::ptrdiff_t i = (n - 2) / 2; i >= 0; --i) sift_down(a, i, n);
  for (std::ptrdiff_t i = n - 1; i > 0; --i) {
    std::swap(a[0], a[i]);
    sift_down(a, 0, i);
  }
}

// Hoare partition around a copy of the pivot, which sits at *first. The pivot
// stays there: it is the sentinel that stops the right-hand scan, while the
// median-of-three choice guarantees one for the left-hand scan.
template <class T>
T* partition(T* first, T* last, const T& pivot) {
  for (;;) {
    while (*first < pivot) ++first;
    --last;
    while (pivot < *last) --last;
    if (!(first < last)) return first;
    std::swap(*first, *last);
    ++first;
  }
}

template <class T>
void sort_loop(T* first, T* last, int depth) {
  while (last - first > kCutoff) {
    if (depth == 0) {  // recursion budget exhausted: guarantee O(n log n)
      heapsort(first, last);
      return;
    }
    --depth;
    T* mid = first + (last - first) / 2;
    // Move the median of three to *first and leave it there (see partition).
    if (*mid < *first) std::swap(*mid, *first);
    if (*(last - 1) < *first) std::swap(*(last - 1), *first);
    if (*(last - 1) < *mid) std::swap(*(last - 1), *mid);
    std::swap(*mid, *first);
    const T pivot = *first;
    T* cut = partition(first + 1, last, pivot);
    sort_loop(cut, last, depth);  // recurse on the right part
    last = cut;                   // loop on the left part (tail call)
  }
}

template <class T>
void sort(T* a, T* b) {
  if (b - a < 2) return;
  int depth = 0;
  for (std::ptrdiff_t k = b - a; k > 1; k >>= 1) ++depth;
  sort_loop(a, b, 2 * depth);
  sb::insertion_sort(a, b);
}
}  // namespace introsort

// ---- 2c. LSD radix sort for 32- and 64-bit unsigned keys ------------------
// Least-significant-digit first: one counting pass per digit, ping-pong between
// two buffers. Stability inside each pass is what makes the whole thing correct:
// after pass k the keys are sorted by their low k digits.
//
// kBits = 8  -> 4 passes for uint32, 8 for uint64, 256 counters
// kBits = 11 -> 3 passes for uint32, 6 for uint64, 2048 counters
namespace radixlsd {
constexpr std::size_t kCutoff = 96;  // below this, insertion sort wins

template <class U, int kBits>
void sort(U* a, U* b) {
  const std::size_t n = static_cast<std::size_t>(b - a);
  if (n < 2) return;
  if (n < kCutoff) {
    sb::insertion_sort(a, b);
    return;
  }
  constexpr int kB = 1 << kBits;
  constexpr U kMask = static_cast<U>(kB - 1);
  constexpr int kPasses = (static_cast<int>(sizeof(U)) * 8 + kBits - 1) / kBits;

  // One scratch buffer per thread, kept alive between calls and only ever
  // grown, so the allocation and the first-touch page faults land in the
  // warm-up runs rather than in a timed one. A tuned library radix does the
  // same; the interface the caller sees is still sort(a, b).
  static thread_local std::vector<U> scratch;
  if (scratch.size() < n) scratch.resize(n);

  U* src = a;
  U* dst = scratch.data();
  for (int pass = 0; pass < kPasses; ++pass) {
    const int shift = pass * kBits;
    std::size_t count[kB] = {};
    for (std::size_t i = 0; i < n; ++i) ++count[(src[i] >> shift) & kMask];
    std::size_t sum = 0;
    for (int d = 0; d < kB; ++d) {  // counts become start offsets
      const std::size_t c = count[d];
      count[d] = sum;
      sum += c;
    }
    for (std::size_t i = 0; i < n; ++i) dst[count[(src[i] >> shift) & kMask]++] = src[i];
    std::swap(src, dst);
  }
  // After an even number of passes the data is home; after an odd number it is
  // in the scratch buffer and has to be copied back.
  if (src != a) std::memcpy(a, src, n * sizeof(U));
}
}  // namespace radixlsd

// ---- 2d. MSD radix sort for variable-length byte strings ------------------
// "American flag" sort: count the byte at the current depth, then permute the
// range in place with one cursor per bucket. Bucket 0 holds the strings that
// have already ended, which is what makes variable length work without padding
// every key to the longest one.
namespace radixmsd {
constexpr std::size_t kCutoff = 32;
constexpr int kB = 257;  // 0 = string ended, 1..256 = byte value + 1

inline int bucket_of(const std::string& s, std::size_t depth) {
  return depth >= s.size() ? 0 : static_cast<unsigned char>(s[depth]) + 1;
}

inline void sort_rec(std::string* a, std::string* b, std::size_t depth) {
  const std::size_t n = static_cast<std::size_t>(b - a);
  if (n < 2) return;
  if (n < kCutoff) {
    sb::insertion_sort(a, b);
    return;
  }
  std::size_t start[kB + 1] = {};
  for (std::string* p = a; p < b; ++p) ++start[bucket_of(*p, depth) + 1];
  for (int d = 0; d < kB; ++d) start[d + 1] += start[d];  // exclusive prefix sums

  std::size_t cursor[kB];
  for (int d = 0; d < kB; ++d) cursor[d] = start[d];
  for (int d = 0; d < kB; ++d) {
    while (cursor[d] < start[d + 1]) {
      const int target = bucket_of(a[cursor[d]], depth);
      if (target == d) {
        ++cursor[d];  // already where it belongs
      } else {
        std::swap(a[cursor[d]], a[cursor[target]]);
        ++cursor[target];  // that slot is now final
      }
    }
  }
  // Recurse into the byte buckets; bucket 0 is finished, those strings ended.
  for (int d = 1; d < kB; ++d)
    if (start[d + 1] - start[d] > 1) sort_rec(a + start[d], a + start[d + 1], depth + 1);
}

inline void sort(std::string* a, std::string* b) { sort_rec(a, b, 0); }
}  // namespace radixmsd

// ---- 2e. pdqsort: vendored, one call -------------------------------------
namespace pdq {
template <class T>
void sort(T* a, T* b) {
  pdqsort(a, b);
}
}  // namespace pdq

// ---- 2f. IPS4o: vendored, one call ---------------------------------------
// IPS4o is 19 headers, so it is optional: build with -DSORTBENCH_HAVE_IPS4O and
// -Ithird_party to get it, otherwise the program runs with five sorters and the
// CSV simply has no ips4o rows. It takes a num_threads parameter; we run it
// single threaded so it is compared like for like against the others.
namespace ips {
inline int& threads() {
  static int t = 1;
  return t;
}
template <class T>
void sort(T* a, T* b) {
#ifdef SORTBENCH_HAVE_IPS4O
  ips4o::parallel::sort(a, b, std::less<>(), threads());
#else
  std::sort(a, b);  // unreachable: this entry is not registered without the flag
#endif
}
}  // namespace ips

}  // namespace sb

// ===========================================================================
// 3. The registry: name -> callable, so the harness can loop over algorithms
//    at run time instead of duplicating the whole benchmark six times.
// ===========================================================================
enum class Key { U32, U64, Str };

static const char* key_name(Key k) {
  return k == Key::U32 ? "u32" : (k == Key::U64 ? "u64" : "str");
}

struct Algo {
  const char* name;
  Key key;
  void (*run)(void* base, std::size_t n);
};

// Turns sort(T*, T*) into run(void*, size_t). One indirect call per measured
// run, which is nanoseconds against a sort of at least 10^5 keys.
template <class T, void (*Fn)(T*, T*)>
static void erased(void* base, std::size_t n) {
  T* p = static_cast<T*>(base);
  Fn(p, p + n);
}

static void u32_lsd8(std::uint32_t* a, std::uint32_t* b) {
  sb::radixlsd::sort<std::uint32_t, 8>(a, b);
}
static void u32_lsd11(std::uint32_t* a, std::uint32_t* b) {
  sb::radixlsd::sort<std::uint32_t, 11>(a, b);
}
static void u64_lsd8(std::uint64_t* a, std::uint64_t* b) {
  sb::radixlsd::sort<std::uint64_t, 8>(a, b);
}
static void u64_lsd11(std::uint64_t* a, std::uint64_t* b) {
  sb::radixlsd::sort<std::uint64_t, 11>(a, b);
}

static std::vector<Algo> build_registry() {
  using u32 = std::uint32_t;
  using u64 = std::uint64_t;
  using str = std::string;
  std::vector<Algo> r = {
      {"std_sort", Key::U32, &erased<u32, &sb::stdsort::sort<u32>>},
      {"introsort", Key::U32, &erased<u32, &sb::introsort::sort<u32>>},
      {"pdqsort", Key::U32, &erased<u32, &sb::pdq::sort<u32>>},
      {"radix_lsd8", Key::U32, &erased<u32, &u32_lsd8>},
      {"radix_lsd11", Key::U32, &erased<u32, &u32_lsd11>},
      {"std_sort", Key::U64, &erased<u64, &sb::stdsort::sort<u64>>},
      {"introsort", Key::U64, &erased<u64, &sb::introsort::sort<u64>>},
      {"pdqsort", Key::U64, &erased<u64, &sb::pdq::sort<u64>>},
      {"radix_lsd8", Key::U64, &erased<u64, &u64_lsd8>},
      {"radix_lsd11", Key::U64, &erased<u64, &u64_lsd11>},
      {"std_sort", Key::Str, &erased<str, &sb::stdsort::sort<str>>},
      {"introsort", Key::Str, &erased<str, &sb::introsort::sort<str>>},
      {"pdqsort", Key::Str, &erased<str, &sb::pdq::sort<str>>},
      {"radix_msd", Key::Str, &erased<str, &sb::radixmsd::sort>},
  };
#ifdef SORTBENCH_HAVE_IPS4O
  r.push_back({"ips4o", Key::U32, &erased<u32, &sb::ips::sort<u32>>});
  r.push_back({"ips4o", Key::U64, &erased<u64, &sb::ips::sort<u64>>});
  r.push_back({"ips4o", Key::Str, &erased<str, &sb::ips::sort<str>>});
#endif
  return r;
}

// ===========================================================================
// 4. Input generation
//    Five distributions, generated in memory from a seed: nothing is written to
//    disk except the results CSV, so a run needs no free space.
// ===========================================================================
enum class Dist { Uniform, Zipf, NearlySorted, Dup2, Dup256 };
static const Dist kDists[] = {Dist::Uniform, Dist::Zipf, Dist::NearlySorted, Dist::Dup2,
                              Dist::Dup256};

static const char* dist_name(Dist d) {
  switch (d) {
    case Dist::Uniform: return "uniform";
    case Dist::Zipf: return "zipf";
    case Dist::NearlySorted: return "nearly_sorted";
    case Dist::Dup2: return "dup2";
    case Dist::Dup256: return "dup256";
  }
  return "?";
}

// Inverse-CDF table for Zipf(s) over ranks 1..n, cached because every instance
// of the same size reuses it. Sampling is then one binary search per key.
static const std::vector<double>& zipf_cdf(std::size_t n) {
  static std::vector<double> cdf;
  static std::size_t built = 0;
  if (built == n && !cdf.empty()) return cdf;
  constexpr double kShape = 1.1;  // the value the SOSD benchmark uses
  cdf.assign(n, 0.0);
  double acc = 0.0;
  for (std::size_t i = 0; i < n; ++i) {
    acc += 1.0 / std::pow(static_cast<double>(i + 1), kShape);
    cdf[i] = acc;
  }
  for (double& c : cdf) c /= acc;
  built = n;
  return cdf;
}

static std::size_t zipf_rank(std::size_t n, Rng& rng) {
  const std::vector<double>& cdf = zipf_cdf(n);
  const auto it = std::lower_bound(cdf.begin(), cdf.end(), rng.unit());
  const std::size_t r = static_cast<std::size_t>(it - cdf.begin());
  return r < n ? r : n - 1;
}

// Rank r in [0, domain) spread over the whole range of the key type. Packing
// the ranks into 1..n instead would leave the high digits of every key
// constant and a radix sort would skip whole passes for free; spreading them
// makes radix do all of its work, which is the conservative choice.
template <class U>
static U spread(std::size_t rank, std::size_t domain) {
  if (domain <= 1) return 0;
  const long double f = static_cast<long double>(rank) / static_cast<long double>(domain - 1);
  return static_cast<U>(f * static_cast<long double>(~static_cast<U>(0)));
}

static void plain_sort(std::uint32_t* a, std::uint32_t* b) { std::sort(a, b); }
static void plain_sort(std::uint64_t* a, std::uint64_t* b) { std::sort(a, b); }
static void plain_sort(std::string* a, std::string* b) { std::sort(a, b); }

template <class U>
static void generate_numeric(std::vector<U>* out, Dist d, Rng& rng) {
  std::vector<U>& v = *out;
  const std::size_t n = v.size();
  switch (d) {
    case Dist::Uniform:
      for (std::size_t i = 0; i < n; ++i) v[i] = static_cast<U>(rng.next());
      break;
    case Dist::Zipf:
      for (std::size_t i = 0; i < n; ++i) v[i] = spread<U>(zipf_rank(n, rng), n);
      break;
    case Dist::NearlySorted:
      for (std::size_t i = 0; i < n; ++i) v[i] = static_cast<U>(rng.next());
      plain_sort(v.data(), v.data() + n);
      for (std::size_t s = 0; s < n / 100; ++s)  // 1 per cent transpositions
        std::swap(v[rng.below(n)], v[rng.below(n)]);
      break;
    case Dist::Dup2:
      for (std::size_t i = 0; i < n; ++i) v[i] = spread<U>(rng.below(2), 2);
      break;
    case Dist::Dup256:
      for (std::size_t i = 0; i < n; ++i) v[i] = spread<U>(rng.below(256), 256);
      break;
  }
}

static std::string random_letters(Rng& rng, std::size_t len) {
  std::string s(len, 'a');
  for (std::size_t i = 0; i < len; ++i) s[i] = static_cast<char>('a' + rng.below(26));
  return s;
}

// Mean length 16: uniform lengths in 1..31 have mean exactly 16.
static void generate_strings(std::vector<std::string>* out, Dist d, Rng& rng) {
  std::vector<std::string>& v = *out;
  const std::size_t n = v.size();
  switch (d) {
    case Dist::Uniform:
      for (std::size_t i = 0; i < n; ++i) v[i] = random_letters(rng, 1 + rng.below(31));
      break;
    case Dist::Zipf: {
      // Rank rendered as a fixed-width base-26 word, so the frequent keys share
      // their leading characters: the case MSD radix is good at, and the case a
      // comparison sort spends its first comparisons on.
      for (std::size_t i = 0; i < n; ++i) {
        std::size_t r = zipf_rank(n, rng);
        std::string core(6, 'a');
        for (int k = 5; k >= 0; --k) {
          core[static_cast<std::size_t>(k)] = static_cast<char>('a' + r % 26);
          r /= 26;
        }
        v[i] = core + random_letters(rng, 1 + rng.below(20));
      }
      break;
    }
    case Dist::NearlySorted:
      for (std::size_t i = 0; i < n; ++i) v[i] = random_letters(rng, 1 + rng.below(31));
      plain_sort(v.data(), v.data() + n);
      for (std::size_t s = 0; s < n / 100; ++s)
        std::swap(v[rng.below(n)], v[rng.below(n)]);
      break;
    case Dist::Dup2:
    case Dist::Dup256: {
      const std::size_t k = (d == Dist::Dup2) ? 2 : 256;
      std::vector<std::string> pool(k);
      for (std::size_t i = 0; i < k; ++i) pool[i] = random_letters(rng, 1 + rng.below(31));
      for (std::size_t i = 0; i < n; ++i) v[i] = pool[rng.below(k)];
      break;
    }
  }
}

// ===========================================================================
// 5. Correctness, before anything is timed
// ===========================================================================
static bool check_one(const Algo& a, const std::vector<std::uint32_t>& in) {
  std::vector<std::uint32_t> w = in, ref = in;
  std::uint32_t dummy = 0;
  a.run(w.empty() ? &dummy : w.data(), w.size());
  std::stable_sort(ref.begin(), ref.end());
  return w == ref;
}
static bool check_one(const Algo& a, const std::vector<std::uint64_t>& in) {
  std::vector<std::uint64_t> w = in, ref = in;
  std::uint64_t dummy = 0;
  a.run(w.empty() ? &dummy : w.data(), w.size());
  std::stable_sort(ref.begin(), ref.end());
  return w == ref;
}
static bool check_one(const Algo& a, const std::vector<std::string>& in) {
  std::vector<std::string> w = in, ref = in;
  std::string dummy;
  a.run(w.empty() ? &dummy : w.data(), w.size());
  std::stable_sort(ref.begin(), ref.end());
  return w == ref;
}

// Small inputs built to break a sorter: empty, one element, all equal, already
// sorted, reversed, and every size that sits on one of the cutoffs above.
template <class T>
static std::vector<std::vector<T>> adversarial();
template <>
std::vector<std::vector<std::uint32_t>> adversarial<std::uint32_t>() {
  std::vector<std::vector<std::uint32_t>> out;
  for (std::size_t n : {0u, 1u, 2u, 3u, 7u, 15u, 16u, 17u, 31u, 32u, 33u, 95u, 96u, 97u, 255u,
                        256u, 257u, 1000u}) {
    Rng r(n * 7919u + 1);
    std::vector<std::uint32_t> v(n);
    for (auto& x : v) x = static_cast<std::uint32_t>(r.next());
    out.push_back(v);
    out.push_back(std::vector<std::uint32_t>(n, 7u));
    out.push_back([n] { std::vector<std::uint32_t> s(n); for (std::size_t i = 0; i < n; ++i) s[i] = static_cast<std::uint32_t>(i); return s; }());
    out.push_back([n] { std::vector<std::uint32_t> s(n); for (std::size_t i = 0; i < n; ++i) s[i] = static_cast<std::uint32_t>(n - i); return s; }());
  }
  return out;
}
template <>
std::vector<std::vector<std::uint64_t>> adversarial<std::uint64_t>() {
  std::vector<std::vector<std::uint64_t>> out;
  for (std::size_t n : {0u, 1u, 2u, 3u, 7u, 15u, 16u, 17u, 31u, 32u, 33u, 95u, 96u, 97u, 255u,
                        256u, 257u, 1000u}) {
    Rng r(n * 7919u + 2);
    std::vector<std::uint64_t> v(n);
    for (auto& x : v) x = r.next();
    out.push_back(v);
    out.push_back(std::vector<std::uint64_t>(n, 7ull));
    out.push_back([n] { std::vector<std::uint64_t> s(n); for (std::size_t i = 0; i < n; ++i) s[i] = i; return s; }());
    out.push_back([n] { std::vector<std::uint64_t> s(n); for (std::size_t i = 0; i < n; ++i) s[i] = n - i; return s; }());
  }
  return out;
}
template <>
std::vector<std::vector<std::string>> adversarial<std::string>() {
  std::vector<std::vector<std::string>> out;
  for (std::size_t n : {0u, 1u, 2u, 3u, 7u, 15u, 16u, 17u, 31u, 32u, 33u, 95u, 96u, 97u, 255u,
                        256u, 257u, 1000u}) {
    Rng r(n * 7919u + 3);
    std::vector<std::string> v(n);
    for (auto& x : v) x = random_letters(r, 1 + r.below(31));
    out.push_back(v);
    out.push_back(std::vector<std::string>(n, std::string("same_key")));
    out.push_back(std::vector<std::string>(n, std::string()));  // all empty
    // strings that are prefixes of one another, and a shared long prefix
    std::vector<std::string> pre(n), shared(n);
    for (std::size_t i = 0; i < n; ++i) {
      pre[i] = std::string(i % 12, 'z');
      shared[i] = std::string(40, 'p') + static_cast<char>('a' + i % 26);
    }
    out.push_back(pre);
    out.push_back(shared);
  }
  return out;
}

// Runs every sorter of one key type over the adversarial set. Returns the
// number of failures and prints the first few.
template <class T>
static int run_correctness(Key key) {
  int failures = 0, checks = 0;
  const std::vector<Algo>& reg = build_registry();
  const auto cases = adversarial<T>();
  for (const auto& c : cases) {
    for (const auto& a : reg) {
      if (a.key != key) continue;
      ++checks;
      if (!check_one(a, c)) {
        if (failures < 5)
          std::fprintf(stderr, "[correctness] FAIL %s on a %zu-key case\n", a.name, c.size());
        ++failures;
      }
    }
  }
  std::printf("[correctness] %-3s %5d checks, %d failures\n", key_name(key), checks, failures);
  return failures;
}

// ===========================================================================
// 6. Hardware counters
//    Cycles, last-level cache misses and branch mispredictions, counted around
//    the sort call only. This block is Linux specific and completely optional:
//    whatever the kernel refuses is recorded as 0 and the run carries on, so a
//    machine without perf support still produces a full timing CSV.
// ===========================================================================
#include <linux/perf_event.h>
#include <sys/ioctl.h>
#include <sys/syscall.h>
#include <unistd.h>

struct Counters {
  int fd[3] = {-1, -1, -1};
  std::uint64_t value[3] = {0, 0, 0};
  const char* why = "";

  static int open_one(std::uint64_t type, std::uint64_t config) {
    perf_event_attr attr;
    std::memset(&attr, 0, sizeof(attr));
    attr.type = type;
    attr.size = sizeof(attr);
    attr.config = config;
    attr.disabled = 1;
    attr.exclude_kernel = 1;  // user space only: that is what paranoid=2 allows
    attr.exclude_hv = 1;
    attr.read_format = PERF_FORMAT_TOTAL_TIME_ENABLED | PERF_FORMAT_TOTAL_TIME_RUNNING;
    return static_cast<int>(syscall(__NR_perf_event_open, &attr, 0, -1, -1, 0UL));
  }

  void open_all() {
    fd[0] = open_one(PERF_TYPE_HARDWARE, PERF_COUNT_HW_CPU_CYCLES);
    fd[1] = open_one(PERF_TYPE_HARDWARE, PERF_COUNT_HW_CACHE_MISSES);
    fd[2] = open_one(PERF_TYPE_HARDWARE, PERF_COUNT_HW_BRANCH_MISSES);
    if (fd[0] < 0 && fd[1] < 0 && fd[2] < 0) why = "perf_event_open refused";
  }
  bool usable() const { return fd[0] >= 0 || fd[1] >= 0 || fd[2] >= 0; }
  void start() {
    for (int f : fd) if (f >= 0) { ioctl(f, PERF_EVENT_IOC_RESET, 0); ioctl(f, PERF_EVENT_IOC_ENABLE, 0); }
  }
  void stop() {
    for (int i = 2; i >= 0; --i) {
      if (fd[i] < 0) { value[i] = 0; continue; }
      ioctl(fd[i], PERF_EVENT_IOC_DISABLE, 0);
      std::uint64_t buf[3] = {0, 0, 0};
      if (::read(fd[i], buf, sizeof(buf)) < 8) { value[i] = 0; continue; }
      // The kernel multiplexes counters when there are more events than
      // registers; scale the count up to the full window when it does.
      value[i] = (buf[2] > 0 && buf[2] < buf[1])
                     ? static_cast<std::uint64_t>(buf[0] * (long double)buf[1] / buf[2] + 0.5L)
                     : buf[0];
    }
  }
};

// ===========================================================================
// 7. The harness
//
//    Per instance: build the input from its seed (untimed), sort a copy with
//    std::stable_sort and keep its checksum (untimed), then for each repetition
//    block shuffle the algorithm order and time each sort on a fresh copy.
//
//    The shuffle is the point: whoever goes first in a block pays the cold cache
//    and the frequency ramp, so a fixed order would hand a permanent penalty to
//    one algorithm. The shuffle seed comes from the instance and the block
//    number, so the order is reproducible from the CSV.
//
//    Warm-up blocks run first (phase=warmup) and are dropped by the analysis.
//    They exist so the radix scratch buffer is allocated and its pages touched,
//    and so the first timed block is not the first thing the process ever does.
// ===========================================================================
static std::uint64_t checksum(const std::vector<std::uint32_t>& v) {
  return fnv(v.data(), v.size() * sizeof(std::uint32_t));
}
static std::uint64_t checksum(const std::vector<std::uint64_t>& v) {
  return fnv(v.data(), v.size() * sizeof(std::uint64_t));
}
static std::uint64_t checksum(const std::vector<std::string>& v) {
  std::uint64_t h = 0xCBF29CE484222325ULL;
  for (const auto& s : v) {  // fold the length in, so {"ab","c"} != {"a","bc"}
    const std::uint64_t len = s.size();
    h = fnv(&len, sizeof(len), h);
    h = fnv(s.data(), s.size(), h);
  }
  return h;
}

struct Options {
  const char* out = "results.csv";
  long long instances = 5;
  int warmups = 1;
  int reps = 3;
  std::uint64_t seed = 20261217ULL;
};

template <class T>
static void generate(std::vector<T>* v, Dist d, std::size_t n, std::uint64_t seed) {
  Rng rng(seed);
  v->resize(n);
  // if constexpr, not a plain if: each generator only compiles for its own
  // element type, so the unused branch has to be discarded, not just skipped.
  if constexpr (std::is_same_v<T, std::string>) {
    generate_strings(v, d, rng);
  } else {
    generate_numeric(v, d, rng);
  }
}

template <class T>
static void run_cell(Key key, Dist d, std::size_t n, std::size_t inst, const Options& opt,
                     const std::vector<Algo>& reg, Counters* perf, std::FILE* csv, long long* rows,
                     long long* invalid) {
  char instance[96];
  std::snprintf(instance, sizeof(instance), "%s_%s_n%zu_i%02zu", key_name(key), dist_name(d), n,
                inst);
  const std::uint64_t seed = opt.seed ^ (static_cast<std::uint64_t>(key) << 56) ^ (n * 1000003ULL) ^
                             (inst * 7919ULL) ^ fnv(dist_name(d), std::strlen(dist_name(d)));

  std::vector<T> pristine;
  generate(&pristine, d, n, seed);

  // The reference answer, computed once and never timed.
  std::vector<T> ref = pristine;
  std::stable_sort(ref.begin(), ref.end());
  const std::uint64_t ref_sum = checksum(ref);
  ref.clear();
  ref.shrink_to_fit();

  std::vector<const Algo*> algos;  // the sorters that apply to this key type
  for (const auto& a : reg)
    if (a.key == key) algos.push_back(&a);

  std::vector<T> work;
  const int blocks = opt.warmups + opt.reps;
  for (int block = 1; block <= blocks; ++block) {
    const bool warmup = block <= opt.warmups;
    std::vector<std::size_t> order(algos.size());
    for (std::size_t i = 0; i < order.size(); ++i) order[i] = i;
    Rng shuf(seed ^ (static_cast<std::uint64_t>(block) * 0x2545F4914F6CDD1DULL));
    for (std::size_t i = order.size(); i > 1; --i) std::swap(order[i - 1], order[shuf.below(i)]);

    for (std::size_t idx : order) {
      const Algo& a = *algos[idx];
      work = pristine;  // a fresh copy every run, outside the timed window
      perf->start();
      const std::int64_t t0 = now_ns();
      a.run(work.data(), work.size());
      const std::int64_t t1 = now_ns();
      perf->stop();
      // Validation, deliberately outside the timed window.
      const bool ok = checksum(work) == ref_sum && std::is_sorted(work.begin(), work.end());
      if (!ok) ++*invalid;
      std::fprintf(csv, "%s,%s,%s,%zu,%s,%d,%s,%lld,%d,%llu,%llu,%llu\n", instance, a.name,
                   key_name(key), n, dist_name(d), block, warmup ? "warmup" : "timed",
                   static_cast<long long>(t1 - t0), ok ? 1 : 0,
                   static_cast<unsigned long long>(perf->value[1]),
                   static_cast<unsigned long long>(perf->value[2]),
                   static_cast<unsigned long long>(perf->value[0]));
      ++*rows;
    }
    std::fflush(csv);
  }
  std::printf("[bench] %-40s n=%-9zu\n", instance, n);
  std::fflush(stdout);
}

// ===========================================================================
// 8. main
// ===========================================================================
static void usage() {
  std::printf(
      "usage: ./sortbench [options]\n"
      "  --out FILE        results CSV (default results.csv)\n"
      "  --instances N     instances per cell (default 5)\n"
      "  --warmups N       warm-up blocks (default 1)\n"
      "  --reps N          timed blocks (default 3)\n"
      "  --seed N          master seed (default 20261217)\n"
      "  --help\n"
      "\nThe grid: u32 and u64 at 10^5, 10^6, 10^7; strings at 10^5 and 10^6;\n"
      "five distributions; every sorter that applies to the key type.\n");
}

int main(int argc, char** argv) {
  Options opt;
  for (int i = 1; i < argc; ++i) {
    const std::string a = argv[i];
    auto next = [&](long long fallback) {
      return (i + 1 < argc) ? std::strtoll(argv[++i], nullptr, 10) : fallback;
    };
    if (a == "--out" && i + 1 < argc) opt.out = argv[++i];
    else if (a == "--instances") opt.instances = next(opt.instances);
    else if (a == "--warmups") opt.warmups = static_cast<int>(next(opt.warmups));
    else if (a == "--reps") opt.reps = static_cast<int>(next(opt.reps));
    else if (a == "--seed") opt.seed = static_cast<std::uint64_t>(next((long long)opt.seed));
    else if (a == "--help" || a == "-h") { usage(); return 0; }
    else { std::fprintf(stderr, "unknown option %s\n", a.c_str()); usage(); return 2; }
  }

  const std::vector<Algo> reg = build_registry();
#ifdef SORTBENCH_HAVE_IPS4O
  const char* ips_state = "enabled";
#else
  const char* ips_state = "disabled (build with -DSORTBENCH_HAVE_IPS4O to add it)";
#endif
  std::printf("[sortbench] %zu sorter/key-type pairs, IPS4o %s\n", reg.size(), ips_state);

  // ---- correctness before any timing -------------------------------------
  int failures = 0;
  failures += run_correctness<std::uint32_t>(Key::U32);
  failures += run_correctness<std::uint64_t>(Key::U64);
  failures += run_correctness<std::string>(Key::Str);
  if (failures > 0) {
    std::fprintf(stderr, "[sortbench] %d failing correctness checks: fix that before timing\n",
                 failures);
    return 1;
  }

  Counters perf;
  perf.open_all();
  if (perf.usable())
    std::printf("[bench] hardware counters: cycles=%s cache_misses=%s branch_misses=%s\n",
                perf.fd[0] >= 0 ? "on" : "off", perf.fd[1] >= 0 ? "on" : "off",
                perf.fd[2] >= 0 ? "on" : "off");
  else
    std::printf("[bench] no hardware counters (%s); the counter columns stay 0. "
                "Try: sudo sysctl -w kernel.perf_event_paranoid=1\n", perf.why);

  std::FILE* csv = std::fopen(opt.out, "w");
  if (!csv) {
    std::fprintf(stderr, "cannot write %s\n", opt.out);
    return 1;
  }
  std::fprintf(csv,
               "instance,algorithm,key_type,size,distribution,repetition,phase,nanoseconds,"
               "validity,cache_misses,branch_misses,cycles\n");

  const std::size_t numeric_sizes[] = {100000, 1000000, 10000000};
  const std::size_t string_sizes[] = {100000, 1000000};
  const std::int64_t start = now_ns();
  long long rows = 0, invalid = 0;

  for (Key key : {Key::U32, Key::U64, Key::Str}) {
    const std::size_t* sizes = (key == Key::Str) ? string_sizes : numeric_sizes;
    const std::size_t count = (key == Key::Str) ? 2 : 3;
    for (std::size_t si = 0; si < count; ++si) {
      for (Dist d : kDists) {
        for (long long inst = 0; inst < opt.instances; ++inst) {
          const std::size_t idx = static_cast<std::size_t>(inst);
          switch (key) {
            case Key::U32:
              run_cell<std::uint32_t>(key, d, sizes[si], idx, opt, reg, &perf, csv, &rows, &invalid);
              break;
            case Key::U64:
              run_cell<std::uint64_t>(key, d, sizes[si], idx, opt, reg, &perf, csv, &rows, &invalid);
              break;
            case Key::Str:
              run_cell<std::string>(key, d, sizes[si], idx, opt, reg, &perf, csv, &rows, &invalid);
              break;
          }
        }
      }
    }
  }
  std::fclose(csv);
  const double secs = static_cast<double>(now_ns() - start) / 1e9;
  std::printf("[sortbench] %lld rows, %lld invalid, %.1f s -> %s\n", rows, invalid, secs, opt.out);
  if (invalid > 0) {
    std::fprintf(stderr, "[sortbench] %lld runs produced an invalid result; do not use those rows\n",
                 invalid);
    return 1;
  }
  return 0;
}
