// Exact-integer certified shape-DP verifier for PC-90645 (p_th >= 1/100).
//
// C++17 (requires a 64-bit compiler supporting unsigned __int128, e.g. GCC or
// Clang). Integer-only arithmetic (no IEEE reals); all runtime checks call
// require() and exit nonzero on failure.
// Every fixed-point quantity is an unsigned 128-bit integer representing
// x * 2^{-88}, with overflow-checked exact addition and strictly upward-rounded
// multiplication and division.
//
// Phase 1 (deterministic warm-up, integer-only): iterates the S_3-orbit shape
//   recurrence to find a candidate kept set K_P and candidate supersolution
//   (P_cert, vf1_cert, vf2_cert, vw1_cert).
// Phase 2 (certified verification):
//   (a) Runs one exact upward-rounded step F(P_cert) on fixed K_P, recording
//       the exact kept intermediate sets K_Q, K_T, K_dA[0..3], K_M0, K_dR[0..2]
//       and all exit weights, and verifies P_out[s] <= P_cert[s] for every
//       s in K_P as well as vf1_out <= vf1_cert, vf2_out <= vf2_cert,
//       vw1_out <= vw1_cert.
//   (b) Re-runs the exact same step in RECORD=true mode, verifying that every
//       output probability and exit matches (a) bit-for-bit, while recording
//       the exact upward-rounded linear transition edges (32-bit normalized
//       dyadic mantissa, relative error <= 2^{-31}) and source vectors.
//   (c) Iterates the linear recurrence in exact upward-rounded 2^{-88}
//       arithmetic for:
//         - D^{(t)} (t = 0..A_max): exact age-t density bound (exiting vw1 at
//           age A_max - 1 and Q/vf2/vw1 at age A_max);
//         - N^{(t)} (t = 0..A_max): support-count by height-lag t, yielding
//           gx0, gx1[t], gx2[t] for the backward-shortcut kernel g_X(lambda);
//         - B^{(t)} (t = 0..A_max-1, base mu_b): backward span MGF;
//         - BX^{(t)} (t = 0..A_max-1, base mu_p): coordinate-0 shortcut kernel;
//         - F^{(t)} (t = 0..A_max-1, base mu_f): forward span MGF.

#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <utility>
#include <vector>

#ifndef __SIZEOF_INT128__
#error "This verifier requires a 64-bit compiler with unsigned __int128."
#endif

__extension__ using u128 = unsigned __int128;

namespace {

[[noreturn]] void fail(const char* msg) {
  std::fprintf(stderr, "VERIFY_DP FAILED: %s\n", msg);
  std::exit(1);
}

inline void require(bool cond, const char* msg) {
  if (!cond) fail(msg);
}

// --- Exact upward-rounded 128-bit fixed-point arithmetic (scale 2^88) ---

constexpr int SHIFT = 88;
constexpr u128 ONE = static_cast<u128>(1) << SHIFT;
constexpr u128 LOW_MASK = ONE - 1;
constexpr u128 U128_MAX = ~static_cast<u128>(0);

inline int pop64(uint64_t x) { return __builtin_popcountll(x); }
inline int pop32(uint32_t x) { return __builtin_popcount(x); }
inline int ctz64(uint64_t x) { return __builtin_ctzll(x); }
inline int ctz32(uint32_t x) { return __builtin_ctz(x); }

inline int bitlen128(u128 x) {
  uint64_t hi = static_cast<uint64_t>(x >> 64);
  if (hi) return 128 - __builtin_clzll(hi);
  uint64_t lo = static_cast<uint64_t>(x);
  if (lo) return 64 - __builtin_clzll(lo);
  return 0;
}

inline u128 add_chk(u128 a, u128 b) {
  u128 s = a + b;
  if (s < a) fail("u128 add overflow");
  return s;
}

inline void add_to(u128& a, u128 b) { a = add_chk(a, b); }

inline u128 mul_u64_chk(u128 a, uint64_t b) {
  if (a == 0 || b == 0) return 0;
  uint64_t a0 = static_cast<uint64_t>(a);
  uint64_t a1 = static_cast<uint64_t>(a >> 64);
  u128 p0 = static_cast<u128>(a0) * b;
  u128 p1 = static_cast<u128>(a1) * b + (p0 >> 64);
  if (p1 >> 64) fail("mul_u64 overflow");
  return (p1 << 64) | static_cast<uint64_t>(p0);
}

inline void mul256(u128 a, u128 b, u128& hi, u128& lo) {
  uint64_t a0 = static_cast<uint64_t>(a);
  uint64_t a1 = static_cast<uint64_t>(a >> 64);
  uint64_t b0 = static_cast<uint64_t>(b);
  uint64_t b1 = static_cast<uint64_t>(b >> 64);
  u128 p00 = static_cast<u128>(a0) * b0;
  u128 p01 = static_cast<u128>(a0) * b1;
  u128 p10 = static_cast<u128>(a1) * b0;
  u128 p11 = static_cast<u128>(a1) * b1;
  u128 mid = (p00 >> 64) + static_cast<uint64_t>(p01) + static_cast<uint64_t>(p10);
  lo = (mid << 64) | static_cast<uint64_t>(p00);
  hi = p11 + (p01 >> 64) + (p10 >> 64) + (mid >> 64);
}

// ceil(a * b / 2^88)
inline u128 mul_up(u128 a, u128 b) {
  if (a == 0 || b == 0) return 0;
  u128 hi, lo;
  mul256(a, b, hi, lo);
  if (hi >> SHIFT) fail("mul_up overflow");
  u128 q = (hi << (128 - SHIFT)) | (lo >> SHIFT);
  if (lo & LOW_MASK) {
    if (q == U128_MAX) fail("mul_up round overflow");
    ++q;
  }
  return q;
}

inline u128 div_up_u64(u128 a, uint64_t d) {
  require(d > 0, "div_up by zero");
  if (a == 0) return 0;
  u128 q = a / d;
  if (a % d) ++q;
  return q;
}

// ceil(num * 2^88 / den) for uint64_t num, den (den > 0).
u128 from_rat_up(uint64_t num, uint64_t den) {
  require(den > 0, "from_rat_up den=0");
  if (num == 0) return 0;
  // Exact 256-bit-free long division: num = q0 * den + r0, then shift r0 by 88.
  u128 q0 = num / den;
  u128 r0 = num % den;
  require((q0 >> (128 - SHIFT)) == 0, "from_rat_up overflow");
  // Shift r0 by 44 twice (r0 < 2^64, so r0 << 44 < 2^108).
  u128 t1 = r0 << 44;
  u128 q1 = t1 / den;
  u128 r1 = t1 % den;
  u128 t2 = r1 << 44;
  u128 q2 = t2 / den;
  u128 r2 = t2 % den;
  u128 res = (q0 << 88) | (q1 << 44) | q2;
  if (r2) res = add_chk(res, 1);
  return res;
}

struct Dy64 {
  uint64_t m;
  int16_t e;  // represents m * 2^e (m == 0 => 0)
};

struct Dy32 {
  uint32_t m;
  int16_t e;  // represents m * 2^e (m == 0 => 0)
};

inline Dy32 dy32_from_dy64_up(Dy64 a) {
  if (a.m == 0) return {0, 0};
  int bl = 64 - __builtin_clzll(a.m);
  if (bl <= 32) return {static_cast<uint32_t>(a.m), a.e};
  int sh = bl - 32;
  uint64_t q = a.m >> sh;
  if (a.m & ((1ULL << sh) - 1)) ++q;
  if (q >> 32) {
    q >>= 1;
    ++sh;
  }
  int ne = static_cast<int>(a.e) + sh;
  require(ne >= -30000 && ne <= 30000, "dy32 exp range");
  return {static_cast<uint32_t>(q), static_cast<int16_t>(ne)};
}

inline Dy64 dy64_from_u128_up(u128 x, int e) {
  if (x == 0) return {0, 0};
  int bl = bitlen128(x);
  if (bl <= 64) {
    require(e >= -30000 && e <= 30000, "dy64 exp range");
    return {static_cast<uint64_t>(x), static_cast<int16_t>(e)};
  }
  int sh = bl - 64;
  u128 q = x >> sh;
  u128 mask = (static_cast<u128>(1) << sh) - 1;
  if (x & mask) ++q;
  if (q >> 64) {
    // q == 2^64
    q >>= 1;
    ++sh;
  }
  int ne = e + sh;
  require(ne >= -30000 && ne <= 30000, "dy64 exp range");
  return {static_cast<uint64_t>(q), static_cast<int16_t>(ne)};
}

inline Dy64 dy64_mul_up(Dy64 a, Dy64 b) {
  if (a.m == 0 || b.m == 0) return {0, 0};
  u128 p = static_cast<u128>(a.m) * static_cast<u128>(b.m);
  return dy64_from_u128_up(p, static_cast<int>(a.e) + static_cast<int>(b.e));
}

Dy64 dy64_from_rat_up(uint64_t num, uint64_t den) {
  require(den > 0, "dy64_from_rat_up den=0");
  if (num == 0) return {0, 0};
  u128 q0 = num / den;
  u128 r0 = num % den;
  // Compute ceil(num * 2^64 / den)
  u128 t = r0 << 64;
  u128 q1 = t / den;
  u128 r1 = t % den;
  u128 res = (q0 << 64) | q1;
  if (r1) res = add_chk(res, 1);
  return dy64_from_u128_up(res, -64);
}

// Upward-rounded 32-bit dyadic for x * 2^{-88}.
inline void to_dy32_up(u128 x, uint32_t& wm, int16_t& we) {
  if (x == 0) {
    wm = 0;
    we = 0;
    return;
  }
  int bl = bitlen128(x);
  if (bl <= 32) {
    wm = static_cast<uint32_t>(x);
    we = static_cast<int16_t>(-SHIFT);
    return;
  }
  int sh = bl - 32;
  u128 q = x >> sh;
  u128 mask = (static_cast<u128>(1) << sh) - 1;
  if (x & mask) ++q;
  if (q >> 32) {
    q >>= 1;
    ++sh;
  }
  wm = static_cast<uint32_t>(q);
  we = static_cast<int16_t>(sh - SHIFT);
}

// ceil(a * m * 2^e) for u128 a (scaled by 2^88), uint64_t m, int e.
inline u128 mul_dy64_up(u128 a, uint64_t m, int e) {
  if (a == 0 || m == 0) return 0;
  uint64_t a0 = static_cast<uint64_t>(a);
  uint64_t a1 = static_cast<uint64_t>(a >> 64);
  u128 p0 = static_cast<u128>(a0) * m;
  u128 p1 = static_cast<u128>(a1) * m + (p0 >> 64);
  // 192-bit product: (p_hi << 128) | p_lo
  uint64_t p_hi = static_cast<uint64_t>(p1 >> 64);
  u128 p_lo = (p1 << 64) | static_cast<uint64_t>(p0);
  if (e >= 0) {
    if (p_hi != 0 || e >= 128) fail("mul_dy64_up left overflow");
    if (e > 0 && (p_lo >> (128 - e)) != 0) fail("mul_dy64_up left overflow");
    return p_lo << e;
  }
  int sh = -e;
  if (sh >= 64 && sh < 128) {
    u128 q = (static_cast<u128>(p_hi) << (128 - sh)) | (p_lo >> sh);
    u128 mask = (static_cast<u128>(1) << sh) - 1;
    if (p_lo & mask) {
      if (q == U128_MAX) fail("mul_dy64_up round overflow");
      ++q;
    }
    return q;
  }
  if (sh >= 192) return 1;  // product > 0, so ceil is 1
  if (sh >= 128) {
    int s2 = sh - 128;
    uint64_t q = p_hi >> s2;
    bool rem = (p_lo != 0) || (s2 > 0 && (p_hi & ((1ULL << s2) - 1)) != 0);
    return static_cast<u128>(q) + (rem ? 1 : 0);
  }
  // 1 <= sh <= 63
  if ((p_hi >> sh) != 0) fail("mul_dy64_up right overflow");
  u128 q = (static_cast<u128>(p_hi) << (128 - sh)) | (p_lo >> sh);
  u128 mask = (static_cast<u128>(1) << sh) - 1;
  if (p_lo & mask) {
    if (q == U128_MAX) fail("mul_dy64_up round overflow");
    ++q;
  }
  return q;
}

std::string u128_str(u128 x) {
  if (x == 0) return "0";
  char buf[64];
  int pos = 0;
  while (x > 0) {
    buf[pos++] = static_cast<char>('0' + static_cast<int>(x % 10));
    x /= 10;
  }
  std::reverse(buf, buf + pos);
  return std::string(buf, static_cast<size_t>(pos));
}

// --- Compact 48-byte canonical shape representation ---
// S_max <= 22, span_max <= 15. Each point is packed as (x << 4) | y in [0,255].
// X at local h=0, F1 at h=1, F2 at h=2, W at h=-1.
// nX + nF1 + nF2 <= 22, nW <= 22 => total <= 44 bytes. Unused bytes are 0.

struct Mask {
  uint64_t w[4];
  inline int cmp(const Mask& o) const {
    if (w[0] != o.w[0]) return w[0] < o.w[0] ? -1 : 1;
    if (w[1] != o.w[1]) return w[1] < o.w[1] ? -1 : 1;
    if (w[2] != o.w[2]) return w[2] < o.w[2] ? -1 : 1;
    if (w[3] != o.w[3]) return w[3] < o.w[3] ? -1 : 1;
    return 0;
  }
  inline void set(int x, int y) {
    int b = (x << 4) | y;
    w[b >> 6] |= 1ULL << (b & 63);
  }
  inline int pop() const {
    return pop64(w[0]) + pop64(w[1]) + pop64(w[2]) + pop64(w[3]);
  }
};

struct alignas(8) State {
  uint8_t nX, nF1, nF2, nW;
  uint8_t pts[44];
  inline bool empty() const { return (nX | nF1 | nF2 | nW) == 0; }
  inline bool operator==(const State& o) const {
    return std::memcmp(this, &o, sizeof(State)) == 0;
  }
  inline bool operator<(const State& o) const {
    return std::memcmp(this, &o, sizeof(State)) < 0;
  }
};
static_assert(sizeof(State) == 48, "State must be 48 bytes");

inline uint64_t hstate(const State& s) {
  uint64_t w[6];
  std::memcpy(w, &s, 48);
  uint64_t h = 0x123456789abcdef0ULL;
  for (int i = 0; i < 6; ++i) {
    h = (h ^ w[i]) * 0x9e3779b97f4a7c15ULL;
  }
  return h ^ (h >> 30);
}

struct PMap {
  struct Slot {
    State k;
    u128 v;
  };
  static_assert(sizeof(Slot) == 64, "PMap::Slot must be 64 bytes");
  std::vector<Slot> tab;
  size_t sz = 0;
  size_t mask = 0;
  explicit PMap(size_t cap = 4096) { init(cap); }
  void init(size_t cap) {
    size_t c = 1024;
    while (c < cap) c <<= 1;
    tab.assign(c, Slot{});
    sz = 0;
    mask = c - 1;
  }
  void release() {
    std::vector<Slot>().swap(tab);
    sz = 0;
    mask = 0;
  }
  void clear() {
    if (tab.size() > (1u << 23) && sz < (1u << 19)) {
      init(1u << 20);
      return;
    }
    std::memset(tab.data(), 0, tab.size() * sizeof(Slot));
    sz = 0;
  }
  void rehash(size_t nc) {
    std::vector<Slot> old = std::move(tab);
    tab.assign(nc, Slot{});
    mask = nc - 1;
    for (const auto& s : old) {
      if (!s.k.empty()) {
        size_t i = hstate(s.k) & mask;
        while (!tab[i].k.empty()) i = (i + 1) & mask;
        tab[i] = s;
      }
    }
  }
  inline void add(const State& k, u128 v) {
    if (v == 0) return;
    if (sz * 2 >= tab.size()) rehash(tab.size() * 2);
    size_t i = hstate(k) & mask;
    while (true) {
      if (tab[i].k.empty()) {
        tab[i].k = k;
        tab[i].v = v;
        ++sz;
        return;
      }
      if (tab[i].k == k) {
        add_to(tab[i].v, v);
        return;
      }
      i = (i + 1) & mask;
    }
  }
  inline u128 get(const State& k) const {
    size_t i = hstate(k) & mask;
    while (true) {
      if (tab[i].k.empty()) return 0;
      if (tab[i].k == k) return tab[i].v;
      i = (i + 1) & mask;
    }
  }
};

constexpr uint32_t NO_IDX = UINT32_MAX;

struct IdxMap {
  struct Slot {
    State k;
    uint32_t idx;
    uint32_t pad;
  };
  std::vector<Slot> tab;
  size_t mask = 0;
  void build(const std::vector<std::pair<u128, State>>& vec) {
    size_t c = 64;
    while (c < vec.size() * 2 + 16) c <<= 1;
    tab.assign(c, Slot{});
    mask = c - 1;
    for (size_t j = 0; j < vec.size(); ++j) {
      size_t i = hstate(vec[j].second) & mask;
      while (!tab[i].k.empty()) i = (i + 1) & mask;
      tab[i].k = vec[j].second;
      tab[i].idx = static_cast<uint32_t>(j);
    }
  }
  inline uint32_t find(const State& k) const {
    size_t i = hstate(k) & mask;
    while (true) {
      if (tab[i].k.empty()) return NO_IDX;
      if (tab[i].k == k) return tab[i].idx;
      i = (i + 1) & mask;
    }
  }
  void release() {
    std::vector<Slot>().swap(tab);
    mask = 0;
  }
};

struct Pt3 {
  int8_t x, y, z;
};

constexpr int EX[3] = {1, 0, 0};
constexpr int EY[3] = {0, 1, 0};
constexpr int PX[3] = {0, 1, 1};
constexpr int PY[3] = {1, 0, 1};
constexpr int DX6[6] = {1, -1, 0, 0, 1, -1};
constexpr int DY6[6] = {0, 0, 1, -1, -1, 1};
constexpr int PM[6][3] = {
    {0, 1, 2}, {1, 0, 2}, {1, 2, 0}, {2, 1, 0}, {2, 0, 1}, {0, 2, 1}};

inline int coord(const Pt3& p, int c) {
  return c == 0 ? p.x : (c == 1 ? p.y : p.z);
}

inline void bbox_of(const Pt3* pX, int nX, const Pt3* pF1, int nF1,
                    const Pt3* pF2, int nF2, const Pt3* pW, int nW,
                    int lo[3], int hi[3]) {
  int l0 = 1000, u0 = -1000, l1 = 1000, u1 = -1000, l2 = 1000, u2 = -1000;
  auto upd = [&](const Pt3* p, int n) {
    for (int i = 0; i < n; ++i) {
      if (p[i].x < l0) l0 = p[i].x;
      if (p[i].x > u0) u0 = p[i].x;
      if (p[i].y < l1) l1 = p[i].y;
      if (p[i].y > u1) u1 = p[i].y;
      if (p[i].z < l2) l2 = p[i].z;
      if (p[i].z > u2) u2 = p[i].z;
    }
  };
  upd(pX, nX);
  upd(pF1, nF1);
  upd(pF2, nF2);
  upd(pW, nW);
  lo[0] = l0; lo[1] = l1; lo[2] = l2;
  hi[0] = u0; hi[1] = u1; hi[2] = u2;
}

inline uint8_t dump_mask(const Mask& m, uint8_t* dst, int& pos) {
  int start = pos;
  for (int k = 0; k < 4; ++k) {
    uint64_t v = m.w[k];
    while (v) {
      int b = (k << 6) + ctz64(v);
      v &= v - 1;
      dst[pos++] = static_cast<uint8_t>(b);
    }
  }
  return static_cast<uint8_t>(pos - start);
}

inline bool canon_ex(const Pt3* pX, int nX, const Pt3* pF1, int nF1,
                     const Pt3* pF2, int nF2, const Pt3* pW, int nW,
                     int span_max, State& out, int lo[3], int hi[3],
                     int& best_pm) {
  bbox_of(pX, nX, pF1, nF1, pF2, nF2, pW, nW, lo, hi);
  if (hi[0] - lo[0] > span_max || hi[1] - lo[1] > span_max ||
      hi[2] - lo[2] > span_max) {
    return false;
  }
  Mask bX{}, bF1{}, bF2{}, bW{};
  best_pm = 0;
  for (int pm = 0; pm < 6; ++pm) {
    int c0 = PM[pm][0], c1 = PM[pm][1];
    int lc0 = lo[c0], lc1 = lo[c1];
    auto fill = [&](const Pt3* p, int n, Mask& m) {
      for (int i = 0; i < n; ++i) {
        m.set(coord(p[i], c0) - lc0, coord(p[i], c1) - lc1);
      }
    };
    Mask sX{}, sF1{}, sF2{}, sW{};
    fill(pX, nX, sX);
    if (pm > 0) {
      int c = sX.cmp(bX);
      if (c > 0) continue;
      if (c == 0) {
        fill(pF1, nF1, sF1);
        c = sF1.cmp(bF1);
        if (c > 0) continue;
        if (c == 0) {
          fill(pF2, nF2, sF2);
          c = sF2.cmp(bF2);
          if (c > 0) continue;
          if (c == 0) {
            fill(pW, nW, sW);
            if (sW.cmp(bW) >= 0) continue;
          } else {
            fill(pW, nW, sW);
          }
        } else {
          fill(pF2, nF2, sF2);
          fill(pW, nW, sW);
        }
      } else {
        fill(pF1, nF1, sF1);
        fill(pF2, nF2, sF2);
        fill(pW, nW, sW);
      }
    } else {
      fill(pF1, nF1, sF1);
      fill(pF2, nF2, sF2);
      fill(pW, nW, sW);
    }
    bX = sX; bF1 = sF1; bF2 = sF2; bW = sW;
    best_pm = pm;
  }
  out = State{};
  int pos = 0;
  require(bX.pop() + bF1.pop() + bF2.pop() <= 22 && bW.pop() <= 22,
          "canon_ex size overflow");
  out.nX = dump_mask(bX, out.pts, pos);
  out.nF1 = dump_mask(bF1, out.pts, pos);
  out.nF2 = dump_mask(bF2, out.pts, pos);
  out.nW = dump_mask(bW, out.pts, pos);
  return true;
}

inline void unpack_state(const State& s, Pt3* pX, Pt3* pF1, Pt3* pF2, Pt3* pW) {
  int pos = 0;
  for (int i = 0; i < s.nX; ++i) {
    int b = s.pts[pos++], x = b >> 4, y = b & 15;
    pX[i] = {static_cast<int8_t>(x), static_cast<int8_t>(y),
             static_cast<int8_t>(-x - y)};
  }
  for (int i = 0; i < s.nF1; ++i) {
    int b = s.pts[pos++], x = b >> 4, y = b & 15;
    pF1[i] = {static_cast<int8_t>(x), static_cast<int8_t>(y),
              static_cast<int8_t>(1 - x - y)};
  }
  for (int i = 0; i < s.nF2; ++i) {
    int b = s.pts[pos++], x = b >> 4, y = b & 15;
    pF2[i] = {static_cast<int8_t>(x), static_cast<int8_t>(y),
              static_cast<int8_t>(2 - x - y)};
  }
  for (int i = 0; i < s.nW; ++i) {
    int b = s.pts[pos++], x = b >> 4, y = b & 15;
    pW[i] = {static_cast<int8_t>(x), static_cast<int8_t>(y),
             static_cast<int8_t>(-1 - x - y)};
  }
}

uint8_t aut_mask_of(const State& s) {
  Pt3 pX[32], pF1[32], pF2[32], pW[32];
  unpack_state(s, pX, pF1, pF2, pW);
  int lo[3], hi[3];
  bbox_of(pX, s.nX, pF1, s.nF1, pF2, s.nF2, pW, s.nW, lo, hi);
  uint8_t am = 1;
  for (int pm = 1; pm < 6; ++pm) {
    int c0 = PM[pm][0], c1 = PM[pm][1];
    Mask mX{}, mF1{}, mF2{}, mW{};
    for (int i = 0; i < s.nX; ++i) mX.set(coord(pX[i], c0) - lo[c0], coord(pX[i], c1) - lo[c1]);
    for (int i = 0; i < s.nF1; ++i) mF1.set(coord(pF1[i], c0) - lo[c0], coord(pF1[i], c1) - lo[c1]);
    for (int i = 0; i < s.nF2; ++i) mF2.set(coord(pF2[i], c0) - lo[c0], coord(pF2[i], c1) - lo[c1]);
    for (int i = 0; i < s.nW; ++i) mW.set(coord(pW[i], c0) - lo[c0], coord(pW[i], c1) - lo[c1]);
    State t{};
    int pos = 0;
    t.nX = dump_mask(mX, t.pts, pos);
    t.nF1 = dump_mask(mF1, t.pts, pos);
    t.nF2 = dump_mask(mF2, t.pts, pos);
    t.nW = dump_mask(mW, t.pts, pos);
    if (t == s) am |= static_cast<uint8_t>(1u << pm);
  }
  return am;
}

struct Foot {
  uint32_t A[20];
  uint32_t R[20];
  int nA, nR, nX, nF1, rX;
};

inline void get_foot_pts(const Pt3* pX, int nX, const Pt3* pF1, int nF1,
                         const Pt3* pW, int nW, Foot& ft, bool want_R) {
  std::memset(&ft, 0, sizeof(Foot));
  uint32_t X[20] = {};
  for (int i = 0; i < nX; ++i) {
    int x = pX[i].x + 1, y = pX[i].y + 1;
    X[x] |= 1u << y;
    ft.A[x] |= 3u << y;
    ft.A[x + 1] |= 1u << y;
  }
  for (int i = 0; i < nF1; ++i) {
    int x = pF1[i].x + 1, y = pF1[i].y + 1;
    ft.A[x] |= 1u << y;
  }
  if (want_R) {
    for (int i = 0; i < nX; ++i) {
      int ux = pX[i].x + 1, uy = pX[i].y + 1;
      for (int d = 0; d < 3; ++d) {
        int wx = ux - EX[d], wy = uy - EY[d];
        if (((X[wx + 1] >> wy) & 1u) + ((X[wx] >> (wy + 1)) & 1u) +
                ((X[wx] >> wy) & 1u) ==
            1u) {
          ft.R[wx + PX[d]] |= 1u << (wy + PY[d]);
        }
      }
    }
    for (int i = 0; i < nW; ++i) {
      int x = pW[i].x + 1, y = pW[i].y + 1;
      for (int d = 0; d < 3; ++d) {
        ft.R[x + PX[d]] |= 1u << (y + PY[d]);
      }
    }
  }
  for (int x = 0; x < 20; ++x) {
    ft.R[x] &= ~ft.A[x];
    ft.nA += pop32(ft.A[x]);
    ft.nR += pop32(ft.R[x]);
  }
  int r = 0;
  for (int x = 0; x < 18; ++x) {
    uint32_t u = (X[x] << 1) | (X[x] >> 1);
    if (x > 0) u |= X[x - 1] | (X[x - 1] >> 1);
    if (x < 17) u |= X[x + 1] | (X[x + 1] << 1);
    r += pop32(u & ~X[x]);
  }
  ft.nX = nX;
  ft.nF1 = nF1;
  ft.rX = r;
}

inline void get_foot(const State& s, Foot& ft, bool want_R) {
  Pt3 pX[32], pF1[32], pF2[32], pW[32];
  unpack_state(s, pX, pF1, pF2, pW);
  get_foot_pts(pX, s.nX, pF1, s.nF1, pW, s.nW, ft, want_R);
}

// Precomputed rotated B entry for fast merge_A / merge_R.
struct RotOri {
  Pt3 X[22], F1[22], F2[22], W[22];
  int8_t lo[3], hi[3];
  uint8_t cA, cR;
  std::pair<int8_t, int8_t> pA[96];
  std::pair<int8_t, int8_t> pR[144];
};

struct RotEntry {
  uint8_t nX, nF1, nF2, nW;
  RotOri o[6];
};

void build_rot(const State& s, RotEntry& re, bool want_R) {
  Pt3 bX[32], bF1[32], bF2[32], bW[32];
  unpack_state(s, bX, bF1, bF2, bW);
  re.nX = s.nX; re.nF1 = s.nF1; re.nF2 = s.nF2; re.nW = s.nW;
  for (int ori = 0; ori < 6; ++ori) {
    RotOri& ro = re.o[ori];
    int mx = 1000, my = 1000, c0 = PM[ori][0], c1 = PM[ori][1];
    auto rot = [&](const Pt3* src, int n, Pt3* d) {
      for (int t = 0; t < n; ++t) {
        int a = coord(src[t], c0), b = coord(src[t], c1);
        d[t] = {static_cast<int8_t>(a), static_cast<int8_t>(b), 0};
        if (a < mx) mx = a;
        if (b < my) my = b;
      }
    };
    rot(bX, re.nX, ro.X);
    rot(bF1, re.nF1, ro.F1);
    rot(bF2, re.nF2, ro.F2);
    rot(bW, re.nW, ro.W);
    for (int t = 0; t < re.nX; ++t) {
      ro.X[t].x = static_cast<int8_t>(ro.X[t].x - mx);
      ro.X[t].y = static_cast<int8_t>(ro.X[t].y - my);
      ro.X[t].z = static_cast<int8_t>(-ro.X[t].x - ro.X[t].y);
    }
    for (int t = 0; t < re.nF1; ++t) {
      ro.F1[t].x = static_cast<int8_t>(ro.F1[t].x - mx);
      ro.F1[t].y = static_cast<int8_t>(ro.F1[t].y - my);
      ro.F1[t].z = static_cast<int8_t>(1 - ro.F1[t].x - ro.F1[t].y);
    }
    for (int t = 0; t < re.nF2; ++t) {
      ro.F2[t].x = static_cast<int8_t>(ro.F2[t].x - mx);
      ro.F2[t].y = static_cast<int8_t>(ro.F2[t].y - my);
      ro.F2[t].z = static_cast<int8_t>(2 - ro.F2[t].x - ro.F2[t].y);
    }
    for (int t = 0; t < re.nW; ++t) {
      ro.W[t].x = static_cast<int8_t>(ro.W[t].x - mx);
      ro.W[t].y = static_cast<int8_t>(ro.W[t].y - my);
      ro.W[t].z = static_cast<int8_t>(-1 - ro.W[t].x - ro.W[t].y);
    }
    int lo[3], hi[3];
    bbox_of(ro.X, re.nX, ro.F1, re.nF1, ro.F2, re.nF2, ro.W, re.nW, lo, hi);
    for (int c = 0; c < 3; ++c) {
      ro.lo[c] = static_cast<int8_t>(lo[c]);
      ro.hi[c] = static_cast<int8_t>(hi[c]);
    }
    Foot ft;
    get_foot_pts(ro.X, re.nX, ro.F1, re.nF1, ro.W, re.nW, ft, want_R);
    int cA = 0, cR = 0;
    for (int x = 0; x < 20; ++x) {
      uint32_t u = ft.A[x];
      while (u) {
        int y = ctz32(u);
        u &= u - 1;
        require(cA < 96, "RotOri cA overflow");
        ro.pA[cA++] = {static_cast<int8_t>(x - 1), static_cast<int8_t>(y - 1)};
      }
      if (want_R) {
        u = ft.R[x];
        while (u) {
          int y = ctz32(u);
          u &= u - 1;
          require(cR < 144, "RotOri cR overflow");
          ro.pR[cR++] = {static_cast<int8_t>(x - 1), static_cast<int8_t>(y - 1)};
        }
      }
    }
    ro.cA = static_cast<uint8_t>(cA);
    ro.cR = static_cast<uint8_t>(cR);
  }
}

// --- Triangular-lattice site animals (Redelmeier) ---

std::vector<std::vector<std::pair<State, uint64_t>>> anim_by_k;
std::vector<uint64_t> anim_tot;

void precompute_animals(int K) {
  anim_by_k.assign(static_cast<size_t>(K + 1), {});
  anim_tot.assign(static_cast<size_t>(K + 1), 0);
  std::vector<PMap> fm(static_cast<size_t>(K + 1));
  constexpr int OFF = 16;
  uint8_t seen[32][32] = {};
  for (int x = 0; x < 32; ++x) {
    for (int y = 0; y < 32; ++y) {
      int rx = x - OFF, ry = y - OFF;
      if (rx < 0 || (rx == 0 && ry < 0)) seen[x][y] = 1;
    }
  }
  Pt3 cur[16];
  cur[0] = {0, 0, 0};
  seen[OFF][OFF] = 1;
  Pt3 unt[128];
  int nu = 0;
  for (int d = 0; d < 6; ++d) {
    int nx = DX6[d], ny = DY6[d];
    if (!seen[nx + OFF][ny + OFF]) {
      seen[nx + OFF][ny + OFF] = 1;
      unt[nu++] = {static_cast<int8_t>(nx), static_cast<int8_t>(ny),
                   static_cast<int8_t>(-nx - ny)};
    }
  }
  State s1{};
  int lo[3], hi[3], bpm = 0;
  require(canon_ex(cur, 1, nullptr, 0, nullptr, 0, nullptr, 0, 15, s1, lo, hi, bpm),
          "s1 canon");
  fm[1].add(s1, 1);
  anim_tot[1] = 1;
  auto dfs = [&](auto& self, int sz, int l, int h) -> void {
    if (sz == K - 1) {
      anim_tot[K] += static_cast<uint64_t>(h - l);
      return;
    }
    for (int i = l; i < h; ++i) {
      Pt3 p = unt[i];
      cur[sz] = p;
      int nsz = sz + 1;
      anim_tot[nsz]++;
      State cs{};
      require(canon_ex(cur, nsz, nullptr, 0, nullptr, 0, nullptr, 0, 15, cs, lo, hi, bpm),
              "animal canon");
      fm[nsz].add(cs, 1);
      int nh = h;
      for (int d = 0; d < 6; ++d) {
        int nx = p.x + DX6[d], ny = p.y + DY6[d];
        if (!seen[nx + OFF][ny + OFF]) {
          seen[nx + OFF][ny + OFF] = 1;
          unt[nh++] = {static_cast<int8_t>(nx), static_cast<int8_t>(ny),
                       static_cast<int8_t>(-nx - ny)};
        }
      }
      self(self, nsz, i + 1, nh);
      for (int t = h; t < nh; ++t) seen[unt[t].x + OFF][unt[t].y + OFF] = 0;
    }
  };
  dfs(dfs, 1, 0, nu);
  for (int k = 1; k < K; ++k) {
    for (const auto& sl : fm[k].tab) {
      if (!sl.k.empty()) {
        anim_by_k[k].push_back({sl.k, static_cast<uint64_t>(sl.v)});
      }
    }
    std::sort(anim_by_k[k].begin(), anim_by_k[k].end(),
              [](const auto& a, const auto& b) { return a.first < b.first; });
  }
}

// --- Parameters and linear-recording structures ---

struct Params {
  u128 pn, q1_push, qc, q0, q0zX[4], q0zZ, qz0, qz1, qz1b, a_s0, a_bd;
  u128 pr_th, pk_th;
  int S_max, span_max, A_max;
  int kmax_cap = 5;
  int anim_K = 8;
  uint64_t mub_n, mub_d, mup_n, mup_d, muf_n, muf_d;
  Dy64 mub_p[65], mup_p[65], muf_p[65];  // index d + 32 for d in [-32, 32]
};

void fill_pow_table(uint64_t n, uint64_t d, Dy64 tbl[65]) {
  require(n >= d && d > 0, "mu must be >= 1");
  tbl[32] = {1, 0};
  Dy64 pos = dy64_from_rat_up(n, d);
  Dy64 neg = dy64_from_rat_up(d, n);
  for (int k = 1; k <= 32; ++k) {
    tbl[32 + k] = dy64_mul_up(tbl[32 + k - 1], pos);
    tbl[32 - k] = dy64_mul_up(tbl[32 - k + 1], neg);
  }
}

struct Exits {
  u128 hit = 0, c = 0, pr = 0, sz = 0, h = 0, mA = 0, mR = 0, wd = 0;
  u128 total() const {
    return add_chk(add_chk(add_chk(hit, c), add_chk(pr, sz)),
                   add_chk(add_chk(h, mA), add_chk(mR, wd)));
  }
  bool operator==(const Exits& o) const {
    return hit == o.hit && c == o.c && pr == o.pr && sz == o.sz &&
           h == o.h && mA == o.mA && mR == o.mR && wd == o.wd;
  }
};

using SVec = std::vector<std::pair<u128, State>>;
using Vec3 = std::array<u128, 3>;

// Stage indices for linear propagation within one step:
// Inputs from previous steps:
//   IN_P (t-1), IN_F1 (t-1), IN_F2 (t-1), IN_W1_1 (t-1, for merge_R),
//   IN_W1_2 (t-2, for evolve).
// Outputs / intermediates in topological order:
//   ST_Q, ST_T, ST_DA0..3, ST_M0, ST_DR0..2, ST_P, ST_F1, ST_F2, ST_W1.
enum StageId : int {
  ST_Q = 0,
  ST_T = 1,
  ST_DA0 = 2,
  ST_DA1 = 3,
  ST_DA2 = 4,
  ST_DA3 = 5,
  ST_M0 = 6,
  ST_DR0 = 7,
  ST_DR1 = 8,
  ST_DR2 = 9,
  ST_P = 10,
  ST_F1 = 11,
  ST_F2 = 12,
  ST_W1 = 13,
  NUM_ST = 14
};

struct Edge {
  uint32_t src;
  uint32_t dst;
  uint32_t wm;
  int16_t we;
  uint8_t pmap;  // src_coord(c) = (pmap >> (2*c)) & 3
  int8_t db[3];  // in dst coords: hi_dst[PM[pm][c]] - hi_src[PM[pm][c]]
  int8_t df[3];  // in dst coords: lo_src[PM[pm][c]] - lo_dst[PM[pm][c]]
};

inline void push_edge(std::vector<Edge>& ev, uint32_t src, uint32_t dst,
                      u128 wt, const int lo_s[3], const int hi_s[3],
                      const int lo_d[3], const int hi_d[3],
                      int pm_dst, int ori_src = 0) {
  if (wt == 0 || dst == NO_IDX) return;
  Edge e{};
  e.src = src;
  e.dst = dst;
  to_dy32_up(wt, e.wm, e.we);
  uint8_t pmap = 0;
  for (int c = 0; c < 3; ++c) {
    int i = PM[pm_dst][c];
    int sc = PM[ori_src][i];
    pmap |= static_cast<uint8_t>(sc << (2 * c));
    int db = hi_d[i] - hi_s[i];
    int df = lo_s[i] - lo_d[i];
    require(db >= -32 && db <= 32 && df >= -32 && df <= 32, "edge db/df range");
    e.db[c] = static_cast<int8_t>(db);
    e.df[c] = static_cast<int8_t>(df);
  }
  e.pmap = pmap;
  ev.push_back(e);
}

struct KeptSets {
  SVec K[NUM_ST];  // K[ST_F1/F2/W1] unused (size 1 each)
  IdxMap idx[NUM_ST];
  uint32_t s1_idx = NO_IDX;
  std::vector<uint8_t> aut[NUM_ST];
  size_t n_of(int st) const {
    if (st == ST_F1 || st == ST_F2 || st == ST_W1) return 1;
    return K[st].size();
  }
};

struct LinGraph {
  std::vector<Edge> e_P_Q, e_P_F2, e_P_W1;
  std::vector<Edge> e_F1_Q, e_F2_Q;
  std::vector<Edge> e_W12_Q, e_W12_F2, e_W12_W1;
  std::vector<Edge> e_Q_T;
  std::vector<Edge> e_T_DA0;
  std::vector<Edge> e_DA_DA[3], e_T_DA[3];
  std::vector<Edge> e_T_M0, e_DA_M0[4], e_Q_M0;
  std::vector<Edge> e_M0_DR0, e_W11_DR0;
  std::vector<Edge> e_DR_DR[2], e_M0_DR[2], e_W11_DR[2];
  std::vector<Edge> e_M0_P, e_M0_F1, e_M0_F2;
  std::vector<Edge> e_DR_P[3], e_DR_F1[3], e_DR_F2[3];

  std::vector<u128> src_D0[NUM_ST];
  std::vector<u128> src_N0[NUM_ST];
  std::vector<u128> src_N1[NUM_ST];
  std::vector<Vec3> src_B[NUM_ST];
  std::vector<Vec3> src_BX[NUM_ST];
  std::vector<Vec3> src_F[NUM_ST];

  void init(const KeptSets& ks) {
    for (int st = 0; st < NUM_ST; ++st) {
      size_t n = ks.n_of(st);
      if (st == ST_Q || st == ST_F2 || st == ST_W1) {
        src_D0[st].assign(n, 0);
        src_N1[st].assign(n, 0);
      }
      if (st == ST_Q || st == ST_F2 || st == ST_W1 ||
          st == ST_DR0 || st == ST_DR1 || st == ST_DR2) {
        src_N0[st].assign(n, 0);
        src_B[st].assign(n, Vec3{0, 0, 0});
        src_BX[st].assign(n, Vec3{0, 0, 0});
        src_F[st].assign(n, Vec3{0, 0, 0});
      }
      if (st == ST_P || st == ST_F1) {
        src_F[st].assign(n, Vec3{0, 0, 0});
      }
    }
  }

  size_t total_edges() const {
    size_t s = e_P_Q.size() + e_P_F2.size() + e_P_W1.size() +
               e_F1_Q.size() + e_F2_Q.size() +
               e_W12_Q.size() + e_W12_F2.size() + e_W12_W1.size() +
               e_Q_T.size() + e_T_DA0.size() + e_T_M0.size() + e_Q_M0.size() +
               e_M0_DR0.size() + e_W11_DR0.size() +
               e_M0_P.size() + e_M0_F1.size() + e_M0_F2.size();
    for (int r = 0; r < 3; ++r) {
      s += e_DA_DA[r].size() + e_T_DA[r].size() +
           e_DR_P[r].size() + e_DR_F1[r].size() + e_DR_F2[r].size();
    }
    for (int r = 0; r < 4; ++r) s += e_DA_M0[r].size();
    for (int r = 0; r < 2; ++r) {
      s += e_DR_DR[r].size() + e_M0_DR[r].size() + e_W11_DR[r].size();
    }
    return s;
  }
};

uint64_t BINOM[68][68];
void init_binom() {
  for (int n = 0; n <= 66; ++n) {
    BINOM[n][0] = BINOM[n][n] = 1;
    for (int k = 1; k < n; ++k) {
      u128 s = static_cast<u128>(BINOM[n - 1][k - 1]) + BINOM[n - 1][k];
      require((s >> 64) == 0, "binom overflow");
      BINOM[n][k] = static_cast<uint64_t>(s);
    }
  }
}

uint8_t h_seen[48][48];

struct WorkMaps {
  PMap Q, T, M0, d1, d2, Pout;
  WorkMaps() : Q(16384), T(16384), M0(16384), d1(8192), d2(4096), Pout(16384) {}
};

// Deterministic sort: descending p, then ascending State.
SVec prune_sort(const PMap& mp, u128 pr_th, u128& ex_pr) {
  SVec v;
  v.reserve(mp.sz);
  for (const auto& sl : mp.tab) {
    if (!sl.k.empty()) {
      if (sl.v < pr_th) {
        add_to(ex_pr, sl.v);
      } else {
        v.push_back({sl.v, sl.k});
      }
    }
  }
  std::sort(v.begin(), v.end(), [](const auto& a, const auto& b) {
    if (a.first != b.first) return a.first > b.first;
    return a.second < b.second;
  });
  return v;
}

// One full step of the S_3-orbit recurrence.
// - fixed_KP == false: warm-up mode (prunes Pout at pr_th, fills P_next).
// - fixed_KP == true, RECORD == false: certification pass (a); keeps only
//   states in ks.K[ST_P] (others -> ex.pr), populates ks.K[*] and ks.idx[*].
// - fixed_KP == true, RECORD == true: certification pass (b); uses ks.idx[*],
//   records LinGraph, and verifies every intermediate K[*] matches pass (a).
template <bool RECORD>
void run_step(const Params& par, u128 pr_th, u128 pk_th, u128 p_ext_est,
              const SVec& vP, u128 vf1_in, u128 vf2_in,
              u128 vw1_in1, u128 vw1_in2,
              bool fixed_KP, bool save_kept,
              KeptSets& ks, LinGraph* lg, WorkMaps& wm,
              std::vector<u128>& P_out_vec, SVec& P_next,
              u128& vf1_out, u128& vf2_out, u128& vw1_out,
              u128& p_ext_X_out, Exits& ex) {
  ex = Exits{};
  vf1_out = vf2_out = vw1_out = 0;
  const int S_max = par.S_max;
  const int span_max = par.span_max;

  Pt3 pt0{0, 0, 0}, pt01{0, 0, 1};
  int dlo[3], dhi[3], dbpm = 0;
  State s1{}, sf1{};
  require(canon_ex(&pt0, 1, nullptr, 0, nullptr, 0, nullptr, 0, 15, s1, dlo, dhi, dbpm), "s1");
  require(canon_ex(nullptr, 0, &pt01, 1, nullptr, 0, nullptr, 0, 15, sf1, dlo, dhi, dbpm), "sf1");

  const u128 py_ev = add_chk(par.q1_push, vw1_in2);
  const u128 py_mr = add_chk(par.q1_push, vw1_in1);
  const u128 pn = par.pn;
  const u128 qc = par.qc;
  const u128 qc2 = mul_u64_chk(qc, 2);
  const u128 pc0_1 = mul_u64_chk(qc, 3);
  const u128 pc0_2 = mul_u64_chk(mul_up(qc, qc), 3);
  const u128 pz1_f = mul_up(par.qz1, par.q0zZ);
  const u128 pz1_c = mul_up(par.qz1, qc);
  const u128 pz1b_f = mul_up(par.qz1b, par.q0zZ);
  const u128 pz1b_c = mul_up(par.qz1b, qc);
  const u128 w_ext_fac = mul_up(p_ext_est, py_mr);
  require(qc < ONE && qc2 < ONE && pc0_1 < ONE && pc0_2 < ONE, "qc < 1");
  require(par.q0zX[1] <= par.q0zX[2] && par.q0zX[2] <= par.q0zX[3] && par.q0zX[3] < ONE, "q0zX order");
  require(pz1b_f <= pz1_f && pz1_f < ONE && pz1b_c <= pz1_c && pz1_c < ONE, "pz1 order");

  u128 pn_pow[68], py_pow[68];
  pn_pow[0] = ONE; py_pow[0] = ONE;
  for (int k = 1; k <= 66; ++k) {
    pn_pow[k] = mul_up(pn_pow[k - 1], pn);
    py_pow[k] = mul_up(py_pow[k - 1], py_ev);
  }
  // Precomputed powers for Aut(s)-invariant canonical factor-order in dfs_c.
  u128 qc_p[24], qc2_p[24], p1_p[24], p2_p[24];
  qc_p[0] = qc2_p[0] = p1_p[0] = p2_p[0] = ONE;
  for (int k = 1; k <= 22; ++k) {
    qc_p[k] = mul_up(qc_p[k - 1], qc);
    qc2_p[k] = mul_up(qc2_p[k - 1], qc2);
    p1_p[k] = mul_up(p1_p[k - 1], pc0_1);
    p2_p[k] = mul_up(p2_p[k - 1], pc0_2);
  }
  auto bin_tail = [&](int nb, int k0) -> u128 {
    u128 s = 0;
    for (int k = k0; k <= nb; ++k) {
      u128 t = mul_up(pn_pow[nb - k], py_pow[k]);
      add_to(s, mul_u64_chk(t, BINOM[nb][k]));
    }
    return s;
  };
  auto mub = [&](int d) -> Dy64 {
    require(d >= -32 && d <= 32, "mub d");
    return par.mub_p[d + 32];
  };
  auto mup = [&](int d) -> Dy64 {
    require(d >= -32 && d <= 32, "mup d");
    return par.mup_p[d + 32];
  };
  auto muf = [&](int d) -> Dy64 {
    require(d >= -32 && d <= 32, "muf d");
    return par.muf_p[d + 32];
  };

  wm.Q.clear();
  u128 w_drop_R = 0;

  // 1. Seed vf2_in as sf1 in Q.
  if (vf2_in > 0) {
    wm.Q.add(sf1, vf2_in);
    if constexpr (RECORD) {
      uint32_t di = ks.idx[ST_Q].find(sf1);
      int z0[3] = {0, 0, 0};
      push_edge(lg->e_F2_Q, 0, di, ONE, z0, z0, z0, z0, 0);
    }
  }

  // 2. Seed fresh s_0 (par.q0) and vf1_in at u = (0,0,0), revealing z_1 on 3 parents.
  {
    const u128 vs_p = add_chk(par.q0, vf1_in);
    int z0[3] = {0, 0, 0};
    for (int m0 = 0; m0 < 3; ++m0) {
      for (int m1 = 0; m1 < 3; ++m1) {
        for (int m2 = 0; m2 < 3; ++m2) {
          int ms[3] = {m0, m1, m2};
          Pt3 xp[1] = {{0, 0, 0}}, f1p[3], f2p[3];
          int nf1 = 0, nf2 = 0;
          for (int i = 0; i < 3; ++i) {
            if (ms[i] == 1) {
              int x = PX[i] - EX[i], y = PY[i] - EY[i];
              f1p[nf1++] = {static_cast<int8_t>(x), static_cast<int8_t>(y),
                            static_cast<int8_t>(1 - x - y)};
            } else if (ms[i] == 2) {
              int x = PX[i], y = PY[i];
              f2p[nf2++] = {static_cast<int8_t>(x), static_cast<int8_t>(y),
                            static_cast<int8_t>(2 - x - y)};
            }
          }
          // Canonical factor order (nf1 then nf2) for exact S_3 invariance.
          u128 wt = ONE;
          for (int t = 0; t < nf1; ++t) wt = mul_up(wt, pz1_f);
          for (int t = 0; t < nf2; ++t) wt = mul_up(wt, pz1_c);
          u128 wp = mul_up(vs_p, wt);
          if (1 + nf1 + nf2 > S_max) {
            add_to(ex.sz, wp);
            continue;
          }
          State cs{};
          int lo[3], hi[3], bpm = 0;
          if (!canon_ex(xp, 1, f1p, nf1, f2p, nf2, nullptr, 0, span_max, cs, lo, hi, bpm)) {
            add_to(ex.sz, wp);
            continue;
          }
          wm.Q.add(cs, wp);
          if constexpr (RECORD) {
            uint32_t di = ks.idx[ST_Q].find(cs);
            if (di != NO_IDX) {
              int k = nf1 + nf2;
              u128 w0 = mul_up(par.q0, wt);
              u128 w1 = mul_up(vf1_in, wt);
              u128 w01 = add_chk(w0, w1);
              add_to(lg->src_D0[ST_Q][di], w0);
              add_to(lg->src_N0[ST_Q][di], mul_u64_chk(w01, static_cast<uint64_t>(1 + 3 * k)));
              add_to(lg->src_N1[ST_Q][di],
                     add_chk(mul_up(w0, par.a_s0), mul_u64_chk(w01, static_cast<uint64_t>(k))));
              push_edge(lg->e_F1_Q, 0, di, wt, z0, z0, lo, hi, bpm);
              for (int c = 0; c < 3; ++c) {
                int i = PM[bpm][c];
                int sp1 = hi[i] - lo[i] + 1;
                Dy64 mb = mub(sp1), mf = muf(sp1);
                u128 wb = (k > 0) ? w01 : w0;
                add_to(lg->src_B[ST_Q][di][c], mul_dy64_up(wb, mb.m, mb.e));
                add_to(lg->src_F[ST_Q][di][c], mul_dy64_up(wb, mf.m, mf.e));
                Dy64 mp0 = mup(hi[i]), mp1 = mup(hi[i] + 1), mps = mup(sp1);
                u128 bx = add_chk(mul_dy64_up(w01, mp0.m, mp0.e),
                                  mul_dy64_up(mul_up(w0, par.a_s0), mp1.m, mp1.e));
                if (k > 0) {
                  add_to(bx, mul_dy64_up(mul_u64_chk(w01, static_cast<uint64_t>(4 * k)),
                                         mps.m, mps.e));
                }
                add_to(lg->src_BX[ST_Q][di][c], bx);
              }
            }
          }
        }
      }
    }
  }

  // 3. Seed qz0 (ne = 0, w = (0,0,0) at h-1, p_d at h+1, u = (1,1,1) at h+2).
  if (par.qz0 > 0) {
    auto rec_qz = [&](int st, uint32_t di, u128 wp, int ksZ, int kc,
                      const int lo[3], const int hi[3], int bpm) {
      if constexpr (RECORD) {
        if (di == NO_IDX || wp == 0) return;
        add_to(lg->src_D0[st][di], wp);
        add_to(lg->src_N0[st][di], mul_u64_chk(wp, static_cast<uint64_t>(1 + 2 * ksZ + kc)));
        add_to(lg->src_N1[st][di], wp);
        uint64_t ntot = static_cast<uint64_t>(2 + 2 * ksZ + kc);
        for (int c = 0; c < 3; ++c) {
          int i = PM[bpm][c];
          int sp1 = hi[i] - lo[i] + 1;
          Dy64 mb = mub(sp1), mf = muf(sp1), mp = mup(sp1);
          add_to(lg->src_B[st][di][c], mul_dy64_up(wp, mb.m, mb.e));
          add_to(lg->src_F[st][di][c], mul_dy64_up(wp, mf.m, mf.e));
          add_to(lg->src_BX[st][di][c], mul_dy64_up(mul_u64_chk(wp, ntot), mp.m, mp.e));
        }
      } else {
        (void)st; (void)di; (void)wp; (void)ksZ; (void)kc; (void)lo; (void)hi; (void)bpm;
      }
    };
    Pt3 f1p[3], f2p[1] = {{1, 1, 1}};
    for (int sm = 0; sm < 8; ++sm) {
      int k = pop32(static_cast<uint32_t>(sm));
      u128 ws = par.qz0;
      for (int t = 0; t < k; ++t) ws = mul_up(ws, par.q0zZ);
      int nf1 = 0;
      for (int d = 0; d < 3; ++d) {
        if ((sm >> d) & 1) {
          f1p[nf1++] = {static_cast<int8_t>(PX[d]), static_cast<int8_t>(PY[d]),
                        static_cast<int8_t>(2 - PX[d] - PY[d])};
        }
      }
      if (k == 0) {
        int lo0[3] = {0, 0, 0}, hi0[3] = {0, 0, 0};
        u128 ww = mul_up(ws, pc0_1);
        u128 wf = mul_up(ws, pc0_2);
        add_to(vw1_out, ww);
        add_to(vf2_out, wf);
        rec_qz(ST_W1, 0, ww, 0, 1, lo0, hi0, 0);
        rec_qz(ST_F2, 0, wf, 0, 2, lo0, hi0, 0);
      } else if (k == 1) {
        State cs{};
        int lo[3], hi[3], bpm = 0;
        if (1 <= S_max && canon_ex(nullptr, 0, f1p, 1, nullptr, 0, nullptr, 0, span_max, cs, lo, hi, bpm)) {
          wm.Q.add(cs, ws);
          if constexpr (RECORD) rec_qz(ST_Q, ks.idx[ST_Q].find(cs), ws, 1, 0, lo, hi, bpm);
        } else {
          add_to(ex.sz, ws);
        }
        u128 w2 = mul_up(ws, qc2);
        if (2 <= S_max && canon_ex(nullptr, 0, f1p, 1, f2p, 1, nullptr, 0, span_max, cs, lo, hi, bpm)) {
          wm.Q.add(cs, w2);
          if constexpr (RECORD) rec_qz(ST_Q, ks.idx[ST_Q].find(cs), w2, 1, 1, lo, hi, bpm);
        } else {
          add_to(ex.sz, w2);
        }
      } else {
        State cs{};
        int lo[3], hi[3], bpm = 0;
        if (nf1 <= S_max && canon_ex(nullptr, 0, f1p, nf1, nullptr, 0, nullptr, 0, span_max, cs, lo, hi, bpm)) {
          wm.Q.add(cs, ws);
          if constexpr (RECORD) rec_qz(ST_Q, ks.idx[ST_Q].find(cs), ws, k, 0, lo, hi, bpm);
        } else {
          add_to(ex.sz, ws);
        }
      }
    }
  }

  // 4. Evolve P (layer h-1 -> h).
  Pt3 pX[32], pF1[32], pF2[32], pW[32];
  Pt3 core[128], bd[128], nX[128], nF1[128], nF2[256], nW[128];
  for (size_t pi = 0; pi < vP.size(); ++pi) {
    const u128 v = vP[pi].first;
    const State& sk = vP[pi].second;
    if (v == 0) continue;
    const int nX0 = sk.nX, nF10 = sk.nF1, nF20 = sk.nF2, nW0 = sk.nW;
    unpack_state(sk, pX, pF1, pF2, pW);
    int lo0[3], hi0[3];
    bbox_of(pX, nX0, pF1, nF10, pF2, nF20, pW, nW0, lo0, hi0);
    constexpr int O = 2;
    uint8_t inX[24][24] = {}, cnt[24][24] = {}, inF1[24][24] = {};
    int mx = 0, my = 0;
    for (int i = 0; i < nX0; ++i) {
      int x = pX[i].x + O, y = pX[i].y + O;
      inX[x][y] = 1;
      cnt[x + 1][y]++;
      cnt[x][y + 1]++;
      cnt[x][y]++;
      if (x > mx) mx = x;
      if (y > my) my = y;
    }
    for (int i = 0; i < nF10; ++i) {
      int x = pF1[i].x + O, y = pF1[i].y + O;
      inF1[x][y] = 1;
      if (x > mx) mx = x;
      if (y > my) my = y;
    }
    int nc = 0, nb = 0;
    for (int x = O; x <= mx + 1; ++x) {
      for (int y = O; y <= my + 1; ++y) {
        Pt3 pt{static_cast<int8_t>(x - O), static_cast<int8_t>(y - O),
               static_cast<int8_t>(1 - (x - O) - (y - O))};
        if (cnt[x][y] >= 2 || inF1[x][y]) core[nc++] = pt;
        else if (cnt[x][y] == 1) bd[nb++] = pt;
      }
    }
    require(nc <= 128 && nb <= 66, "nc/nb bound");
    if (nc > S_max) {
      add_to(ex.sz, v);
      continue;
    }
    // Precompute sum_{x in core U bd} mu_p^{hi0[i] - x_i} (as u128 scaled 2^88) when recording.
    u128 cb_mup[3] = {0, 0, 0};
    if constexpr (RECORD) {
      for (int i = 0; i < 3; ++i) {
        for (int t = 0; t < nc; ++t) {
          Dy64 mp = mup(hi0[i] - coord(core[t], i));
          add_to(cb_mup[i], mul_dy64_up(ONE, mp.m, mp.e));
        }
        for (int t = 0; t < nb; ++t) {
          Dy64 mp = mup(hi0[i] - coord(bd[t], i));
          add_to(cb_mup[i], mul_dy64_up(ONE, mp.m, mp.e));
        }
      }
    }

    auto handle_nX = [&](int nnX, int khit, u128 pr_x, u128 pr_x_pw1) {
      uint8_t inNX[24][24] = {}, cntNX[24][24] = {}, inNF1[24][24] = {};
      for (int i = 0; i < nnX; ++i) {
        int x = nX[i].x + O, y = nX[i].y + O;
        inNX[x][y] = 1;
        cntNX[x + 1][y]++;
        cntNX[x][y + 1]++;
        cntNX[x][y]++;
      }
      int nf1 = 0;
      auto add_f1 = [&](int x, int y) {
        if (cntNX[x][y] < 2 && !inNF1[x][y]) {
          inNF1[x][y] = 1;
          require(nf1 < 128, "nf1 overflow");
          nF1[nf1++] = {static_cast<int8_t>(x - O), static_cast<int8_t>(y - O),
                        static_cast<int8_t>(2 - (x - O) - (y - O))};
        }
      };
      for (int i = 0; i < nF20; ++i) add_f1(pF2[i].x + O, pF2[i].y + O);
      for (int i = 0; i < nW0; ++i) {
        int x = pW[i].x + O, y = pW[i].y + O;
        for (int d = 0; d < 3; ++d) {
          if (inNX[x + PX[d]][y + PY[d]]) {
            add_f1(x + 1, y + 1);
            break;
          }
        }
      }
      for (int i = 0; i < nX0; ++i) {
        int ux = pX[i].x + O, uy = pX[i].y + O;
        for (int d = 0; d < 3; ++d) {
          int x = ux - EX[d], y = uy - EY[d];
          if (inX[x + 1][y] + inX[x][y + 1] + inX[x][y] == 1 &&
              inNX[x + PX[d]][y + PY[d]]) {
            add_f1(x + 1, y + 1);
          }
        }
      }
      if (nnX + nf1 > S_max) {
        add_to(ex.sz, mul_up(v, pr_x));
        return;
      }

      int nz = 0;
      Pt3 zp[32];
      int zne[32], zwi[32];
      uint8_t inR[24][24] = {};
      Pt3 rz[128];
      int nr = 0;
      auto add_r = [&](int x, int y) {
        if (!cntNX[x][y] && !inNF1[x][y]) {
          if (!inR[x][y]) {
            rz[nr++] = {static_cast<int8_t>(x), static_cast<int8_t>(y), 0};
          }
          inR[x][y]++;
        }
      };
      for (int i = 0; i < nX0; ++i) {
        int x = pX[i].x + O, y = pX[i].y + O;
        int ne = 0, wi = -1;
        for (int d = 0; d < 3; ++d) {
          if (inNX[x + EX[d]][y + EY[d]]) {
            ++ne;
            wi = d;
          }
        }
        if (ne <= 1) {
          zp[nz] = pX[i];
          zne[nz] = ne;
          zwi[nz] = wi;
          ++nz;
          if (ne == 1) add_r(x + PX[wi], y + PY[wi]);
          else {
            for (int d = 0; d < 3; ++d) add_r(x + PX[d], y + PY[d]);
          }
        }
      }
      // Collect bd_-(nX) \ X_0 (ne == 1 in nX).
      int nz1 = 0;
      struct Z1Item {
        Pt3 p;
        uint8_t dir;
        uint8_t is_f1;
      } z1[128];
      for (int i = 0; i < nnX; ++i) {
        int ux = nX[i].x + O, uy = nX[i].y + O;
        for (int d = 0; d < 3; ++d) {
          int x = ux - EX[d], y = uy - EY[d];
          if (!inX[x][y] && inNX[x + 1][y] + inNX[x][y + 1] + inNX[x][y] == 1) {
            z1[nz1++] = {{static_cast<int8_t>(x - O), static_cast<int8_t>(y - O),
                          static_cast<int8_t>(-(x - O) - (y - O))},
                         static_cast<uint8_t>(d), inF1[ux][uy]};
          }
        }
      }

      auto emit = [&](int cf1, int cf2, int cw, int kr, int kz, int kc, u128 pr_c) {
        if (nnX == 0 && cf1 == 0 && cf2 == 0 && cw == 0) return;
        u128 pr = mul_up(pr_x, pr_c);
        u128 wf = mul_up(v, pr);
        if (nnX + cf1 + cf2 > S_max || cw > S_max) {
          add_to(ex.sz, wf);
          return;
        }
        State cs{};
        int lo[3], hi[3], bpm = 0;
        if (!canon_ex(nX, nnX, nF1, cf1, nF2, cf2, nW, cw, span_max, cs, lo, hi, bpm)) {
          add_to(ex.sz, wf);
          return;
        }
        int dst_st = ST_Q;
        uint32_t di = NO_IDX;
        if (nnX == 0 && cf1 == 0 && cf2 == 1 && cw == 0) {
          add_to(vf2_out, wf);
          dst_st = ST_F2;
          di = 0;
        } else if (nnX == 0 && cf1 == 0 && cf2 == 0 && cw == 1) {
          add_to(vw1_out, wf);
          dst_st = ST_W1;
          di = 0;
        } else {
          wm.Q.add(cs, wf);
          if constexpr (RECORD) di = ks.idx[ST_Q].find(cs);
        }
        if constexpr (RECORD) {
          if (di == NO_IDX) return;
          auto& ep = (dst_st == ST_Q) ? lg->e_P_Q
                                      : (dst_st == ST_F2 ? lg->e_P_F2 : lg->e_P_W1);
          push_edge(ep, static_cast<uint32_t>(pi), di, pr, lo0, hi0, lo, hi, bpm);
          if (khit > 0) {
            u128 w_pw1 = mul_up(v, mul_up(pr_x_pw1, pr_c));
            auto& ew = (dst_st == ST_Q) ? lg->e_W12_Q
                                        : (dst_st == ST_F2 ? lg->e_W12_F2 : lg->e_W12_W1);
            for (int t = 0; t < khit; ++t) {
              Pt3 u = nX[nc + t];
              int ws[3] = {u.x - 1, u.y - 1, u.z - 1};
              push_edge(ew, 0, di, w_pw1, ws, ws, lo, hi, bpm);
            }
          }
          uint64_t n0 = static_cast<uint64_t>(nc + nb + 2 * kr + 3 * kz + kc);
          add_to(lg->src_N0[dst_st][di], mul_u64_chk(wf, n0));
          u128 w_abd = (khit > 0) ? mul_u64_chk(mul_up(wf, par.a_bd), static_cast<uint64_t>(khit)) : 0;
          u128 n1 = add_chk(w_abd, mul_u64_chk(wf, static_cast<uint64_t>(kz)));
          if (n1) add_to(lg->src_N1[dst_st][di], n1);
          u128 w_rz = add_chk(w_abd, mul_u64_chk(wf, static_cast<uint64_t>(2 * kr + 4 * kz)));
          u128 w_kc = (kc > 0) ? mul_u64_chk(wf, static_cast<uint64_t>(kc)) : 0;
          for (int c = 0; c < 3; ++c) {
            int i = PM[bpm][c];
            int sp1 = hi[i] - lo[i] + 1;
            Dy64 mb = mub(sp1), mf = muf(sp1);
            add_to(lg->src_B[dst_st][di][c], mul_dy64_up(wf, mb.m, mb.e));
            add_to(lg->src_F[dst_st][di][c], mul_dy64_up(wf, mf.m, mf.e));
            Dy64 mpd = mup(hi[i] - hi0[i]);
            u128 bx = mul_dy64_up(mul_up(wf, cb_mup[i]), mpd.m, mpd.e);
            if (w_rz) {
              Dy64 mps = mup(sp1);
              add_to(bx, mul_dy64_up(w_rz, mps.m, mps.e));
            }
            if (w_kc) {
              Dy64 mpc = mup(hi[i] - lo0[i]);
              add_to(bx, mul_dy64_up(w_kc, mpc.m, mpc.e));
            }
            add_to(lg->src_BX[dst_st][di][c], bx);
          }
        }
      };

      // Stage 4d: reveal_c on zp (after dfs_r, dfs_z_f, dfs_z_c, so inNF1 is final).
      auto reveal_c = [&](int cf1, int cf2_0, int kr, int kz, u128 pr_base) {
        if (nz == 0) {
          emit(cf1, cf2_0, 0, kr, kz, 0, pr_base);
          return;
        }
        u128 w_base = mul_up(v, mul_up(pr_x, pr_base));
        bool solo_w = (nnX == 0 && cf1 == 0 && cf2_0 == 0 && nz == 1);
        bool keep_w_ext = solo_w || (mul_up(mul_up(w_base, pc0_1), w_ext_fac) >= pk_th);
        // Fast path when no c-branch can reach pk_th (qc, qc2, pc0_2 <= pc0_1).
        if (!solo_w && !keep_w_ext) {
          u128 wp1 = mul_up(v, mul_up(pr_x, mul_up(pr_base, pc0_1)));
          if (wp1 < pk_th) {
            u128 wqc = mul_up(v, mul_up(pr_x, mul_up(pr_base, qc)));
            u128 wqc2 = mul_up(v, mul_up(pr_x, mul_up(pr_base, qc2)));
            u128 wp2 = mul_up(v, mul_up(pr_x, mul_up(pr_base, pc0_2)));
            for (int i = 0; i < nz; ++i) {
              int x = zp[i].x + O, y = zp[i].y + O;
              if (zne[i] == 1) {
                int wi = zwi[i];
                if (!inNF1[x + PX[wi]][y + PY[wi]]) add_to(ex.c, wqc);
              } else {
                int m = 0, hit_own = 0;
                for (int d = 0; d < 3; ++d) {
                  int rx = x + PX[d], ry = y + PY[d];
                  if (inNF1[rx][ry]) ++m;
                  if (cntNX[rx][ry]) ++hit_own;
                }
                if (m == 1) {
                  add_to(ex.c, wqc2);
                } else if (m == 0) {
                  add_to(ex.c, wp2);
                  if (hit_own > 0) add_to(ex.c, wp1);
                  else add_to(w_drop_R, mul_u64_chk(wp1, 3));
                }
              }
            }
            emit(cf1, cf2_0, 0, kr, kz, 0, pr_base);
            return;
          }
        }
        // Canonical factor-order product (bit-for-bit Aut(s)-invariant).
        auto mk_prc = [&](int c0, int c1, int c2, int c3) -> u128 {
          u128 p = pr_base;
          if (c0) p = mul_up(p, qc_p[c0]);
          if (c1) p = mul_up(p, qc2_p[c1]);
          if (c2) p = mul_up(p, p1_p[c2]);
          if (c3) p = mul_up(p, p2_p[c3]);
          return p;
        };
        auto dfs_c = [&](auto& self, int i, int cf2, int cw, int kc,
                         int c0, int c1, int c2, int c3, u128 pr_c) -> void {
          if (i == nz) {
            emit(cf1, cf2, cw, kr, kz, kc, pr_c);
            return;
          }
          int x = zp[i].x + O, y = zp[i].y + O;
          int ux = x + 1 - O, uy = y + 1 - O;
          Pt3 u{static_cast<int8_t>(ux), static_cast<int8_t>(uy),
                static_cast<int8_t>(3 - ux - uy)};
          if (zne[i] == 1) {
            int wi = zwi[i], rx = x + PX[wi], ry = y + PY[wi];
            if (!inNF1[rx][ry]) {
              u128 pn1 = mk_prc(c0 + 1, c1, c2, c3);
              u128 w1 = mul_up(v, mul_up(pr_x, pn1));
              if (w1 < pk_th || nnX + cf1 + cf2 + 1 > S_max) {
                add_to(ex.c, w1);
              } else {
                nF2[cf2] = u;
                self(self, i + 1, cf2 + 1, cw, kc + 1, c0 + 1, c1, c2, c3, pn1);
              }
            }
            self(self, i + 1, cf2, cw, kc, c0, c1, c2, c3, pr_c);
          } else {
            int m = 0, hit_own = 0;
            for (int d = 0; d < 3; ++d) {
              int rx = x + PX[d], ry = y + PY[d];
              if (inNF1[rx][ry]) ++m;
              if (cntNX[rx][ry]) ++hit_own;
            }
            if (m == 1) {
              u128 pn1 = mk_prc(c0, c1 + 1, c2, c3);
              u128 w1 = mul_up(v, mul_up(pr_x, pn1));
              if (w1 < pk_th || nnX + cf1 + cf2 + 1 > S_max) {
                add_to(ex.c, w1);
              } else {
                nF2[cf2] = u;
                self(self, i + 1, cf2 + 1, cw, kc + 1, c0, c1 + 1, c2, c3, pn1);
              }
            } else if (m == 0) {
              u128 pn2 = mk_prc(c0, c1, c2, c3 + 1);
              u128 w2 = mul_up(v, mul_up(pr_x, pn2));
              if (w2 < pk_th || nnX + cf1 + cf2 + 1 > S_max) {
                add_to(ex.c, w2);
              } else {
                nF2[cf2] = u;
                self(self, i + 1, cf2 + 1, cw, kc + 2, c0, c1, c2, c3 + 1, pn2);
              }
              u128 pn1 = mk_prc(c0, c1, c2 + 1, c3);
              u128 w1 = mul_up(v, mul_up(pr_x, pn1));
              if (hit_own > 0) {
                if (w1 < pk_th || cw + 1 > S_max) {
                  add_to(ex.c, w1);
                } else {
                  nW[cw] = zp[i];
                  self(self, i + 1, cf2, cw + 1, kc + 1, c0, c1, c2 + 1, c3, pn1);
                }
              } else {
                if (keep_w_ext && (w1 >= pk_th || solo_w) && cw + 1 <= S_max) {
                  nW[cw] = zp[i];
                  self(self, i + 1, cf2, cw + 1, kc + 1, c0, c1, c2 + 1, c3, pn1);
                } else {
                  add_to(w_drop_R, mul_u64_chk(w1, 3));
                }
              }
            }
            self(self, i + 1, cf2, cw, kc, c0, c1, c2, c3, pr_c);
          }
        };
        dfs_c(dfs_c, 0, cf2_0, 0, 0, 0, 0, 0, 0, pr_base);
      };

      // Sort z1 by is_f1 (0 then 1) and rz by inR (1, 2, 3) for Aut(s)-invariant
      // multiplication order (only needed when we actually branch, cheap always).
      bool z1_sorted = false;
      auto ensure_z1_sorted = [&]() {
        if (!z1_sorted && nz1 > 1) {
          std::stable_sort(z1, z1 + nz1,
                           [](const Z1Item& a, const Z1Item& b) { return a.is_f1 < b.is_f1; });
          z1_sorted = true;
        }
      };

      // Stage 4c: reveal_z1_c (c_i triggers on bd_-(nX) \ X_0).
      auto reveal_z1_c = [&](int cf1, int kr, int kzf, u128 pr_c0) {
        if (nz1 == 0) {
          reveal_c(cf1, 0, kr, kzf, pr_c0);
          return;
        }
        u128 w_max = mul_up(v, mul_up(pr_x, mul_up(pr_c0, pz1_c)));
        if (w_max < pk_th || nnX + cf1 + 1 > S_max) {
          u128 w_lo = mul_up(v, mul_up(pr_x, mul_up(pr_c0, pz1b_c)));
          for (int t = 0; t < nz1; ++t) {
            int rx = z1[t].p.x + O + PX[z1[t].dir], ry = z1[t].p.y + O + PY[z1[t].dir];
            if (!inNF1[rx][ry]) add_to(ex.c, z1[t].is_f1 ? w_max : w_lo);
          }
          reveal_c(cf1, 0, kr, kzf, pr_c0);
          return;
        }
        ensure_z1_sorted();
        auto dfs_zc = [&](auto& self, int i, int cf2, int kzc, u128 pr_c) -> void {
          if (i == nz1) {
            reveal_c(cf1, cf2, kr, kzf + kzc, pr_c);
            return;
          }
          int x = z1[i].p.x + O, y = z1[i].p.y + O, wi = z1[i].dir;
          int rx = x + PX[wi], ry = y + PY[wi];
          if (!inNF1[rx][ry]) {
            u128 pn1 = mul_up(pr_c, z1[i].is_f1 ? pz1_c : pz1b_c);
            u128 w1 = mul_up(v, mul_up(pr_x, pn1));
            if (w1 < pk_th || nnX + cf1 + cf2 + 1 > S_max) {
              add_to(ex.c, w1);
            } else {
              int ux = x + 1 - O, uy = y + 1 - O;
              nF2[cf2] = {static_cast<int8_t>(ux), static_cast<int8_t>(uy),
                          static_cast<int8_t>(3 - ux - uy)};
              self(self, i + 1, cf2 + 1, kzc + 1, pn1);
            }
          }
          self(self, i + 1, cf2, kzc, pr_c);
        };
        dfs_zc(dfs_zc, 0, 0, 0, pr_c0);
      };

      // Stage 4b: reveal_z1_f (s_Z triggers on bd_-(nX) \ X_0).
      auto reveal_z1_f = [&](int cf1_0, int kr, u128 pr_c0) {
        if (nz1 == 0) {
          reveal_c(cf1_0, 0, kr, 0, pr_c0);
          return;
        }
        u128 w_max = mul_up(v, mul_up(pr_x, mul_up(pr_c0, pz1_f)));
        if (w_max < pk_th || nnX + cf1_0 + 1 > S_max) {
          u128 w_lo = mul_up(v, mul_up(pr_x, mul_up(pr_c0, pz1b_f)));
          for (int t = 0; t < nz1; ++t) {
            int rx = z1[t].p.x + O + PX[z1[t].dir], ry = z1[t].p.y + O + PY[z1[t].dir];
            if (!inNF1[rx][ry] && !cntNX[rx][ry]) {
              add_to(ex.c, z1[t].is_f1 ? w_max : w_lo);
            }
          }
          reveal_z1_c(cf1_0, kr, 0, pr_c0);
          return;
        }
        ensure_z1_sorted();
        auto dfs_zf = [&](auto& self, int i, int cf1, int kzf, u128 pr_c) -> void {
          if (i == nz1) {
            reveal_z1_c(cf1, kr, kzf, pr_c);
            return;
          }
          int x = z1[i].p.x + O, y = z1[i].p.y + O, wi = z1[i].dir;
          int rx = x + PX[wi], ry = y + PY[wi];
          if (!inNF1[rx][ry] && !cntNX[rx][ry]) {
            u128 pn1 = mul_up(pr_c, z1[i].is_f1 ? pz1_f : pz1b_f);
            u128 w1 = mul_up(v, mul_up(pr_x, pn1));
            if (w1 < pk_th || nnX + cf1 + 1 > S_max) {
              add_to(ex.c, w1);
            } else {
              inNF1[rx][ry] = 1;
              nF1[cf1] = {static_cast<int8_t>(rx - O), static_cast<int8_t>(ry - O),
                          static_cast<int8_t>(2 - (rx - O) - (ry - O))};
              self(self, i + 1, cf1 + 1, kzf + 1, pn1);
              inNF1[rx][ry] = 0;
            }
          }
          self(self, i + 1, cf1, kzf, pr_c);
        };
        dfs_zf(dfs_zf, 0, cf1_0, 0, pr_c0);
      };

      // Stage 4a: dfs_r (s_{Z,X} triggers on R(X_0)).
      if (nr == 0) {
        reveal_z1_f(nf1, 0, ONE);
        return;
      }
      u128 wr_max = mul_up(v, mul_up(pr_x, par.q0zX[3]));
      if (wr_max < pk_th || nnX + nf1 + 1 > S_max) {
        u128 wr[4] = {0,
                      mul_up(v, mul_up(pr_x, par.q0zX[1])),
                      mul_up(v, mul_up(pr_x, par.q0zX[2])),
                      wr_max};
        for (int t = 0; t < nr; ++t) {
          int c = inR[rz[t].x][rz[t].y];
          require(c >= 1 && c <= 3, "inR range");
          add_to(ex.c, wr[c]);
        }
        reveal_z1_f(nf1, 0, ONE);
        return;
      }
      if (nr > 1) {
        std::stable_sort(rz, rz + nr, [&](const Pt3& a, const Pt3& b) {
          return inR[a.x][a.y] < inR[b.x][b.y];
        });
      }
      auto dfs_r = [&](auto& self, int i, int cf1, int kr, u128 pr_c) -> void {
        if (i == nr) {
          reveal_z1_f(cf1, kr, pr_c);
          return;
        }
        int x = rz[i].x, y = rz[i].y;
        int c = inR[x][y];
        require(c >= 1 && c <= 3, "inR range");
        u128 pn1 = mul_up(pr_c, par.q0zX[c]);
        u128 w1 = mul_up(v, mul_up(pr_x, pn1));
        if (w1 < pk_th || nnX + cf1 + 1 > S_max) {
          add_to(ex.c, w1);
        } else {
          inNF1[x][y] = 1;
          nF1[cf1] = {static_cast<int8_t>(x - O), static_cast<int8_t>(y - O),
                      static_cast<int8_t>(2 - (x - O) - (y - O))};
          self(self, i + 1, cf1 + 1, kr + 1, pn1);
          inNF1[x][y] = 0;
        }
        self(self, i + 1, cf1, kr, pr_c);
      };
      dfs_r(dfs_r, 0, nf1, 0, ONE);
    };

    for (int i = 0; i < nc; ++i) nX[i] = core[i];
    handle_nX(nc, 0, pn_pow[nb], 0);
    for (int k = 1; k <= nb; ++k) {
      if (nc + k > S_max) {
        add_to(ex.sz, mul_up(v, bin_tail(nb, k)));
        break;
      }
      u128 pr_x = mul_up(pn_pow[nb - k], py_pow[k]);
      u128 pk = mul_up(v, pr_x);
      if (k > 7 || pk < pk_th) {
        add_to(ex.hit, mul_up(v, bin_tail(nb, k)));
        break;
      }
      u128 pr_x_pw1 = mul_up(pn_pow[nb - k], py_pow[k - 1]);
      int idx[8];
      for (int i = 0; i < k; ++i) idx[i] = i;
      while (true) {
        for (int i = 0; i < k; ++i) nX[nc + i] = bd[idx[i]];
        handle_nX(nc + k, k, pr_x, pr_x_pw1);
        int pos = k - 1;
        while (pos >= 0 && idx[pos] == nb - k + pos) --pos;
        if (pos < 0) break;
        idx[pos]++;
        for (int i = pos + 1; i < k; ++i) idx[i] = idx[i - 1] + 1;
      }
    }
  }

  auto finalize_stage = [&](int st, const PMap& mp) -> SVec {
    SVec v = prune_sort(mp, pr_th, ex.pr);
    if constexpr (RECORD) {
      require(v == ks.K[st], "RECORD stage mismatch");
    } else if (save_kept) {
      ks.K[st] = v;
      ks.idx[st].build(v);
    }
    return v;
  };

  SVec vQ = finalize_stage(ST_Q, wm.Q);
  u128 p1 = 0;
  uint32_t s1_idx = NO_IDX;
  u128 p_ext_X = 0, p_ext_F = 0;
  for (size_t i = 0; i < vQ.size(); ++i) {
    if (vQ[i].second == s1) {
      p1 = vQ[i].first;
      s1_idx = static_cast<uint32_t>(i);
    }
    add_to(p_ext_X, mul_u64_chk(vQ[i].first, vQ[i].second.nX));
    add_to(p_ext_F, mul_u64_chk(vQ[i].first, vQ[i].second.nF1));
  }
  require(s1_idx != NO_IDX, "s1 missing from K_Q");
  if (save_kept) ks.s1_idx = s1_idx;
  p_ext_X_out = p_ext_X;
  ex.wd = mul_up(w_drop_R, add_chk(mul_up(p_ext_X, py_mr), p_ext_F));

  // 5. Stage-1 s1-halo (Redelmeier on non-s1 clusters in K_Q).
  wm.T.clear();
  u128 p1p[10];
  p1p[0] = ONE;
  for (int k = 1; k <= 8; ++k) p1p[k] = mul_up(p1p[k - 1], p1);
  for (size_t qi = 0; qi < vQ.size(); ++qi) {
    if (qi == s1_idx) continue;
    const u128 v = vQ[qi].first;
    const State& s = vQ[qi].second;
    wm.T.add(s, v);
    Pt3 hX[64], hF1[32], hF2[32], hW[32];
    int nX0 = s.nX, nF10 = s.nF1, nF20 = s.nF2, nW0 = s.nW;
    unpack_state(s, hX, hF1, hF2, hW);
    int lo0[3], hi0[3];
    bbox_of(hX, nX0, hF1, nF10, hF2, nF20, hW, nW0, lo0, hi0);
    if constexpr (RECORD) {
      push_edge(lg->e_Q_T, static_cast<uint32_t>(qi), ks.idx[ST_T].find(s),
                ONE, lo0, hi0, lo0, hi0, 0);
    }
    Foot ft;
    get_foot_pts(hX, nX0, hF1, nF10, hW, nW0, ft, false);
    constexpr int OFF = 16;
    for (int i = 0; i < nX0; ++i) h_seen[hX[i].x + OFF][hX[i].y + OFF] = 1;
    Pt3 forb[256];
    int nforb = 0;
    for (int i = 0; i < nW0; ++i) {
      for (int d = 0; d < 3; ++d) {
        int fx = hW[i].x + EX[d], fy = hW[i].y + EY[d];
        if (!h_seen[fx + OFF][fy + OFF]) {
          h_seen[fx + OFF][fy + OFF] = 1;
          forb[nforb++] = {static_cast<int8_t>(fx), static_cast<int8_t>(fy), 0};
        }
      }
    }
    Pt3 unt[512];
    int r = 0;
    for (int x = 0; x < 20; ++x) {
      uint32_t u = ft.A[x];
      while (u) {
        int y = ctz32(u);
        u &= u - 1;
        int rx = x - 1, ry = y - 1;
        for (int d = 0; d < 3; ++d) {
          int nx = rx - EX[d], ny = ry - EY[d];
          if (!h_seen[nx + OFF][ny + OFF]) {
            h_seen[nx + OFF][ny + OFF] = 1;
            unt[r++] = {static_cast<int8_t>(nx), static_cast<int8_t>(ny),
                        static_cast<int8_t>(-nx - ny)};
          }
        }
      }
    }
    require(r <= 400, "halo r overflow");
    int kmax = 0;
    for (int k = 1; k <= par.kmax_cap; ++k) {
      if (nX0 + nF10 + nF20 + k > S_max || mul_up(v, p1p[k]) < pk_th) break;
      kmax = k;
    }
    if (kmax == 0) {
      add_to(ex.h, mul_u64_chk(mul_up(v, p1), static_cast<uint64_t>(r)));
    } else {
      uint64_t cnt_next = 0;
      auto dfs = [&](auto& self, int k, int l, int h) -> void {
        if (k >= 5) return;
        for (int i = l; i < h; ++i) {
          Pt3 p = unt[i];
          hX[nX0 + k] = p;
          int nk = k + 1;
          u128 wp = mul_up(v, p1p[nk]);
          State cs{};
          int lo[3], hi[3], bpm = 0;
          if (canon_ex(hX, nX0 + nk, hF1, nF10, hF2, nF20, hW, nW0, span_max, cs, lo, hi, bpm)) {
            wm.T.add(cs, wp);
            if constexpr (RECORD) {
              uint32_t di = ks.idx[ST_T].find(cs);
              if (di != NO_IDX) {
                push_edge(lg->e_Q_T, static_cast<uint32_t>(qi), di,
                          p1p[nk], lo0, hi0, lo, hi, bpm);
                u128 ws1 = mul_up(v, p1p[nk - 1]);
                for (int t = 0; t < nk; ++t) {
                  Pt3 q = hX[nX0 + t];
                  int qs[3] = {q.x, q.y, q.z};
                  push_edge(lg->e_Q_T, s1_idx, di, ws1, qs, qs, lo, hi, bpm);
                }
              }
            }
          } else {
            add_to(ex.sz, wp);
          }
          if (nk < kmax && nk < 5) {
            int nh = h;
            for (int d = 0; d < 6; ++d) {
              int nx = p.x + DX6[d], ny = p.y + DY6[d];
              if (!h_seen[nx + OFF][ny + OFF]) {
                h_seen[nx + OFF][ny + OFF] = 1;
                unt[nh++] = {static_cast<int8_t>(nx), static_cast<int8_t>(ny),
                             static_cast<int8_t>(-nx - ny)};
              }
            }
            self(self, nk, i + 1, nh);
            for (int t = h; t < nh; ++t) h_seen[unt[t].x + OFF][unt[t].y + OFF] = 0;
          } else {
            uint64_t addc = static_cast<uint64_t>(h - i - 1);
            for (int d = 0; d < 6; ++d) {
              if (!h_seen[p.x + DX6[d] + OFF][p.y + DY6[d] + OFF]) ++addc;
            }
            cnt_next += addc;
          }
        }
      };
      dfs(dfs, 0, 0, r);
      add_to(ex.h, mul_u64_chk(mul_up(v, p1p[kmax + 1]), cnt_next));
    }
    for (int i = 0; i < r; ++i) h_seen[unt[i].x + OFF][unt[i].y + OFF] = 0;
    for (int i = 0; i < nforb; ++i) h_seen[forb[i].x + OFF][forb[i].y + OFF] = 0;
    for (int i = 0; i < nX0; ++i) h_seen[hX[i].x + OFF][hX[i].y + OFF] = 0;
  }

  // 6. Stage-1 merge_A (with precomputed RotEntry cache for top B entries).
  auto merge_A = [&](const SVec& A, const SVec& B, bool same, PMap& dst,
                     int dst_st, std::vector<Edge>* eA, std::vector<Edge>* eB) {
    dst.clear();
    const size_t m = B.size();
    if (A.empty() || m == 0) return;
    std::vector<u128> sufX(m + 1, 0), sufF(m + 1, 0);
    for (size_t j = m; j-- > 0;) {
      sufX[j] = add_chk(sufX[j + 1], mul_u64_chk(B[j].first, B[j].second.nX));
      sufF[j] = add_chk(sufF[j + 1], mul_u64_chk(B[j].first, B[j].second.nF1));
    }
    // Precompute rotated B entries up to j_lim (capped to keep RAM modest).
    size_t j_lim = 0;
    while (j_lim < m && j_lim < 32768 && mul_up(A[0].first, B[j_lim].first) >= pk_th) {
      ++j_lim;
    }
    std::vector<RotEntry> rcache(j_lim);
    for (size_t j = 0; j < j_lim; ++j) build_rot(B[j].second, rcache[j], false);
    RotEntry rtmp{};

    Pt3 aX[32], aF1[32], aF2[32], aW[32];
    Pt3 uX[64], uF1[64], uF2[64], uW[64];
    int shifts[4096];
    for (size_t i = 0; i < A.size(); ++i) {
      const u128 v1 = A[i].first;
      size_t j0 = same ? i : 0;
      if (j0 >= m) break;
      const State& sa = A[i].second;
      int naX = sa.nX, naF1 = sa.nF1, naF2 = sa.nF2, naW = sa.nW;
      unpack_state(sa, aX, aF1, aF2, aW);
      Foot f1;
      get_foot_pts(aX, naX, aF1, naF1, aW, naW, f1, false);
      auto tub = [&](size_t j) -> u128 {
        u128 t = add_chk(mul_u64_chk(sufX[j], static_cast<uint64_t>(f1.rX + 3 * f1.nF1)),
                         mul_u64_chk(sufF[j], static_cast<uint64_t>(f1.nA)));
        return mul_up(v1, t);
      };
      if (mul_up(v1, B[j0].first) < pk_th) {
        add_to(ex.mA, tub(j0));
        continue;
      }
      int lo1[3], hi1[3];
      bbox_of(aX, naX, aF1, naF1, aF2, naF2, aW, naW, lo1, hi1);
      std::pair<int8_t, int8_t> p1A[128];
      int c1A = 0;
      for (int x = 0; x < 20; ++x) {
        uint32_t u = f1.A[x];
        while (u) {
          int y = ctz32(u);
          u &= u - 1;
          p1A[c1A++] = {static_cast<int8_t>(x - 1), static_cast<int8_t>(y - 1)};
        }
      }
      for (size_t j = j0; j < m; ++j) {
        const u128 v2 = B[j].first;
        const u128 v12 = mul_up(v1, v2);
        if (v12 < pk_th) {
          add_to(ex.mA, tub(j));
          break;
        }
        const State& sb = B[j].second;
        int nbX = sb.nX, nbF1 = sb.nF1, nbF2 = sb.nF2, nbW = sb.nW;
        uint64_t fdiv = (same && i == j) ? 2 : 1;
        if (naX + nbX + naF1 + nbF1 + naF2 + nbF2 > S_max || naW + nbW > S_max) {
          uint64_t cnt = static_cast<uint64_t>((f1.rX + 3 * f1.nF1) * nbX + f1.nA * nbF1);
          add_to(ex.sz, div_up_u64(mul_u64_chk(v12, cnt), fdiv));
          continue;
        }
        const RotEntry* rep = nullptr;
        if (j < j_lim) {
          rep = &rcache[j];
        } else {
          build_rot(sb, rtmp, false);
          rep = &rtmp;
        }
        uint64_t div6 = fdiv * 6;
        u128 wp = div_up_u64(v12, div6);
        u128 wa = RECORD ? div_up_u64(v2, div6) : 0;
        u128 wb = RECORD ? div_up_u64(v1, div6) : 0;
        for (int ori = 0; ori < 6; ++ori) {
          const RotOri& ro = rep->o[ori];
          uint64_t ovl[44] = {}, seen[44] = {};
          constexpr int SO = 22;
          for (int a = 0; a < naX; ++a) {
            for (int b = 0; b < nbX; ++b) {
              ovl[aX[a].x - ro.X[b].x + SO] |= 1ULL << (aX[a].y - ro.X[b].y + SO);
            }
          }
          for (int a = 0; a < naW; ++a) {
            for (int b = 0; b < nbX; ++b) {
              for (int d = 0; d < 3; ++d) {
                ovl[aW[a].x + EX[d] - ro.X[b].x + SO] |=
                    1ULL << (aW[a].y + EY[d] - ro.X[b].y + SO);
              }
            }
          }
          for (int a = 0; a < naX; ++a) {
            for (int b = 0; b < nbW; ++b) {
              for (int d = 0; d < 3; ++d) {
                ovl[aX[a].x - (ro.W[b].x + EX[d]) + SO] |=
                    1ULL << (aX[a].y - (ro.W[b].y + EY[d]) + SO);
              }
            }
          }
          int ns = 0;
          for (int a = 0; a < c1A; ++a) {
            for (int b = 0; b < ro.cA; ++b) {
              int sx = p1A[a].first - ro.pA[b].first + SO;
              int sy = p1A[a].second - ro.pA[b].second + SO;
              if (!((ovl[sx] >> sy) & 1ULL) && !((seen[sx] >> sy) & 1ULL)) {
                seen[sx] |= 1ULL << sy;
                shifts[ns++] = (sx << 8) | sy;
              }
            }
          }
          for (int s = 0; s < ns; ++s) {
            int sx = (shifts[s] >> 8) - SO, sy = (shifts[s] & 255) - SO, sz = -sx - sy;
            int nuX = 0, nuF1 = 0, nuF2 = 0, nuW = 0;
            auto cp = [&](const Pt3* a, int na, const Pt3* b, int nb, Pt3* u, int& nu) {
              for (int t = 0; t < na; ++t) u[nu++] = a[t];
              for (int t = 0; t < nb; ++t) {
                u[nu++] = {static_cast<int8_t>(b[t].x + sx),
                           static_cast<int8_t>(b[t].y + sy),
                           static_cast<int8_t>(b[t].z + sz)};
              }
            };
            cp(aX, naX, ro.X, nbX, uX, nuX);
            cp(aF1, naF1, ro.F1, nbF1, uF1, nuF1);
            cp(aF2, naF2, ro.F2, nbF2, uF2, nuF2);
            cp(aW, naW, ro.W, nbW, uW, nuW);
            State cs{};
            int lo[3], hi[3], bpm = 0;
            if (canon_ex(uX, nuX, uF1, nuF1, uF2, nuF2, uW, nuW, span_max, cs, lo, hi, bpm)) {
              dst.add(cs, wp);
              if constexpr (RECORD) {
                uint32_t di = ks.idx[dst_st].find(cs);
                if (di != NO_IDX) {
                  int lo2[3] = {ro.lo[0] + sx, ro.lo[1] + sy, ro.lo[2] + sz};
                  int hi2[3] = {ro.hi[0] + sx, ro.hi[1] + sy, ro.hi[2] + sz};
                  push_edge(*eA, static_cast<uint32_t>(i), di, wa, lo1, hi1, lo, hi, bpm, 0);
                  push_edge(*eB, static_cast<uint32_t>(j), di, wb, lo2, hi2, lo, hi, bpm, ori);
                }
              }
            } else {
              add_to(ex.sz, wp);
            }
          }
        }
      }
    }
  };

  SVec vT = finalize_stage(ST_T, wm.T);
  wm.M0.clear();
  auto add_to_M0 = [&](const SVec& vec, std::vector<Edge>* ev) {
    int z0[3] = {0, 0, 0};
    for (size_t i = 0; i < vec.size(); ++i) {
      wm.M0.add(vec[i].second, vec[i].first);
      if constexpr (RECORD) {
        push_edge(*ev, static_cast<uint32_t>(i), ks.idx[ST_M0].find(vec[i].second),
                  ONE, z0, z0, z0, z0, 0);
      }
    }
  };
  add_to_M0(vT, RECORD ? &lg->e_T_M0 : nullptr);
  merge_A(vT, vT, true, wm.d1, ST_DA0,
          RECORD ? &lg->e_T_DA0 : nullptr, RECORD ? &lg->e_T_DA0 : nullptr);
  SVec vd = finalize_stage(ST_DA0, wm.d1);
  add_to_M0(vd, RECORD ? &lg->e_DA_M0[0] : nullptr);
  for (int rep = 0; rep < 3; ++rep) {
    merge_A(vd, vT, false, wm.d2, ST_DA1 + rep,
            RECORD ? &lg->e_DA_DA[rep] : nullptr, RECORD ? &lg->e_T_DA[rep] : nullptr);
    vd = finalize_stage(ST_DA1 + rep, wm.d2);
    add_to_M0(vd, RECORD ? &lg->e_DA_M0[rep + 1] : nullptr);
  }
  {
    u128 sd_rX = 0, sd_nA = 0, sd_F = 0, st_X = 0, st_F = 0;
    for (const auto& kv : vd) {
      Foot f;
      get_foot(kv.second, f, false);
      add_to(sd_rX, mul_u64_chk(kv.first, static_cast<uint64_t>(f.rX)));
      add_to(sd_nA, mul_u64_chk(kv.first, static_cast<uint64_t>(f.nA)));
      add_to(sd_F, mul_u64_chk(kv.first, static_cast<uint64_t>(f.nF1)));
    }
    for (const auto& kv : vT) {
      add_to(st_X, mul_u64_chk(kv.first, kv.second.nX));
      add_to(st_F, mul_u64_chk(kv.first, kv.second.nF1));
    }
    add_to(ex.mA, add_chk(mul_up(add_chk(sd_rX, mul_u64_chk(sd_F, 3)), st_X),
                          mul_up(sd_nA, st_F)));
  }

  // Add pure s1 animals (k = 1..7; k >= 8 exits via anim_tot[8] * p1^8).
  for (int k = 1; k < par.anim_K; ++k) {
    for (const auto& kv : anim_by_k[k]) {
      u128 w = mul_u64_chk(p1p[k], kv.second);
      Pt3 ax[32], d1p[32], d2p[32], d3p[32];
      unpack_state(kv.first, ax, d1p, d2p, d3p);
      int lo[3], hi[3];
      bbox_of(ax, k, nullptr, 0, nullptr, 0, nullptr, 0, lo, hi);
      if (k > S_max || hi[0] - lo[0] > span_max || hi[1] - lo[1] > span_max ||
          hi[2] - lo[2] > span_max) {
        add_to(ex.sz, w);
        continue;
      }
      wm.M0.add(kv.first, w);
      if constexpr (RECORD) {
        uint32_t di = ks.idx[ST_M0].find(kv.first);
        if (di != NO_IDX) {
          u128 ws1 = mul_u64_chk(p1p[k - 1], kv.second);
          for (int t = 0; t < k; ++t) {
            int qs[3] = {ax[t].x, ax[t].y, ax[t].z};
            push_edge(lg->e_Q_M0, s1_idx, di, ws1, qs, qs, lo, hi, 0);
          }
        }
      }
    }
  }
  add_to(ex.h, mul_u64_chk(p1p[par.anim_K], anim_tot[par.anim_K]));

  // 7. Stage-2 merge_R.
  SVec vM0 = finalize_stage(ST_M0, wm.M0);
  auto merge_R = [&](const SVec& A, const SVec& B, bool same, PMap& dst,
                     int dst_st, std::vector<Edge>* eA, std::vector<Edge>* eB,
                     std::vector<Edge>* eW) {
    dst.clear();
    const size_t m = B.size();
    if (A.empty() || m == 0) return;
    std::vector<int> b_nR(m);
    for (size_t j = 0; j < m; ++j) {
      Foot f;
      get_foot(B[j].second, f, true);
      b_nR[j] = f.nR;
    }
    std::vector<u128> sufX(m + 1, 0), sufF(m + 1, 0), sufR(m + 1, 0);
    for (size_t j = m; j-- > 0;) {
      sufX[j] = add_chk(sufX[j + 1], mul_u64_chk(B[j].first, B[j].second.nX));
      sufF[j] = add_chk(sufF[j + 1], mul_u64_chk(B[j].first, B[j].second.nF1));
      sufR[j] = add_chk(sufR[j + 1], mul_u64_chk(B[j].first, static_cast<uint64_t>(b_nR[j])));
    }
    size_t j_lim = 0;
    while (j_lim < m && j_lim < 32768 && mul_up(A[0].first, B[j_lim].first) >= pk_th) {
      ++j_lim;
    }
    std::vector<RotEntry> rcache(j_lim);
    for (size_t j = 0; j < j_lim; ++j) build_rot(B[j].second, rcache[j], true);
    RotEntry rtmp{};

    Pt3 aX[32], aF1[32], aF2[32], aW[32];
    Pt3 uX[64], uF1[64], uF2[64], uW[64];
    for (size_t i = 0; i < A.size(); ++i) {
      const u128 v1 = A[i].first;
      size_t j0 = same ? i : 0;
      if (j0 >= m) break;
      const State& sa = A[i].second;
      int naX = sa.nX, naF1 = sa.nF1, naF2 = sa.nF2, naW = sa.nW;
      unpack_state(sa, aX, aF1, aF2, aW);
      Foot f1;
      get_foot_pts(aX, naX, aF1, naF1, aW, naW, f1, true);
      auto tub = [&](size_t j) -> u128 {
        u128 t1 = mul_u64_chk(add_chk(mul_up(sufX[j], py_mr), sufF[j]),
                              static_cast<uint64_t>(f1.nR));
        u128 t2 = add_chk(mul_up(mul_u64_chk(sufR[j], static_cast<uint64_t>(f1.nX)), py_mr),
                          mul_u64_chk(sufR[j], static_cast<uint64_t>(f1.nF1)));
        return mul_up(v1, add_chk(t1, t2));
      };
      if (mul_up(v1, B[j0].first) < pk_th) {
        add_to(ex.mR, tub(j0));
        continue;
      }
      int lo1[3], hi1[3];
      bbox_of(aX, naX, aF1, naF1, aF2, naF2, aW, naW, lo1, hi1);
      std::pair<int8_t, int8_t> p1A[128], p1R[256];
      int c1A = 0, c1R = 0;
      for (int x = 0; x < 20; ++x) {
        uint32_t u = f1.A[x];
        while (u) {
          int y = ctz32(u);
          u &= u - 1;
          p1A[c1A++] = {static_cast<int8_t>(x - 1), static_cast<int8_t>(y - 1)};
        }
        u = f1.R[x];
        while (u) {
          int y = ctz32(u);
          u &= u - 1;
          p1R[c1R++] = {static_cast<int8_t>(x - 1), static_cast<int8_t>(y - 1)};
        }
      }
      for (size_t j = j0; j < m; ++j) {
        const u128 v2 = B[j].first;
        const u128 v12 = mul_up(v1, v2);
        if (v12 < pk_th) {
          add_to(ex.mR, tub(j));
          break;
        }
        const State& sb = B[j].second;
        int nbX = sb.nX, nbF1 = sb.nF1, nbF2 = sb.nF2, nbW = sb.nW;
        int nbR = b_nR[j];
        uint64_t fdiv = (same && i == j) ? 2 : 1;
        u128 v12x = mul_up(v12, py_mr);
        bool do_X = (v12x >= pk_th);
        bool has_F = (f1.nF1 > 0 || nbF1 > 0);
        uint64_t cX = static_cast<uint64_t>(f1.nR * nbX + f1.nX * nbR);
        uint64_t cF = static_cast<uint64_t>(f1.nR * nbF1 + f1.nF1 * nbR);
        if (!do_X && !has_F) {
          add_to(ex.mR, div_up_u64(mul_u64_chk(v12x, cX), fdiv));
          continue;
        }
        if (naX + nbX + naF1 + nbF1 + naF2 + nbF2 + 1 > S_max || naW + nbW > S_max) {
          add_to(ex.sz, div_up_u64(add_chk(mul_u64_chk(v12x, cX), mul_u64_chk(v12, cF)), fdiv));
          continue;
        }
        if (!do_X) {
          add_to(ex.mR, div_up_u64(mul_u64_chk(v12x, cX), fdiv));
        }
        const RotEntry* rep = nullptr;
        if (j < j_lim) {
          rep = &rcache[j];
        } else {
          build_rot(sb, rtmp, true);
          rep = &rtmp;
        }
        uint64_t div6 = fdiv * 6;
        u128 wpF = div_up_u64(v12, div6);
        u128 wpX = div_up_u64(v12x, div6);
        u128 waF = RECORD ? div_up_u64(v2, div6) : 0;
        u128 wbF = RECORD ? div_up_u64(v1, div6) : 0;
        u128 waX = RECORD ? div_up_u64(mul_up(v2, py_mr), div6) : 0;
        u128 wbX = RECORD ? div_up_u64(mul_up(v1, py_mr), div6) : 0;
        for (int ori = 0; ori < 6; ++ori) {
          const RotOri& ro = rep->o[ori];
          uint64_t ovl[44] = {}, seenF[44] = {};
          constexpr int SO = 22;
          for (int a = 0; a < c1A; ++a) {
            for (int b = 0; b < ro.cA; ++b) {
              ovl[p1A[a].first - ro.pA[b].first + SO] |=
                  1ULL << (p1A[a].second - ro.pA[b].second + SO);
            }
          }
          for (int a = 0; a < naW; ++a) {
            for (int b = 0; b < nbX; ++b) {
              for (int d = 0; d < 3; ++d) {
                ovl[aW[a].x + EX[d] - ro.X[b].x + SO] |=
                    1ULL << (aW[a].y + EY[d] - ro.X[b].y + SO);
              }
            }
          }
          for (int a = 0; a < naX; ++a) {
            for (int b = 0; b < nbW; ++b) {
              for (int d = 0; d < 3; ++d) {
                ovl[aX[a].x - (ro.W[b].x + EX[d]) + SO] |=
                    1ULL << (aX[a].y - (ro.W[b].y + EY[d]) + SO);
              }
            }
          }
          auto emit_u = [&](int sx, int sy, bool addp, int px, int pyc) {
            int sz = -sx - sy;
            int nuX = 0, nuF1 = 0, nuF2 = 0, nuW = 0;
            auto cp = [&](const Pt3* a, int na, const Pt3* b, int nb, Pt3* u, int& nu) {
              for (int t = 0; t < na; ++t) u[nu++] = a[t];
              for (int t = 0; t < nb; ++t) {
                u[nu++] = {static_cast<int8_t>(b[t].x + sx),
                           static_cast<int8_t>(b[t].y + sy),
                           static_cast<int8_t>(b[t].z + sz)};
              }
            };
            cp(aX, naX, ro.X, nbX, uX, nuX);
            cp(aF1, naF1, ro.F1, nbF1, uF1, nuF1);
            int pzc = 1 - px - pyc;
            if (addp) {
              uF1[nuF1++] = {static_cast<int8_t>(px), static_cast<int8_t>(pyc),
                             static_cast<int8_t>(pzc)};
            }
            cp(aF2, naF2, ro.F2, nbF2, uF2, nuF2);
            cp(aW, naW, ro.W, nbW, uW, nuW);
            u128 wp = addp ? wpX : wpF;
            State cs{};
            int lo[3], hi[3], bpm = 0;
            if (canon_ex(uX, nuX, uF1, nuF1, uF2, nuF2, uW, nuW, span_max, cs, lo, hi, bpm)) {
              dst.add(cs, wp);
              if constexpr (RECORD) {
                uint32_t di = ks.idx[dst_st].find(cs);
                if (di != NO_IDX) {
                  int lo2[3] = {ro.lo[0] + sx, ro.lo[1] + sy, ro.lo[2] + sz};
                  int hi2[3] = {ro.hi[0] + sx, ro.hi[1] + sy, ro.hi[2] + sz};
                  push_edge(*eA, static_cast<uint32_t>(i), di,
                            addp ? waX : waF, lo1, hi1, lo, hi, bpm, 0);
                  push_edge(*eB, static_cast<uint32_t>(j), di,
                            addp ? wbX : wbF, lo2, hi2, lo, hi, bpm, ori);
                  if (addp) {
                    int ws[3] = {px - 1, pyc - 1, pzc - 1};
                    push_edge(*eW, 0, di, wpF, ws, ws, lo, hi, bpm, 0);
                    u128 wp2 = mul_u64_chk(wp, 2);
                    add_to(lg->src_N0[dst_st][di], wp2);
                    for (int c = 0; c < 3; ++c) {
                      int ci = PM[bpm][c];
                      int sp1 = hi[ci] - lo[ci] + 1;
                      Dy64 mb = mub(sp1), mf = muf(sp1), mp = mup(hi[ci] - ws[ci]);
                      add_to(lg->src_B[dst_st][di][c], mul_dy64_up(wp, mb.m, mb.e));
                      add_to(lg->src_F[dst_st][di][c], mul_dy64_up(wp, mf.m, mf.e));
                      add_to(lg->src_BX[dst_st][di][c], mul_dy64_up(wp2, mp.m, mp.e));
                    }
                  }
                }
              }
            } else {
              add_to(ex.sz, wp);
            }
          };
          for (int a = 0; a < c1R; ++a) {
            for (int b = 0; b < nbF1; ++b) {
              int sx = p1R[a].first - ro.F1[b].x + SO;
              int sy = p1R[a].second - ro.F1[b].y + SO;
              if (!((ovl[sx] >> sy) & 1ULL) && !((seenF[sx] >> sy) & 1ULL)) {
                seenF[sx] |= 1ULL << sy;
                emit_u(sx - SO, sy - SO, false, 0, 0);
              }
            }
          }
          for (int a = 0; a < naF1; ++a) {
            for (int b = 0; b < ro.cR; ++b) {
              int sx = aF1[a].x - ro.pR[b].first + SO;
              int sy = aF1[a].y - ro.pR[b].second + SO;
              if (!((ovl[sx] >> sy) & 1ULL) && !((seenF[sx] >> sy) & 1ULL)) {
                seenF[sx] |= 1ULL << sy;
                emit_u(sx - SO, sy - SO, false, 0, 0);
              }
            }
          }
          if (do_X) {
            for (int a = 0; a < c1R; ++a) {
              for (int b = 0; b < ro.cA; ++b) {
                int sx = p1R[a].first - ro.pA[b].first + SO;
                int sy = p1R[a].second - ro.pA[b].second + SO;
                if (!((ovl[sx] >> sy) & 1ULL) && !((seenF[sx] >> sy) & 1ULL)) {
                  emit_u(sx - SO, sy - SO, true, p1R[a].first, p1R[a].second);
                }
              }
            }
            for (int a = 0; a < c1A; ++a) {
              for (int b = 0; b < ro.cR; ++b) {
                int sx = p1A[a].first - ro.pR[b].first + SO;
                int sy = p1A[a].second - ro.pR[b].second + SO;
                if (!((ovl[sx] >> sy) & 1ULL) && !((seenF[sx] >> sy) & 1ULL)) {
                  emit_u(sx - SO, sy - SO, true, p1A[a].first, p1A[a].second);
                }
              }
            }
          }
        }
      }
    }
  };

  if (fixed_KP) {
    P_out_vec.assign(ks.K[ST_P].size(), 0);
  } else {
    wm.Pout.clear();
  }
  auto put_P = [&](const State& out, u128 sv, uint32_t si,
                   const int lo0[3], const int hi0[3],
                   const int lo[3], const int hi[3], int bpm,
                   std::vector<Edge>* eP, std::vector<Edge>* eF1, std::vector<Edge>* eF2) {
    int dst_st = ST_P;
    uint32_t di = NO_IDX;
    if (out.nX == 0 && out.nF2 == 0 && out.nW == 0 && out.nF1 == 1) {
      add_to(vf1_out, sv);
      dst_st = ST_F1;
      di = 0;
    } else if (out.nX == 0 && out.nF1 == 0 && out.nW == 0 && out.nF2 == 1) {
      add_to(vf2_out, sv);
      dst_st = ST_F2;
      di = 0;
    } else if (fixed_KP) {
      di = ks.idx[ST_P].find(out);
      if (di == NO_IDX) {
        add_to(ex.pr, sv);
        return;
      }
      add_to(P_out_vec[di], sv);
    } else {
      wm.Pout.add(out, sv);
    }
    if constexpr (RECORD) {
      auto* ev = (dst_st == ST_P) ? eP : (dst_st == ST_F1 ? eF1 : eF2);
      push_edge(*ev, si, di, ONE, lo0, hi0, lo, hi, bpm, 0);
      for (int c = 0; c < 3; ++c) {
        int i = PM[bpm][c];
        require(lo[i] >= lo0[i], "strip_W lo decreased");
        if (hi[i] > hi0[i]) {
          Dy64 mf = muf(hi[i] - lo[i] + 1);
          add_to(lg->src_F[dst_st][di][c], mul_dy64_up(sv, mf.m, mf.e));
        }
      }
    }
  };
  auto add_stripped = [&](const SVec& vec, std::vector<Edge>* eP,
                          std::vector<Edge>* eF1, std::vector<Edge>* eF2) {
    int z0[3] = {0, 0, 0};
    for (size_t si = 0; si < vec.size(); ++si) {
      const u128 sv = vec[si].first;
      const State& s = vec[si].second;
      if (s.nW == 0) {
        put_P(s, sv, static_cast<uint32_t>(si), z0, z0, z0, z0, 0, eP, eF1, eF2);
        continue;
      }
      Pt3 sX[32], sF1[32], sF2[64], sW[32], nw[32];
      int nx = s.nX, nf1 = s.nF1, nf2 = s.nF2, nw0 = s.nW;
      unpack_state(s, sX, sF1, sF2, sW);
      int lo0[3], hi0[3];
      bbox_of(sX, nx, sF1, nf1, sF2, nf2, sW, nw0, lo0, hi0);
      uint32_t Am[20] = {}, Fm[20] = {};
      for (int i = 0; i < nx; ++i) {
        int x = sX[i].x + 1, y = sX[i].y + 1;
        Am[x] |= 3u << y;
        Am[x + 1] |= 1u << y;
      }
      for (int i = 0; i < nf1; ++i) {
        int x = sF1[i].x + 1, y = sF1[i].y + 1;
        Fm[x] |= 1u << y;
        Am[x] |= 1u << y;
      }
      int nnw = 0;
      for (int i = 0; i < nw0; ++i) {
        int x = sW[i].x + 1, y = sW[i].y + 1;
        bool hF = false, hA = false;
        for (int d = 0; d < 3; ++d) {
          int rx = x + PX[d], ry = y + PY[d];
          if ((Fm[rx] >> ry) & 1u) hF = true;
          if ((Am[rx] >> ry) & 1u) hA = true;
        }
        if (hF) {
          int ux = sW[i].x + 1, uy = sW[i].y + 1;
          sF2[nf2++] = {static_cast<int8_t>(ux), static_cast<int8_t>(uy),
                        static_cast<int8_t>(2 - ux - uy)};
        } else if (hA) {
          nw[nnw++] = sW[i];
        }
      }
      if (nx == 0 && nf1 == 0 && nf2 == 0 && nnw == 0) continue;
      if (nx + nf1 + nf2 > S_max) {
        add_to(ex.sz, sv);
        continue;
      }
      State out{};
      int lo[3], hi[3], bpm = 0;
      if (!canon_ex(sX, nx, sF1, nf1, sF2, nf2, nw, nnw, span_max, out, lo, hi, bpm)) {
        add_to(ex.sz, sv);
        continue;
      }
      put_P(out, sv, static_cast<uint32_t>(si), lo0, hi0, lo, hi, bpm, eP, eF1, eF2);
    }
  };

  add_stripped(vM0, RECORD ? &lg->e_M0_P : nullptr,
               RECORD ? &lg->e_M0_F1 : nullptr, RECORD ? &lg->e_M0_F2 : nullptr);
  merge_R(vM0, vM0, true, wm.d1, ST_DR0,
          RECORD ? &lg->e_M0_DR0 : nullptr, RECORD ? &lg->e_M0_DR0 : nullptr,
          RECORD ? &lg->e_W11_DR0 : nullptr);
  vd = finalize_stage(ST_DR0, wm.d1);
  add_stripped(vd, RECORD ? &lg->e_DR_P[0] : nullptr,
               RECORD ? &lg->e_DR_F1[0] : nullptr, RECORD ? &lg->e_DR_F2[0] : nullptr);
  for (int rep = 0; rep < 2; ++rep) {
    merge_R(vd, vM0, false, wm.d2, ST_DR1 + rep,
            RECORD ? &lg->e_DR_DR[rep] : nullptr,
            RECORD ? &lg->e_M0_DR[rep] : nullptr,
            RECORD ? &lg->e_W11_DR[rep] : nullptr);
    vd = finalize_stage(ST_DR1 + rep, wm.d2);
    add_stripped(vd, RECORD ? &lg->e_DR_P[rep + 1] : nullptr,
                 RECORD ? &lg->e_DR_F1[rep + 1] : nullptr,
                 RECORD ? &lg->e_DR_F2[rep + 1] : nullptr);
  }
  {
    u128 srR = 0, srX = 0, srF = 0, smR = 0, smX = 0, smF = 0;
    for (const auto& kv : vd) {
      Foot f;
      get_foot(kv.second, f, true);
      add_to(srR, mul_u64_chk(kv.first, static_cast<uint64_t>(f.nR)));
      add_to(srX, mul_u64_chk(kv.first, kv.second.nX));
      add_to(srF, mul_u64_chk(kv.first, kv.second.nF1));
    }
    for (const auto& kv : vM0) {
      Foot f;
      get_foot(kv.second, f, true);
      add_to(smR, mul_u64_chk(kv.first, static_cast<uint64_t>(f.nR)));
      add_to(smX, mul_u64_chk(kv.first, kv.second.nX));
      add_to(smF, mul_u64_chk(kv.first, kv.second.nF1));
    }
    add_to(ex.mR, add_chk(mul_up(srR, add_chk(mul_up(smX, py_mr), smF)),
                          mul_up(add_chk(mul_up(srX, py_mr), srF), smR)));
  }

  if (!fixed_KP) {
    P_next = prune_sort(wm.Pout, pr_th, ex.pr);
  }
}

// --- Linear propagation helpers ---

inline void apply_scalar(const std::vector<Edge>& ev,
                         const std::vector<u128>& src,
                         std::vector<u128>& dst) {
  for (const Edge& e : ev) {
    u128 x = src[e.src];
    if (x) add_to(dst[e.dst], mul_dy64_up(x, e.wm, e.we));
  }
}

// Sort edges by (dst, src, pmap, db, df) and merge identical keys with exact
// upward-rounded weight addition (improves cache locality and shrinks count).
void compact_edges(std::vector<Edge>& ev) {
  if (ev.size() <= 1) return;
  auto tag_of = [](const Edge& e) -> uint64_t {
    return static_cast<uint64_t>(e.pmap) |
           (static_cast<uint64_t>(static_cast<uint8_t>(e.db[0])) << 8) |
           (static_cast<uint64_t>(static_cast<uint8_t>(e.db[1])) << 16) |
           (static_cast<uint64_t>(static_cast<uint8_t>(e.db[2])) << 24) |
           (static_cast<uint64_t>(static_cast<uint8_t>(e.df[0])) << 32) |
           (static_cast<uint64_t>(static_cast<uint8_t>(e.df[1])) << 40) |
           (static_cast<uint64_t>(static_cast<uint8_t>(e.df[2])) << 48);
  };
  std::sort(ev.begin(), ev.end(), [&](const Edge& a, const Edge& b) {
    if (a.dst != b.dst) return a.dst < b.dst;
    if (a.src != b.src) return a.src < b.src;
    return tag_of(a) < tag_of(b);
  });
  size_t out = 0;
  for (size_t i = 0; i < ev.size();) {
    size_t j = i + 1;
    uint64_t ti = tag_of(ev[i]);
    while (j < ev.size() && ev[j].dst == ev[i].dst && ev[j].src == ev[i].src &&
           tag_of(ev[j]) == ti) {
      ++j;
    }
    Edge e = ev[i];
    if (j > i + 1) {
      u128 acc = 0;
      for (size_t k = i; k < j; ++k) {
        add_to(acc, mul_dy64_up(ONE, ev[k].wm, ev[k].we));
      }
      to_dy32_up(acc, e.wm, e.we);
    }
    ev[out++] = e;
    i = j;
  }
  ev.resize(out);
  ev.shrink_to_fit();
}

void compact_graph(LinGraph& lg) {
  compact_edges(lg.e_P_Q); compact_edges(lg.e_P_F2); compact_edges(lg.e_P_W1);
  compact_edges(lg.e_F1_Q); compact_edges(lg.e_F2_Q);
  compact_edges(lg.e_W12_Q); compact_edges(lg.e_W12_F2); compact_edges(lg.e_W12_W1);
  compact_edges(lg.e_Q_T); compact_edges(lg.e_T_DA0);
  compact_edges(lg.e_T_M0); compact_edges(lg.e_Q_M0);
  compact_edges(lg.e_M0_DR0); compact_edges(lg.e_W11_DR0);
  compact_edges(lg.e_M0_P); compact_edges(lg.e_M0_F1); compact_edges(lg.e_M0_F2);
  for (int r = 0; r < 3; ++r) {
    compact_edges(lg.e_DA_DA[r]); compact_edges(lg.e_T_DA[r]);
    compact_edges(lg.e_DR_P[r]); compact_edges(lg.e_DR_F1[r]); compact_edges(lg.e_DR_F2[r]);
  }
  for (int r = 0; r < 4; ++r) compact_edges(lg.e_DA_M0[r]);
  for (int r = 0; r < 2; ++r) {
    compact_edges(lg.e_DR_DR[r]); compact_edges(lg.e_M0_DR[r]); compact_edges(lg.e_W11_DR[r]);
  }
}

template <bool USE_F>
inline void apply_vec3(const std::vector<Edge>& ev,
                       const std::vector<Vec3>& src,
                       std::vector<Vec3>& dst,
                       const Dy32 mp[65]) {
  for (const Edge& e : ev) {
    const Vec3& sv = src[e.src];
    if ((sv[0] | sv[1] | sv[2]) == 0) continue;
    Vec3& dv = dst[e.dst];
    const uint64_t wm = e.wm;
    const int we = e.we;
    for (int c = 0; c < 3; ++c) {
      int sc = (e.pmap >> (2 * c)) & 3;
      u128 x = sv[sc];
      if (!x) continue;
      int d = USE_F ? e.df[c] : e.db[c];
      const Dy32& p = mp[d + 32];
      // wm < 2^32 and p.m < 2^32, so wm * p.m fits in uint64_t with no rounding.
      add_to(dv[c], mul_dy64_up(x, wm * p.m, we + p.e));
    }
  }
}

inline void sym_stage(std::vector<Vec3>& v, const std::vector<uint8_t>& aut) {
  for (size_t i = 0; i < v.size(); ++i) {
    uint8_t am = aut[i];
    if (am == 1) continue;
    Vec3& x = v[i];
    u128 s0 = x[0], s1 = x[1], s2 = x[2];
    uint64_t cnt = 1;
    for (int pm = 1; pm < 6; ++pm) {
      if ((am >> pm) & 1u) {
        ++cnt;
        add_to(s0, x[PM[pm][0]]);
        add_to(s1, x[PM[pm][1]]);
        add_to(s2, x[PM[pm][2]]);
      }
    }
    x[0] = div_up_u64(s0, cnt);
    x[1] = div_up_u64(s1, cnt);
    x[2] = div_up_u64(s2, cnt);
  }
}

void lin_step_scalar(const LinGraph& lg,
                     const std::vector<u128>& inP,
                     const std::vector<u128>& inF1,
                     const std::vector<u128>& inF2,
                     const std::vector<u128>& inW1_1,
                     const std::vector<u128>& inW1_2,
                     const std::vector<u128>* src_arr,
                     std::vector<u128> cur[NUM_ST],
                     bool only_Q) {
  for (int st = 0; st < NUM_ST; ++st) {
    if (only_Q && st != ST_Q && st != ST_F2 && st != ST_W1) continue;
    if (src_arr && !src_arr[st].empty()) {
      cur[st] = src_arr[st];
    } else {
      std::fill(cur[st].begin(), cur[st].end(), 0);
    }
  }
  apply_scalar(lg.e_P_Q, inP, cur[ST_Q]);
  apply_scalar(lg.e_F1_Q, inF1, cur[ST_Q]);
  apply_scalar(lg.e_F2_Q, inF2, cur[ST_Q]);
  apply_scalar(lg.e_W12_Q, inW1_2, cur[ST_Q]);
  apply_scalar(lg.e_P_F2, inP, cur[ST_F2]);
  apply_scalar(lg.e_W12_F2, inW1_2, cur[ST_F2]);
  apply_scalar(lg.e_P_W1, inP, cur[ST_W1]);
  apply_scalar(lg.e_W12_W1, inW1_2, cur[ST_W1]);
  if (only_Q) return;

  apply_scalar(lg.e_Q_T, cur[ST_Q], cur[ST_T]);
  apply_scalar(lg.e_T_DA0, cur[ST_T], cur[ST_DA0]);
  for (int r = 0; r < 3; ++r) {
    apply_scalar(lg.e_DA_DA[r], cur[ST_DA0 + r], cur[ST_DA1 + r]);
    apply_scalar(lg.e_T_DA[r], cur[ST_T], cur[ST_DA1 + r]);
  }
  apply_scalar(lg.e_T_M0, cur[ST_T], cur[ST_M0]);
  for (int r = 0; r < 4; ++r) apply_scalar(lg.e_DA_M0[r], cur[ST_DA0 + r], cur[ST_M0]);
  apply_scalar(lg.e_Q_M0, cur[ST_Q], cur[ST_M0]);

  apply_scalar(lg.e_M0_DR0, cur[ST_M0], cur[ST_DR0]);
  apply_scalar(lg.e_W11_DR0, inW1_1, cur[ST_DR0]);
  for (int r = 0; r < 2; ++r) {
    apply_scalar(lg.e_DR_DR[r], cur[ST_DR0 + r], cur[ST_DR1 + r]);
    apply_scalar(lg.e_M0_DR[r], cur[ST_M0], cur[ST_DR1 + r]);
    apply_scalar(lg.e_W11_DR[r], inW1_1, cur[ST_DR1 + r]);
  }

  apply_scalar(lg.e_M0_P, cur[ST_M0], cur[ST_P]);
  apply_scalar(lg.e_M0_F1, cur[ST_M0], cur[ST_F1]);
  apply_scalar(lg.e_M0_F2, cur[ST_M0], cur[ST_F2]);
  for (int r = 0; r < 3; ++r) {
    apply_scalar(lg.e_DR_P[r], cur[ST_DR0 + r], cur[ST_P]);
    apply_scalar(lg.e_DR_F1[r], cur[ST_DR0 + r], cur[ST_F1]);
    apply_scalar(lg.e_DR_F2[r], cur[ST_DR0 + r], cur[ST_F2]);
  }
}

template <bool USE_F>
void lin_step_vec3(const KeptSets& ks, const LinGraph& lg,
                   const std::vector<Vec3>& inP,
                   const std::vector<Vec3>& inF1,
                   const std::vector<Vec3>& inF2,
                   const std::vector<Vec3>& inW1_1,
                   const std::vector<Vec3>& inW1_2,
                   const std::vector<Vec3> src_arr[NUM_ST],
                   std::vector<Vec3> cur[NUM_ST],
                   const Dy32 mp[65]) {
  for (int st = 0; st < NUM_ST; ++st) {
    if (!src_arr[st].empty()) {
      cur[st] = src_arr[st];
    } else {
      std::fill(cur[st].begin(), cur[st].end(), Vec3{0, 0, 0});
    }
  }
  apply_vec3<USE_F>(lg.e_P_Q, inP, cur[ST_Q], mp);
  apply_vec3<USE_F>(lg.e_F1_Q, inF1, cur[ST_Q], mp);
  apply_vec3<USE_F>(lg.e_F2_Q, inF2, cur[ST_Q], mp);
  apply_vec3<USE_F>(lg.e_W12_Q, inW1_2, cur[ST_Q], mp);
  sym_stage(cur[ST_Q], ks.aut[ST_Q]);

  apply_vec3<USE_F>(lg.e_P_F2, inP, cur[ST_F2], mp);
  apply_vec3<USE_F>(lg.e_W12_F2, inW1_2, cur[ST_F2], mp);
  apply_vec3<USE_F>(lg.e_P_W1, inP, cur[ST_W1], mp);
  apply_vec3<USE_F>(lg.e_W12_W1, inW1_2, cur[ST_W1], mp);
  sym_stage(cur[ST_W1], ks.aut[ST_W1]);

  apply_vec3<USE_F>(lg.e_Q_T, cur[ST_Q], cur[ST_T], mp);
  sym_stage(cur[ST_T], ks.aut[ST_T]);

  apply_vec3<USE_F>(lg.e_T_DA0, cur[ST_T], cur[ST_DA0], mp);
  sym_stage(cur[ST_DA0], ks.aut[ST_DA0]);
  for (int r = 0; r < 3; ++r) {
    apply_vec3<USE_F>(lg.e_DA_DA[r], cur[ST_DA0 + r], cur[ST_DA1 + r], mp);
    apply_vec3<USE_F>(lg.e_T_DA[r], cur[ST_T], cur[ST_DA1 + r], mp);
    sym_stage(cur[ST_DA1 + r], ks.aut[ST_DA1 + r]);
  }

  apply_vec3<USE_F>(lg.e_T_M0, cur[ST_T], cur[ST_M0], mp);
  for (int r = 0; r < 4; ++r) apply_vec3<USE_F>(lg.e_DA_M0[r], cur[ST_DA0 + r], cur[ST_M0], mp);
  apply_vec3<USE_F>(lg.e_Q_M0, cur[ST_Q], cur[ST_M0], mp);
  sym_stage(cur[ST_M0], ks.aut[ST_M0]);

  apply_vec3<USE_F>(lg.e_M0_DR0, cur[ST_M0], cur[ST_DR0], mp);
  apply_vec3<USE_F>(lg.e_W11_DR0, inW1_1, cur[ST_DR0], mp);
  sym_stage(cur[ST_DR0], ks.aut[ST_DR0]);
  for (int r = 0; r < 2; ++r) {
    apply_vec3<USE_F>(lg.e_DR_DR[r], cur[ST_DR0 + r], cur[ST_DR1 + r], mp);
    apply_vec3<USE_F>(lg.e_M0_DR[r], cur[ST_M0], cur[ST_DR1 + r], mp);
    apply_vec3<USE_F>(lg.e_W11_DR[r], inW1_1, cur[ST_DR1 + r], mp);
    sym_stage(cur[ST_DR1 + r], ks.aut[ST_DR1 + r]);
  }

  apply_vec3<USE_F>(lg.e_M0_P, cur[ST_M0], cur[ST_P], mp);
  apply_vec3<USE_F>(lg.e_M0_F1, cur[ST_M0], cur[ST_F1], mp);
  apply_vec3<USE_F>(lg.e_M0_F2, cur[ST_M0], cur[ST_F2], mp);
  for (int r = 0; r < 3; ++r) {
    apply_vec3<USE_F>(lg.e_DR_P[r], cur[ST_DR0 + r], cur[ST_P], mp);
    apply_vec3<USE_F>(lg.e_DR_F1[r], cur[ST_DR0 + r], cur[ST_F1], mp);
    apply_vec3<USE_F>(lg.e_DR_F2[r], cur[ST_DR0 + r], cur[ST_F2], mp);
  }
  sym_stage(cur[ST_P], ks.aut[ST_P]);
  sym_stage(cur[ST_F1], ks.aut[ST_F1]);
  sym_stage(cur[ST_F2], ks.aut[ST_F2]);
}

// --- Strict CLI parsing ---

uint64_t parse_u64(const std::string& s) {
  require(!s.empty(), "empty integer");
  uint64_t v = 0;
  for (char ch : s) {
    require(ch >= '0' && ch <= '9', "non-digit in integer");
    uint64_t d = static_cast<uint64_t>(ch - '0');
    require(v <= (UINT64_MAX - d) / 10, "u64 parse overflow");
    v = v * 10 + d;
  }
  return v;
}

void parse_rat(const std::string& s, uint64_t& n, uint64_t& d) {
  size_t p = s.find('/');
  if (p == std::string::npos) {
    n = parse_u64(s);
    d = 1;
  } else {
    n = parse_u64(s.substr(0, p));
    d = parse_u64(s.substr(p + 1));
  }
  require(d > 0, "zero denominator");
}

void run_selftest() {
  // Check exact rounding of from_rat_up, mul_up, div_up_u64, to_dy32_up, mul_dy64_up.
  require(mul_up(ONE, ONE) == ONE, "1*1");
  require(mul_up(1, 1) == 1, "ceil(1/2^88)=1");
  require(mul_up(ONE + 1, ONE + 1) == ONE + 3, "(1+eps)^2");
  require(from_rat_up(1, 2) == (ONE >> 1), "1/2");
  u128 third = from_rat_up(1, 3);
  require(third * 3 > ONE && (third - 1) * 3 < ONE, "1/3");
  require(mul_up(third, from_rat_up(3, 1)) >= ONE, "1/3*3");
  // Check to_dy32_up and mul_dy64_up on boundary values.
  uint64_t st = 0x123456789abcdefULL;
  auto nxt = [&]() -> uint64_t {
    st = st * 6364136223846793005ULL + 1442695040888963407ULL;
    return st;
  };
  for (int i = 0; i < 1000; ++i) {
    u128 x = (static_cast<u128>(nxt() & ((1ULL << 30) - 1)) << 64) | nxt();
    if (i == 0) x = (static_cast<u128>(0xffffffffULL) << 40) | 1;  // carry to 2^32
    if (i == 1) x = 1;
    if (i == 2) x = 0;
    uint32_t wm;
    int16_t we;
    to_dy32_up(x, wm, we);
    u128 back = mul_dy64_up(ONE, wm, we);
    require(back >= x, "dy32 not upper bound");
    if (x > 0) {
      // Check tightness: back <= x + x/2^30 + 1
      require(back - x <= (x >> 30) + 1, "dy32 too loose");
    }
  }
  // Check Dy64 power table
  Dy64 tbl[65];
  fill_pow_table(5, 2, tbl);
  require(mul_dy64_up(ONE, tbl[32].m, tbl[32].e) == ONE, "pow 0");
  require(mul_dy64_up(ONE, tbl[33].m, tbl[33].e) == from_rat_up(5, 2), "pow 1");
  require(mul_dy64_up(ONE, tbl[31].m, tbl[31].e) >= from_rat_up(2, 5), "pow -1");
  // Check fixed triangular-lattice site animal counts (k = 1..8).
  precompute_animals(8);
  const uint64_t expected[9] = {0, 1, 3, 11, 44, 186, 814, 3652, 16689};
  for (int k = 1; k <= 8; ++k) {
    require(anim_tot[k] == expected[k], "animal count mismatch");
  }
  std::printf("SELFTEST_OK\n");
}

}  // namespace

int main(int argc, char** argv) {
  if (argc == 2 && std::string(argv[1]) == "--selftest") {
    run_selftest();
    return 0;
  }
  Params par{};
  par.q0zX[0] = 0;
  uint64_t pr_n = 0, pr_d = 0, pk_div = 5;
  int warm_steps = 18;
  bool verbose = false;
  uint32_t seen = 0;
  auto set_rat = [&](const std::string& val, u128& dst, int bit) {
    uint64_t n, d;
    parse_rat(val, n, d);
    dst = from_rat_up(n, d);
    seen |= 1u << bit;
  };
  for (int i = 1; i < argc; ++i) {
    std::string a(argv[i]);
    if (a == "--verbose") { verbose = true; continue; }
    size_t eq = a.find('=');
    require(eq != std::string::npos, "expected key=val");
    std::string k = a.substr(0, eq), v = a.substr(eq + 1);
    if (k == "pn") set_rat(v, par.pn, 0);
    else if (k == "q1_push") set_rat(v, par.q1_push, 1);
    else if (k == "qc") set_rat(v, par.qc, 2);
    else if (k == "q0") set_rat(v, par.q0, 3);
    else if (k == "q0zX1") set_rat(v, par.q0zX[1], 4);
    else if (k == "q0zX2") set_rat(v, par.q0zX[2], 5);
    else if (k == "q0zX3") set_rat(v, par.q0zX[3], 6);
    else if (k == "q0zZ") set_rat(v, par.q0zZ, 7);
    else if (k == "qz0") set_rat(v, par.qz0, 8);
    else if (k == "qz1") set_rat(v, par.qz1, 9);
    else if (k == "qz1b") set_rat(v, par.qz1b, 10);
    else if (k == "a_s0") set_rat(v, par.a_s0, 11);
    else if (k == "a_bd") set_rat(v, par.a_bd, 12);
    else if (k == "pr_th") { parse_rat(v, pr_n, pr_d); seen |= 1u << 13; }
    else if (k == "pk_div") { pk_div = parse_u64(v); seen |= 1u << 14; }
    else if (k == "S_max") { par.S_max = static_cast<int>(parse_u64(v)); seen |= 1u << 15; }
    else if (k == "span_max") { par.span_max = static_cast<int>(parse_u64(v)); seen |= 1u << 16; }
    else if (k == "A_max") { par.A_max = static_cast<int>(parse_u64(v)); seen |= 1u << 17; }
    else if (k == "mu_b") { parse_rat(v, par.mub_n, par.mub_d); seen |= 1u << 18; }
    else if (k == "mu_p") { parse_rat(v, par.mup_n, par.mup_d); seen |= 1u << 19; }
    else if (k == "mu_f") { parse_rat(v, par.muf_n, par.muf_d); seen |= 1u << 20; }
    else if (k == "warm_steps") { warm_steps = static_cast<int>(parse_u64(v)); }
    else fail("unknown argument key");
  }
  require(seen == ((1u << 21) - 1), "missing required argument");
  require(par.S_max >= 1 && par.S_max <= 22, "S_max range");
  require(par.span_max >= 1 && par.span_max <= 15, "span_max range");
  require(par.A_max >= 2 && par.A_max <= 200, "A_max range");
  require(pk_div >= 1, "pk_div range");
  par.pr_th = from_rat_up(pr_n, pr_d);
  par.pk_th = div_up_u64(par.pr_th, pk_div);
  fill_pow_table(par.mub_n, par.mub_d, par.mub_p);
  fill_pow_table(par.mup_n, par.mup_d, par.mup_p);
  fill_pow_table(par.muf_n, par.muf_d, par.muf_p);

  init_binom();
  precompute_animals(par.anim_K);
  {
    const uint64_t expected[9] = {0, 1, 3, 11, 44, 186, 814, 3652, 16689};
    for (int k = 1; k <= 8; ++k) {
      require(anim_tot[k] == expected[k], "animal count mismatch");
    }
  }

  WorkMaps wm;
  KeptSets ks;
  SVec vP, P_next;
  std::vector<u128> P_out_vec;
  u128 vf1 = 0, vf2 = 0, vw1_1 = 0, vw1_2 = 0;
  u128 vf1_o = 0, vf2_o = 0, vw1_o = 0, p_ext_X = 0;
  u128 p_ext_est = mul_u64_chk(par.q0, 2);
  Exits ex;

  // Phase 1: deterministic integer-only warm-up (coarse -> fine) with slightly
  // inflated heuristic parameters par_w so the candidate has positive slack
  // when switched back to the exact par for certification.
  Params par_w = par;
  auto bump_rat = [](u128 x, uint64_t num, uint64_t den) -> u128 {
    return div_up_u64(mul_u64_chk(x, num), den);
  };
  par_w.q0 = bump_rat(par.q0, 1003, 1000);
  par_w.qz0 = bump_rat(par.qz0, 1003, 1000);
  par_w.q1_push = bump_rat(par.q1_push, 1001, 1000);
  par_w.qc = bump_rat(par.qc, 1001, 1000);
  auto do_warm = [&](const Params& pw, u128 th, int nst) {
    u128 pkt = div_up_u64(th, pk_div);
    for (int st = 0; st < nst; ++st) {
      run_step<false>(pw, th, pkt, p_ext_est, vP, vf1, vf2, vw1_1, vw1_2,
                      false, false, ks, nullptr, wm, P_out_vec, P_next,
                      vf1_o, vf2_o, vw1_o, p_ext_X, ex);
      vP.swap(P_next);
      vf1 = vf1_o; vf2 = vf2_o; vw1_2 = vw1_1; vw1_1 = vw1_o;
      p_ext_est = std::max(p_ext_X, par.q0);
      if (verbose) {
        std::fprintf(stderr, "warm st=%d |P|=%zu ex=%s\n",
                     st + 1, vP.size(), u128_str(ex.total()).c_str());
      }
    }
  };
  if (mul_u64_chk(par.pr_th, 1000) < par.q0) do_warm(par_w, mul_u64_chk(par.pr_th, 1000), 10);
  if (mul_u64_chk(par.pr_th, 100) < par.q0) do_warm(par_w, mul_u64_chk(par.pr_th, 100), 8);
  if (mul_u64_chk(par.pr_th, 10) < par.q0) do_warm(par_w, mul_u64_chk(par.pr_th, 10), 8);
  do_warm(par_w, par.pr_th, warm_steps);

  // Freeze K_P, take one residual-extrapolation step on par_w, and then
  // certify a strict supersolution against the exact parameters par.
  ks.K[ST_P] = vP;
  ks.idx[ST_P].build(ks.K[ST_P]);
  u128 vf1_c = vf1;
  u128 vf2_c = vf2;
  u128 vw1_c = vw1_1;
  const u128 p_ext_est_cert = p_ext_est;
  {
    run_step<false>(par_w, par.pr_th, par.pk_th, p_ext_est_cert,
                    ks.K[ST_P], vf1_c, vf2_c, vw1_c, vw1_c,
                    true, false, ks, nullptr, wm, P_out_vec, P_next,
                    vf1_o, vf2_o, vw1_o, p_ext_X, ex);
    auto extrap = [](u128& cur, u128 out) {
      if (out > cur) {
        u128 diff = out - cur;
        cur = add_chk(add_chk(out, mul_u64_chk(diff, 10)), 1024);
      }
    };
    for (size_t i = 0; i < ks.K[ST_P].size(); ++i) extrap(ks.K[ST_P][i].first, P_out_vec[i]);
    extrap(vf1_c, vf1_o);
    extrap(vf2_c, vf2_o);
    extrap(vw1_c, vw1_o);
  }

  bool certified = false;
  int cert_iters = 0;
  for (int it = 0; it < 40; ++it) {
    ++cert_iters;
    run_step<false>(par, par.pr_th, par.pk_th, p_ext_est_cert,
                    ks.K[ST_P], vf1_c, vf2_c, vw1_c, vw1_c,
                    true, false, ks, nullptr, wm, P_out_vec, P_next,
                    vf1_o, vf2_o, vw1_o, p_ext_X, ex);
    size_t nbad = 0;
    const uint64_t mult = 1;
    for (size_t i = 0; i < ks.K[ST_P].size(); ++i) {
      if (P_out_vec[i] > ks.K[ST_P][i].first) {
        ++nbad;
        u128 diff = P_out_vec[i] - ks.K[ST_P][i].first;
        ks.K[ST_P][i].first = add_chk(add_chk(P_out_vec[i], mul_u64_chk(diff, mult)), 1024);
      }
    }
    if (vf1_o > vf1_c) { ++nbad; vf1_c = add_chk(add_chk(vf1_o, mul_u64_chk(vf1_o - vf1_c, mult)), 1024); }
    if (vf2_o > vf2_c) { ++nbad; vf2_c = add_chk(add_chk(vf2_o, mul_u64_chk(vf2_o - vf2_c, mult)), 1024); }
    if (vw1_o > vw1_c) { ++nbad; vw1_c = add_chk(add_chk(vw1_o, mul_u64_chk(vw1_o - vw1_c, mult)), 1024); }
    if (verbose) {
      std::fprintf(stderr, "cert it=%d nbad=%zu |K_P|=%zu ex=%s\n",
                   it + 1, nbad, ks.K[ST_P].size(), u128_str(ex.total()).c_str());
    }
    if (nbad == 0) {
      certified = true;
      break;
    }
  }
  require(certified, "failed to find supersolution P_cert");

  // Phase 2a: certified pass saving kept intermediate sets K[*].
  std::vector<u128> P_out_a, P_out_b;
  u128 vf1_a = 0, vf2_a = 0, vw1_a = 0, pex_a = 0;
  Exits ex_a, ex_b;
  run_step<false>(par, par.pr_th, par.pk_th, p_ext_est_cert,
                  ks.K[ST_P], vf1_c, vf2_c, vw1_c, vw1_c,
                  true, true, ks, nullptr, wm, P_out_a, P_next,
                  vf1_a, vf2_a, vw1_a, pex_a, ex_a);
  for (size_t i = 0; i < ks.K[ST_P].size(); ++i) {
    require(P_out_a[i] <= ks.K[ST_P][i].first, "P_cert supersolution violated");
  }
  require(vf1_a <= vf1_c && vf2_a <= vf2_c && vw1_a <= vw1_c,
          "peeled supersolution violated");

  // Phase 2b: exact same step in RECORD=true mode, cross-checked bit-for-bit.
  LinGraph lg;
  lg.init(ks);
  u128 vf1_b = 0, vf2_b = 0, vw1_b = 0, pex_b = 0;
  run_step<true>(par, par.pr_th, par.pk_th, p_ext_est_cert,
                 ks.K[ST_P], vf1_c, vf2_c, vw1_c, vw1_c,
                 true, false, ks, &lg, wm, P_out_b, P_next,
                 vf1_b, vf2_b, vw1_b, pex_b, ex_b);
  require(P_out_a == P_out_b && vf1_a == vf1_b && vf2_a == vf2_b &&
              vw1_a == vw1_b && pex_a == pex_b && ex_a == ex_b,
          "RECORD pass mismatch");
  const size_t raw_edges = lg.total_edges();
  compact_graph(lg);
  if (verbose) {
    std::fprintf(stderr, "recorded raw_edges=%zu compacted=%zu\n",
                 raw_edges, lg.total_edges());
  }

  // Free hash maps and precompute Aut masks (keep only K[ST_P] states for g_X).
  wm.Q.release(); wm.T.release(); wm.M0.release();
  wm.d1.release(); wm.d2.release(); wm.Pout.release();
  for (int st = 0; st < NUM_ST; ++st) {
    ks.idx[st].release();
    if (st == ST_F1 || st == ST_F2 || st == ST_W1) {
      ks.aut[st].assign(1, 0x3f);  // full S_3
    } else {
      ks.aut[st].resize(ks.K[st].size());
      for (size_t i = 0; i < ks.K[st].size(); ++i) {
        ks.aut[st][i] = aut_mask_of(ks.K[st][i].second);
      }
    }
  }
  size_t st_sz[NUM_ST];
  for (int st = 0; st < NUM_ST; ++st) st_sz[st] = ks.n_of(st);
  for (int st = 0; st < NUM_ST; ++st) {
    if (st != ST_P) SVec().swap(ks.K[st]);
  }

  // Precompute per-state g_X exit weights on K_P.
  const size_t nP = ks.K[ST_P].size();
  const u128 f_wt = from_rat_up(4, 101);  // 2 exits * 2/101
  // sum_{d in P} mu_p^{d_c} = 3 + 4 * mu_p (3 vectors with d_c=0, 4 with d_c=1).
  const u128 p_exit_mup = add_chk(
      mul_u64_chk(ONE, 3),
      mul_dy64_up(mul_u64_chk(ONE, 4), par.mup_p[33].m, par.mup_p[33].e));
  const u128 p_exit_mup2 = mul_u64_chk(p_exit_mup, 2);
  std::vector<uint32_t> w_gx1(nP);
  std::vector<u128> w_gx2(nP);
  std::vector<Vec3> w_gxx(nP);
  u128 sum_p_nb = 0;
  for (size_t i = 0; i < nP; ++i) {
    const State& s = ks.K[ST_P][i].second;
    Pt3 pX[32], pF1[32], pF2[32], pW[32];
    unpack_state(s, pX, pF1, pF2, pW);
    int lo[3], hi[3];
    bbox_of(pX, s.nX, pF1, s.nF1, pF2, s.nF2, pW, s.nW, lo, hi);
    uint8_t cnt[20][20] = {}, inF1[20][20] = {}, inE2[20][20] = {};
    for (int t = 0; t < s.nX; ++t) {
      int x = pX[t].x, y = pX[t].y;
      cnt[x + 1][y]++; cnt[x][y + 1]++; cnt[x][y]++;
      for (int d = 0; d < 3; ++d) inE2[x + PX[d]][y + PY[d]] = 1;
    }
    for (int t = 0; t < s.nF1; ++t) inF1[pF1[t].x][pF1[t].y] = 1;
    uint32_t nE = 0, nb = 0, ne2 = 0;
    Vec3 wx{0, 0, 0};
    auto add_wx = [&](int x, int y, int z, u128 coeff) {
      int cc[3] = {x, y, z};
      for (int c = 0; c < 3; ++c) {
        int d = cc[c] - hi[c];
        require(d >= -32 && d <= 32, "wx d range");
        Dy64 mp = par.mup_p[d + 32];
        add_to(wx[c], mul_dy64_up(coeff, mp.m, mp.e));
      }
    };
    for (int x = 0; x < 18; ++x) {
      for (int y = 0; y < 18; ++y) {
        if (cnt[x][y] > 0) {
          ++nE;
          add_wx(x, y, 1 - x - y, ONE);
          if (cnt[x][y] == 1 && !inF1[x][y]) {
            ++nb;
            add_wx(x + 1, y + 1, (1 - x - y) + 1, f_wt);
          }
        }
        if (inE2[x][y]) {
          ++ne2;
          add_wx(x, y, 2 - x - y, ONE);
        }
      }
    }
    for (int t = 0; t < s.nX; ++t) {
      add_wx(pX[t].x + 1, pX[t].y + 1, pX[t].z + 1, ONE);
    }
    for (int t = 0; t < s.nF2; ++t) {
      add_wx(pF2[t].x, pF2[t].y, pF2[t].z, p_exit_mup2);
    }
    for (int t = 0; t < s.nW; ++t) {
      add_wx(pW[t].x + 1, pW[t].y + 1, pW[t].z + 1, p_exit_mup);
    }
    w_gx1[i] = nE;
    uint64_t g2_int = static_cast<uint64_t>(ne2 + s.nX + (2 * s.nF2 + s.nW) * 7);
    w_gx2[i] = add_chk(mul_u64_chk(ONE, g2_int), mul_u64_chk(f_wt, nb));
    w_gxx[i] = wx;
    add_to(sum_p_nb, mul_u64_chk(ks.K[ST_P][i].first, nb));
  }

  // Phase 2c-1: D^{(t)} for t = 0..A_max (also print per-t D_Q+D_F2+D_W1 and D_W1).
  std::vector<u128> curS[NUM_ST];
  for (int st = 0; st < NUM_ST; ++st) curS[st].assign(st_sz[st], 0);
  std::vector<u128> inP(nP, 0), inF1(1, 0), inF2(1, 0), inW1(1, 0), inW2(1, 0);
  std::vector<u128> d_qsum(static_cast<size_t>(par.A_max + 1), 0);
  std::vector<u128> d_w1(static_cast<size_t>(par.A_max + 1), 0);
  u128 ex_age = 0;
  for (int t = 0; t <= par.A_max; ++t) {
    bool only_Q = (t == par.A_max);
    lin_step_scalar(lg, inP, inF1, inF2, inW1, inW2,
                    (t == 0) ? lg.src_D0 : nullptr, curS, only_Q);
    u128 sq = add_chk(curS[ST_F2][0], curS[ST_W1][0]);
    for (u128 x : curS[ST_Q]) add_to(sq, x);
    d_qsum[t] = sq;
    d_w1[t] = curS[ST_W1][0];
    if (t == par.A_max - 1) {
      add_to(ex_age, curS[ST_W1][0]);
      curS[ST_W1][0] = 0;  // vw1 of age A_max - 1 exits
    }
    if (t == par.A_max) {
      add_to(ex_age, sq);
      break;
    }
    inP.swap(curS[ST_P]);
    inF1 = curS[ST_F1];
    inF2 = curS[ST_F2];
    inW2 = inW1;
    inW1 = curS[ST_W1];
  }

  // Phase 2c-2: N^{(t)} for t = 0..A_max.
  std::fill(inP.begin(), inP.end(), 0);
  inF1[0] = inF2[0] = inW1[0] = inW2[0] = 0;
  std::vector<u128> gx1(static_cast<size_t>(par.A_max + 1), 0);
  std::vector<u128> gx2(static_cast<size_t>(par.A_max + 1), 0);
  for (int t = 0; t <= par.A_max; ++t) {
    const std::vector<u128>* sa = (t == 0) ? lg.src_N0 : ((t == 1) ? lg.src_N1 : nullptr);
    lin_step_scalar(lg, inP, inF1, inF2, inW1, inW2, sa, curS, false);
    u128 s1v = 0, s2v = 0;
    for (size_t i = 0; i < nP; ++i) {
      u128 nv = curS[ST_P][i];
      if (!nv) continue;
      add_to(s1v, mul_u64_chk(nv, w_gx1[i]));
      add_to(s2v, mul_up(nv, w_gx2[i]));
    }
    add_to(s2v, mul_u64_chk(curS[ST_F2][0], 14));
    add_to(s2v, mul_u64_chk(curS[ST_W1][0], 7));
    gx1[t] = s1v;
    gx2[t] = s2v;
    inP.swap(curS[ST_P]);
    inF1 = curS[ST_F1];
    inF2 = curS[ST_F2];
    inW2 = inW1;
    inW1 = curS[ST_W1];
  }
  for (int st = 0; st < NUM_ST; ++st) std::vector<u128>().swap(curS[st]);
  std::vector<u128>().swap(inP);

  // Phase 2c-3: B, BX, F (each iterated for A_max steps: t = 0..A_max-1).
  std::vector<Vec3> curV[NUM_ST];
  for (int st = 0; st < NUM_ST; ++st) curV[st].assign(st_sz[st], Vec3{0, 0, 0});
  std::vector<Vec3> vInP(nP), vInF1(1), vInF2(1), vInW1(1), vInW2(1);

  auto run_vec3 = [&](bool use_f, const std::vector<Vec3> src_arr[NUM_ST],
                      const Dy64 mp[65], bool want_gxx, u128& sum_all, u128& gxx_out) {
    Dy32 mp32[65];
    for (int i = 0; i < 65; ++i) mp32[i] = dy32_from_dy64_up(mp[i]);
    std::fill(vInP.begin(), vInP.end(), Vec3{0, 0, 0});
    vInF1[0] = vInF2[0] = vInW1[0] = vInW2[0] = Vec3{0, 0, 0};
    for (int t = 0; t < par.A_max; ++t) {
      if (use_f) {
        lin_step_vec3<true>(ks, lg, vInP, vInF1, vInF2, vInW1, vInW2, src_arr, curV, mp32);
      } else {
        lin_step_vec3<false>(ks, lg, vInP, vInF1, vInF2, vInW1, vInW2, src_arr, curV, mp32);
      }
      if (t + 1 < par.A_max) {
        vInP.swap(curV[ST_P]);
        vInF1 = curV[ST_F1];
        vInF2 = curV[ST_F2];
        vInW2 = vInW1;
        vInW1 = curV[ST_W1];
      }
    }
    sum_all = 0;
    for (int st = 0; st < NUM_ST; ++st) {
      for (const Vec3& x : curV[st]) {
        add_to(sum_all, add_chk(add_chk(x[0], x[1]), x[2]));
      }
    }
    gxx_out = 0;
    if (want_gxx) {
      u128 s3 = 0;
      for (size_t i = 0; i < nP; ++i) {
        for (int c = 0; c < 3; ++c) {
          add_to(s3, mul_up(curV[ST_P][i][c], w_gxx[i][c]));
        }
      }
      gxx_out = div_up_u64(s3, 3);
      Dy64 mp1 = mp[33];
      add_to(gxx_out, mul_up(curV[ST_F2][0][0], p_exit_mup2));
      add_to(gxx_out, mul_dy64_up(mul_up(curV[ST_W1][0][0], p_exit_mup), mp1.m, mp1.e));
      // x = y in bd(s): sum_p_nb * ((5 + 4*mu_p)/3 + (4/101)*mu_p)
      u128 y_self = add_chk(
          div_up_u64(add_chk(mul_u64_chk(ONE, 5),
                             mul_dy64_up(mul_u64_chk(ONE, 4), mp1.m, mp1.e)),
                     3),
          mul_dy64_up(f_wt, mp1.m, mp1.e));
      add_to(gxx_out, mul_up(sum_p_nb, y_self));
    }
  };

  u128 sumB_all = 0, sumBX_all = 0, sumF_all = 0, gxx = 0, dummy = 0;
  run_vec3(false, lg.src_B, par.mub_p, false, sumB_all, dummy);
  run_vec3(false, lg.src_BX, par.mup_p, true, sumBX_all, gxx);
  run_vec3(true, lg.src_F, par.muf_p, false, sumF_all, dummy);

  u128 sum_P = 0;
  for (const auto& kv : ks.K[ST_P]) add_to(sum_P, kv.first);

  // Print deterministic exact-integer certificate (all values scaled by 2^88).
  std::printf("STATUS=CERTIFIED\n");
  std::printf("SHIFT=%d\n", SHIFT);
  std::printf("IN_pn=%s\n", u128_str(par.pn).c_str());
  std::printf("IN_q1_push=%s\n", u128_str(par.q1_push).c_str());
  std::printf("IN_qc=%s\n", u128_str(par.qc).c_str());
  std::printf("IN_q0=%s\n", u128_str(par.q0).c_str());
  std::printf("IN_q0zX1=%s\n", u128_str(par.q0zX[1]).c_str());
  std::printf("IN_q0zX2=%s\n", u128_str(par.q0zX[2]).c_str());
  std::printf("IN_q0zX3=%s\n", u128_str(par.q0zX[3]).c_str());
  std::printf("IN_q0zZ=%s\n", u128_str(par.q0zZ).c_str());
  std::printf("IN_qz0=%s\n", u128_str(par.qz0).c_str());
  std::printf("IN_qz1=%s\n", u128_str(par.qz1).c_str());
  std::printf("IN_qz1b=%s\n", u128_str(par.qz1b).c_str());
  std::printf("IN_a_s0=%s\n", u128_str(par.a_s0).c_str());
  std::printf("IN_a_bd=%s\n", u128_str(par.a_bd).c_str());
  std::printf("IN_f_wt=%s\n", u128_str(f_wt).c_str());
  std::printf("IN_pr_th=%s\n", u128_str(par.pr_th).c_str());
  std::printf("IN_pk_th=%s\n", u128_str(par.pk_th).c_str());
  std::printf("IN_S_max=%d\n", par.S_max);
  std::printf("IN_span_max=%d\n", par.span_max);
  std::printf("IN_A_max=%d\n", par.A_max);
  std::printf("IN_mu_b=%llu/%llu\n",
              static_cast<unsigned long long>(par.mub_n),
              static_cast<unsigned long long>(par.mub_d));
  std::printf("IN_mu_p=%llu/%llu\n",
              static_cast<unsigned long long>(par.mup_n),
              static_cast<unsigned long long>(par.mup_d));
  std::printf("IN_mu_f=%llu/%llu\n",
              static_cast<unsigned long long>(par.muf_n),
              static_cast<unsigned long long>(par.muf_d));
  std::printf("cert_iters=%d\n", cert_iters);
  std::printf("K_P=%zu\n", st_sz[ST_P]);
  std::printf("K_Q=%zu\n", st_sz[ST_Q]);
  std::printf("K_T=%zu\n", st_sz[ST_T]);
  std::printf("K_M0=%zu\n", st_sz[ST_M0]);
  std::printf("total_edges=%zu\n", lg.total_edges());
  std::printf("sum_P=%s\n", u128_str(sum_P).c_str());
  std::printf("vf1_cert=%s\n", u128_str(vf1_c).c_str());
  std::printf("vf2_cert=%s\n", u128_str(vf2_c).c_str());
  std::printf("vw1_cert=%s\n", u128_str(vw1_c).c_str());
  std::printf("ex_hit=%s\n", u128_str(ex_a.hit).c_str());
  std::printf("ex_c=%s\n", u128_str(ex_a.c).c_str());
  std::printf("ex_pr=%s\n", u128_str(ex_a.pr).c_str());
  std::printf("ex_sz=%s\n", u128_str(ex_a.sz).c_str());
  std::printf("ex_h=%s\n", u128_str(ex_a.h).c_str());
  std::printf("ex_mA=%s\n", u128_str(ex_a.mA).c_str());
  std::printf("ex_mR=%s\n", u128_str(ex_a.mR).c_str());
  std::printf("ex_wd=%s\n", u128_str(ex_a.wd).c_str());
  std::printf("ex_dp=%s\n", u128_str(ex_a.total()).c_str());
  std::printf("ex_age=%s\n", u128_str(ex_age).c_str());
  std::printf("sumB_all=%s\n", u128_str(sumB_all).c_str());
  std::printf("sumF_all=%s\n", u128_str(sumF_all).c_str());
  std::printf("g_X_x=%s\n", u128_str(gxx).c_str());
  std::printf("sum_p_nb=%s\n", u128_str(sum_p_nb).c_str());
  for (int t = 0; t <= par.A_max; ++t) {
    std::printf("d_q_%d=%s\n", t, u128_str(d_qsum[t]).c_str());
    std::printf("d_w1_%d=%s\n", t, u128_str(d_w1[t]).c_str());
    std::printf("gx1_%d=%s\n", t, u128_str(gx1[t]).c_str());
    std::printf("gx2_%d=%s\n", t, u128_str(gx2[t]).c_str());
  }
  return 0;
}
