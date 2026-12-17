#pragma once
#include <CommonCrypto/CommonDigest.h>
#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cstring>
#include <fstream>
#include <iostream>
#include <span>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;
void require(bool ok, const char *s) {
  if (!ok)
    throw runtime_error(s);
}
constexpr uint32_t q = 2147483647;
constexpr int N = 4, K = 4, rankA = 4, M = 32768, L = 16, H = M * L, lg = 19,
              nu = 2, rounds = lg + nu;
constexpr int T = 4, base = 48, gamma0 = 564, gamma1 = 2285,
              step = T * (2 + gamma0 + gamma1 + K);
struct F {
  uint32_t a;
  F() : a(0) {}
  F(int64_t v) : a((v % q + q) % q) {}
  static F raw(uint32_t x) {
    F f;
    f.a = x;
    return f;
  }
  int lift() const { return a > q / 2 ? int(a) - int(q) : int(a); }
  bool operator==(const F &) const = default;
  F operator+(F b) const {
    uint32_t x = a + b.a;
    return raw(x >= q ? x - q : x);
  }
  F operator-(F b) const { return raw(a < b.a ? a + q - b.a : a - b.a); }
  F operator*(F b) const {
    uint64_t z = uint64_t(a) * b.a;
    uint32_t x = (z & q) + (z >> 31);
    return raw(x >= q ? x - q : x);
  }
  F inv() const {
    require(a, "division by zero");
    F s = 1, x = *this;
    for (int n = q - 2; n; n >>= 1, x = x * x)
      if (n & 1)
        s = s * x;
    return s;
  }
};
struct R {
  array<F, N> a{};
  R() = default;
  R(int v) { a[0] = v; }
  bool operator==(const R &) const = default;
  R operator+(const R &b) const {
    R r;
    for (int j = 0; j < N; j++)
      r.a[j] = a[j] + b.a[j];
    return r;
  }
  R operator-(const R &b) const {
    R r;
    for (int j = 0; j < N; j++)
      r.a[j] = a[j] - b.a[j];
    return r;
  }
  R operator*(F b) const {
    R r;
    for (int j = 0; j < N; j++)
      r.a[j] = a[j] * b;
    return r;
  }
  R operator*(const R &b) const {
    R r;
    for (int i = 0; i < N; i++)
      for (int j = 0; j < N; j++) {
        auto p = a[i] * b.a[j];
        int t = (i + j) % N;
        r.a[t] = i + j >= N ? r.a[t] - p : r.a[t] + p;
      }
    return r;
  }
};
using V = vector<R>;
using S = vector<F>;
using Bytes = vector<uint8_t>;
static_assert(sizeof(R) == 16 && endian::native == endian::little);
V shortset() {
  V v;
  for (int i = -4; i <= 4; i++)
    for (int j = -4; j <= 4; j++)
      for (int k = -4; k <= 4; k++)
        for (int l = -4; l <= 4; l++) {
          int n = abs(i) + abs(j) + abs(k) + abs(l);
          if (n && n <= T) {
            R x;
            x.a = {i, j, k, l};
            v.push_back(x);
          }
        }
  return v;
}
const auto C = shortset();
using Digest = array<uint8_t, 32>;
Digest hash256(const void *p, int n) {
  Digest d;
  CC_SHA256(p, n, d.data());
  return d;
}
struct Wire {
  bool prove;
  Bytes &data;
  size_t pos = 0, last = 0;
  Digest state{};
  Wire(bool p, Bytes &buf, const vector<string> &digests, bool direct)
      : prove(p), data(buf) {
    string seed = string("PGL-Q-demo1/") + (direct ? "plain" : "merged");
    for (auto &d : digests) {
      require(d.size() == 64 &&
                  d.find_first_not_of("0123456789abcdef") == string::npos,
              "digest syntax");
      seed += d;
    }
    state = hash256(seed.data(), seed.size());
  }
  void exchange(void *p, int n) {
    if (prove) {
      auto b = (const uint8_t *)p;
      data.insert(data.end(), b, b + n);
    } else {
      require(pos + n <= data.size(), "truncated proof");
      memcpy(p, data.data() + pos, n);
    }
    pos += n;
  }
  F send(F x) {
    exchange(&x, 4);
    require(x.a < q, "noncanonical scalar");
    return x;
  }
  R send(R x) {
    for (F &v : x.a)
      v = send(v);
    return x;
  }
  V send(V x) {
    for (auto &v : x)
      v = send(v);
    return x;
  }
  uint32_t sample(uint32_t bound) {
    for (;;) {
      CC_SHA256_CTX ctx;
      CC_SHA256_Init(&ctx);
      CC_SHA256_Update(&ctx, state.data(), 32);
      uint64_t n = pos - last;
      CC_SHA256_Update(&ctx, &n, 8);
      if (n)
        CC_SHA256_Update(&ctx, data.data() + last, n);
      CC_SHA256_Final(state.data(), &ctx);
      last = pos;
      uint32_t v;
      memcpy(&v, state.data(), 4);
      if (v >= uint32_t(-bound) % bound)
        return v % bound;
    }
  }
  F field() { return F::raw(sample(q)); }
  R small() { return C[sample(C.size())]; }
  S fields(int n) {
    S a(n);
    for (auto &t : a)
      t = field();
    return a;
  }
  V smalls(int n) {
    V a(n);
    for (auto &t : a)
      t = small();
    return a;
  }
  // Fixed length signed coefficients encoded as offsets from -B.
  void reveal(V &w, int size, int B) {
    unsigned bits = bit_width(unsigned(2 * B));
    uint64_t buf = 0;
    int fill = 0;
    Bytes packed((size * N * bits + 7) / 8);
    int j = 0;
    if (!prove) {
      w.resize(size);
      exchange(packed.data(), packed.size());
    }
    for (auto &x : w)
      for (F &f : x.a) {
        if (prove) {
          int val = f.lift() + B;
          require(val >= 0 && val <= 2 * B, "overflow at decider");
          buf |= uint64_t(val) << fill;
          fill += bits;
          while (fill >= 8) {
            packed[j++] = buf & 255;
            buf >>= 8;
            fill -= 8;
          }
        } else {
          while (fill < int(bits)) {
            buf |= uint64_t(packed[j++]) << fill;
            fill += 8;
          }
          int val = buf & ((1ull << bits) - 1);
          require(val <= 2 * B, "decider bound");
          f = val - B;
          buf >>= bits;
          fill -= bits;
        }
      }
    if (prove) {
      if (fill)
        packed[j++] = buf;
      require(j == int(packed.size()), "packing");
      exchange(packed.data(), packed.size());
    } else
      require(!buf, "padding");
  }
};
// Deterministic experiment key. A is the first M columns of the extended key.
vector<array<R, rankA>> key;
void setup() {
  key.resize(H);
  uint64_t ctr = 0x50474c5100000000ull;
  array<uint32_t, 8> a{};
  int pos = 8;
  for (auto &col : key)
    for (auto &entry : col)
      for (F &x : entry.a) {
        uint32_t v;
        do {
          if (pos == 8) {
            auto d = hash256(&ctr, 8);
            ++ctr;
            memcpy(a.data(), d.data(), 32);
            pos = 0;
          }
          v = a[pos++] & q;
        } while (v == q);
        x = F::raw(v);
      }
}
V commit(const V &w) {
  V c(rankA);
  for (int i = 0; i < int(w.size()); i++)
    if (w[i] != R{})
      for (int j = 0; j < rankA; j++)
        c[j] = c[j] + key[i][j] * w[i];
  return c;
}
void addmul(V &v, const V &w, R s) {
  for (int i = 0; i < int(w.size()); i++)
    v[i] = v[i] + w[i] * s;
}
template <class U> U eval(vector<U> v, span<const F> z) {
  if (v.empty())
    return {};
  for (F a : z) {
    if (v.size() == 1)
      v[0] = v[0] * (F(1) - a);
    else {
      for (size_t j = 0; j < v.size() / 2; j++) {
        auto x = v[2 * j];
        v[j] = x + (v[2 * j + 1] - x) * a;
      }
      v.resize(v.size() / 2);
    }
  }
  require(v.size() == 1, "bad MLE length");
  return v[0];
}
template <class U> U interp(const vector<U> &v, F a) {
  U r{};
  for (int i = 0; i < int(v.size()); i++) {
    F u = 1, d = 1;
    for (int j = 0; j < int(v.size()); j++)
      if (i != j) {
        u = u * (a - F(j));
        d = d * F(i - j);
      }
    r = r + v[i] * (u * d.inv());
  }
  return r;
}
S eqvec(span<const F> z) {
  S r(1 << z.size());
  r[0] = 1;
  int n = 1;
  for (F x : z) {
    for (int i = 0; i < n; i++) {
      r[i + n] = x * r[i];
      r[i] = r[i] - r[i + n];
    }
    n *= 2;
  }
  return r;
}
F dot(R x, const S &t) {
  F r;
  for (int i = 0; i < N; i++)
    r = r + x.a[i] * t[i];
  return r;
}
