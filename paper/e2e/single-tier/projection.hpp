#pragma once
#include "../range.hpp"
#include <CommonCrypto/CommonCryptor.h>
#include <cmath>
#include <memory>
namespace pcs {
constexpr int rows = 1024, groups = rows / 8;
// AES-CTR expands public Fiat-Shamir challenges. Each byte holds eight
// independent Bernoulli variables. A difference of two bits is ternary.
class Coins {
  CCCryptorRef c{};
  uint64_t counter = 0;
  array<uint64_t, 4096> ctr;
  array<uint8_t, 32768> data;
  int offset = 32768;

public:
  explicit Coins(const Digest &seed) {
    require(CCCryptorCreate(kCCEncrypt, kCCAlgorithmAES, kCCOptionECBMode,
                            seed.data(), 32, nullptr, &c) == kCCSuccess,
            "AES init");
  }
  ~Coins() { CCCryptorRelease(c); }
  Coins(const Coins &) = delete;
  const uint8_t *take(int n) {
    if (offset + n > 32768) {
      for (int j = 0; j < 4096; j += 2) {
        ctr[j] = counter++;
        ctr[j + 1] = 0;
      }
      size_t written;
      require(CCCryptorUpdate(c, ctr.data(), 32768, data.data(), 32768,
                              &written) == kCCSuccess &&
                  written == 32768,
              "AES stream");
      offset = 0;
    }
    auto a = data.data() + offset;
    offset += n;
    return a;
  }
  F scalar() {
    uint32_t v;
    do {
      memcpy(&v, take(4), 4);
      v &= q;
    } while (v == q);
    return F::raw(v);
  }
  R ring() {
    R x;
    for (auto &f : x.a)
      f = scalar();
    return x;
  }
};
Digest challenge(Wire &io) {
  io.sample(2);
  return io.state;
}
using Matrix = vector<V>;
struct Shape {
  int r, n;
  int len() const { return r * n; }
};
F mod64(int64_t v) { return F(v); }
R dual(R x) {
  R a;
  a.a[0] = x.a[0];
  for (int j = 1; j < N; j++)
    a.a[j] = F() - x.a[N - j];
  return a;
}
uint64_t squared(const V &s, uint64_t limit) {
  uint64_t acc = 0;
  for (auto &x : s)
    for (F f : x.a) {
      int64_t k = f.lift();
      acc += k * k;
      require(acc <= limit, "Euclidean bound");
    }
  return acc;
}
S project(const V &s, const Digest &seed, bool binary) {
  Coins coins(seed);
  array<int64_t, rows> sum{};
  array<uint64_t, 256> bits{};
  for (int a = 0; a < 256; a++)
    for (int j = 0; j < 8; j++)
      bits[a] |= uint64_t((a >> j) & 1) << (8 * j);
  if (binary) {
    // Add at most 128 independent bit columns between flushes.
    array<uint64_t, groups> pos{}, neg{};
    int count = 0;
    for (auto &x : s)
      for (F f : x.a) {
        auto p = coins.take(256);
        if (f.a) {
          require(f.a == 1, "non-bit");
          for (int j = 0; j < groups; j++) {
            pos[j] += bits[p[j]];
            neg[j] += bits[p[128 + j]];
          }
        }
        if (++count == 128) {
          for (int j = 0; j < groups; j++)
            for (int h = 0; h < 8; h++)
              sum[8 * j + h] += int((pos[j] >> (8 * h)) & 255) -
                                int((neg[j] >> (8 * h)) & 255);
          pos.fill(0);
          neg.fill(0);
          count = 0;
        }
      }
    require(!count, "JL alignment");
  } else {
    // The short recursive witness can have signed coefficients.
    array<array<int32_t, 8>, 256> table{};
    for (int i = 0; i < 256; i++)
      for (int j = 0; j < 8; j++)
        table[i][j] = (i >> j) & 1;
    array<int32_t, rows> tmp{};
    int count = 0;
    for (auto &x : s)
      for (F f : x.a) {
        auto p = coins.take(256);
        int v = f.lift();
        require(abs(v) <= 1000000, "JL fast path");
        if (v)
          for (int j = 0; j < groups; j++)
            for (int h = 0; h < 8; h++)
              tmp[j * 8 + h] += (table[p[j]][h] - table[p[128 + j]][h]) * v;
        if (++count == 1024) {
          for (int j = 0; j < rows; j++)
            sum[j] += tmp[j];
          tmp.fill(0);
          count = 0;
        }
      }
    for (int j = 0; j < rows; j++)
      sum[j] += tmp[j];
  }
  S ans(rows);
  for (int j = 0; j < rows; j++)
    ans[j] = mod64(sum[j]);
  return ans;
}
// Recreate the transposed projection times the scalar batching vector.
// A precomputed subset-sum table evaluates each 8-row group.
void jl_weights(V &phi, const S &omega, const Digest &seed) {
  Coins coins(seed);
  vector<array<uint32_t, 256>> lut(groups);
  for (int j = 0; j < groups; j++)
    for (int mask = 1; mask < 256; mask++) {
      int b = countr_zero(unsigned(mask));
      lut[j][mask] = (F::raw(lut[j][mask ^ (1 << b)]) + omega[j * 8 + b]).a;
    }
  for (auto &x : phi) {
    R u;
    for (F &f : u.a) {
      const uint8_t *p = coins.take(256);
      int64_t a = 0;
      for (int j = 0; j < 128; j++)
        a += int64_t(lut[j][p[j]]) - lut[j][p[128 + j]];
      f = mod64(a);
    }
    x = dual(u);
  }
}
R inner(const V &a, int off, const V &b, int start, int n) {
  R z;
  for (int i = 0; i < n; i++)
    z = z + a[off + i] * b[start + i];
  return z;
}
R inner(const V &a, const V &b) {
  require(a.size() == b.size(), "shape");
  return inner(a, 0, b, 0, a.size());
}
} // namespace pcs
