#pragma once
#include "projection.hpp"
namespace pcs {
// Zig-zag encode centered residues. The public norm cap is checked after
// decoding. Canonical optimal Rice parameter and zero final padding.
uint32_t zig(F x) {
  int a = x.lift();
  return 2u * unsigned(abs(a)) - (a < 0);
}
unsigned best_k(const S &x) {
  uint64_t best = UINT64_MAX;
  unsigned k = 0;
  for (unsigned j = 0; j <= 30; j++) {
    uint64_t length = (1 + j) * x.size();
    for (F f : x)
      length += zig(f) >> j;
    if (length < best) {
      best = length;
      k = j;
    }
  }
  return k;
}
void packed(Wire &io, S &x) {
  size_t start = io.pos;
  uint8_t k = io.prove ? best_k(x) : 0;
  io.exchange(&k, 1);
  require(k <= 30, "Rice parameter");
  uint8_t buf = 0;
  int bit = 0;
  auto next = [&](unsigned b) {
    if (!io.prove && !bit)
      io.exchange(&buf, 1);
    if (io.prove)
      buf |= (b & 1) << bit;
    unsigned out = (buf >> bit) & 1;
    if (++bit == 8) {
      if (io.prove)
        io.exchange(&buf, 1);
      require(io.pos - start <= 4097, "Rice length");
      bit = 0;
      buf = 0;
    }
    return out;
  };
  for (auto &v : x) {
    if (io.prove) {
      auto a = zig(v);
      for (uint32_t i = 0; i < (a >> k); i++)
        next(1);
      next(0);
      for (int j = 0; j < k; j++)
        next(a >> j);
    } else {
      uint64_t a = 0;
      while (next(0))
        ++a;
      a <<= k;
      for (int j = 0; j < k; j++)
        a |= uint64_t(next(0)) << j;
      require(a < q, "Rice residue");
      int z = (a + 1) / 2;
      v = (a & 1) ? -z : z;
    }
  }
  if (bit && io.prove)
    io.exchange(&buf, 1);
  if (!io.prove) {
    require((buf >> bit) == 0 && best_k(x) == k, "Rice canonical");
  }
}
} // namespace pcs
