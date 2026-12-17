// Exact quadratic SHA-256 circuit over the benchmark ring, with explicit digest
// wires.
#include "../ring.hpp"
#include <bit>
#include <chrono>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

using Word = std::array<int, 32>;
using Trace = std::vector<Ring>;
enum class Op { boolean, parity, select };
struct Gate {
  Op op;
  int x, y, z, out;
};
struct Term {
  int wire, coeff;
};
using Linear = std::vector<Term>;
constexpr std::array<uint32_t, 8> iv = {0x6a09e667, 0xbb67ae85, 0x3c6ef372,
                                        0xa54ff53a, 0x510e527f, 0x9b05688c,
                                        0x1f83d9ab, 0x5be0cd19};
constexpr std::array<uint32_t, 64> round_k = {
    0x428a2f98, 0x71374491, 0xb5c0fbcf, 0xe9b5dba5, 0x3956c25b, 0x59f111f1,
    0x923f82a4, 0xab1c5ed5, 0xd807aa98, 0x12835b01, 0x243185be, 0x550c7dc3,
    0x72be5d74, 0x80deb1fe, 0x9bdc06a7, 0xc19bf174, 0xe49b69c1, 0xefbe4786,
    0x0fc19dc6, 0x240ca1cc, 0x2de92c6f, 0x4a7484aa, 0x5cb0a9dc, 0x76f988da,
    0x983e5152, 0xa831c66d, 0xb00327c8, 0xbf597fc7, 0xc6e00bf3, 0xd5a79147,
    0x06ca6351, 0x14292967, 0x27b70a85, 0x2e1b2138, 0x4d2c6dfc, 0x53380d13,
    0x650a7354, 0x766a0abb, 0x81c2c92e, 0x92722c85, 0xa2bfe8a1, 0xa81a664b,
    0xc24b8b70, 0xc76c51a3, 0xd192e819, 0xd6990624, 0xf40e3585, 0x106aa070,
    0x19a4c116, 0x1e376c08, 0x2748774c, 0x34b0bcb5, 0x391c0cb3, 0x4ed8aa4a,
    0x5b9cca4f, 0x682e6ff3, 0x748f82ee, 0x78a5636f, 0x84c87814, 0x8cc70208,
    0x90befffa, 0xa4506ceb, 0xbef9a3f7, 0xc67178f2};
Word constant(uint32_t x) {
  Word w;
  for (int i = 0; i < 32; ++i)
    w[i] = (x >> i) & 1;
  return w;
}
Word shift(const Word &w, int n, bool rotate) {
  Word out;
  for (int i = 0; i < 32; ++i)
    out[i] = rotate || i + n < 32 ? w[(i + n) % 32] : 0;
  return out;
}
struct Circuit {
  std::vector<uint8_t> bits{0, 1}; // wire indices 0 and 1 are fixed constants
  std::vector<Gate> gates;
  std::vector<Linear> linear;
  int alloc(int b) {
    bits.push_back(b);
    return int(bits.size() - 1);
  }
  int boolean(int b) {
    int out = alloc(b);
    gates.push_back({Op::boolean, out, out, 0, 0});
    return out;
  }
  int parity(int a, int b) {
    int out = alloc(bits[a] ^ bits[b]);
    gates.push_back({Op::parity, a, b, 0, out});
    return out;
  }
  int select(int s, int a, int b) {
    int out = alloc(bits[s] ? bits[a] : bits[b]);
    gates.push_back({Op::select, s, a, b, out});
    return out;
  }
  Word sigma(const Word &x, int a, int b, int c, bool rotate = true) {
    auto u = shift(x, a, true), v = shift(x, b, true), w = shift(x, c, rotate);
    Word out;
    for (int i = 0; i < 32; ++i)
      out[i] = parity(parity(u[i], v[i]), w[i]);
    return out;
  }
  Word add(std::initializer_list<Word> terms) {
    Word out;
    std::vector<int> carry;
    for (int limb = 0; limb < 2; ++limb) {
      int sum = 0;
      Linear eq;
      for (const auto &w : terms)
        for (int i = 0; i < 16; ++i) {
          int wire = w[16 * limb + i];
          sum += bits[wire] << i;
          eq.push_back({wire, 1 << i});
        }
      for (size_t i = 0; i < carry.size(); ++i) {
        sum += bits[carry[i]] << i;
        eq.push_back({carry[i], 1 << i});
      }
      for (int i = 0; i < 16; ++i) {
        out[16 * limb + i] = boolean((sum >> i) & 1);
        eq.push_back({out[16 * limb + i], -(1 << i)});
      }
      carry.clear();
      for (int i = 0; i < std::bit_width(terms.size() - 1); ++i) {
        int bit = boolean((sum >> (16 + i)) & 1);
        eq.push_back({bit, -(1 << (16 + i))});
        carry.push_back(bit);
      }
      linear.push_back(std::move(eq));
    }
    return out;
  }
  Circuit(const std::string &input, const std::string &digest) {
    if (input.size() != 48 || digest.size() != 64)
      throw std::runtime_error("input lengths");
    std::array<Word, 64> w;
    for (int t = 0; t < 16; ++t) {
      w[t] = constant(t == 6 ? 0x80000000 : t == 15 ? 192 : 0);
      if (t < 6) {
        uint32_t word = std::stoul(input.substr(t * 8, 8), nullptr, 16);
        for (int i = 0; i < 32; ++i)
          w[t][i] = boolean((word >> i) & 1);
      }
    }
    for (int i = 16; i < 64; ++i) {
      auto s0 = sigma(w[i - 15], 7, 18, 3, false);
      auto s1 = sigma(w[i - 2], 17, 19, 10, false);
      w[i] = add({w[i - 16], s0, w[i - 7], s1});
    }
    std::array<Word, 8> h;
    for (int j = 0; j < 8; ++j)
      h[j] = constant(iv[j]);
    for (int i = 0; i < 64; ++i) {
      auto [a, b, c, d, e, f, g, hh] = h;
      Word ch, maj;
      for (int j = 0; j < 32; ++j) {
        ch[j] = select(e[j], f[j], g[j]);
        maj[j] = select(parity(a[j], b[j]), c[j], a[j]);
      }
      auto s1 = sigma(e, 6, 11, 25), s0 = sigma(a, 2, 13, 22);
      auto t1 = add({hh, s1, ch, constant(round_k[i]), w[i]});
      auto t2 = add({s0, maj});
      auto new_a = add({t1, t2}), new_e = add({d, t1});
      h = {new_a, a, b, c, new_e, e, f, g};
    }
    for (int j = 0; j < 8; ++j) {
      Word wout = add({h[j], constant(iv[j])});
      uint32_t expected = std::stoul(digest.substr(j * 8, 8), nullptr, 16);
      for (int i = 0; i < 32; ++i) {
        int public_bit = alloc((expected >> i) & 1);
        if (bits[public_bit] != bits[wout[i]])
          throw std::runtime_error("SHA digest mismatch");
        linear.push_back({{wout[i], 1}, {public_bit, -1}});
      }
    }
  }
  void check_fresh() const {
    for (const auto &[op, x, y, z, o] : gates) {
      int a = bits[x], b = bits[y], c = bits[z], v = bits[o];
      int error = op == Op::boolean  ? a * a - a
                  : op == Op::parity ? 2 * a * b - a - b + v
                                     : a * (b - c) + c - v;
      if (error)
        throw std::runtime_error("fresh quadratic");
    }
    for (const auto &eq : linear) {
      int sum = 0;
      for (auto [w, c] : eq)
        sum += bits[w] * c;
      if (sum)
        throw std::runtime_error("fresh linear");
    }
  }
};
Ring sample(std::mt19937_64 &rng) {
  Ring x;
  for (auto &v : x.v)
    v = rng() % modulus;
  return x;
}
Ring residual(const Circuit &c, const Trace &t, const Trace &weights) {
  Ring result;
  size_t row = 0;
  for (const auto &[op, x, y, z, o] : c.gates) {
    auto a = t[x], b = t[y], d = t[z], v = t[o];
    Ring e;
    if (op == Op::boolean)
      e = a * a - a;
    if (op == Op::parity)
      e = (a + a) * b - a - b + v;
    if (op == Op::select)
      e = a * (b - d) + d - v;
    result = result + weights[row++] * e;
  }
  for (const auto &eq : c.linear) {
    Ring e;
    for (auto [w, coef] : eq)
      e = e + t[w] * Ring(coef >= 0 ? coef : int(modulus) + coef);
    result = result + weights[row++] * e;
  }
  return result;
}
// Only the coefficient of Y_r Y_s can contribute to a degree-two quotient.
// Linear and constant terms are verified independently using the folding
// identity.
template <size_t K>
Trace construct(const Circuit &c, const Trace &running,
                const std::array<const std::vector<uint8_t> *, K> &fresh,
                const Trace &weights) {
  // The first direction can be an arbitrary ring element. The remaining
  // directions are differences of bits, so handle their small integer factors
  // directly.
  Trace k(K * (K + 1) / 2);
  for (size_t row = 0; row < c.gates.size(); ++row) {
    const auto [op, x, y, z, out] = c.gates[row];
    auto bindex = op == Op::boolean ? x : y;
    Ring a0 = running[x] - Ring((*fresh[0])[x]);
    auto fresh_b = [&](int j) {
      return int((*fresh[j])[bindex]) -
             (op == Op::select ? int((*fresh[j])[z]) : 0);
    };
    auto from_int = [](int s) { return Ring(s < 0 ? modulus + s : s); };
    Ring b0 = running[bindex] - from_int(fresh_b(0));
    if (op == Op::select)
      b0 = b0 - running[z];
    Ring weight = weights[row];
    if (op == Op::parity)
      weight = weight + weight;
    // Subtract a small signed multiple without doing a full ring multiply.
    auto subtract_multiple = [](Ring &dst, const Ring &v, int n) {
      if (n < 0)
        for (int j = 0; j < -n; ++j)
          dst = dst + v;
      else
        for (int j = 0; j < n; ++j)
          dst = dst - v;
    };
    auto wa = weight * a0, wb = weight * b0;
    k[0] = k[0] - wa * b0;
    std::array<int, K> da{}, db{};
    for (size_t j = 1; j < K; ++j) {
      da[j] = int((*fresh[j - 1])[x]) - int((*fresh[j])[x]);
      db[j] = fresh_b(j - 1) - fresh_b(j);
      subtract_multiple(k[j], wa, db[j]);
      subtract_multiple(k[j], wb, da[j]);
    }
    size_t idx = K;
    for (size_t r = 1; r < K; ++r)
      for (size_t s = r; s < K; ++s) {
        int h = da[r] * db[s] + (r == s ? 0 : da[s] * db[r]);
        subtract_multiple(k[idx++], weight, h);
      }
  }
  Trace dense(K * K);
  int pair = 0;
  for (size_t r = 0; r < K; ++r)
    for (size_t s = r; s < K; ++s)
      dense[r + K * s] = k[pair++];
  return dense;
}
template <size_t K>
void run(const Circuit &relation,
         const std::vector<std::vector<uint8_t>> &witnesses,
         std::mt19937_64 &rng) {
  Trace running(relation.bits.size());
  running[1] = Ring(1);
  size_t rows = relation.gates.size() + relation.linear.size();
  Trace beta(std::bit_width(rows - 1));
  std::cerr << "wires=" << running.size()
            << " quadratic=" << relation.gates.size()
            << " linear=" << relation.linear.size() << '\n';
  for (size_t fold = 0; fold < 64 / K; ++fold) {
    auto alpha = sample(rng), delta = sample(rng);
    Trace weights{Ring(1)};
    for (auto &b : beta) {
      b = b + alpha * delta;
      delta = delta * delta;
      auto len = weights.size();
      for (size_t j = 0; j < len; ++j)
        weights.push_back(weights[j] * b);
    }
    std::array<const std::vector<uint8_t> *, K> fresh;
    for (size_t i = 0; i < K; ++i)
      fresh[i] = &witnesses[fold * K + i];
    auto start = std::chrono::steady_clock::now();
    auto k = construct(relation, running, fresh, weights);
    double sec =
        std::chrono::duration<double>(std::chrono::steady_clock::now() - start)
            .count();
    Ring old = residual(relation, running, weights);
    std::array<Ring, K> y;
    for (auto &v : y)
      v = sample(rng);
    Trace next(running.size());
    for (size_t i = 0; i < next.size(); ++i) {
      next[i] = y[0] * running[i];
      for (size_t j = 0; j < K; ++j)
        if ((*fresh[j])[i])
          next[i] = next[i] + ((j + 1 == K ? Ring(1) : y[j + 1]) - y[j]);
    }
    for (size_t s = 0; s < K; ++s)
      for (size_t r = s + 1; r < K; ++r)
        if (!(k[r + K * s] == Ring()))
          throw std::runtime_error("invalid pair padding");
    Ring expected = y[0] * old;
    for (size_t r = 0; r < K; ++r)
      for (size_t s = r; s < K; ++s)
        expected = expected + k[r + K * s] * y[r] * (Ring(1) - y[s]);
    if (!(expected == residual(relation, next, weights)))
      throw std::runtime_error("fold identity");
    std::cout << "RING," << fold << ",2," << (K * (K + 1) / 2) << ","
              << std::setprecision(10) << sec << '\n';
    running.swap(next);
  }
}
int main(int argc, char **argv) {
  if (argc != 3 && argc != 4)
    throw std::invalid_argument(
        "sha_ring PREIMAGE_DIGEST_PAIRS seed [width: 4 or 64]");
  std::ifstream in(argv[1]);
  std::mt19937_64 rng(std::stoull(argv[2]));
  std::string preimage, digest;
  std::vector<std::vector<uint8_t>> witnesses;
  if (!(in >> preimage >> digest))
    throw std::runtime_error("empty input");
  Circuit relation(preimage, digest);
  relation.check_fresh();
  witnesses.push_back(relation.bits);
  while (in >> preimage >> digest) {
    Circuit instance(preimage, digest);
    instance.check_fresh();
    witnesses.push_back(std::move(instance.bits));
  }
  if (witnesses.size() != 64)
    throw std::runtime_error("need exactly 64 pairs");
  const std::string width = argc == 4 ? argv[3] : "4";
  if (width == "4")
    run<4>(relation, witnesses, rng);
  else if (width == "64")
    run<64>(relation, witnesses, rng);
  else
    throw std::invalid_argument("supported widths are 4 and 64");
}
