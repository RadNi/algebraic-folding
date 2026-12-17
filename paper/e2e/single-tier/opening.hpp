#pragma once
#include "frontend.hpp"
#include "rice.hpp"
namespace pcs {
#ifdef FIXED_WIDTH
constexpr bool compact = false;
#else
constexpr bool compact = true;
#endif
constexpr int layers = compact ? 7 : 5, split = compact ? 4 : 8;
array<Matrix, layers> keys;
void setup_keys() {
  for (int i = 0, n = H; i < layers; i++, n /= split) {
    string label = "single-tier/LAB-linear-key-v1/" + to_string(i);
    Coins coins(hash256(label.data(), label.size()));
    for (int a = 0; a < rankA; a++) {
      V row(n);
      for (auto &x : row)
        x = coins.ring();
      keys[i].push_back(std::move(row));
    }
  }
}
struct Log {
  Clock::time_point start;
  size_t cursor;
  struct Row {
    string name;
    size_t bytes;
    double millis;
  };
  vector<Row> items;
  explicit Log(const Wire &io) : start(Clock::now()), cursor(io.pos) {}
  void end(string name, const Wire &io) {
    auto e = Clock::now();
    items.push_back({name, io.pos - cursor, ms(start, e)});
    cursor = io.pos;
    start = e;
  }
};
struct Next {
  int baseDigit = 0;
  V a, cm;
  R b;
  // Pull the previous Az and <a,z> equations back to z_low||z_high.
  void add(V &phi, R &rhs, Coins &coins, int layer) {
    int n = a.size();
    V coeff(n);
    R rho = coins.ring();
    rhs = rhs + rho * b;
    addmul(coeff, a, rho);
    for (int j = 0; j < rankA; j++) {
      R r = coins.ring();
      rhs = rhs + r * cm[j];
      addmul(coeff, keys[layer - 1][j], r);
    }
    for (int i = 0; i < n; i++) {
      phi[i] = phi[i] + coeff[i];
      phi[n + i] = phi[n + i] + coeff[i] * F(baseDigit);
    }
  }
};
void open(Wire &io, State &st, int depth, Log &log) {
  // Separate this opening from the explicit-opening benchmark.
  auto seed = challenge(io);
  string tag = compact ? "PGL/LAB-linear/v1/packed" : "PGL/LAB-linear/v1";
  tag.append((const char *)seed.data(), 32);
  io.state = hash256(tag.data(), tag.size());
  Root root(depth);
  Shape d = root.dim;
  V s;
  Next parent;
  if (io.prove)
    s = root.pack(st);
  int beta = ceil(sqrt(double(d.len()) * N));
  log.end("pack", io);
  for (int layer = 0; layer < layers; layer++) {
    string prefix = "L" + to_string(layer + 1) + "_";
    auto &A = keys[layer];
    int n = d.n, r = d.r;
    require(n == int(A[0].size()), "key shape");
    require(250 * ceil(sqrt(16. / 3) * beta) < q, "JL modulus");
    V t(r * rankA);
    if (io.prove) {
      require(int(s.size()) == d.len(), "witness layout");
      squared(s, uint64_t(beta) * beta);
      for (int j = 0; j < r; j++)
        for (int h = 0; h < rankA; h++)
          t[j * rankA + h] = inner(A[h], 0, s, n * j, n);
    }
    t = io.send(std::move(t));
    log.end(prefix + "commit", io);
    if (!layer) {
      root.bit = bitcheck(io, s, d.len());
      log.end("bits_sumcheck", io);
      root.sha = reduce_sha(io, st);
      log.end("sha_sumcheck", io);
    }
    Digest pi = challenge(io);
    S proj(rows);
    if (io.prove)
      proj = project(s, pi, !layer);
    uint64_t norm = 0;
    if (compact)
      packed(io, proj);
    for (auto &x : proj) {
      if (!compact)
        x = io.send(x);
      int64_t raw = x.lift();
      norm += raw * raw;
      require(norm <= 640ull * beta * beta, "JL threshold");
    }
    log.end(prefix + "projection", io);
    // One scalar aggregation in this small-field experiment.
    S omega = io.fields(rows);
    F expected;
    for (int i = 0; i < rows; i++)
      expected = expected + proj[i] * omega[i];
    V phi(d.len());
    jl_weights(phi, omega, pi);
    if (!layer) {
      F c = io.field();
      root.attach_bit(phi, c);
      expected = expected + c * root.bit.value;
    }
    R b = io.send(io.prove ? inner(s, phi) : R());
    require(b.a[0] == expected, "projection opening");
    log.end(prefix + "projected_form", io);
    Coins mix(challenge(io));
    R rho = mix.ring();
    b = b * rho;
    for (R &x : phi)
      x = x * rho;
    if (layer)
      parent.add(phi, b, mix, layer);
    else
      root.add(phi, b, mix, st);
    log.end(prefix + "aggregate", io);
    // Only linear forms remain. Publish H directly. No second Ajtai layer
    // and no Gram matrix for square terms.
    R diagonal;
    V aux;
    F half = F(2).inv();
    for (int i = 0; i < r; i++)
      for (int j = i; j < r; j++) {
        R h;
        if (io.prove) {
          h = inner(phi, i * n, s, j * n, n);
          if (i != j)
            h = (h + inner(phi, j * n, s, i * n, n)) * half;
        }
        h = io.send(h);
        aux.push_back(h);
        if (i == j)
          diagonal = diagonal + h;
      }
    require(diagonal == b, "mixed linear equation");
    log.end(prefix + "symmetric_terms", io);
    V c = io.smalls(r);
    parent.cm = V(rankA);
    parent.a = V(n);
    parent.b = R();
    V z(n);
    int idx = 0;
    for (int i = 0; i < r; i++) {
      for (int h = 0; h < rankA; h++)
        parent.cm[h] = parent.cm[h] + t[i * rankA + h] * c[i];
      for (int j = i; j < r; j++) {
        R x = aux[idx++] * c[i] * c[j];
        parent.b = parent.b + (i == j ? x : x + x);
      }
      for (int j = 0; j < n; j++) {
        parent.a[j] = parent.a[j] + phi[i * n + j] * c[i];
        if (io.prove)
          z[j] = z[j] + s[i * n + j] * c[i];
      }
    }
    // ||c||_op <= 4 and Cauchy-Schwarz give an unconditional cap.
    int cap = ceil(T * sqrt(double(r)) * beta);
    if (layer + 1 == layers) {
      log.end(prefix + "fold", io);
      io.reveal(z, n, cap);
      squared(z, uint64_t(cap) * cap);
      require(inner(z, parent.a) == parent.b, "final linear form");
      for (int j = 0; j < rankA; j++)
        require(inner(A[j], z) == parent.cm[j], "final block opening");
      log.end("final_response", io);
      return;
    }
    int g = compact || layer == 0 ? 16 : 32;
    parent.baseDigit = g;
    if (io.prove) {
      s.resize(2 * n);
      for (int j = 0; j < n; j++)
        for (int k = 0; k < N; k++) {
          int v = z[j].a[k].lift(), lo = v % g;
          if (lo > g / 2)
            lo -= g;
          if (lo < -g / 2)
            lo += g;
          s[j].a[k] = lo;
          s[j + n].a[k] = (v - lo) / g;
        }
    }
    double D = double(n) * N;
    beta = ceil(sqrt(D * g * g / 4 + pow(double(cap) / g + sqrt(D) / 2, 2)));
    d = {2 * split, n / split};
    log.end(prefix + "fold", io);
  }
}
} // namespace pcs
