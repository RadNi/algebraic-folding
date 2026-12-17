#pragma once
#include "circuit.hpp"
#include "field.hpp"
constexpr int t = 16;
const Circuit shape(string(48, '0'), string(64, '0'), false);
V public_bits(const string &d) {
  V a{R(1)};
  for (int j = 0; j < 8; j++) {
    uint32_t w = stoul(d.substr(8 * j, 8), nullptr, 16);
    for (int i = 0; i < 32; i++)
      a.emplace_back((w >> i) & 1);
  }
  return a;
}
V errors(const V &w, const V &x) {
  V v(1 << t);
  int i = 0;
  for (auto [op, a, b, c, o] : shape.gates) {
    R u = w[a], z = w[b];
    v[i++] = op == Op::boolean  ? u * u - u
             : op == Op::parity ? (u + u) * z - u - z + w[o]
                                : u * (z - w[c]) + w[c] - w[o];
  }
  for (auto &eq : shape.linear) {
    R e;
    for (auto [a, b] : eq)
      e = e + w[a] * F(b);
    v[i++] = e;
  }
  v[i++] = w[0];
  for (int h = 0; h < 257; h++)
    v[i++] = w[shape.pub[h]] - x[h];
  return v;
}
V powers(const V &beta) {
  V a(1 << beta.size());
  a[0] = 1;
  int n = 1;
  for (R b : beta) {
    for (int i = 0; i < n; i++)
      a[n + i] = a[i] * b;
    n *= 2;
  }
  return a;
}
R residual(const V &w, const V &x, const V &pow) {
  auto f = errors(w, x);
  R r;
  for (int i = 0; i < int(f.size()); i++)
    r = r + pow[i] * f[i];
  return r;
}
// Sum residuals times the products of beta_i + X*delta_i selected by the row
// bits.
V perturb(const V &w, const V &x, const V &beta, const V &delta) {
  V a = errors(w, x);
  for (int j = 0; j < t; j++) {
    int n = 1 << (t - 1 - j);
    V b(n * (j + 2));
    for (int i = 0; i < n; i++)
      for (int l = 0; l <= j; l++) {
        int u = 2 * i * (j + 1) + l, v = i * (j + 2) + l;
        R z = a[u + j + 1];
        b[v] = b[v] + a[u] + z * beta[j];
        b[v + 1] = b[v + 1] + z * delta[j];
      }
    a.swap(b);
  }
  return a;
}
R horner(const V &f, R x) {
  R r;
  for (int i = int(f.size()) - 1; i >= 0; i--)
    r = r * x + f[i];
  return r;
}
// For degree two K_rs is the negative quadratic coefficient of the residual.
// D[j] = w[j] - w[j+1]. Linear constraints contribute no quadratic terms.
V quotients(const vector<V> &w, const V &pow) {
  int k = int(w.size()) - 1;
  vector<V> d(k, V(M));
  V a;
  for (int j = 0; j < k; j++)
    for (int i = 0; i < M; i++)
      d[j][i] = w[j][i] - w[j + 1][i];
  for (int s = 0; s < k; s++)
    for (int r = 0; r <= s; r++) {
      R z;
      int i = 0;
      for (auto [op, x, y, h, o] : shape.gates) {
        auto term = [&](int j, int l) {
          return d[j][x] * (op == Op::select ? d[l][y] - d[l][h] : d[l][y]);
        };
        R u = term(r, s);
        if (r != s)
          u = u + term(s, r);
        if (op == Op::parity)
          u = u + u;
        z = z - pow[i++] * u;
      }
      a.push_back(z);
    }
  return a;
}
R correction(const V &a, const V &y) {
  int i = 0;
  R z;
  for (int s = 0; s < int(y.size()); s++)
    for (int r = 0; r <= s; r++)
      z = z + a[i++] * y[r] * (R(1) - y[s]);
  return z;
}
V combine(const vector<V> &w, const V &y, bool boot = false) {
  V a(w[0].size());
  R prev;
  for (int j = 0; j < int(w.size()) - int(boot); j++) {
    R u = j < int(y.size()) ? y[j] : R(1);
    addmul(a, w[j], u - prev);
    prev = u;
  }
  return a;
}
// Address i=r+4s+16j. All invalid positions have public weight zero.
constexpr int digits = 20, Qsize = 512;
V qdigits(V a) {
  V d(Qsize);
  int i = 0;
  for (int s = 0; s < K; s++)
    for (int r = 0; r <= s; r++) {
      for (int c = 0; c < N; c++) {
        int v = a[i].a[c].lift();
        for (int j = 0; j < digits; j++) {
          int b = v % 3;
          if (b > 1)
            b -= 3;
          if (b < -1)
            b += 3;
          d[r + K * s + 16 * j].a[c] = b;
          v = (v - b) / 3;
        }
        require(v == 0, "digit length");
      }
      i++;
    }
  return d;
}
S weights(const V &y, const S &theta) {
  S a(Qsize * N);
  F power = 1;
  for (int j = 0; j < digits; j++) {
    for (int s = 0; s < K; s++)
      for (int r = 0; r <= s; r++) {
        R w = y[r] * (R(1) - y[s]) * power;
        for (int c = 0; c < N; c++) {
          R b;
          b.a[c] = 1;
          a[(r + K * s + 16 * j) * N + c] = dot(w * b, theta);
        }
      }
    power = power * F(3);
  }
  return a;
}
const S g0 = {1, 3, 9, 27, 81, 243, 200, 0, 0, 0, 0, 0, 0, 0, 0, 0};
const S g1 = {0, 0, 0, 0, 0, 0, 0, 1, 3, 9, 27, 81, 243, 729, 1192, 0};
V decompose(const V &w0, const V &mid) {
  V d(H);
  auto put = [&](const V &w, int first, int last, const S &g, int bound) {
    for (int i = 0; i < M; i++)
      for (int c = 0; c < N; c++) {
        int v = w[i].a[c].lift(), cap = bound;
        for (int j = last; j >= first; j--) {
          int val = g[j].lift();
          cap -= val;
          int b = (v > cap) - (v < -cap);
          d[j * M + i].a[c] = b;
          v -= b * val;
        }
        require(v == 0, "decomposition");
      }
  };
  put(w0, 0, 6, g0, gamma0);
  put(mid, 7, 14, g1, gamma1);
  return d;
}
struct State {
  V main = V(M), x = V(257), cm = V(rankA), beta = V(t), side = V(H),
    cs = V(rankA);
  R e, u;
  S point = S(lg);
};
using Clock = chrono::steady_clock;
double ms(Clock::time_point a, Clock::time_point b) {
  return chrono::duration<double, milli>(b - a).count();
}
enum Phase {
  init,
  trace,
  fresh,
  perturbation,
  build,
  quot,
  fold,
  boot,
  limbs,
  sc,
  endpoints,
  line,
  main_dec,
  side_dec,
  check_count
};
const char *labels[] = {"init",         "sha_trace",      "fresh_commit",
                        "perturb",      "quotient_build", "quotient_message",
                        "fold",         "boot",           "digits_commit",
                        "sumcheck",     "endpoints",      "line",
                        "main_decider", "side_decider"};
struct Stats {
  double elapsed[check_count]{}, total = 0;
  size_t bytes[check_count]{}, prev = 0;
  vector<size_t> offsets;
  Clock::time_point start, prior;
  void begin() { prior = start = Clock::now(); }
  void end(Phase p, const Wire &io) {
    auto now = Clock::now();
    elapsed[p] += ms(prior, now);
    if (io.pos > prev)
      offsets.push_back(prev);
    bytes[p] += io.pos - prev;
    prev = io.pos;
    prior = now;
  }
  void finish() { total = ms(start, Clock::now()); }
};
void bootstrap(State &s, Wire &io, const V &pow, const V &mid, const V &cm,
               const V &x, R e) {
  vector<V> w(3);
  V c1(rankA), a(3);
  R e1;
  if (io.prove) {
    for (auto &v : w)
      v.resize(M);
    for (int i = 0; i < M; i++)
      for (int j = 0; j < N; j++) {
        int v = mid[i].a[j].lift();
        w[0][i].a[j] = v % base;
        w[1][i].a[j] = v / base;
      }
    c1 = commit(w[1]);
    e1 = residual(w[1], V(257), pow);
    a = quotients(w, pow);
  }
  c1 = io.send(c1);
  e1 = io.send(e1);
  a = io.send(a);
  V c0 = cm;
  addmul(c0, c1, -base);
  R e0 = e - e1 * R(base) - correction(a, {1, base + 1});
  V y = io.smalls(2);
  s.cm = combine({c0, c1, {}}, y, true);
  s.e = e0 * y[0] + e1 * (y[1] - y[0]) + correction(a, y);
  s.x = V(257);
  addmul(s.x, x, y[0]);
  if (io.prove)
    s.main = combine(w, y, true);
}
