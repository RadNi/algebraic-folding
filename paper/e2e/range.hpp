#pragma once
#include "fold.hpp"
// Tables in protocol order: packed limbs, old, middle, fresh[4], quotient.
// On the scalar cube the two low bits address coefficients.
constexpr int countMax = K + 4;
struct Range {
  const V &y;
  S tau, mix, theta, pub;
  F claim;
  int n;
  Range(Wire &io, const V &y, R corr, bool direct)
      : y(y), n(countMax - int(direct)) {
    theta = io.fields(N);
    tau = io.fields(rounds);
    mix = io.fields(2 * n + 3);
    if (!direct) {
      if (io.prove)
        pub = weights(y, theta);
      claim = mix[2 * n + 2] * dot(corr, theta);
    }
  }
  // eqAll is the full equality tensor. eqRest omits the four limb bits.
  F integrand(const array<F, countMax> &v, F eqAll, F eqRest, F a, F b, F high,
              F weight, bool sparse) const {
    auto cubic = [](F u) { return u * (u * u - F(1)); };
    F tr = mix[0] * cubic(v[0]),
      rec = (mix[2 * n] * a + mix[2 * n + 1] * b) * v[0];
    F lin;
    if (!sparse) {
      for (int i = 3; i < n; i++)
        tr = tr + mix[i] * cubic(v[i]);
      for (int i = 1; i < 3 + K; i++)
        lin = lin + mix[n + i] * v[i];
      rec = rec - mix[2 * n] * v[1] - mix[2 * n + 1] * v[2];
    }
    return eqAll * (tr + high * lin) + eqRest * rec +
           mix[2 * n + 2] * weight * v[countMax - 1];
  }
  // Degree two has no exponent bits. Factor the public weight at the
  // terminal point into a coefficient basis, pair prefix, digit and padding.
  F public_mle(span<const F> z) const {
    if (n < countMax)
      return {};
    auto c = eqvec(z.first(nu)), u = eqvec(z.subspan(nu, 2)),
         v = eqvec(z.subspan(nu + 2, 2)), d = eqvec(z.subspan(nu + 4, 5));
    R mon, prefix, pair;
    copy(c.begin(), c.end(), mon.a.begin());
    for (int j = 0; j < K; j++) {
      prefix = prefix + y[j] * u[j];
      pair = pair + (R(1) - y[j]) * prefix * v[j];
    }
    F a, pow = 1;
    for (int j = 0; j < digits; j++) {
      a = a + pow * d[j];
      pow = pow * F(3);
    }
    for (F x : z.subspan(nu + 9))
      a = a * (F(1) - x);
    return dot(mon * pair, theta) * a;
  }
  F terminal(const S &z, const V &end) const {
    auto lo = span(z).first(nu);
    auto hi = span(z).last(4);
    auto t = eqvec(lo);
    array<F, countMax> v{};
    for (int i = 0; i < n; i++)
      v[i] = dot(end[i], t);
    F e = 1, low = 1, zero = 1;
    for (int i = 0; i < rounds; i++) {
      e = e * ((F(1) - z[i]) * (F(1) - tau[i]) + z[i] * tau[i]);
      if (i < rounds - 4)
        low = e;
      else
        zero = zero * (F(1) - z[i]);
    }
    return integrand(v, e, low, eval(g0, hi), eval(g1, hi), F(1) - zero,
                     public_mle(z), false);
  }
  S run(Wire &io, const vector<V> &w) {
    // Only the prover expands the witness tables.
    array<S, countMax + 6> u;
    auto &all = u[countMax], &rest = u[countMax + 1], &ga = u[countMax + 2],
         &gb = u[countMax + 3], &high = u[countMax + 4], &wt = u[countMax + 5];
    if (io.prove) {
      for (int i = 0; i < n; i++) {
        auto &a = u[i];
        a.reserve(w[i].size() * N);
        for (auto &x : w[i])
          for (auto f : x.a)
            a.push_back(f);
      }
      all = eqvec(tau);
      auto e = eqvec(span(tau).first(rounds - 4));
      wt = pub;
      for (int j = 0; j < L; j++) {
        rest.insert(rest.end(), e.begin(), e.end());
        ga.insert(ga.end(), M * N, g0[j]);
        gb.insert(gb.end(), M * N, g1[j]);
        high.insert(high.end(), M * N, F(j != 0));
      }
    }
    S z;
    for (int round = 0; round < rounds; round++) {
      S sums(5);
      if (io.prove) {
        for (int j = 0; j < int(all.size()); j += 2) {
          array<F, countMax + 6> x{}, diff{};
          bool sparse = j >= int(u[1].size());
          for (int i = 0; i < countMax + 6; i++)
            if (j < int(u[i].size())) {
              x[i] = u[i][j];
              diff[i] = (j + 1 < int(u[i].size()) ? u[i][j + 1] : F{}) - x[i];
            }
          for (int b = 0; b < 5; b++) {
            array<F, countMax> a;
            copy_n(x.begin(), countMax, a.begin());
            sums[b] =
                sums[b] + integrand(a, x[countMax], x[countMax + 1],
                                    x[countMax + 2], x[countMax + 3],
                                    x[countMax + 4], x[countMax + 5], sparse);
            for (int i = 0; i < countMax + 6; i++)
              x[i] = x[i] + diff[i];
          }
        }
        require(sums[0] + sums[1] == claim, "sumcheck input");
      }
      for (int j : {0, 2, 3, 4})
        sums[j] = io.send(sums[j]);
      sums[1] = claim - sums[0];
      F r = io.field();
      z.push_back(r);
      claim = interp(sums, r);
      if (io.prove)
        for (auto &table : u) {
          if (table.size() == 1)
            table[0] = table[0] * (F(1) - r);
          else {
            for (size_t i = 0; i < table.size() / 2; i++) {
              auto a = table[2 * i];
              table[i] = a + (table[2 * i + 1] - a) * r;
            }
            table.resize(table.size() / 2);
          }
        }
    }
    return z;
  }
};
// Restrict a packed multilinear polynomial to r0 + X (r1-r0).
V restrict_line(const V &w, const S &r0, const S &r1) {
  V u = w;
  for (int j = 0; j < lg; j++) {
    int len = j + 1;
    int pairs = H >> (j + 1);
    V next(pairs * (len + 1));
    F slope = r1[j] - r0[j];
    for (int i = 0; i < pairs; i++)
      for (int l = 0; l < len; l++) {
        int h = 2 * i * len + l, k = i * (len + 1) + l;
        R x = u[h], d = u[h + len] - x;
        next[k] = next[k] + x + d * r0[j];
        next[k + 1] = next[k + 1] + d * slope;
      }
    u.swap(next);
  }
  return u;
}
void rangeproof(Wire &io, State &s, Stats &stats, vector<V> &w, vector<V> &cm,
                const V &y, R corr, bool direct) {
  if (io.prove) {
    w[0] = decompose(w[1], w[2]);
    cm[0] = commit(w[0]);
  }
  cm[0] = io.send(cm[0]);
  stats.end(limbs, io);
  Range rp(io, y, corr, direct);
  S z = rp.run(io, w);
  stats.end(sc, io);
  S r1(z.begin() + nu, z.end());
  V left(rp.n), right(rp.n);
  R at1;
  if (io.prove) {
    for (int j = 0; j < rp.n; j++) {
      left[j] = eval(w[j], s.point);
      right[j] = eval(w[j], r1);
    }
    at1 = eval(s.side, r1);
  }
  left = io.send(left);
  right = io.send(right);
  at1 = io.send(at1);
  require(rp.terminal(z, right) == rp.claim, "terminal sumcheck");
  V chi = io.smalls(rp.n);
  for (int j = 0; j < rp.n; j++) {
    if (io.prove)
      addmul(s.side, w[j], chi[j]);
    addmul(s.cs, cm[j], chi[j]);
    s.u = s.u + chi[j] * left[j];
    at1 = at1 + chi[j] * right[j];
  }
  stats.end(endpoints, io);
  V g(lg + 1);
  if (io.prove)
    g = restrict_line(s.side, s.point, r1);
  g = io.send(g);
  require(g[0] == s.u && horner(g, R(1)) == at1, "line endpoints");
  F eta = io.field();
  for (int j = 0; j < lg; j++)
    s.point[j] = s.point[j] + eta * (r1[j] - s.point[j]);
  s.u = horner(g, R(eta.lift()));
  stats.end(line, io);
}
