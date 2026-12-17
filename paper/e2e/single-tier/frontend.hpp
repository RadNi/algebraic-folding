#pragma once
#include "projection.hpp"
namespace pcs {
S gadget(int bound) {
  S g;
  int remaining = 2 * bound;
  for (int a = 1; remaining > 0; a *= 2) {
    int v = min(remaining, a);
    g.emplace_back(v);
    remaining -= v;
  }
  return g;
}
// The main bit planes occupy the prefix of the first H-wide block.
// Side bit planes each occupy one full block.
void encode(V &dst, int start, const V &src, int B, const S &g) {
  for (int i = 0; i < int(src.size()); i++)
    for (int j = 0; j < N; j++) {
      int v = src[i].a[j].lift() + B;
      require(v >= 0 && v <= 2 * B, "range");
      for (int k = int(g.size()) - 1; k >= 0; k--) {
        bool bit = v >= int(g[k].a);
        dst[start + src.size() * k + i].a[j] = int(bit);
        if (bit)
          v -= g[k].a;
      }
      require(v == 0, "encode");
    }
}
struct BitClaim {
  S point;
  F value;
};
// Prove bitness by sumcheck of eq(tau,x)*b(x)*(b(x)-1). The final
// coefficient-level evaluation is folded into the scalar opening below.
BitClaim bitcheck(Wire &io, const V &s, int length) {
  const int logd = bit_width(unsigned(N * length - 1));
  S tau = io.fields(logd), point;
  F claim, eq = 1;
  S b;
  if (io.prove) {
    b.resize(1 << logd);
    for (int i = 0; i < length; i++)
      for (int j = 0; j < N; j++)
        b[N * i + j] = s[i].a[j];
  }
  for (int l = 0; l < logd; l++) {
    S a(4);
    if (io.prove) {
      S w = eqvec(span(tau).subspan(l + 1));
      for (int j = 0; j < int(w.size()); j++) {
        F x = b[2 * j], d = b[2 * j + 1] - x;
        for (int h = 0; h < 4; h++) {
          a[h] = a[h] + w[j] * x * (x - F(1));
          x = x + d;
        }
      }
      for (int h = 0; h < 4; h++)
        a[h] = a[h] * eq * ((F(1) - tau[l]) * (F(1) - F(h)) + tau[l] * F(h));
      require(a[0] + a[1] == claim, "bit sum");
    }
    for (int j : {0, 2, 3})
      a[j] = io.send(a[j]);
    a[1] = claim - a[0];
    F r = io.field();
    point.push_back(r);
    claim = interp(a, r);
    eq = eq * ((F(1) - tau[l]) * (F(1) - r) + tau[l] * r);
    if (io.prove) {
      for (int j = 0; j < int(b.size() / 2); j++)
        b[j] = b[2 * j] + r * (b[2 * j + 1] - b[2 * j]);
      b.resize(b.size() / 2);
    }
  }
  F value = io.send(io.prove ? b[0] : F());
  require(claim == eq * value * (value - F(1)), "bit claim");
  return {point, value};
}
// Split the full weighted SHA residual into <w,Mw> + <l,w> + constant.
// Apply M or its transpose directly from the sparse SHA circuit.
struct SHA {
  V p = powers(V(t)), lin = V(M);
  R constant;
  explicit SHA(const State &st) : p(powers(st.beta)) {
    int row = 0;
    for (auto [op, x, y, z, o] : shape.gates) {
      R a = p[row++];
      if (op == Op::boolean)
        lin[x] = lin[x] - a;
      if (op == Op::parity) {
        lin[x] = lin[x] - a;
        lin[y] = lin[y] - a;
        lin[o] = lin[o] + a;
      }
      if (op == Op::select) {
        lin[z] = lin[z] + a;
        lin[o] = lin[o] - a;
      }
    }
    for (auto &eq : shape.linear) {
      R a = p[row++];
      for (auto [idx, k] : eq)
        lin[idx] = lin[idx] + a * F(k);
    }
    lin[0] = lin[0] + p[row++];
    for (int j = 0; j < 257; j++) {
      R a = p[row++];
      int i = shape.pub[j];
      lin[i] = lin[i] + a;
      constant = constant - a * st.x[j];
    }
  }
  V apply(const V &w, bool transpose) const {
    V out(M);
    int i = 0;
    for (auto [op, x, y, z, o] : shape.gates) {
      R a = p[i++];
      if (op == Op::parity)
        a = a + a;
      if (transpose) {
        R u = a * w[x];
        out[y] = out[y] + u;
        if (op == Op::select)
          out[z] = out[z] - u;
      } else
        out[x] = out[x] + a * (op == Op::select ? w[y] - w[z] : w[y]);
    }
    return out;
  }
};
struct SHAClaim {
  V lin, eval, transposed;
  R linear, u, v;
};
SHAClaim reduce_sha(Wire &io, const State &st) {
  SHA sha(st);
  R l = io.send(io.prove ? inner(sha.lin, st.main) : R());
  R claim = st.e - sha.constant - l;
  S point;
  V w, v;
  if (io.prove) {
    w = st.main;
    v = sha.apply(w, false);
  }
  for (int h = 0; h < 15; h++) {
    R a0, a2;
    if (io.prove)
      for (int i = 0; i < int(w.size()); i += 2) {
        a0 = a0 + w[i] * v[i];
        a2 = a2 + (w[i + 1] - w[i]) * (v[i + 1] - v[i]);
      }
    a0 = io.send(a0);
    a2 = io.send(a2);
    F z = io.field();
    point.push_back(z);
    claim = a0 + (claim - a0 - a0 - a2) * z + a2 * (z * z);
    if (io.prove)
      for (auto *arr : {&w, &v}) {
        auto &a = *arr;
        for (int j = 0; j < int(a.size() / 2); j++)
          a[j] = a[2 * j] + (a[2 * j + 1] - a[2 * j]) * z;
        a.resize(a.size() / 2);
      }
  }
  R u = io.send(io.prove ? w[0] : R()), val = io.send(io.prove ? v[0] : R());
  require(u * val == claim, "SHA inner-product claim");
  auto weights = eqvec(point);
  V psi(M);
  for (int i = 0; i < M; i++)
    psi[i].a[0] = weights[i];
  auto mt = sha.apply(psi, true);
  return {std::move(sha.lin), std::move(psi), std::move(mt), l, u, val};
}
struct Root {
  int bound;
  S gm, gu;
  Shape dim;
  BitClaim bit;
  SHAClaim sha;
  explicit Root(int depth)
      : bound(depth * step), gm(gadget(gamma0)), gu(gadget(bound)),
        dim{1 + int(gu.size()), H} {}
  V pack(const State &st) const {
    V s(dim.len());
    encode(s, 0, st.main, gamma0, gm);
    encode(s, H, st.side, bound, gu);
    return s;
  }
  void attach_bit(V &phi, F scalar) const {
    auto c = eqvec(span(bit.point).first(nu));
    auto w = eqvec(span(bit.point).subspan(nu));
    R a;
    for (int i = 0; i < N; i++)
      a.a[i] = c[i] * scalar;
    a = dual(a);
    for (int i = 0; i < dim.len(); i++)
      phi[i] = phi[i] + a * w[i];
  }
  // Add all original opening equations to one mixed linear form.
  void add(V &phi, R &rhs, Coins &coins, const State &st) const {
    V mw(M), su(H);
    auto eq = eqvec(st.point);
    for (int j = 0; j < rankA; j++) {
      R a = coins.ring(), b = coins.ring();
      rhs = rhs + a * st.cm[j] + b * st.cs[j];
      for (int i = 0; i < M; i++)
        mw[i] = mw[i] + a * key[i][j];
      for (int i = 0; i < H; i++)
        su[i] = su[i] + b * key[i][j];
    }
    R c = coins.ring(), d = coins.ring(), e = coins.ring(), f = coins.ring();
    rhs = rhs + c * st.u + d * sha.linear + e * sha.u + f * sha.v;
    for (int i = 0; i < H; i++)
      su[i] = su[i] + c * eq[i];
    addmul(mw, sha.lin, d);
    addmul(mw, sha.eval, e);
    addmul(mw, sha.transposed, f);
    auto lift = [&](const V &weight, int baseIndex, int B, const S &g) {
      R sum, J;
      J.a.fill(F(B));
      for (auto z : weight)
        sum = sum + z;
      rhs = rhs + sum * J;
      for (int j = 0; j < int(g.size()); j++)
        for (int i = 0; i < int(weight.size()); i++) {
          auto &v = phi[baseIndex + j * weight.size() + i];
          v = v + weight[i] * g[j];
        }
    };
    lift(mw, 0, gamma0, gm);
    lift(su, H, bound, gu);
    for (int i = gm.size() * M; i < H; i++)
      phi[i] = phi[i] + coins.ring();
  }
};
} // namespace pcs
