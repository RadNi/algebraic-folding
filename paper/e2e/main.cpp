#include "range.hpp"
#include <iomanip>
// The verifier gets no preimages or prover state. All messages cross Wire.
void protocol(Bytes &proof, const vector<string> &digests,
              const vector<string> *pre, bool direct, Stats &stats) {
  stats.begin();
  bool p = pre != nullptr;
  Wire io(p, proof, digests, direct);
  State s;
  require(digests.size() % K == 0 && digests.size() >= K &&
              digests.size() <= 64,
          "batch");
  stats.end(init, io);
  for (int offset = 0; offset < int(digests.size()); offset += K) {
    vector<V> w(K + 1), cm(K + 1, V(rankA)), x(K + 1);
    cm[0] = s.cm;
    x[0] = s.x;
    if (p)
      w[0] = std::move(s.main);
    for (int j = 1; j <= K; j++) {
      int i = offset + j - 1;
      x[j] = public_bits(digests[i]);
      if (p) {
        Circuit c(pre->at(i), digests[i]);
        w[j].resize(M);
        for (int h = 0; h < int(c.bits.size()); h++)
          w[j][h] = int(c.bits[h]);
      }
    }
    stats.end(trace, io);
    for (int j = 1; j <= K; j++) {
      if (p)
        cm[j] = commit(w[j]);
      cm[j] = io.send(cm[j]);
    }
    stats.end(fresh, io);
    V delta(t);
    delta[0] = io.small();
    for (int j = 1; j < t; j++)
      delta[j] = delta[j - 1] * delta[j - 1];
    V f(t + 1);
    f[0] = s.e;
    if (p) {
      f = perturb(w[0], s.x, s.beta, delta);
      require(f[0] == s.e, "incoming accumulator");
    }
    for (int j = 1; j <= t; j++)
      f[j] = io.send(f[j]);
    R alpha = io.small();
    addmul(s.beta, delta, alpha);
    R fa = horner(f, alpha);
    stats.end(perturbation, io);
    V pow, a(K * (K + 1) / 2);
    if (p) {
      pow = powers(s.beta);
      a = quotients(w, pow);
    }
    stats.end(build, io);
    V cq(rankA), dq;
    if (direct)
      a = io.send(a);
    else {
      if (p) {
        dq = qdigits(a);
        cq = commit(dq);
      }
      cq = io.send(cq);
    }
    V y = io.smalls(K);
    R corr;
    if (p || direct)
      corr = correction(a, y);
    if (!direct)
      corr = io.send(corr);
    stats.end(quot, io);
    V mid;
    if (p)
      mid = combine(w, y);
    V c = combine(cm, y), xp = combine(x, y);
    R e = y[0] * fa + corr;
    stats.end(fold, io);
    bootstrap(s, io, pow, mid, c, xp, e);
    stats.end(boot, io);
    w.insert(w.begin(), V{});
    w.insert(w.begin() + 2, std::move(mid));
    cm.insert(cm.begin(), V(rankA));
    cm.insert(cm.begin() + 2, c);
    if (!direct) {
      w.push_back(std::move(dq));
      cm.push_back(cq);
    }
    rangeproof(io, s, stats, w, cm, y, corr, direct);
  }
  io.reveal(s.main, M, gamma0);
  if (!p) {
    require(commit(s.main) == s.cm, "main opening");
    require(residual(s.main, s.x, powers(s.beta)) == s.e, "main equation");
  }
  stats.end(main_dec, io);
  io.reveal(s.side, H, (step - (direct ? T : 0)) * (digests.size() / K));
  if (!p) {
    require(commit(s.side) == s.cs, "side opening");
    require(eval(s.side, s.point) == s.u, "side equation");
  }
  require(io.pos == proof.size(), "trailing proof");
  stats.end(side_dec, io);
  stats.finish();
}
int main(int argc, char **argv) try {
  require(argc >= 3, "usage: bench batches.txt merged|direct [test]");
  bool direct = string(argv[2]) == "direct";
  require(direct || string(argv[2]) == "merged", "mode");
  auto t0 = Clock::now();
  setup();
  double setup_ms = ms(t0, Clock::now());
  cerr << "setup_ms " << setup_ms << " C " << C.size() << "\n";
  ifstream file(argv[1]);
  require(bool(file), "input");
  int n, rep;
  while (file >> n >> rep) {
    require(n >= K && n <= 64 && n % K == 0, "invalid batch size");
    vector<string> pre(n), d(n);
    for (int i = 0; i < n; i++)
      require(bool(file >> pre[i] >> d[i]), "input missing");
    Bytes proof;
    Stats a, b;
    protocol(proof, d, &pre, direct, a);
    protocol(proof, d, nullptr, direct, b);
    require(a.prev == proof.size() && b.prev == a.prev, "bad size");
    for (int i = 0; i <= check_count; i++)
      cout << fixed << setprecision(6) << argv[2] << "," << n << "," << rep
           << "," << (i == check_count ? "total" : labels[i]) << ","
           << (i == check_count ? proof.size() : a.bytes[i]) << ","
           << (i == check_count ? a.total : a.elapsed[i]) << ","
           << (i == check_count ? b.total : b.elapsed[i]) << "," << setup_ms
           << "\n";
    cout.flush();
    if (argc >= 4) {
      auto reject = [&]() {
        Stats s;
        try {
          protocol(proof, d, nullptr, direct, s);
        } catch (const runtime_error &) {
          return;
        }
        throw runtime_error("tampered proof accepted");
      };
      for (auto i : a.offsets) {
        proof.at(i) ^= 1;
        reject();
        proof.at(i) ^= 1;
      }
      auto saved = d[0];
      d[0][0] = d[0][0] == 'a' ? 'b' : 'a';
      reject();
      d[0] = saved;
      proof.push_back(0);
      reject();
      proof.pop_back();
      proof.pop_back();
      reject();
      cerr << "rejected " << a.offsets.size() + 3 << " mutations\n";
    }
  }
  return 0;
} catch (exception &e) {
  cerr << e.what() << "\n";
  return 1;
}
