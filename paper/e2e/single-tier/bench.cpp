#include "opening.hpp"
#include <iomanip>
// The verifier gets no preimages or prover state. All messages cross Wire.
void protocol(Bytes &proof, const vector<string> &digests,
              const vector<string> *pre, bool direct, Stats &stats,
              vector<pcs::Log::Row> &details) {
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
  pcs::Log log(io);
  pcs::open(io, s, digests.size() / K, log);
  details = log.items;
  stats.end(main_dec, io);
  require(io.pos == proof.size(), "trailing proof");
  stats.end(side_dec, io);
  stats.finish();
}
int main(int argc, char **argv) try {
  require(argc >= 2, "usage: bench batch-file [test]");
  auto start = Clock::now();
  setup();
  pcs::setup_keys();
  auto setupMs = ms(start, Clock::now());
  cerr << "setup ms " << setupMs << endl;
  ifstream input(argv[1]);
  require(bool(input), "batches");
  int n, rep;
  cout << "n,rep,phase,bytes,prover_ms,verifier_ms,setup_ms\n";
  while (input >> n >> rep) {
    require(n == 64, "expected 64 inputs");
    vector<string> pre(n), d(n);
    for (int i = 0; i < n; i++)
      require(bool(input >> pre[i] >> d[i]), "missing samples");
    Bytes proof;
    Stats a, b;
    vector<pcs::Log::Row> p, v;
    protocol(proof, d, &pre, false, a, p);
    cerr << "proved " << rep << " " << proof.size() << " B, " << a.total
         << " ms" << endl;
    protocol(proof, d, nullptr, false, b, v);
    cerr << "verified " << rep << " " << b.total << " ms" << endl;
    auto emit = [&](string label, size_t bytes, double x, double y) {
      cout << n << "," << rep << "," << label << "," << bytes << "," << fixed
           << setprecision(6) << x << "," << y << "," << setupMs << "\n";
    };
    for (int i = 0; i < main_dec; i++)
      emit(labels[i], a.bytes[i], a.elapsed[i], b.elapsed[i]);
    require(p.size() == v.size(), "stages");
    for (int i = 0; i < int(p.size()); i++) {
      require(p[i].name == v[i].name && p[i].bytes == v[i].bytes, "stage data");
      emit(p[i].name, p[i].bytes, p[i].millis, v[i].millis);
    }
    emit("opening", a.bytes[main_dec], a.elapsed[main_dec],
         b.elapsed[main_dec]);
    emit("total", proof.size(), a.total, b.total);
    cout.flush();
    if (argc > 2) {
      auto reject = [&]() {
        Stats z;
        try {
          protocol(proof, d, nullptr, false, z, v);
        } catch (const runtime_error &e) {
          cerr << "rejected " << e.what() << endl;
          return;
        }
        throw runtime_error("mutation accepted");
      };
      auto saved = d[0];
      d[0][0] = saved[0] == 'a' ? 'b' : 'a';
      reject();
      d[0] = saved;
      size_t offset = proof.size() - a.bytes[main_dec];
      for (auto &x : p) {
        if (x.name == "L1_commit" || x.name == "L1_projection" ||
            x.name == "L1_symmetric_terms" || x.name == "bits_sumcheck" ||
            x.name == "sha_sumcheck" || x.name == "final_response") {
          proof.at(offset) ^= 1;
          reject();
          proof.at(offset) ^= 1;
        }
        offset += x.bytes;
      }
      proof.pop_back();
      reject();
    }
  }
  return 0;
} catch (exception &e) {
  cerr << e.what() << endl;
  return 1;
}
