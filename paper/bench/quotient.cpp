// Honest-prover arithmetic benchmark. The public linear checksum has no binding guarantee.
#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cstdint>
#include <iostream>
#include <random>
#include <stdexcept>
#include <string>
#include <sys/resource.h>
#include <vector>

#include "ring.hpp"
using Table = std::vector<Ring>;
using Point = std::array<Ring, 4>;
const Ring one(1);
Ring sample(std::mt19937_64& rng) {
    Ring a;
    for (auto& x : a.v) x = rng() % modulus;
    return a;
}
Table samples(size_t n, std::mt19937_64& rng) {
    Table t(n);
    for (auto& a : t) a = sample(rng);
    return t;
}
Ring dot(const Table& a, const Table& b) {
    if (a.size() != b.size()) throw std::logic_error("dot length");
    Ring s;
    for (size_t i = 0; i < a.size(); ++i) s = s + a[i] * b[i];
    return s;
}
struct Layout {
    int cutoff, bits, rounds, dense;
    std::vector<std::array<int, 4>> exps;
    std::vector<int> slots;
    explicit Layout(int degree) : cutoff(degree-2), bits(std::bit_width(unsigned(cutoff))),
        rounds(4+4*bits), dense(1 << rounds) {
        for (int a = 0; a <= cutoff; ++a)
            for (int b = 0; a+b <= cutoff; ++b)
                for (int c = 0; a+b+c <= cutoff; ++c)
                    for (int e = 0; a+b+c+e <= cutoff; ++e) exps.push_back({a,b,c,e});
        for (int r = 0; r < 4; ++r) for (int s = r; s < 4; ++s)
            for (const auto& e : exps) {
                int idx = r + (s << 2);
                for (int j = 0; j < 4; ++j) idx |= e[j] << (4 + bits*j);
                slots.push_back(idx);
            }
    }
    Table expand(const Table& a) const {
        Table out(dense);
        for (size_t i = 0; i < slots.size(); ++i) out[slots[i]] = a[i];
        return out;
    }
    Table monomials(const Point& y) const {
        std::array<Table,4> powers;
        for (int j = 0; j < 4; ++j) {
            powers[j].push_back(one);
            for (int i = 1; i <= cutoff; ++i) powers[j].push_back(powers[j].back()*y[j]);
        }
        Table mons;
        for (auto e : exps) {
            Ring m = one;
            for (int j = 0; j < 4; ++j) if (e[j]) m = m*powers[j][e[j]];
            mons.push_back(m);
        }
        return mons;
    }
    Ring direct(const Table& a, const Point& y) const {
        auto mons = monomials(y);
        size_t idx = 0;
        Ring total;
        for (int r = 0; r < 4; ++r) for (int s = r; s < 4; ++s) {
            Ring k;
            for (const auto& mon : mons) k = k + a[idx++]*mon;
            total = total + k*y[r]*(one-y[s]);
        }
        return total;
    }
    Table weights(const Point& y) const {
        auto mons = monomials(y);
        Table weights;
        weights.reserve(slots.size());
        for (int r = 0; r < 4; ++r) for (int s = r; s < 4; ++s) {
            Ring pair = y[r]*(one-y[s]);
            for (const auto& mon : mons) weights.push_back(pair*mon);
        }
        return weights;
    }
    Ring weight_mle(const Point& y, const Table& z) const {
        auto basis = [&](int v, int offset) {
            return ((v&1) ? z[offset] : one-z[offset]) *
                   ((v&2) ? z[offset+1] : one-z[offset+1]);
        };
        Ring pair, prefix;
        for (int s = 0; s < 4; ++s) {
            prefix = prefix + y[s]*basis(s,0);
            pair = pair + prefix*(one-y[s])*basis(s,2);
        }
        Point powers = y;
        Table carry(5);
        carry[0] = one;
        int bias = (1 << bits)-1-cutoff;
        for (int b = 0; b < bits; ++b) {
            Table p(5);
            p[0] = one;
            for (int j = 0; j < 4; ++j) {
                auto xi = z[4+j*bits+b], high = xi*powers[j];
                for (int n = j+1; n >= 1; --n) p[n] = p[n]*(one-xi)+p[n-1]*high;
                p[0] = p[0]*(one-xi);
                powers[j] = powers[j]*powers[j];
            }
            Table next(5);
            for (int c = 0; c <= 4; ++c) for (int j = 0; j <= 4; ++j) {
                int out = (c+j+((bias>>b)&1))/2;
                next[out] = next[out]+carry[c]*p[j];
            }
            carry.swap(next);
        }
        return pair*carry[0];
    }
};
Table eq_table(const Table& z) {
    Table eq(size_t(1)<<z.size());
    eq[0] = one;
    size_t len = 1;
    for (const auto& r : z) {
        for (size_t i = 0; i < len; ++i) {
            eq[len+i] = eq[i]*r;
            eq[i] = eq[i]-eq[len+i];
        }
        len *= 2;
    }
    return eq;
}
Ring eq_at(const Table& u, const Table& v) {
    Ring value = one;
    for (size_t i = 0; i < u.size(); ++i)
        value = value*((one-u[i])*(one-v[i])+u[i]*v[i]);
    return value;
}
struct Round { Ring constant, quadratic; };
struct Proof { Ring checksum, correction, u, v; std::vector<Round> rounds; };
void restrict_table(Table& t, const Ring& r) {
    size_t half = t.size()/2;
    for (size_t i = 0; i < half; ++i) t[i] = t[2*i]+r*(t[2*i+1]-t[2*i]);
    t.resize(half);
}
Proof prove(const Layout& l, const Table& old, const Table& fresh, const Table& key,
            const Point& y, const Table& prior_z, const Ring& lambda, const Table& z) {
    Proof p;
    p.checksum = dot(key,fresh);
    auto weights = l.weights(y);
    p.correction = dot(fresh,weights);
    auto a = l.expand(old), b = l.expand(fresh), w = l.expand(weights), e = eq_table(prior_z);
    for (auto& x : w) x = x*lambda;
    for (const auto& r : z) {
        Round round;
        for (size_t i = 0; i < a.size(); i+=2) {
            round.constant = round.constant+a[i]*e[i]+b[i]*w[i];
            round.quadratic = round.quadratic+(a[i+1]-a[i])*(e[i+1]-e[i])
                                            +(b[i+1]-b[i])*(w[i+1]-w[i]);
        }
        p.rounds.push_back(round);
        for (auto* t : {&a,&b,&w,&e}) restrict_table(*t,r);
    }
    p.u = a.front();
    p.v = b.front();
    return p;
}
struct State { Ring checksum, value; Table z; };
bool verify(const Layout& l, const State& state, const Proof& p, const Point& y,
            const Ring& lambda, const Table& z) {
    Ring claim = state.value+lambda*p.correction;
    for (size_t j = 0; j < z.size(); ++j) {
        const auto& [a,c] = p.rounds[j];
        Ring linear = claim-a-a-c;
        claim = a+z[j]*(linear+z[j]*c);
    }
    return claim == p.u*eq_at(state.z,z)+lambda*p.v*l.weight_mle(y,z);
}
bool open_final(const Layout& l, const State& state, const Table& key, const Table& table) {
    if (!(dot(key,table) == state.checksum)) return false;
    Ring value;
    // Factor the equality basis by index blocks to avoid allocating the padded cube.
    auto block = [&](int offset, int width) {
        return eq_table(Table(state.z.begin()+offset,state.z.begin()+offset+width));
    };
    auto r_basis = block(0,2), s_basis = block(2,2);
    std::array<Table,4> exponent_basis;
    for (int j = 0; j < 4; ++j) exponent_basis[j] = block(4+j*l.bits,l.bits);
    Table monomial_basis;
    for (auto exponent : l.exps) {
        Ring weight = one;
        for (int j = 0; j < 4; ++j) weight = weight*exponent_basis[j][exponent[j]];
        monomial_basis.push_back(weight);
    }
    size_t index = 0;
    for (int r = 0; r < 4; ++r) for (int s = r; s < 4; ++s) {
        Ring partial;
        for (const auto& w : monomial_basis) partial = partial+table[index++]*w;
        value = value+partial*r_basis[r]*s_basis[s];
    }
    return value == state.value;
}
using Clock = std::chrono::steady_clock;
template<class F> double timed(F&& f) {
    auto begin = Clock::now();
    f();
    return std::chrono::duration<double,std::milli>(Clock::now()-begin).count();
}
void self_test() {
    std::mt19937_64 rng(412);
    for (int degree = 2; degree <= 6; ++degree) {
        Layout l(degree);
        auto key = samples(l.slots.size(),rng), old = samples(l.slots.size(),rng);
        auto prior_z = samples(l.rounds,rng), z = samples(l.rounds,rng);
        State state{dot(key,old),dot(l.expand(old),eq_table(prior_z)),prior_z};
        auto fresh = samples(l.slots.size(),rng);
        auto lambda = sample(rng), rho = sample(rng);
        Point y;
        for (auto& r : y) r = sample(rng);
        auto p = prove(l,old,fresh,key,y,prior_z,lambda,z);
        if (!(p.correction == l.direct(fresh,y))
            || !(l.weight_mle(y,z) == dot(l.expand(l.weights(y)),eq_table(z)))
            || !verify(l,state,p,y,lambda,z)) throw std::logic_error("reference mismatch");
        p.correction = p.correction+one;
        if (verify(l,state,p,y,lambda,z)) throw std::logic_error("accepted altered correction");
        p.correction = p.correction-one;
        for (size_t i = 0; i < old.size(); ++i) old[i] = old[i]+rho*fresh[i];
        state = {state.checksum+rho*p.checksum,p.u+rho*p.v,z};
        if (!open_final(l,state,key,old)) throw std::logic_error("valid opening rejected");
        old[0] = old[0]+one;
        if (open_final(l,state,key,old)) throw std::logic_error("accepted altered opening");
    }
}
int main(int argc, char** argv) {
    if (argc == 2 && std::string(argv[1]) == "--self-test") {
        self_test();
        std::cout << "passed degree 2 through 6, direct, dense MLE, and tamper checks" << std::endl;
        return 0;
    }
    if (argc != 5) throw std::invalid_argument("direct|deferred degree[2..6] folds seed");
    const std::string mode = argv[1];
    int degree = std::stoi(argv[2]), folds = std::stoi(argv[3]);
    if ((mode!="direct" && mode!="deferred") || degree<2 || degree>6 || folds<1)
        throw std::invalid_argument("unsupported mode, degree, or folds");
    const bool deferred = mode=="deferred";
    const uint64_t seed = std::stoull(argv[4]);
    Layout l(degree);
    size_t valid = l.slots.size();
    Table key, old;
    State state{Ring(), Ring(), Table(l.rounds)};
    if (deferred) {
        std::mt19937_64 setup(19331);
        key = samples(valid,setup);
        old.resize(valid);
    }
    double prover_ms = 0, verifier_ms = 0, final_ms = 0;
    uint64_t payload = 0, final_bytes = 0, digest = 0;
    for (int fold = 0; fold < folds; ++fold) {
        std::mt19937_64 rng(seed+fold);
        auto fresh = samples(valid,rng);
        Point y;
        for (auto& x : y) x = sample(rng);
        Ring correction;
        Table wire;
        if (deferred) {
            auto lambda = sample(rng);
            auto z = samples(l.rounds,rng);
            auto rho = sample(rng);
            Proof p;
            prover_ms += timed([&] {
                p = prove(l,old,fresh,key,y,state.z,lambda,z);
                wire = {p.checksum,p.correction};
                for (const auto& r : p.rounds) {
                    wire.push_back(r.constant);
                    wire.push_back(r.quadratic);
                }
                wire.push_back(p.u);
                wire.push_back(p.v);
                for (size_t i = 0; i < valid; ++i) old[i] = old[i]+rho*fresh[i];
            });
            verifier_ms += timed([&] {
                Proof msg;
                msg.checksum = wire[0];
                msg.correction = wire[1];
                for (int j = 0; j < l.rounds; ++j) msg.rounds.push_back({wire[2+2*j],wire[3+2*j]});
                msg.u = wire[wire.size()-2];
                msg.v = wire.back();
                if (!verify(l,state,msg,y,lambda,z)) throw std::logic_error("sumcheck");
                state = {state.checksum+rho*msg.checksum,msg.u+rho*msg.v,z};
                correction = msg.correction;
            });
        } else {
            prover_ms += timed([&] { wire = fresh; });
            verifier_ms += timed([&] { correction = l.direct(wire,y); });
        }
        for (auto x : correction.v) digest = digest*1000003+x;
        payload += wire.size()*sizeof(Ring);
    }
    if (deferred) {
        final_ms = timed([&] {
            if (!open_final(l,state,key,old)) throw std::logic_error("final opening");
        });
        final_bytes = valid*sizeof(Ring);
    }
    rusage usage{};
    getrusage(RUSAGE_SELF,&usage);
#ifdef __APPLE__
    double rss = usage.ru_maxrss/1048576.;
#else
    double rss = usage.ru_maxrss/1024.;
#endif
    std::cout << mode << ',' << degree << ',' << folds << ',' << seed << ',' << valid << ','
              << l.dense << ',' << prover_ms << ',' << verifier_ms << ',' << final_ms << ','
              << payload << ',' << final_bytes << ',' << rss << ',' << digest << '\n';
}
