#pragma once
#include <array>
#include <cstdint>

constexpr uint32_t modulus = 998244353;
struct Ring {
    std::array<uint32_t, 64> v{};
    explicit Ring(uint32_t x = 0) { v.fill(x); }
    bool operator==(const Ring&) const = default;
};
static_assert(sizeof(Ring) == 256);
inline Ring operator+(Ring a, const Ring& b) {
    for (int i = 0; i < 64; ++i) {
        auto s = a.v[i] + b.v[i];
        a.v[i] = s >= modulus ? s - modulus : s;
    }
    return a;
}
inline Ring operator-(Ring a, const Ring& b) {
    for (int i = 0; i < 64; ++i) {
        auto d = a.v[i] + modulus - b.v[i];
        a.v[i] = d >= modulus ? d - modulus : d;
    }
    return a;
}
inline Ring operator*(Ring a, const Ring& b) {
    for (int i = 0; i < 64; ++i)
        a.v[i] = uint64_t(a.v[i]) * b.v[i] % modulus;
    return a;
}
