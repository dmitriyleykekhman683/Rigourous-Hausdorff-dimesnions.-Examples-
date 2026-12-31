#pragma once
#include "ball.hpp"
#include <array>
#include <stdexcept>

namespace rb {

// A[k](t) = W(t) Q(t)^k.  a[k][n] encloses [t^n] A[k].
// norm[k] bounds the l1 norm of coefficients of orders 0..M.
// tail[k] bounds the l1 norm of all orders > M on the unit disk.
template<int K, int M>
struct EdgeSeries {
    std::array<std::array<B, M+1>, K+1> a{};
    std::array<double, K+1> norm{}, tail{};
    double qnorm = 0;
};

// u = r_i/(z_i-c), q0 = (g-z_j)/r_j, slope = g/r_j,
// b = (2|g|)^(-s/2). Here g is the signed square root for this edge.
// W(t) = b (1+ut)^(-s/4)
// Q(t) = q0 + slope ((1+ut)^(1/2)-1).
template<int K, int M>
EdgeSeries<K,M> make_edge(B u, B q0, B slope, B b, B s) {
    static_assert(K >= 0 && M >= 1, "invalid Taylor orders");
    const double eta = mag(u);
    if (!(eta < 1 && s.m.imag()==0 && dn(s.m.real()-s.r) >= 0 && add_up(s.m.real(),s.r) <= 4))
        throw std::domain_error("make_edge requires |u| < 1 and 0 <= s <= 4");
    auto out = EdgeSeries<K,M>{};
    std::array<B,M+1> q{};
    std::array<double,M+1> qabs{};
    q[0] = q0;
    out.a[0][0] = b;
    B qc = slope;
    B bc = b;
    const B half(0.5), gamma=B(-0.25)*s;
    for (int n = 1; n <= M; ++n) {
        B prev(double(n-1)), divisor(static_cast<double>(n));
        qc = (qc * u) * ((half-prev)/divisor);
        bc = (bc * u) * ((gamma-prev)/divisor);
        q[n] = qc;
        out.a[0][n] = bc;
    }
    // Consecutive binomial coefficient moduli beyond order M decrease
    // by at least the factor eta, since both exponents lie in [-1,1].
    const double tailfactor = div_up(eta,dn(1.0-eta));
    const double qtail = mul_up(mag(q[M]),tailfactor);
    out.qnorm = qtail;
    out.tail[0] = mul_up(mag(out.a[0][M]),tailfactor);
    for (int n = 0; n <= M; ++n) {
        qabs[n] = mag(q[n]);
        out.qnorm = add_up(out.qnorm,qabs[n]);
        out.norm[0] = add_up(out.norm[0],mag(out.a[0][n]));
    }

    for (int k = 1; k <= K; ++k) {
        const auto &prev = out.a[k-1];
        auto &dest = out.a[k];
        // Contributions involving an infinite tail of at least one factor.
        double remainder = add_up(mul_up(out.tail[k-1],out.qnorm),
                                  mul_up(out.norm[k-1],qtail));
        for (int i = 0; i <= M; ++i) {
            for (int j = 0; j <= M-i; ++j)
                dest[i+j] = dest[i+j] + prev[i]*q[j];
            // Discarded terms in the product of the two finite truncations.
            double discarded_q = 0;
            for (int j = M-i+1; j <= M; ++j)
                discarded_q = add_up(discarded_q,qabs[j]);
            remainder = add_up(remainder,mul_up(mag(prev[i]),discarded_q));
        }
        for (int n = 0; n <= M; ++n)
            out.norm[k] = add_up(out.norm[k],mag(dest[n]));
        out.tail[k] = remainder;
    }
    return out;
}
}
