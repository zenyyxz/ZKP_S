#include "pairing.hpp"

namespace zkp {

// BLS12-381 parameter x = -0xd201000000010000
// We use the absolute value for the loop: 0xd201000000010000
const BigInt BLS_X_ABS("0xd201000000010000");

// Line function evaluation at P for doubling T
// Returns {line_eval, 2T}
struct LineDouble {
    Fp12 l;
    G2 next_T;
};

LineDouble double_and_line(const G2& T, const G1& P) {
    Fp2 X = T.x, Y = T.y, Z = T.z;
    Fp ax, ay; P.to_affine(ax, ay);

    Fp2 x2 = X * X;
    Fp2 y2 = Y * Y;
    Fp2 z2 = Z * Z;
    Fp2 y4 = y2 * y2;
    
    Fp2 tmp = X + y2;
    Fp2 s = (tmp * tmp - x2 - y4) * Fp(BigInt(2));
    Fp2 m = x2 * Fp(BigInt(3));
    Fp2 x3 = m * m - s * Fp(BigInt(2));
    Fp2 z3 = (Y + Z) * (Y + Z) - y2 - z2;
    Fp2 y3 = m * (s - x3) - y4 * Fp(BigInt(8));
    
    Fp2 l_00 = z3 * z2 * Fp2(ay);
    Fp2 l_01 = (Fp2(BigInt(0)) - m * z2) * Fp2(ax);
    Fp2 l_11 = m * X - y2 * Fp(BigInt(2));

    G2 next_T;
    next_T.x = x3; next_T.y = y3; next_T.z = z3; next_T.is_infinity = false;

    // l = l_11 + l_01 * v + l_00 * vw
    Fp12 l{Fp6(l_11, l_01, Fp2()), Fp6(Fp2(), l_00, Fp2())};
    return {l, next_T};
}

// Miller loop for BLS12-381
struct LineAdd {
    Fp12 l;
    G2 next_T;
};

LineAdd add_and_line(const G2& T, const G2& Q, const G1& P) {
    Fp ax, ay; P.to_affine(ax, ay);
    Fp2 qx, qy; Q.to_affine(qx, qy);

    Fp2 X1 = T.x, Y1 = T.y, Z1 = T.z;
    Fp2 X2 = qx, Y2 = qy;

    Fp2 z1_2 = Z1 * Z1;
    Fp2 u2 = X2 * z1_2;
    Fp2 s2 = Y2 * z1_2 * Z1;
    
    Fp2 h = u2 - X1;
    Fp2 r = s2 - Y1;
    
    Fp2 h2 = h * h;
    Fp2 h3 = h2 * h;
    Fp2 x3 = r * r - h3 - X1 * h2 * Fp(BigInt(2));
    Fp2 z3 = Z1 * h;
    Fp2 y3 = r * (X1 * h2 - x3) - Y1 * h3;

    Fp2 l_00 = z3 * Fp2(ay);
    Fp2 l_01 = (Fp2(BigInt(0)) - r) * Fp2(ax);
    Fp2 l_11 = r * qx - qy * z3;

    G2 next_T;
    next_T.x = x3; next_T.y = y3; next_T.z = z3; next_T.is_infinity = false;
    
    // l = l_11 + l_01 * v + l_00 * vw
    Fp12 l{Fp6(l_11, l_01, Fp2()), Fp6(Fp2(), l_00, Fp2())};
    return {l, next_T};
}

Fp12 Pairing::miller_loop(const G1& P, const G2& Q) {
    if (P.is_infinity || Q.is_infinity) return Fp12(Fp6(Fp2(Fp(BigInt(1)))));

    Fp ax, ay; P.to_affine(ax, ay);
    Fp2 qx, qy; Q.to_affine(qx, qy);

    Fp12 f(Fp6(Fp2(Fp(BigInt(1)))));
    G2 T = Q;

    // basic miller loop
    for (int i = 62; i >= 0; --i) {
        f = f * f;
        // Line function for doubling T = (x, y)
        // l(P) = (y - yT) - lambda(x - xT) where lambda = 3xT^2 / 2yT
        Fp2 tx, ty; T.to_affine(tx, ty);
        Fp2 lambda = (tx * tx * Fp(BigInt(3))) * (ty * Fp(BigInt(2))).inverse();
        Fp2 c = ty - lambda * tx;
        
        // Eval at P = (ax, ay)
        // l(P) = ay - lambda*ax - c
        Fp2 l_val = Fp2(ay) - lambda * Fp2(ax) - c;
        f = f * Fp12(Fp6(l_val));
        
        T = T.double_point();
        
        if ((BLS_X_ABS.words[i / 64] >> (i % 64)) & 1) {
            Fp2 tx2, ty2; T.to_affine(tx2, ty2);
            Fp2 lambda_a = (qy - ty2) * (qx - tx2).inverse();
            Fp2 c_a = ty2 - lambda_a * tx2;
            Fp2 l_val_a = Fp2(ay) - lambda_a * Fp2(ax) - c_a;
            f = f * Fp12(Fp6(l_val_a));
            T = T + Q;
        }
    }
    return f;
}

Fp12 Pairing::final_exponentiation(const Fp12& f) {
    // Easy part: f^(p^6 - 1) * f^(p^2 + 1)
    Fp12 f1 = f.inverse();
    Fp12 f2 = f.conjugate(); // f^p^6
    Fp12 r = f2 * f1;
    r = r.frobenius_map(2) * r;

    // Hard part for BLS12-381
    // Using the decomposition from "Faster Pairing-Based Cryptography"
    auto exp_by_x = [](const Fp12& f) {
        // x is negative, so f^x = (f^|x|)^-1
        Fp12 res = f.pow(BLS_X_ABS);
        return res.inverse();
    };

    Fp12 y0 = r.frobenius_map(1) * r.frobenius_map(2) * r.frobenius_map(3);
    Fp12 y1 = r.conjugate();
    Fp12 y2 = r.frobenius_map(2);
    Fp12 y3 = r.frobenius_map(1);
    Fp12 y4 = exp_by_x(r);
    Fp12 y5 = exp_by_x(y4);
    Fp12 y6 = exp_by_x(y5);

    Fp12 t0 = y6 * y4 * y5;
    t0 = t0.pow(BigInt(2)) * y0 * y1;
    Fp12 t1 = t0 * y2 * y3 * y5;
    t1 = t1.pow(BigInt(2)) * t0 * r;

    return t1;
}

Fp12 Pairing::ate_pairing(const G1& P, const G2& Q) {
    return final_exponentiation(miller_loop(P, Q));
}

} // namespace zkp
