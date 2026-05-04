p = 0x1a0111ea397fe69a4b1ba7b6434bacd764774b84f38512bf6730d2a0f6b0f6241eabfffeb153ffffb9feffffffffaaab

def fp2_mul(a, b):
    return ((a[0]*b[0] - a[1]*b[1]) % p, (a[0]*b[1] + a[1]*b[0]) % p)

def fp2_pow(a, n):
    res = (1, 0)
    base = a
    while n > 0:
        if n % 2 == 1:
            res = fp2_mul(res, base)
        base = fp2_mul(base, base)
        n //= 2
    return res

xi = (1, 1)

def to_fp2_init(v):
    return f"Fp2(Fp(BigInt(\"{hex(v[0])}\")), Fp(BigInt(\"{hex(v[1])}\")))"

# Fp6 coeffs: g_{i,1} = xi^((p^i-1)/3), g_{i,2} = xi^(2*(p^i-1)/3)
for i in [1, 2, 3, 6]:
    g1 = fp2_pow(xi, (p**i - 1) // 3)
    g2 = fp2_mul(g1, g1)
    print(f"// i={i}")
    print(f"const Fp2 FP6_G{i}_1 = {to_fp2_init(g1)};")
    print(f"const Fp2 FP6_G{i}_2 = {to_fp2_init(g2)};")

# Fp12 coeffs: h_i = v^((p^i-1)/2) = xi^((p^i-1)/6)
for i in [1, 2, 3, 6]:
    h = fp2_pow(xi, (p**i - 1) // 6)
    print(f"const Fp2 FP12_H{i} = {to_fp2_init(h)};")

