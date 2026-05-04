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

q = p*p
b = (4, 4)
for i in range(100):
    x = (i, 0)
    z = ( (x[0]**3 + b[0]) % p, (b[1]) % p )
    if fp2_pow(z, (q-1)//2) == (1, 0):
        root = fp2_pow(z, (q+1)//4)
        print("x:", hex(x[0]), hex(x[1]))
        print("y:", hex(root[0]), hex(root[1]))
        break
