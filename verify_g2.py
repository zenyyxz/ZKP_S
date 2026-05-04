p = 0x1a0111ea397fe69a4b1ba7b6434bacd764774b84f38512bf6730d2a0f6b0f6241eabfffeb153ffffb9feffffffffaaab

def fp2_mul(a, b):
    return ((a[0]*b[0] - a[1]*b[1]) % p, (a[0]*b[1] + a[1]*b[0]) % p)

def fp2_add(a, b):
    return ((a[0] + b[0]) % p, (a[1] + b[1]) % p)

x = (0x024aa2b2f08f0a91260805272dc51051c6e47ad4fa403b02b4510b647ae3d1770bac0326a805bbefd48056c8c121bdb8,
     0x13e02b6052719f607dacd3a088274f65596bd0d09920b61ab5da61bbdc7f504933c87e38e945246520a0fd1ec8482a10)
y = (0x0ce5d52f53f02e1256360817d5e5c06637b5f41589bdc36c66e7309fe45975311b391c79528b14f33919c4d2d2919d6d,
     0x0606c4a02ea734cc32acd2b02bc28b99cb3e287e85a763af267492ab572e99ab3f37005017e66e7493da048f1f502c31)

y2 = fp2_mul(y, y)
x3 = fp2_mul(fp2_mul(x, x), x)

inv_1_i = ( (p+1)//2 % p, (p-1)//2 % p )
b = fp2_mul((4, 0), inv_1_i)

rhs = fp2_add(x3, b)
print("y^2 == x^3 + 4/(1+i)?", y2 == rhs)
