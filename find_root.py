r = 0x73eda753299d7d483339d80809a1d80553bda402fffe5bfeffffffff00000001
g = 7
root = pow(g, (r-1) >> 32, r)
print(hex(root))
