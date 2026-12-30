"""minimap2 2.30's tie number, rewritten from map.c:246-248, khash.h and hit.c:40-64. No minimap2 code is called."""
M32, M64 = 0xffffffff, 0xffffffffffffffff
def x31(s):
    h = 0
    for c in s.encode(): h = ((h << 5) - h + c) & M32
    return h
def wang(k):
    k = (k + ~(k << 15)) & M32; k ^= k >> 10; k = (k + (k << 3)) & M32; k ^= k >> 6
    k = (k + ~(k << 11)) & M32; return k ^ k >> 16
def hash64(k):
    k = (~k + (k << 21)) & M64; k ^= k >> 24; k = (k + (k << 3) + (k << 8)) & M64; k ^= k >> 14
    k = (k + (k << 2) + (k << 4)) & M64; k ^= k >> 28; return (k + (k << 31)) & M64
def read_number(name, length, seed=11, use_name=True):
    return wang((x31(name) if use_name else 0) ^ (wang(length) + wang(seed)) & M32)
def tie_number(x, y, cnt, readnum):          # x, y = first anchor of the chain, cnt = its number of anchors
    return (hash64(((hash64(x) + hash64(y)) & M64) ^ readnum) & M32) ^ cnt
