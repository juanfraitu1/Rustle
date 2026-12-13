#!/usr/bin/env python3
"""The C helpers of this folder as Python functions (ctypes), built on first use: no compiled program to prepare.

    import cnative
    cnative.sw_scores([(a, b), ...])            -> [score, ...]   Smith-Waterman scores (swscore.c), pairs in parallel
    cnative.score_file(PAIRS.tsv, SCORES.tsv)   the file form the benchmarks use (id <TAB> a <TAB> b -> id <TAB> score)
    cnative.py --selftest

Why C and not the Rust `seqtools swscore`: the same loop is 1.7 x slower there (register 2361), and the pairs are
independent, so the library runs them on all cores (OpenMP; OMP_NUM_THREADS limits it). The shared library is kept in
$XDG_CACHE_HOME/rustle_cnative (default ~/.cache), named after the source file's size and time, so an edited swscore.c is
built again. Needs gcc on PATH."""
import ctypes, os, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__))
_LIB = None

def lib():
    global _LIB
    if _LIB is None:
        src = os.path.join(HERE, 'swscore.c'); st = os.stat(src)
        d = os.path.join(os.environ.get('XDG_CACHE_HOME') or os.path.expanduser('~/.cache'), 'rustle_cnative'); os.makedirs(d, exist_ok=True)
        so = os.path.join(d, f'libswscore.{st.st_size}.{st.st_mtime_ns}.so')
        if not os.path.exists(so):
            tmp = f'{so}.{os.getpid()}.tmp'       # built beside itself, then renamed: two processes may build at once
            subprocess.run(['gcc', '-copies', '-fopenmp', '-shared', '-fPIC', '-o', tmp, src], check=True); os.replace(tmp, so)
        _LIB = ctypes.CDLL(so)
        _LIB.swscore_batch.argtypes = [ctypes.c_int, ctypes.POINTER(ctypes.c_char_p), ctypes.POINTER(ctypes.c_char_p), ctypes.POINTER(ctypes.c_int)]
        _LIB.swscore_batch.restype = None
    return _LIB

def sw_scores(pairs):
    """[(a, b), ...] (str or bytes, any case) -> [best local alignment score]: match +2, mismatch -3, a gap of length L costs 5 + 2 L"""
    enc = lambda x: x if isinstance(x, bytes) else x.encode()
    k = len(pairs); A = (ctypes.c_char_p * k)(*(enc(a) for a, _ in pairs)); B = (ctypes.c_char_p * k)(*(enc(b) for _, b in pairs)); out = (ctypes.c_int * k)()
    lib().swscore_batch(k, A, B, out)
    if -1 in out[:]: raise MemoryError('swscore_batch')
    return out[:]

def score_file(pairs, scores, program=None):
    """PAIRS.tsv -> SCORES.tsv as the program `swscore` writes it; `program` (a compiled swscore, when that file exists)
    is run as before, otherwise the library. Lines with an empty or missing field are skipped, as the program does."""
    if program and os.path.exists(program):
        with open(pairs) as fi, open(scores, 'w') as fo: subprocess.run([program], stdin=fi, stdout=fo, check=True)
        return
    rows = [f for f in ([x for x in l.rstrip('\r\n').split('\t') if x] for l in open(pairs, newline='\n')) if len(f) >= 3]
    sc = sw_scores([(f[1], f[2]) for f in rows])
    with open(scores, 'w') as fo: fo.writelines(f'{f[0]}\t{s}\n' for f, s in zip(rows, sc))

def selftest():
    assert sw_scores([('ACGTACGT', 'acgtacgt'), ('AAAACCCCGGGG', 'AAAAGGGG'), ('ACGTACGTACGTTTACGTACGTACGT', 'ACGTACGTACGTACGTACGTACGT'), ('ACGT', 'TTTT'), (b'AC', b'GG')]) == [16, 8, 39, 2, 0]
    assert sw_scores([]) == []
    import random, tempfile
    rnd = random.Random(1); d = tempfile.mkdtemp(); p = os.path.join(d, 'pairs.tsv')
    with open(p, 'w') as w:
        for i in range(300):
            a = ''.join(rnd.choice('ACGT') for _ in range(rnd.randrange(1, 400))); b = a[rnd.randrange(len(a)):] + ''.join(rnd.choice('acgt') for _ in range(rnd.randrange(1, 300)))
            w.write(f'p{i}\t{a}\t{b}\n' if i % 40 else f'p{i}\t\t{a}\t{b}\r\n')
        w.write('short\tACGT\n\n')
    exe = os.path.join(d, 'swscore'); subprocess.run(['gcc', '-copies', '-o', exe, os.path.join(HERE, 'swscore.c')], check=True)
    score_file(p, p + '.lib'); score_file(p, p + '.exe', exe)
    assert open(p + '.lib').read() == open(p + '.exe').read() and len(open(p + '.lib').readlines()) == 300      # the library and the program agree
    print('cnative selftest ok')

if __name__ == '__main__':
    selftest() if sys.argv[1:] == ['--selftest'] else sys.exit(__doc__)
