import sys, collections
def load(p):
    for l in open(p):
        f = l.rstrip('\n').split('\t')
        if f[0] != 'read': yield f
def band(x): return 'unmapped' if x == 'unmapped' else 'none' if x == 'NA' else '<0' if int(x) < 0 else '0' if x == '0' else '1-3' if int(x) < 4 else '4-10' if int(x) < 11 else '11-50' if int(x) < 51 else '>50'
B = ['<0', '0', '1-3', '4-10', '11-50', '>50', 'none', 'unmapped']
def table(p):
    D = collections.defaultdict(lambda: [0] * 12)
    for q, s, lead, right, tied, intied, eq, m, mr, rep in load(p):
        right, m, mr = int(right), int(m), int(mr); c = D[s, band(lead)]
        c[0] += 1; c[1] += right; c[2] += int(intied); c[3] += int(eq); c[4] += int(rep); c[5] += 1 / (int(tied) + 1)
        for k in (1, 2, 3):
            if m >= k: c[4 + 2 * k] += (not right) and mr; c[5 + 2 * k] += right and not mr
    return D
if __name__ == '__main__':
    for p in sys.argv[1:]:
        D = table(p); print('##', p)
        for s in 'ABH':
            nt = [sum(D[s, b][i] for b in B if b not in ('0', 'unmapped')) for i in range(12)]; t = D[s, '0']
            print(f"{s} not tied {nt[0]} right {nt[1]/nt[0]:.4f} fix/break m1 {nt[6]}/{nt[7]} m2 {nt[8]}/{nt[9]} m3 {nt[10]}/{nt[11]} | tied {t[0]} right {t[1]/max(1,t[0]):.3f} chance {t[5]/max(1,t[0]):.3f} in tied {t[2]/max(1,t[0]):.3f} votes eq {t[3]/max(1,t[0]):.3f} fix/break {t[6]}/{t[7]} | unmapped {D[s,'unmapped'][0]}")
            print('   ' + ' '.join(f"{b}:{D[s,b][1]}/{D[s,b][0]}" for b in B[:7]))
