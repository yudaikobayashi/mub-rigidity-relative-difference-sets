# Numerical checks for the note (NumPy). Groups are products of cyclic groups; an RDS is a list of d elements.
#  1. kernel dimensions, frequency by frequency, of the linearised MUB conditions and 2-design conditions (Theorems 1 and 3)
#  2. the families of Theorem 4 (d = 3, 4, 5): all moments of bidegree (2,2) for random parameters, and distance from the MUB condition
import itertools
import numpy as np
rng = np.random.default_rng(1)
def rds(d):
    if d in (3, 5, 7, 11, 13): return (d, d), [(h, h*h % d) for h in range(d)]
    if d == 2: return (4,), [(0,), (1,)]
    if d == 9:   # F_9 = F_3[i], x -> x^2
        return (3,)*4, [(a, b, (a*a-b*b) % 3, 2*a*b % 3) for a in range(3) for b in range(3)]
    if d in (4, 8):   # search in Z_4^b relative to 2 Z_4^b; start with 0
        b = {4: 2, 8: 3}[d]; G = (4,)*b; res = list(itertools.product((0, 1), repeat=b)); D = []; used = set()
        def rec(i):
            if i == d: return True
            for lift in itertools.product((0, 2), repeat=b):
                g = tuple((u+v) % 4 for u, v in zip(res[i], lift))
                if i == 0 and any(g): continue
                new = [tuple((u-v) % 4 for u, v in zip(p, q)) for h in D for p, q in ((g, h), (h, g))]
                if len(set(new)) < len(new) or used & set(new): continue
                D.append(g); used.update(new)
                if rec(i+1): return True
                D.pop(); used.difference_update(new)
            return False
        assert rec(0); return G, D
def kernels(d):
    G, D = rds(d); els = list(itertools.product(*map(range, G)))
    add = lambda x, y: tuple((a+b) % n for a, b, n in zip(x, y, G)); sub = lambda x, y: tuple((a-b) % n for a, b, n in zip(x, y, G))
    F = {}
    for k in range(d):
        for a in range(d):
            v = np.zeros(d); v[k] += 1; v[a] -= 1
            if k == a: F[els[0]] = np.zeros(d); continue
            assert sub(D[k], D[a]) not in F; F[sub(D[k], D[a])] = v
    assert len(F) == d*(d-1) + 1
    zero = np.zeros(d); mub = des = 0
    for x in els[1:]:
        A = np.array([F.get(z, zero) - F.get(add(z, x), zero) for z in els]); mub += d - 1 - np.linalg.matrix_rank(A)
        B = np.array([F[z] - F[add(z, x)] for z in F if add(z, x) in F]); des += d - 1 - np.linalg.matrix_rank(B)
    return mub, des
for d in (2, 3, 4, 5, 7, 8, 9, 11, 13):
    m, t = kernels(d); print(f'd={d}: non-trivial kernel dimension, MUB conditions {m}, 2-design conditions {t}', flush=True)
def test(d):
    G, D = rds(d); els = list(itertools.product(*map(range, G))); D = [np.array(g) for g in D]; n = np.array(G)
    chars = np.array(els)/n
    x = (D[0]-D[1]) % n; idx = lambda z: next(((k, l) for k in range(d) for l in range(d) if k != l and not ((D[k]-D[l]-z) % n).any()), None)
    R = np.exp(2j*np.pi*np.array([chars @ g for g in D])); r = {3: 3, 4: 4, 5: 5}[d]
    j = np.rint(chars @ x * r).astype(int) % r; w = np.zeros((d, d*d))
    if d == 3: w[2] = rng.uniform(0, 6, 3)[j]
    if d == 4: b = rng.uniform(0, 6); e = np.array([b, -b, -b, b]); w[2] = e[j]; w[3] = -e[j]
    if d == 5:
        b = rng.uniform(0, 6, 5); k, l = idx(2*x); w[0] = w[1] = b[j]; w[k] = w[l] = -b[j]
    Z = R*np.exp(1j*w); mom = 0
    for a, b_, c, e in itertools.product(range(d), repeat=4):
        mom = max(mom, abs((Z[a]*Z[b_]*(Z[c]*Z[e]).conj()).mean() - (sorted((a, b_)) == sorted((c, e)))))
    P = abs(Z.conj().T @ Z)**2; off = P[~np.eye(d*d, dtype=bool)]
    print(f'd={d}: family, max moment error {mom:.1e}; squared inner products off by up to {np.minimum(off, abs(off-d)).max():.2f} from the MUB values 0, {d}')
for d in (3, 4, 5): test(d)
