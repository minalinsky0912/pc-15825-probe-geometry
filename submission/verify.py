"""Checks for the PC-15825 note. Needs Python 3 + numpy. Runtime well under a minute.
A: exact rational check of the weight identities (both branches of the proof)
B: exact check of the cyclic constructions (integer arithmetic) + floating-point gap from the definition
C: random ensembles N<d^2 (random rays and sampling weights): mu_S <= (d-1)/d^2 and the proof's test average
"""
import itertools, random
from fractions import Fraction as Fr
import numpy as np

def sgn(x): return (x > 0) - (x < 0)

def weights(r):
    """nonnegative weights c[i][j] (i!=j) on test operators |e_i><e_j|, from eigenvalues r of R; d>=3"""
    d = len(r); t = sum(r); lam = -(d-1)*t/(d*(d-2)); u = [x+lam for x in r]; s = [sgn(x) for x in u]
    if len(set(s)) > 1:
        return 'main', [[(1-s[i]*s[j])*((d-1)*abs(u[i])+abs(u[j])) if i != j else 0*t for j in range(d)] for i in range(d)]
    if s[0] < 0: r = [-x for x in r]; t = -t           # now t<=0 and exactly one r_i>=0
    k = max(range(d), key=lambda i: r[i]); assert t <= 0 and all(r[i] < 0 for i in range(d) if i != k)
    if r[k] == 0: return 'trivial', None               # all rays equal e_k, mu=0
    return 'row', [[(d-2)-2*(d-1)*r[j]/r[k] if (i == k and j != k) else 0*t for j in range(d)] for i in range(d)]

def test_avg(c, p):
    d = len(p); return sum(c[i][j]*p[j]*(1-p[i]) for i in range(d) for j in range(d) if i != j)/sum(map(sum, c))

def partA(n=6000):
    rng = random.Random(0); cnt = {}
    for _ in range(n):
        d = rng.randint(3, 7)
        p = [Fr(rng.randint(0, 9)) for _ in range(d)]
        if rng.random() < .4: p[0] += 60               # concentrated: reaches the 'row' branch
        if sum(p) == 0: continue
        p = [x/sum(p) for x in p]
        r = [Fr(rng.randint(-9, 9)) for _ in range(d)]; k = max(range(d), key=lambda i: p[i])
        r[k] = -sum(r[i]*p[i] for i in range(d) if i != k)/p[k]
        if not any(r): continue
        b, c = weights(r); cnt[b] = cnt.get(b, 0)+1
        if b == 'trivial': continue
        assert all(x >= 0 for row in c for x in row)
        a = test_avg(c, p); T = Fr(d-1, d*d)
        assert a == T if b == 'main' else a <= T
    print('A exact identities OK, branches:', cnt)

def gap(psi, w=None):
    """mu_S from the definition: smallest eigenvalue of S^T(x)I - sum w|P>><<P| on traceless operators"""
    N, d = psi.shape; w = np.full(N, 1/N) if w is None else w
    v = np.einsum('ka,kb->kab', psi, psi.conj()).reshape(N, -1)            # row-major vec(P_k)
    S = np.einsum('k,ka,kb->ab', w, psi, psi.conj())
    Q = np.kron(np.eye(d), S.T) - np.einsum('k,ka,kb->ab', w, v, v.conj())
    I = np.eye(d).ravel()/np.sqrt(d); V = np.linalg.svd(I[None])[2][1:].conj().T
    return np.linalg.eigvalsh(V.conj().T@Q@V)[0]

def partB():
    for d, N, D in [(3, 8, (0,1,3)), (4, 14, (0,1,4,6)), (4, 15, (0,1,3,7)), (5, 23, (0,1,3,8,14)), (5, 24, (0,1,3,9,20)), (6, 35, (0,1,3,7,12,20))]:
        diff = [(a-b) % N for a in D for b in D if a != b]
        assert len(set(diff)) == d*(d-1) and 0 not in diff                   # exact Sidon property
        assert len({tuple((k*(a-D[0])) % N for a in D) for k in range(N)}) == N   # N distinct rays
        psi = np.exp(2j*np.pi*np.outer(np.arange(N), D)/N)/np.sqrt(d); m = gap(psi)
        assert abs(m-(d-1)/d**2) < 1e-12
        print(f'B d={d} N={N} D={D} mu={m:.12f} = (d-1)/d^2; ETF bound {(N-d)/(d*(N-1)):.6f}')

def partC(n=2500):
    rng = np.random.default_rng(7); cnt = {}; worst = -1
    for _ in range(n):
        d = int(rng.integers(3, 6)); N = d*d-1 if rng.random() < .6 else int(rng.integers(d+1, d*d-1))
        y = rng.normal(size=(N, d))+1j*rng.normal(size=(N, d)); mode = rng.integers(3)
        if mode == 1: y = y*.15; y[:, 0] += 1
        if mode == 2: y = np.exp(1j*np.angle(y))+.05*y
        y /= np.linalg.norm(y, axis=1)[:, None]; w = rng.dirichlet(np.ones(N)*rng.choice([.5, 3, 100]))
        P = np.einsum('ka,kb->kab', y, y.conj()); h = []
        for a in range(d):
            for b in range(a, d):
                E = np.zeros((d, d), complex); E[a, b] = 1; h.append(E+E.T)
                if a != b: h.append(1j*(E-E.T))
        h = np.array(h); M = np.einsum('kab,hba->kh', P, h).real; x = np.linalg.svd(M)[2][-1]
        r, U = np.linalg.eigh(np.tensordot(x, h, 1)); assert abs(M@x).max() < 1e-9
        b, c = weights([float(z) for z in r]); cnt[b] = cnt.get(b, 0)+1; c = np.array(c, float)
        # test average computed directly from the operators A=|e_i><e_j|
        num = 0.
        for i, j in itertools.permutations(range(d), 2):
            if c[i, j]:
                A = np.outer(U[:, i], U[:, j].conj()); Ay = y@A.T
                num += c[i, j]*(w@(np.sum(abs(Ay)**2, 1)-abs(np.sum(y.conj()*Ay, 1))**2))
        avg = num/c.sum(); T = (d-1)/d**2; m = gap(y, w)
        assert (abs(avg-T) < 1e-7 if b == 'main' else avg <= T+1e-9) and m <= avg+1e-9
        worst = max(worst, m/T)
    print('C random ensembles OK, branches:', cnt, 'largest mu/bound', round(worst, 4))

if __name__ == '__main__': partA(); partB(); partC(); print('ALL CHECKS PASSED')
