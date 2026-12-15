# -*- coding: utf-8 -*-
"""p6h_upper.py -- find a good B-cell policy (cutting-plane LP; float, NOT in the decision path) (P6H, S2b/S3b).

The policy found is rounded down to integers W (scale 10^6), checked feasible with Fractions, and stored in
p6h_upper.json; its exact value U(w) is certified separately by p6h_big_cert.py (two compiled implementations).
Adversary separation: (1) batch 1-flip local search on vertices; (2) full vertex enumeration (p6h_enum.A_min) when
the heuristic finds nothing; (3) exact edge scan (p6h_enum.run_A2) adds the fractional edge points as cuts.
Usage: python p6h_upper.py <mu> <B> <time_limit_s> [warm_json_key]
"""
import json, os, sys, time
from fractions import Fraction as Fr
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import p6h_enum as E

try:   # keep Windows from idling to sleep while this job runs (ES_CONTINUOUS | ES_SYSTEM_REQUIRED)
    import ctypes
    ctypes.windll.kernel32.SetThreadExecutionState(0x80000000 | 0x00000001)
except Exception:
    pass

OUT = os.path.join(HERE, "p6h_upper.json")
SC = 10 ** 6


def free_gb():
    import psutil
    return psutil.virtual_memory().available / 2 ** 30


def wait_ram(log, need=6.0):
    while free_gb() < need:
        log("pause: free RAM %.1f GB < %.1f" % (free_gb(), need)); time.sleep(30)


class LP:
    def __init__(self, B, mu):
        self.B = B; self.mu = mu; self.u = float(mu) / B; self.beta = 1 / (1 + float(mu))
        self.pairs = [(b, b2) for b in range(B) for b2 in range(b + 1, B)]
        self.pb = np.array([x[0] for x in self.pairs]); self.pb2 = np.array([x[1] for x in self.pairs])
        self.nw = len(self.pairs); self.nv = self.nw + B + 1
        self.cuts = []                       # list of s vectors (float, exact rationals not needed here)
        self.keys = set()

    def add(self, s):
        key = tuple(np.round(s, 9))
        if key in self.keys:
            return False
        self.keys.add(key); self.cuts.append(np.array(s, float)); return True

    def solve(self):
        from scipy.optimize import linprog
        from scipy.sparse import coo_matrix
        B, nw, nv, u = self.B, self.nw, self.nv, self.u
        R, C, V, rhs = [], [], [], []
        r = 0
        for i, (b, b2) in enumerate(self.pairs):           # w <= f_b
            R += [r, r]; C += [i, nw + b]; V += [1.0, -1.0]; rhs.append(0.0); r += 1
        for b in range(B):                                   # u W_b <= f_b
            ii = np.nonzero(self.pb == b)[0]
            R += [r] * (len(ii) + 1); C += list(ii) + [nw + b]; V += [u] * len(ii) + [-1.0]; rhs.append(0.0); r += 1
        R += [r] * B; C += list(range(nw, nw + B)); V += [1.0] * B; rhs.append(1.0); r += 1
        S = np.array(self.cuts)
        c = 1 - u * S.sum(1)
        coef = u * S[:, self.pb] * (S[:, self.pb2] - c[:, None])     # P = c + coef.w ; t >= beta - P
        rr, cc = np.nonzero(coef)
        R += list(rr + r); C += list(cc); V += list(-coef[rr, cc])
        R += list(np.arange(len(S)) + r); C += [nv - 1] * len(S); V += [-1.0] * len(S)
        rhs += list(-(self.beta - c))
        A = coo_matrix((V, (R, C)), shape=(r + len(S), nv)).tocsr()
        obj = np.zeros(nv); obj[-1] = 1
        res = linprog(obj, A_ub=A, b_ub=np.array(rhs), bounds=[(0, None)] * (nv - 1) + [(None, None)],
                      method="highs-ipm" if nw > 600 else "highs")
        w = np.zeros((B, B)); w[self.pb, self.pb2] = res.x[:nw]
        return res.fun, w


def to_int(w, mu):
    B = w.shape[0]; u = Fr(mu) / B
    Wi = np.triu(np.floor(np.maximum(w, 0) * SC + 1e-7).astype(np.int64), 1)
    while True:
        F = sum(max(Fr(int(Wi[b].max()), SC), u * Fr(int(Wi[b].sum()), SC)) for b in range(B))
        if F <= 1:
            return Wi, F
        Wi = (Wi * 999995) // 1000000


def Pbatch(w, u, S):
    Ws = w + w.T; Wrow = w.sum(1)
    k = S.sum(1); deg = S @ Ws; Q = 0.5 * (S * deg).sum(1); L = S @ Wrow; c = 1 - u * k
    return c + u * (Q - c * L)


def local_search(w, u, S, K, rounds=300):
    Ws = w + w.T; Wrow = w.sum(1)
    S = S.copy(); M, B = S.shape
    for _ in range(rounds):
        k = S.sum(1); deg = S @ Ws; Q = 0.5 * (S * deg).sum(1); L = S @ Wrow
        c = 1 - u * k; P = c + u * (Q - c * L)
        sg = 1 - 2 * S; k2 = k[:, None] + sg; c2 = 1 - u * k2
        P2 = c2 + u * (Q[:, None] + sg * deg - c2 * (L[:, None] + sg * Wrow[None, :]))
        P2[k2 > K + 1e-9] = np.inf
        j = P2.argmin(1); v = P2[np.arange(M), j]
        imp = v < P - 1e-13
        if not imp.any():
            break
        rI = np.nonzero(imp)[0]; S[rI, j[rI]] = 1 - S[rI, j[rI]]
    return S, Pbatch(w, u, S)


def row_argmins(Wi, q, lo, rows):
    """exact (int64 numpy) argmin over the low half for the given high rows."""
    B = Wi.shape[0]
    Ws = Wi + Wi.T; Wrow = Wi.sum(1)
    tl = np.arange(1 << lo, dtype=np.int64)
    bl = ((tl[:, None] >> np.arange(lo)) & 1).astype(np.int64)
    Qlo = ((bl @ np.triu(Wi[:lo, :lo])) * bl).sum(1); Llo = bl @ Wrow[:lo]; klo = bl.sum(1)
    out = []
    for Th in rows:
        bh = np.array([(int(Th) >> a) & 1 for a in range(B - lo)], dtype=np.int64)
        khi = bh.sum(); Lhi = bh @ Wrow[lo:]; Qhi = bh @ np.triu(Wi[lo:, lo:]) @ bh
        cr = bl @ (Ws[:lo, lo:] @ bh)
        k = klo + khi
        P = q * SC * (q - k) + q * (Qlo + Qhi + cr) - (q - k) * (Llo + Lhi)
        P[k > q] = 2 ** 62
        t = int(np.argmin(P))
        out.append(((int(Th) << lo) | t, int(P[t])))
    return out


def main():
    mu = Fr(sys.argv[1]); B = int(sys.argv[2]); tlim = float(sys.argv[3])
    u = mu / B; assert u.numerator == 1; q = u.denominator
    beta = 1 / (1 + mu); K = int(q)            # feasible vertices: k <= q
    log = lambda s: print(time.strftime("%H:%M:%S"), s, flush=True)
    lp = LP(B, mu); uf = float(u)
    rng = np.random.default_rng(B)
    # initial cuts: intervals and complements of intervals, singletons
    for i in range(B + 1):
        for j in range(i + 1, B + 1):
            s = np.zeros(B); s[i:j] = 1
            if s.sum() <= K:
                lp.add(s)
            s2 = 1 - s
            if 0 < s2.sum() <= K:
                lp.add(s2)
    lo = min(16, B // 2)
    t0 = time.time(); best = None; it = 0; hist = []
    while True:
        it += 1
        t, w = lp.solve()
        Wi, F = to_int(w, mu); wr = Wi / SC
        S = np.array(lp.cuts[-3000:]); S = (S > 0.5).astype(float)
        Pc = Pbatch(wr, uf, S); tight = np.argsort(Pc)[:300]
        starts = [S[tight]]
        for nf in (1, 2, 3):
            X = S[tight].copy()
            for r in range(len(X)):
                jj = rng.choice(B, nf, replace=False); X[r, jj] = 1 - X[r, jj]
            starts.append(X)
        st = np.vstack(starts); st = st[st.sum(1) <= K]
        S1, P1 = local_search(wr, uf, st, K)
        viol = np.nonzero(float(beta) - P1 > t + 1e-7)[0]
        nadd = 0
        for r in viol[np.argsort(P1[viol])][:200]:
            nadd += lp.add(S1[r])
        el = time.time() - t0
        if nadd and el < tlim:
            if it % 5 == 0:
                log("B=%d it=%d cuts=%d LP=%.7f heur max=%.7f (+%d)  %.0fs" % (B, it, len(lp.cuts), t, float(beta) - P1.min(), nadd, el))
            continue
        # full vertex enumeration + exact edges
        wait_ram(log)
        t1 = time.time()
        vmin, rowmin, edges, nnear, nmin, amax = E.run_A2(Wi, q, SC)
        scale = q * q * SC
        Vex = beta - Fr(vmin, scale)
        bestE = min([Fr(0)] + [Fr(n, 4 * int(Wi[j].sum())) for j, (n, T) in enumerate(edges) if n < 0])
        Uex = beta - (vmin + bestE) / scale
        log("B=%d it=%d cuts=%d LP=%.7f  FULL: V=%.7f U=%.7f near=%d (%.0fs; total %.0fs)" % (
            B, it, len(lp.cuts), t, float(Vex), float(Uex), nnear, time.time() - t1, time.time() - t0))
        hist.append({"it": it, "LP": t, "V": float(Vex), "U": float(Uex)})
        if best is None or Uex < best[0]:
            best = (Uex, Vex, Wi.copy(), F, t)
            json_save(B, mu, best, hist, time.time() - t0)
        nadd = 0
        rows = np.argsort(rowmin)[:300]
        for T, P in row_argmins(Wi, q, lo, rows):
            if float(beta) - P / scale > t + 1e-7:
                nadd += lp.add(np.array([(T >> b) & 1 for b in range(B)], float))
        for j, (n, T0) in enumerate(edges):
            if n < 0:
                a = int(Wi[j].sum()); P0 = None
                s = np.array([(T0 >> b) & 1 for b in range(B)], float)
                # theta = dm/(2a); recompute dm in float from the exact integers
                Ws = Wi + Wi.T; k = s.sum()
                th = None
                # value - vmin = n/(4a) and value = P0 - dm^2/(4a): solve via exact table values
                P0 = int(round(float(q * SC * (q - k) + q * (s @ np.triu(Wi) @ s) - (q - k) * (s @ Wi.sum(1)))))
                dm2 = 4 * a * (P0 - vmin) - n
                dm = float(np.sqrt(max(dm2, 0)))
                s[j] = min(1.0, max(0.0, dm / (2 * a)))
                nadd += lp.add(s)
        if float(Uex) - t < 2e-6 or nadd == 0 or time.time() - t0 > tlim:
            break
    log("BEST B=%d: U=%.7f V=%.7f (LP %.7f)" % (B, float(best[0]), float(best[1]), best[4]))


def json_save(B, mu, best, hist, secs):
    Uex, Vex, Wi, F, t = best
    data = json.load(open(OUT)) if os.path.exists(OUT) else {}
    data["B%d_mu%s" % (B, str(mu).replace("/", "_"))] = {
        "B": B, "mu": str(mu), "beta": str(1 / (1 + mu)), "scale": SC, "U_exact_A_only": str(Uex), "U": float(Uex),
        "V": float(Vex), "LP_value_at_best": t, "sum_f": str(F), "history": hist, "secs": round(secs, 1),
        "W_int_upper_rowmajor": [int(Wi[b, b2]) for b in range(B) for b2 in range(b + 1, B)],
        "note": "policy search (float LP); U here from implementation A only -- certified by p6h_big_cert.py"}
    json.dump(data, open(OUT, "w"), indent=1)


if __name__ == "__main__":
    main()
