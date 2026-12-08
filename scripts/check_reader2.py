# -*- coding: utf-8 -*-
"""
Second, independent check of the statements of the paper (Theorems 1 to 4, Proposition 5): every formula and inequality is recomputed from the statements, 4 December 2026.

Written independently of check_all_v2.py.  Pure Python, one process, exact
rational arithmetic (fractions.Fraction) wherever the statement is rational.

Run:   python -X utf8 -B check_reader2.py
Output is printed and also saved to check_reader2_output.txt next to this file.
"""
import sys, os, time, math, random, itertools, ctypes
from fractions import Fraction as F
from collections import deque

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = open(os.path.join(HERE, "check_reader2_output.txt"), "w", encoding="utf-8")


def say(*a):
    s = " ".join(str(x) for x in a)
    print(s)
    OUT.write(s + "\n")
    OUT.flush()


# ----------------------------------------------------------------------------------------
# priority
# ----------------------------------------------------------------------------------------
def set_below_normal():
    if os.name != "nt":
        return None
    k = ctypes.windll.kernel32
    k.GetCurrentProcess.restype = ctypes.c_void_p
    k.SetPriorityClass.argtypes = [ctypes.c_void_p, ctypes.c_uint32]
    k.SetPriorityClass.restype = ctypes.c_int
    k.GetPriorityClass.argtypes = [ctypes.c_void_p]
    k.GetPriorityClass.restype = ctypes.c_uint32
    h = k.GetCurrentProcess()
    k.SetPriorityClass(h, 0x4000)            # BELOW_NORMAL_PRIORITY_CLASS
    return k.GetPriorityClass(h)


# ----------------------------------------------------------------------------------------
# bookkeeping
# ----------------------------------------------------------------------------------------
CNT = {}
FAIL = []
SEC = "?"


def section(name):
    global SEC
    SEC = name
    CNT.setdefault(name, 0)
    say("")
    say("=== " + name)


def chk(cond, label):
    CNT[SEC] = CNT.get(SEC, 0) + 1
    if not cond:
        FAIL.append((SEC, label))
        if len(FAIL) <= 40:
            say("  FAIL:", SEC, "|", label)
    return cond


ONE = F(1)
HALF = F(1, 2)
INF = "inf"


def le_ext(a, b):          # a <= b on the extended half line
    if b == INF:
        return True
    if a == INF:
        return False
    return a <= b


# ----------------------------------------------------------------------------------------
# the quantities of Section 1, typed in from the text
# ----------------------------------------------------------------------------------------
def Nf(a, x, dl):
    return ((1 - dl) * a + dl * x) / ((1 - dl) * (1 - dl + dl * x))


def N2(a, x, dl):
    return 1 / (1 - dl) - (1 - a) / (1 - dl * (1 - x))


def Bf(t, Lr, LP, dl):
    return Nf(min(Lr * t, ONE), min(LP * t / 2, ONE), dl)


def Gam(t, Lr, LP, dl):
    return min(1 / (1 - dl), Lr * t / (1 - dl) + dl * LP * t / (2 * (1 - dl) ** 2))


def rho_r(t, Lr, LP, dl):
    return min(HALF, Lr * t) / (1 - dl)


def rho_P(t, Lr, LP, dl):
    e = min(LP * t, ONE)
    return dl * e / (2 * (1 - dl) * (1 - dl + dl * e))


def rho_J(t, Lr, LP, dl):
    u = min(Lr * t, HALF)
    e = min(LP * t, ONE)
    return ((1 - dl) * u + dl * e / 2) / ((1 - dl) * (1 - dl + dl * e))


def cval(dl):
    return 1 / (2 * (1 - dl))


# ----------------------------------------------------------------------------------------
# exact linear algebra and Markov chains
# ----------------------------------------------------------------------------------------
def solve(A, b):
    n = len(A)
    M = [list(A[i]) + [b[i]] for i in range(n)]
    for col in range(n):
        piv = None
        for r in range(col, n):
            if M[r][col] != 0:
                piv = r
                break
        if piv is None:
            raise ZeroDivisionError("singular")
        M[col], M[piv] = M[piv], M[col]
        pv = M[col][col]
        M[col] = [v / pv for v in M[col]]
        for r in range(n):
            if r != col and M[r][col] != 0:
                f = M[r][col]
                M[r] = [vr - f * vc for vr, vc in zip(M[r], M[col])]
    return [M[i][n] for i in range(n)]


def values(env, pi, dl):
    """env = (r, P), r[s][a], P[s][a][t]; pi[s][a]. Exact value vector."""
    r, P = env
    S = len(r)
    A = len(r[0])
    rp = [sum(pi[s][a] * r[s][a] for a in range(A)) for s in range(S)]
    Pp = [[sum(pi[s][a] * P[s][a][t] for a in range(A)) for t in range(S)] for s in range(S)]
    Mx = [[(1 if s == t else 0) - dl * Pp[s][t] for t in range(S)] for s in range(S)]
    return solve(Mx, rp), rp, Pp


def env_dist(e1, e2):
    r1, P1 = e1
    r2, P2 = e2
    S = len(r1)
    A = len(r1[0])
    dr = max(abs(r1[s][a] - r2[s][a]) for s in range(S) for a in range(A))
    dp = max(sum(abs(P1[s][a][t] - P2[s][a][t]) for t in range(S)) for s in range(S) for a in range(A))
    return dr, dp


def env_ok(e):
    r, P = e
    for s in range(len(r)):
        for a in range(len(r[0])):
            if not (0 <= r[s][a] <= 1):
                return False
            if any(v < 0 for v in P[s][a]) or sum(P[s][a]) != 1:
                return False
    return True


def rnd_simplex(rng, n, sparse=False, den=12):
    while True:
        w = [rng.randint(0, den) for _ in range(n)]
        if sparse:
            keep = rng.sample(range(n), rng.randint(1, n))
            w = [w[i] if i in keep else 0 for i in range(n)]
        if sum(w) > 0:
            tot = sum(w)
            return [F(v, tot) for v in w]


def rnd_policy(rng, S, A):
    return [rnd_simplex(rng, A, sparse=rng.random() < 0.4) for _ in range(S)]


def rnd_env(rng, S, A, extreme=False):
    if extreme:
        r = [[F(rng.choice([0, 4, rng.randint(0, 4)]), 4) for _ in range(A)] for _ in range(S)]
        P = []
        for s in range(S):
            row = []
            for a in range(A):
                if rng.random() < 0.6:
                    v = [F(0)] * S
                    v[rng.randrange(S)] = F(1)
                    row.append(v)
                else:
                    row.append(rnd_simplex(rng, S, sparse=True))
            P.append(row)
        return (r, P)
    r = [[F(rng.randint(0, 20), 20) for _ in range(A)] for _ in range(S)]
    P = [[rnd_simplex(rng, S, sparse=rng.random() < 0.3) for _ in range(A)] for _ in range(S)]
    return (r, P)


def mix_env(e1, e2, th):
    r1, P1 = e1
    r2, P2 = e2
    S = len(r1)
    A = len(r1[0])
    r = [[(1 - th) * r1[s][a] + th * r2[s][a] for a in range(A)] for s in range(S)]
    P = [[[(1 - th) * P1[s][a][t] + th * P2[s][a][t] for t in range(S)] for a in range(A)] for s in range(S)]
    return (r, P)


# ----------------------------------------------------------------------------------------
# finite metric spaces (all distances rational)
# ----------------------------------------------------------------------------------------
def metric_line(rng, m):
    pts = rng.sample(range(0, 61), m)
    return [[F(abs(pts[i] - pts[j]), 60) for j in range(m)] for i in range(m)], "line"


def metric_plane_l1(rng, m):
    cells = rng.sample([(i, j) for i in range(9) for j in range(9)], m)
    return [[F(abs(a[0] - b[0]) + abs(a[1] - b[1]), 8) for b in cells] for a in cells], "plane-l1"


def metric_plane_max(rng, m):
    cells = rng.sample([(i, j) for i in range(9) for j in range(9)], m)
    return [[F(max(abs(a[0] - b[0]), abs(a[1] - b[1])), 8) for b in cells] for a in cells], "plane-max"


def metric_random(rng, m):
    W = [[F(0)] * m for _ in range(m)]
    for i in range(m):
        for j in range(i + 1, m):
            W[i][j] = W[j][i] = F(rng.randint(2, 40), 40)
    for k in range(m):
        for i in range(m):
            for j in range(m):
                if W[i][k] + W[k][j] < W[i][j]:
                    W[i][j] = W[i][k] + W[k][j]
    return W, "random-shortest-path"


def metric_star(rng, m):
    w = [F(rng.randint(1, 20), 20) for _ in range(m)]
    return [[F(0) if i == j else w[i] + w[j] for j in range(m)] for i in range(m)], "star"


def metric_cube(rng, m):
    verts = rng.sample(list(itertools.product([0, 1], repeat=3)), min(m, 8))
    sc = F(rng.randint(1, 6), 6)
    return [[sc * sum(abs(x - y) for x, y in zip(a, b)) for b in verts] for a in verts], "hamming-cube"


def metric_discrete(rng, m):
    sc = F(rng.randint(1, 8), 8)
    return [[F(0) if i == j else sc for j in range(m)] for i in range(m)], "discrete"


METRICS = [metric_line, metric_plane_l1, metric_plane_max, metric_random, metric_star, metric_cube,
           metric_discrete]


def is_metric(dist):
    m = len(dist)
    for i in range(m):
        if dist[i][i] != 0:
            return False
        for j in range(m):
            if i != j and dist[i][j] <= 0:
                return False
            if dist[i][j] != dist[j][i]:
                return False
            for k in range(m):
                if dist[i][j] > dist[i][k] + dist[k][j]:
                    return False
    return True


def rnd_instance(rng, mk=None):
    """metric space, deployed set, target (not deployed)."""
    mk = mk or rng.choice(METRICS)
    m = rng.randint(3, 8)
    dist, name = mk(rng, m)
    m = len(dist)
    k = rng.randint(1, min(3, m - 1))
    idx = list(range(m))
    rng.shuffle(idx)
    dep = idx[:k]
    tgt = idx[k]
    return dist, name, dep, tgt


def family_lipschitz(envs, dist, Lr, LP):
    m = len(envs)
    for i in range(m):
        if not env_ok(envs[i]):
            return False
        for j in range(i + 1, m):
            dr, dp = env_dist(envs[i], envs[j])
            if dr > Lr * dist[i][j] or dp > LP * dist[i][j]:
                return False
    return True


# two-group chain of the proof of Theorem 3 (b)
def chain_env(S, A, grp, fA, fG, rA, rG, q, p):
    r = [[(rA if grp[s] == 0 else rG) for _ in range(A)] for s in range(S)]
    P = []
    for s in range(S):
        row = [F(0)] * S
        if grp[s] == 0:
            row[s] += 1 - q
            row[fG] += q
        else:
            row[s] += 1 - p
            row[fA] += p
        P.append([list(row) for _ in range(A)])
    return (r, P)


def rnd_groups(rng, S):
    while True:
        grp = [rng.randint(0, 1) for _ in range(S)]
        if 0 < sum(grp) < S:
            break
    fA = rng.choice([s for s in range(S) if grp[s] == 0])
    fG = rng.choice([s for s in range(S) if grp[s] == 1])
    return grp, fA, fG


def VA_VG(rA, rG, q, p, dl):       # the value formulas of the text
    den = (1 - dl) * (1 - dl + dl * (p + q))
    return (rA * (1 - dl + dl * p) + dl * q * rG) / den, (rG * (1 - dl + dl * q) + dl * p * rA) / den


DELTAS = [F(1, 1000), F(1, 10), F(1, 3), F(1, 2), F(2, 3), F(9, 10), F(19, 20), F(99, 100), F(999, 1000)]
CR = [F(0), F(1, 1000), F(1, 10), F(1, 3), F(49, 100), F(1, 2), F(3, 5), F(1), F(2)]          # L_r d
CP = [F(0), F(1, 1000), F(1, 5), F(9, 10), F(1), F(3, 2), F(2), F(3)]                         # L_P d


# ========================================================================================
def sec_A(rng):
    section("A. Section 1: N(a, x), facts N1, N2, N3, identities")
    for it in range(4000):
        dl = rng.choice(DELTAS) if it % 2 else F(rng.randint(1, 99), 100)
        a = F(rng.randint(0, 60), 30)            # in [0, 2]
        x = F(rng.randint(0, 60), 30)
        a2 = F(rng.randint(0, 60), 30)
        x2 = F(rng.randint(0, 60), 30)
        chk(Nf(a, x, dl) == N2(a, x, dl), "two forms of N agree")
        chk(Nf(a, x, dl) == a / (1 - dl + dl * x) + dl * x / ((1 - dl) * (1 - dl + dl * x)), "decomposition of N2")
        # N1 in a
        if a <= a2:
            chk(Nf(a, x, dl) <= Nf(a2, x, dl), "N1 monotone in a")
        # N1 in x for a <= 1
        if a <= 1 and x <= x2:
            chk(Nf(a, x, dl) <= Nf(a, x2, dl), "N1 monotone in x, a<=1")
        # for a > 1 it is strictly DEcreasing in x (documented restriction)
        if a > 1 and x < x2:
            chk(Nf(a, x, dl) > Nf(a, x2, dl), "N strictly decreasing in x when a>1")
        # N2 subadditive, all a, x >= 0
        chk(Nf(a + a2, x + x2, dl) <= Nf(a, x, dl) + Nf(a2, x2, dl), "N2 subadditive")
        # N3 second bound, all a, x >= 0
        chk(Nf(a, x, dl) <= a / (1 - dl) + dl * x / (1 - dl) ** 2, "N3 second bound")
        # N3 first bound: holds exactly when a <= 1
        chk((Nf(a, x, dl) <= 1 / (1 - dl)) == (a <= 1), "N3 first bound holds iff a<=1")
    # identities for rho_J
    for it in range(4000):
        dl = rng.choice(DELTAS)
        Lr = rng.choice([F(0), F(rng.randint(0, 40), 10)])
        LP = rng.choice([F(0), F(rng.randint(0, 40), 10)])
        t = F(rng.randint(0, 80), 40)
        rj = rho_J(t, Lr, LP, dl)
        chk(2 * rj == Nf(min(2 * Lr * t, ONE), min(2 * LP * t, 2 * ONE) / 2, dl), "2 rho_J = N(min{2Lr t,1}, min{2LP t,2}/2)")
        chk(2 * rj == Bf(t, 2 * Lr, 2 * LP, dl), "2 rho_J = B with doubled constants")
        u = min(Lr * t, HALF)
        chk(rj == rho_r(t, Lr, LP, dl) + (1 - 2 * u) * rho_P(t, Lr, LP, dl), "rho_J = rho_r + (1-2u) rho_P")
        chk(rj >= max(rho_r(t, Lr, LP, dl), rho_P(t, Lr, LP, dl)), "rho_J >= max")
        e = min(LP * t, ONE)
        chk(rj - rho_P(t, Lr, LP, dl) == u / (1 - dl + dl * e), "rho_J - rho_P")
        chk(rj <= cval(dl) and ((rj == cval(dl)) == (u == HALF)), "rho_J <= c, equality iff u = 1/2")
        chk(rho_P(t, Lr, LP, dl) <= dl / (2 * (1 - dl)) < cval(dl), "rho_P <= delta/(2(1-delta)) < c")
        chk(Bf(t, Lr, LP, dl) <= Gam(t, Lr, LP, dl), "B <= Gam")
        if LP * t <= 1 - dl:
            chk(rho_P(t, Lr, LP, dl) >= dl * LP * t / (2 * (1 + dl) * (1 - dl) ** 2), "Reading: rho_P lower bound")
        t2 = t + F(rng.randint(0, 40), 40)
        chk(rho_J(t, Lr, LP, dl) <= rho_J(t2, Lr, LP, dl), "rho_J nondecreasing")
        chk(Bf(t, Lr, LP, dl) <= Bf(t2, Lr, LP, dl), "B nondecreasing")
    say("  the first bound of (N3), N <= 1/(1-delta), FAILS for a > 1 (e.g. N(2,0) = 2/(1-delta)); the paper states this bound for a <= 1 only")


# ========================================================================================
def sec_B(rng):
    section("B. Theorem 3 (a): |V - V'| <= N(a, x); proof steps; attained")
    worst = F(0)
    for it in range(700):
        S = rng.randint(1, 5)
        A = rng.randint(1, 3)
        dl = rng.choice(DELTAS)
        mode = it % 4
        e1 = rnd_env(rng, S, A, extreme=(mode in (1, 3)))
        e2 = rnd_env(rng, S, A, extreme=(mode in (1, 3)))
        if mode >= 2:                                   # a close pair
            e2 = mix_env(e1, e2, F(rng.randint(1, 10), 40))
        pi = rnd_policy(rng, S, A)
        V1, r1, P1 = values(e1, pi, dl)
        V2, r2, P2 = values(e2, pi, dl)
        dr, dp = env_dist(e1, e2)
        a, x = dr, dp / 2
        chk(0 <= a <= 1 and 0 <= x <= 1, "a, x in range")
        bound = Nf(a, x, dl)
        chk(all(0 <= v <= 1 / (1 - dl) for v in V1 + V2), "values in [0, 1/(1-delta)]")
        for s in range(S):
            chk(abs(V1[s] - V2[s]) <= bound, "bound N(a,x) at state")
            chk(abs(r1[s] - r2[s]) <= a and sum(abs(P1[s][t] - P2[s][t]) for t in range(S)) <= 2 * x,
                "averaging over actions keeps the distances")
        if bound > 0:
            worst = max(worst, max(abs(V1[s] - V2[s]) for s in range(S)) / bound)
        # the steps of the proof, at the state of largest V - V'
        Dp = max(V1[s] - V2[s] for s in range(S))
        s0 = [s for s in range(S) if V1[s] - V2[s] == Dp][0]
        p, pp = P1[s0], P2[s0]
        mn = [min(u, v) for u, v in zip(p, pp)]
        kap = sum(abs(u - v) for u, v in zip(p, pp)) / 2
        chk(sum(mn) == 1 - kap and kap <= x, "common part has mass 1 - kap, kap <= x")
        lhs = sum(p[t] * V1[t] for t in range(S)) - sum(pp[t] * V2[t] for t in range(S))
        chk(lhs <= (1 - kap) * Dp + kap / (1 - dl), "split inequality")
        chk((1 - kap) * Dp + kap / (1 - dl) <= (1 - x) * Dp + x / (1 - dl), "raising kap to x")
        chk(Dp == r1[s0] - r2[s0] + dl * lhs, "Bellman difference at s0")
        chk(Dp * (1 - dl + dl * x) <= a + dl * x / (1 - dl), "final inequality")
    say("  largest ratio |V-V'| / N(a,x) over random pairs:", float(worst))
    # attained: the two-state example of the text, on a grid of (a, x, delta)
    for dl in DELTAS:
        for a in [F(0), F(1, 7), F(1, 2), F(1)]:
            for x in [F(0), F(1, 9), F(1, 2), F(1)]:
                eM = ([[F(1)], [F(0)]], [[[F(1), F(0)]], [[F(0), F(1)]]])            # state 0 = G, state 1 = Z
                eM2 = ([[1 - a], [F(0)]], [[[1 - x, x]], [[F(0), F(1)]]])
                pi = [[F(1)], [F(1)]]
                V1, _, _ = values(eM, pi, dl)
                V2, _, _ = values(eM2, pi, dl)
                dr, dp = env_dist(eM, eM2)
                chk(dr == a and dp == 2 * x, "tightness example: distances are exactly (a, 2x)")
                chk(V1[0] == 1 / (1 - dl) and V2[0] == (1 - a) / (1 - dl * (1 - x)), "tightness example values")
                chk(V1[0] - V2[0] == Nf(a, x, dl), "tightness example attains N(a,x)")
    # exhaustive small search: two states, one action, all pairs on a grid; the bound is never exceeded
    grid_r = [F(0), HALF, F(1)]
    grid_q = [F(0), F(1, 4), HALF, F(3, 4), F(1)]
    envs = [(rA, rG, q, p) for rA in grid_r for rG in grid_r for q in grid_q for p in grid_q]
    for dl in [F(1, 4), F(9, 10)]:
        vals = [VA_VG(*e, dl) for e in envs]
        best = F(0)
        nviol = 0
        for i in range(len(envs)):
            ei = envs[i]
            for j in range(i + 1, len(envs)):
                ej = envs[j]
                a = max(abs(ei[0] - ej[0]), abs(ei[1] - ej[1]))
                x = max(abs(ei[2] - ej[2]), abs(ei[3] - ej[3]))
                gap = max(abs(vals[i][0] - vals[j][0]), abs(vals[i][1] - vals[j][1]))
                bd = Nf(a, x, dl)
                if gap > bd:
                    nviol += 1
                if bd > 0 and gap / bd > best:
                    best = gap / bd
        CNT[SEC] += len(envs) * (len(envs) - 1) // 2
        chk(nviol == 0, "exhaustive grid: no violation of N")
        chk(best == 1, "exhaustive grid: the bound is reached (ratio exactly 1)")
        say("  exhaustive 2-state grid, delta =", dl, ": pairs", len(envs) * (len(envs) - 1) // 2,
            "violations", nviol, "largest ratio", best)
    # a search for a counterexample: hill climbing on pairs with three states (floating point)
    def fvalues(r, P, dl):
        n = len(r)
        Mx = [[(1.0 if i == j else 0.0) - dl * P[i][j] for j in range(n)] + [r[i]] for i in range(n)]
        for col in range(n):
            piv = max(range(col, n), key=lambda rr: abs(Mx[rr][col]))
            Mx[col], Mx[piv] = Mx[piv], Mx[col]
            pv = Mx[col][col]
            Mx[col] = [v / pv for v in Mx[col]]
            for rr in range(n):
                if rr != col:
                    f = Mx[rr][col]
                    Mx[rr] = [a_ - f * b_ for a_, b_ in zip(Mx[rr], Mx[col])]
        return [Mx[i][n] for i in range(n)]

    def fratio(pair, dl):
        (r1, P1), (r2, P2) = pair
        n = len(r1)
        a = max(abs(r1[i] - r2[i]) for i in range(n))
        x = max(sum(abs(P1[i][j] - P2[i][j]) for j in range(n)) for i in range(n)) / 2
        bd = ((1 - dl) * a + dl * x) / ((1 - dl) * (1 - dl + dl * x))
        if bd < 1e-9:
            return 0.0
        V1, V2 = fvalues(r1, P1, dl), fvalues(r2, P2, dl)
        return max(abs(u - v) for u, v in zip(V1, V2)) / bd

    def frow(n):
        w = [rng.random() ** 3 for _ in range(n)]
        t = sum(w)
        return [v / t for v in w]
    top = 0.0
    for rs in range(120):
        n = 3
        dl = rng.choice([0.2, 0.5, 0.9, 0.97])
        pair = [([rng.random() for _ in range(n)], [frow(n) for _ in range(n)]) for _ in range(2)]
        cur = fratio(pair, dl)
        for step in range(250):
            which = rng.randrange(2)
            r, P = pair[which]
            r2, P2 = list(r), [list(row) for row in P]
            i = rng.randrange(n)
            if rng.random() < 0.4:
                r2[i] = rng.choice([0.0, 1.0, rng.random()])
            else:
                tgt_row = rng.choice([frow(n), [1.0 if j == rng.randrange(n) else 0.0 for j in range(n)]])
                if abs(sum(tgt_row) - 1.0) > 1e-12:
                    tgt_row = frow(n)
                th = rng.random()
                P2[i] = [(1 - th) * u + th * v for u, v in zip(P2[i], tgt_row)]
            cand = list(pair)
            cand[which] = (r2, P2)
            val = fratio(cand, dl)
            if val >= cur:
                pair, cur = cand, val
        top = max(top, cur)
    chk(top <= 1 + 1e-9, "hill climbing: ratio never above 1")
    say("  hill climbing (120 starts, 3 states, floating point): largest ratio found", round(top, 6))
    # the value formulas of (b) against the linear solver
    for it in range(400):
        dl = rng.choice(DELTAS)
        rA, rG, q, p = [F(rng.randint(0, 12), 12) for _ in range(4)]
        e = chain_env(2, 1, [0, 1], 0, 1, rA, rG, q, p)
        V, _, _ = values(e, [[F(1)], [F(1)]], dl)
        chk((V[0], V[1]) == VA_VG(rA, rG, q, p, dl), "value formulas VA, VG")


# ========================================================================================
def b_maps(dist, dep, Lr, LP, u, q0):
    """the two maps of Theorem 3 (b) / Proposition 5 (e) at every point: (rA, rG, q, p), sign +1 and -1"""
    m = len(dist)
    out = {}
    for sg in (+1, -1):
        lst = []
        for i in range(m):
            t = min(dist[i][j] for j in dep)
            w = min(u, Lr * t)
            z = min(q0, LP * t / 2)
            lst.append((u + sg * w, (1 - u) + sg * w, q0 + sg * z, q0 - sg * z))
        out[sg] = lst
    return out


def sec_C(rng):
    section("C. Theorem 3 (b): the joint construction on metric spaces")
    used = {}
    regimes = set()
    n_inst = 0
    for it in range(900):
        dist, name, dep, tgt = rnd_instance(rng, METRICS[it % len(METRICS)])
        if it < 30:
            chk(is_metric(dist), "metric axioms")
        used[name] = used.get(name, 0) + 1
        m = len(dist)
        d = min(dist[tgt][j] for j in dep)
        chk(d > 0, "d > 0")
        dl = rng.choice(DELTAS)
        cr = rng.choice(CR)
        cp = rng.choice(CP)
        Lr, LP = cr / d, cp / d
        regimes.add((cr == 0, cr >= HALF, cp == 0, cp >= 1, cp >= 2, len(dep) == 1))
        u = min(Lr * d, HALF)
        e = min(LP * d, ONE)
        q0 = e / 2
        maps = b_maps(dist, dep, Lr, LP, u, q0)
        # eight functions in [0, 1]
        chk(all(0 <= v <= 1 for sg in maps for tup in maps[sg] for v in tup), "eight functions in [0,1]")
        chk(all(maps[sg][i][3] == e - maps[sg][i][2] for sg in maps for i in range(m)), "p = e - q")
        # agreement at deployed points
        chk(all(maps[+1][j] == maps[-1][j] == (u, 1 - u, q0, q0) for j in dep), "agreement at deployed points")
        # agreement nowhere else unless both constants vanish
        chk(maps[+1][tgt] == (2 * u, ONE, e, F(0)) and maps[-1][tgt] == (F(0), 1 - 2 * u, F(0), e), "the maps at lam*")
        # values: 2 to 5 states, random policy, 1 to 3 actions
        S = rng.randint(2, 5)
        A = rng.randint(1, 3)
        grp, fA, fG = rnd_groups(rng, S)
        fam = {sg: [chain_env(S, A, grp, fA, fG, *maps[sg][i]) for i in range(m)] for sg in maps}
        chk(family_lipschitz(fam[+1], dist, Lr, LP), "map + in E(L_r, L_P): all pairs, full kernel rows")
        chk(family_lipschitz(fam[-1], dist, Lr, LP), "map - in E(L_r, L_P): all pairs, full kernel rows")
        pi = rnd_policy(rng, S, A)
        Vp, _, _ = values(fam[+1][tgt], pi, dl)
        Vm, _, _ = values(fam[-1][tgt], pi, dl)
        gap = 2 * rho_J(d, Lr, LP, dl)
        chk(all(Vp[s] - Vm[s] == gap for s in range(S)), "V+ - V- = 2 rho_J(d) from every state")
        # values as printed in the proof
        VAp, VGp = VA_VG(*maps[+1][tgt], dl)
        VAm, VGm = VA_VG(*maps[-1][tgt], dl)
        chk(VGp == 1 / (1 - dl) and VAp == (2 * u * (1 - dl) + dl * e) / ((1 - dl) * (1 - dl + dl * e)), "map + values")
        chk(VAm == 0 and VGm == (1 - 2 * u) / (1 - dl + dl * e), "map - values")
        chk(all(Vp[s] == (VAp if grp[s] == 0 else VGp) for s in range(S)), "group values, map +")
        chk(all(Vm[s] == (VAm if grp[s] == 0 else VGm) for s in range(S)), "group values, map -")
        # deployed environments identical (so every data set has the same law)
        chk(all(fam[+1][j] == fam[-1][j] for j in dep), "identical deployed environments")
        n_inst += 1
    say("  instances:", n_inst, " metrics used:", used)
    say("  distinct regime patterns (Lr=0, Lr d>=1/2, LP=0, LP d>=1, LP d>=2, one deployment):", len(regimes))


# ========================================================================================
def rnd_class_family(rng, dist, S, A, Lr, LP):
    """a random map of the class on a finite metric space, by construction; checked afterwards"""
    m = len(dist)
    rr = [[None] * A for _ in range(S)]
    PP = [[None] * A for _ in range(S)]
    for s in range(S):
        for a in range(A):
            b = F(rng.randint(0, 20), 20)
            sg = rng.choice([-1, 1])
            kap = Lr * F(rng.randint(0, 4), 4)
            z = rng.randrange(m)
            rr[s][a] = [min(ONE, max(F(0), b + sg * kap * dist[i][z])) for i in range(m)]
            P0 = rnd_simplex(rng, S, sparse=rng.random() < 0.5)
            P1 = rnd_simplex(rng, S, sparse=rng.random() < 0.5)
            n1 = sum(abs(u - v) for u, v in zip(P0, P1))
            z2 = rng.randrange(m)
            if n1 == 0 or LP == 0:
                w = [F(0)] * m
            else:
                kp = LP / n1 * F(rng.randint(1, 4), 4)
                w = [min(ONE, kp * dist[i][z2]) for i in range(m)]
            PP[s][a] = [[(1 - w[i]) * P0[t] + w[i] * P1[t] for t in range(S)] for i in range(m)]
    envs = []
    for i in range(m):
        r = [[rr[s][a][i] for a in range(A)] for s in range(S)]
        P = [[PP[s][a][i] for a in range(A)] for s in range(S)]
        envs.append((r, P))
    return envs


def in_C(env, data, dj, Lr, LP):
    if not env_ok(env):
        return False
    for ej, d in zip(data, dj):
        dr, dp = env_dist(env, ej)
        if dr > Lr * d or dp > LP * d:
            return False
    return True


def sample_C(rng, truth, data, dj, Lr, LP, bias):
    """a member of C: rewards at an end of the admissible interval (or inside), kernel rows pushed
    from the true row towards a random row as far as the constraints allow (dyadic search)"""
    rT, PT = truth
    S = len(rT)
    A = len(rT[0])
    r = [[None] * A for _ in range(S)]
    P = [[None] * A for _ in range(S)]
    for s in range(S):
        for a in range(A):
            lo = max([F(0)] + [ej[0][s][a] - Lr * d for ej, d in zip(data, dj)])
            hi = min([ONE] + [ej[0][s][a] + Lr * d for ej, d in zip(data, dj)])
            assert lo <= rT[s][a] <= hi
            c = rng.random()
            if c < 0.45:
                r[s][a] = hi if bias > 0 else lo
            elif c < 0.7:
                r[s][a] = lo if bias > 0 else hi
            else:
                r[s][a] = lo + (hi - lo) * F(rng.randint(0, 8), 8)
            if rng.random() < 0.6:
                Q = [F(0)] * S
                Q[rng.randrange(S)] = F(1)
            else:
                Q = rnd_simplex(rng, S, sparse=True)
            base = PT[s][a]

            def feas(th):
                row = [(1 - th) * base[t] + th * Q[t] for t in range(S)]
                return all(sum(abs(row[t] - ej[1][s][a][t]) for t in range(S)) <= LP * d for ej, d in zip(data, dj))
            if feas(ONE):
                th = ONE
            else:
                lo_t, hi_t = F(0), ONE
                for _ in range(14):
                    mid = (lo_t + hi_t) / 2
                    if feas(mid):
                        lo_t = mid
                    else:
                        hi_t = mid
                th = lo_t
            P[s][a] = [(1 - th) * base[t] + th * Q[t] for t in range(S)]
    return (r, P)


def sec_D(rng):
    section("D. Theorem 3 (c): R_id = rho_J(d), upper side (random pairs compatible with random data)")
    worst = F(0)
    npairs = 0
    used = {}
    for it in range(450):
        dist, name, dep, tgt = rnd_instance(rng, METRICS[it % len(METRICS)])
        used[name] = used.get(name, 0) + 1
        m = len(dist)
        dj = [dist[tgt][j] for j in dep]
        d = min(dj)
        dl = rng.choice(DELTAS)
        Lr, LP = rng.choice(CR) / d, rng.choice(CP) / d
        S = rng.randint(2, 4)
        A = rng.randint(1, 2)
        if it % 3 == 0:
            # the data of (b): all deployed environments equal
            u = min(Lr * d, HALF)
            q0 = min(LP * d, ONE) / 2
            grp, fA, fG = rnd_groups(rng, S)
            mp = b_maps(dist, dep, Lr, LP, u, q0)
            fam = [chain_env(S, A, grp, fA, fG, *mp[+1][i]) for i in range(m)]
            fam_minus = [chain_env(S, A, grp, fA, fG, *mp[-1][i]) for i in range(m)]
        else:
            fam = rnd_class_family(rng, dist, S, A, Lr, LP)
            fam_minus = None
        chk(family_lipschitz(fam, dist, Lr, LP), "random family is in the class")
        data = [fam[j] for j in dep]
        truth = fam[tgt]
        chk(in_C(truth, data, dj, Lr, LP), "C contains M_lam*")
        members = [truth]
        if fam_minus is not None:
            members.append(fam_minus[tgt])
            chk(in_C(fam_minus[tgt], data, dj, Lr, LP), "C contains the other map of (b)")
        for b in (+1, -1, +1, -1, +1, -1):
            mem = sample_C(rng, truth, data, dj, Lr, LP, b)
            chk(in_C(mem, data, dj, Lr, LP), "sampled member is in C")
            members.append(mem)
        pi = rnd_policy(rng, S, A)
        Vs = [values(mem, pi, dl)[0] for mem in members]
        cap = 2 * rho_J(d, Lr, LP, dl)
        for i in range(len(members)):
            for j in range(i + 1, len(members)):
                dr, dp = env_dist(members[i], members[j])
                chk(dr <= min(2 * Lr * d, ONE) and dp <= min(2 * LP * d, 2 * ONE), "two members within twice the distances")
                g = max(abs(Vs[i][s] - Vs[j][s]) for s in range(S))
                chk(g <= cap, "values of two compatible environments within 2 rho_J(d)")
                npairs += 1
                if cap > 0:
                    worst = max(worst, g / cap)
        if fam_minus is not None:
            chk(all(abs(Vs[0][s] - Vs[1][s]) == cap for s in range(S)), "the pair of (b) is exactly 2 rho_J apart")
    say("  pairs of compatible environments:", npairs, " largest gap / (2 rho_J):", float(worst), " metrics:", used)

    section("D2. Theorem 3 (c): two states, one action: the identified set is a box; exact radius")
    # with two states every coordinate is a real Lipschitz function, so every member of the box extends
    # (checked in section J); the value is a Moebius function of each coordinate, so extremes are at vertices
    mus = [F(0), F(1, 3), F(1)]
    for it in range(500):
        dist, name, dep, tgt = rnd_instance(rng, METRICS[it % len(METRICS)])
        m = len(dist)
        dj = [dist[tgt][j] for j in dep]
        d = min(dj)
        dl = rng.choice(DELTAS)
        Lr, LP = rng.choice(CR) / d, rng.choice(CP) / d
        if it % 2 == 0:
            u = min(Lr * d, HALF)
            q0 = min(LP * d, ONE) / 2
            data = [(u, 1 - u, q0, q0) for _ in dep]
            bdata = True
        else:
            # data of a random two-state map of the class (each coordinate a clipped distance function)
            coords = []
            for c in range(4):
                Lc = Lr if c < 2 else LP / 2
                b = F(rng.randint(0, 12), 12)
                sg = rng.choice([-1, 1])
                kap = Lc * F(rng.randint(0, 4), 4)
                z = rng.randrange(m)
                coords.append([min(ONE, max(F(0), b + sg * kap * dist[i][z])) for i in range(m)])
            data = [tuple(coords[c][j] for c in range(4)) for j in dep]
            bdata = False
        box = []
        for c in range(4):
            Lc = Lr if c < 2 else LP / 2
            lo = max([F(0)] + [dt[c] - Lc * dd for dt, dd in zip(data, dj)])
            hi = min([ONE] + [dt[c] + Lc * dd for dt, dd in zip(data, dj)])
            chk(lo <= hi, "box non-empty")
            box.append((lo, hi))
        verts = [VA_VG(*v, dl) for v in itertools.product(*box)]
        inner = []
        for _ in range(6):
            pt = tuple(lo + (hi - lo) * F(rng.randint(0, 6), 6) for lo, hi in box)
            inner.append(VA_VG(*pt, dl))
        rj = rho_J(d, Lr, LP, dl)
        for mu in mus:
            vv = [mu * a + (1 - mu) * g for a, g in verts]
            ii = [mu * a + (1 - mu) * g for a, g in inner]
            lo_v, hi_v = min(vv), max(vv)
            chk(all(lo_v <= x <= hi_v for x in ii), "interior points inside the vertex range")
            rad = (hi_v - lo_v) / 2
            chk(rad <= rj, "radius of the identified set <= rho_J(d)")
            if bdata:
                chk(rad == rj, "radius = rho_J(d) for the data of (b)")
    # sup over data on a grid, one deployment at distance d: the largest radius is exactly rho_J
    for (dl, cr, cp) in [(F(9, 10), F(1, 4), F(1, 2)), (F(1, 2), F(0), F(1)), (F(9, 10), F(1, 8), F(2)),
                         (F(1, 3), F(1, 2), F(1, 4)), (F(19, 20), F(1, 4), F(0)), (F(9, 10), F(3, 8), F(3, 2))]:
        Lr, LP, d = cr, cp, ONE
        u = min(Lr * d, HALF)
        q0 = min(LP * d, ONE) / 2
        g4 = [F(i, 4) for i in range(5)]
        datas = set(itertools.product(g4, repeat=4))
        datas.add((u, 1 - u, q0, q0))
        best = F(0)
        arg = None
        for dt in datas:
            box = []
            for c in range(4):
                Lc = Lr if c < 2 else LP / 2
                box.append((max(F(0), dt[c] - Lc * d), min(ONE, dt[c] + Lc * d)))
            verts = [VA_VG(*v, dl) for v in itertools.product(*box)]
            for mu in mus:
                vv = [mu * a + (1 - mu) * g for a, g in verts]
                rad = (max(vv) - min(vv)) / 2
                if rad > best:
                    best, arg = rad, dt
        CNT[SEC] += len(datas) * len(mus)
        chk(best == rho_J(d, Lr, LP, dl), "sup over a grid of data of the radius = rho_J(d)")
        say("  delta", dl, "L_r d", cr, "L_P d", cp, ": largest radius over", len(datas), "data points =", best,
            "= rho_J:", best == rho_J(d, Lr, LP, dl))


# ========================================================================================
def sec_E(rng):
    section("E. Theorem 3 (c): plug-in error exactly B(d); the chain; the factor 2")
    for it in range(500):
        dist, name, dep, tgt = rnd_instance(rng, METRICS[it % len(METRICS)])
        m = len(dist)
        d = min(dist[tgt][j] for j in dep)
        jstar = rng.choice([j for j in dep if dist[tgt][j] == d])
        dl = rng.choice(DELTAS)
        Lr, LP = rng.choice(CR) / d, rng.choice(CP) / d
        a = min(Lr * d, ONE)
        x = min(LP * d / 2, ONE)
        pts = []
        for i in range(m):
            tn = dist[i][jstar]
            pts.append((a - min(a, Lr * tn), 1 - min(a, Lr * tn), x - min(x, LP * tn / 2), min(x, LP * tn / 2)))
        chk(all(0 <= v <= 1 for tup in pts for v in tup), "plug-in map in [0,1]")
        chk(pts[jstar] == (a, ONE, x, F(0)) and pts[tgt] == (F(0), 1 - a, F(0), x), "plug-in map at lam_j* and at lam*")
        S = rng.randint(2, 5)
        A = rng.randint(1, 3)
        grp, fA, fG = rnd_groups(rng, S)
        fam = [chain_env(S, A, grp, fA, fG, *pts[i]) for i in range(m)]
        chk(family_lipschitz(fam, dist, Lr, LP), "plug-in map is in the class")
        pi = rnd_policy(rng, S, A)
        Vn = values(fam[jstar], pi, dl)[0]
        Vt = values(fam[tgt], pi, dl)[0]
        chk(all(Vn[s] - Vt[s] == Bf(d, Lr, LP, dl) for s in range(S)), "plug-in is wrong by exactly B(d) from every state")
    # the chain, on a grid and at random
    maxratio = F(0)
    pts = [(dl, cr, cp) for dl in DELTAS for cr in CR + [F(3, 4), F(5)] for cp in CP + [F(1, 2), F(5, 2), F(10)]]
    for it in range(6000):
        pts.append((F(rng.randint(1, 199), 200), F(rng.randint(0, 300), 100), F(rng.randint(0, 500), 100)))
    for dl, cr, cp in pts:
        rj = rho_J(ONE, cr, cp, dl)
        b = Bf(ONE, cr, cp, dl)
        c = cval(dl)
        chk(rj <= min(c, b) <= b <= 2 * rj, "chain rho_J <= min{c,B} <= B <= 2 rho_J")
        if rj > 0:
            maxratio = max(maxratio, b / rj)
            if cr <= HALF and cp <= 1:
                e = cp
                chk(b / rj == (1 - dl + dl * e) / (1 - dl + dl * e / 2), "remark (ii): B/rho_J in the first range")
        else:
            chk(b == 0, "both zero in a fixed environment")
    say("  points of the chain:", len(pts), " largest B / rho_J:", maxratio)
    for dl in DELTAS:
        for cp in [F(2), F(3), F(100)]:
            b = Bf(ONE, F(0), cp, dl)
            rj = rho_J(ONE, F(0), cp, dl)
            chk(b == dl / (1 - dl) and rj == dl / (2 * (1 - dl)) and b == 2 * rj, "factor 2 reached: L_r=0, L_P d>=2")
            chk((b <= cval(dl)) == (dl <= HALF), "B <= c iff delta <= 1/2")
    # one state: R_id = rho_r(d): upper side from (a) with x = 0, lower side from the tent data
    for it in range(300):
        dl = rng.choice(DELTAS)
        Lr = rng.choice(CR)
        d = ONE
        chk(Nf(min(2 * Lr * d, ONE), F(0), dl) / 2 == rho_r(d, Lr, F(0), dl), "one state: N(min{2Lr d,1},0)/2 = rho_r")
    # one state, rewards that may depend on the action: the identified set is a sum of intervals, one per action
    for it in range(300):
        dist, name, dep, tgt = rnd_instance(rng, METRICS[it % len(METRICS)])
        m = len(dist)
        dj = [dist[tgt][j] for j in dep]
        d = min(dj)
        dl = rng.choice(DELTAS)
        Lr = rng.choice(CR) / d
        A = rng.randint(1, 3)
        pi = rnd_simplex(rng, A)
        rad = F(0)
        radh = F(0)
        for a in range(A):
            b = F(rng.randint(0, 12), 12)
            sg = rng.choice([-1, 1])
            z = rng.randrange(m)
            f = [min(ONE, max(F(0), b + sg * Lr * dist[i][z])) for i in range(m)]
            lo = max([F(0)] + [f[j] - Lr * dd for j, dd in zip(dep, dj)])
            hi = min([ONE] + [f[j] + Lr * dd for j, dd in zip(dep, dj)])
            rad += pi[a] * (hi - lo) / 2
            lo = max([F(0)] + [HALF - Lr * dd for dd in dj])
            hi = min([ONE] + [HALF + Lr * dd for dd in dj])
            radh += pi[a] * (hi - lo) / 2
        chk(rad / (1 - dl) <= rho_r(d, Lr, F(0), dl), "one state: radius <= rho_r(d), rewards depending on the action")
        chk(radh / (1 - dl) == rho_r(d, Lr, F(0), dl), "one state: radius = rho_r(d) for the data 1/2")
    # remark (iii) after Theorem 3: with one state and rewards that DEPEND on the action, the intersection of
    # the intervals U +- B(d_j) is valid but not sharp.  Example: L_r = 1, two deployments at distance 1/10
    # from the target and 2/10 from each other, rewards (1/2, 7/10) and (7/10, 1/2), target policy (1/2, 1/2).
    L = ONE
    r1, r2, dd = (F(1, 2), F(7, 10)), (F(7, 10), F(1, 2)), F(1, 10)
    chk(all(abs(x - y) <= L * 2 * dd for x, y in zip(r1, r2)), "remark (iii) example: data from the class")
    per_action = [(max(x - L * dd, y - L * dd, F(0)), min(x + L * dd, y + L * dd, ONE)) for x, y in zip(r1, r2)]
    sharp = (sum(lo for lo, hi in per_action) / 2, sum(hi for lo, hi in per_action) / 2)
    U1, U2 = sum(r1) / 2, sum(r2) / 2
    inter = (max(U1 - L * dd, U2 - L * dd), min(U1 + L * dd, U2 + L * dd))
    chk(sharp == (F(3, 5), F(3, 5)) and inter == (F(1, 2), F(7, 10)), "remark (iii) example: sharp set {3/5}, intersection [1/2, 7/10]")
    say("  remark (iii): one state, action-dependent rewards: sharp set (per unit of 1/(1-delta))", sharp,
        " intersection of U +- B:", inter)


# ========================================================================================
def binom_pmf(n, p):
    return [math.comb(n, k) * p ** k * (1 - p) ** (n - k) for k in range(n + 1)]


def compositions(n, k):
    if k == 1:
        yield (n,)
        return
    for i in range(n + 1):
        for rest in compositions(n - i, k - 1):
            yield (i,) + rest


def sec_F(rng):
    section("F. Theorem 4: the three lines; constants; concentration by enumeration; lower bound")
    for it in range(6000):
        dl = rng.choice(DELTAS) if it % 2 else F(rng.randint(1, 99), 100)
        Lrd = F(rng.randint(0, 150), 100)
        LPd = F(rng.randint(0, 300), 100)
        er = F(rng.randint(0, 150), 100)
        eP = F(rng.randint(0, 300), 100)
        l1 = Nf(min(Lrd + er, ONE), min((LPd + eP) / 2, ONE), dl)
        l2 = Bf(ONE, Lrd, LPd, dl) + Nf(min(er, ONE), min(eP / 2, ONE), dl)
        l3 = Gam(ONE, Lrd, LPd, dl) + (er + dl * eP / (2 * (1 - dl))) / (1 - dl)
        chk(l1 <= l2 <= l3, "three lines of the upper bound in order")
        # the inner steps of the proof
        a1, a2, x1, x2 = Lrd, er, LPd / 2, eP / 2
        a1p, a2p, x1p, x2p = min(a1, ONE), min(a2, ONE), min(x1, ONE), min(x2, ONE)
        chk(min(a1 + a2, ONE) <= a1p + a2p and min(x1 + x2, ONE) <= x1p + x2p, "caps")
        s1 = Nf(min(a1 + a2, ONE), min(x1 + x2, ONE), dl)
        s2 = Nf(min(a1 + a2, ONE), x1p + x2p, dl)
        s3 = Nf(a1p + a2p, x1p + x2p, dl)
        s4 = Nf(a1p, x1p, dl) + Nf(a2p, x2p, dl)
        chk(s1 <= s2 <= s3 <= s4, "N1 in x (a<=1), N1 in a, N2")
    # first line as a statement about environments: Mhat within (er, eP) of M_j within (Lr d, LP d) of M*
    for it in range(250):
        S = rng.randint(2, 4)
        A = rng.randint(1, 2)
        dl = rng.choice(DELTAS)
        e0 = rnd_env(rng, S, A, extreme=it % 2 == 0)
        e1 = mix_env(e0, rnd_env(rng, S, A, extreme=True), F(rng.randint(0, 8), 16))
        e2 = mix_env(e1, rnd_env(rng, S, A, extreme=True), F(rng.randint(0, 8), 16))
        a01, p01 = env_dist(e0, e1)
        a12, p12 = env_dist(e1, e2)
        pi = rnd_policy(rng, S, A)
        V0 = values(e0, pi, dl)[0]
        V2 = values(e2, pi, dl)[0]
        chk(max(abs(V0[s] - V2[s]) for s in range(S)) <= Nf(min(a01 + a12, ONE), min((p01 + p12) / 2, ONE), dl),
            "first line through the triangle inequality")
    # constants and union bound (floating point)
    for it in range(600):
        S = rng.randint(1, 12)
        A = rng.randint(1, 6)
        n = rng.randint(1, 5000)
        eta = rng.choice([0.5, 0.1, 0.05, 0.01, 1e-4])
        er = math.sqrt(math.log(4 * S * A / eta) / (2 * n))
        eP = math.sqrt(2 * (S * math.log(2) + math.log(2 * S * A / eta)) / n)
        hoef = S * A * 2 * math.exp(-2 * n * er * er)
        weis = S * A * (2 ** S - 2) * math.exp(-n * eP * eP / 2)
        chk(abs(hoef - eta / 2) <= 1e-9 * eta, "Hoeffding with union bound gives eta/2")
        chk(weis <= eta / 2 * (1 + 1e-9), "l1 inequality with union bound gives at most eta/2")
    # Hoeffding by exact enumeration (Bernoulli rewards)
    nh = 0
    for n in [1, 2, 3, 5, 8, 13, 21, 34]:
        for p in [0.0, 0.03, 0.2, 0.5, 0.77, 1.0]:
            pm = binom_pmf(n, p)
            for eps in [0.01, 0.05, 0.1, 0.2, 0.35, 0.5, 0.8]:
                tail = sum(pm[k] for k in range(n + 1) if abs(k / n - p) >= eps - 1e-15)
                chk(tail <= 2 * math.exp(-2 * n * eps * eps) + 1e-12, "Hoeffding, exact binomial tail")
                nh += 1
    # the l1 inequality as cited, by exact enumeration of the multinomial
    nw = 0
    for S in [2, 3, 4]:
        for n in ([1, 2, 4, 7, 12, 20] if S < 4 else [1, 2, 4, 7, 11]):
            for trial in range(4):
                p = [float(v) for v in rnd_simplex(rng, S, sparse=trial == 0)]
                comps = list(compositions(n, S))
                probs = []
                for cnt in comps:
                    coef = math.factorial(n)
                    pr = 1.0
                    for c, pp in zip(cnt, p):
                        coef //= math.factorial(c)
                        pr *= pp ** c
                    probs.append(coef * pr)
                l1s = [sum(abs(c / n - pp) for c, pp in zip(cnt, p)) for cnt in comps]
                for eps in [0.05, 0.2, 0.5, 0.8, 1.2, 1.7]:
                    tail = sum(pr for pr, l in zip(probs, l1s) if l >= eps - 1e-15)
                    chk(tail <= (2 ** S - 2) * math.exp(-n * eps * eps / 2) + 1e-12, "l1 deviation inequality, enumerated")
                    nw += 1
    say("  Hoeffding cases:", nh, " l1-deviation cases:", nw, "(enumeration; not a proof of the cited inequality)")
    # lower bound, second term: the sub-family and the count n |St| |Ac|
    for it in range(200):
        S = rng.randint(1, 4)
        A = rng.randint(1, 3)
        dl = rng.choice(DELTAS)
        mval = F(rng.randint(0, 10), 10)
        e = ([[mval] * A for _ in range(S)], [[rnd_simplex(rng, S) for _ in range(A)] for _ in range(S)])
        V = values(e, rnd_policy(rng, S, A), dl)[0]
        chk(all(v == mval / (1 - dl) for v in V), "common reward mean m: value m/(1-delta) whatever the kernel and policy")


# ========================================================================================
def mobius_root(g, lo, hi, eps):
    """g is a Moebius function (alpha s + beta)/(gamma s + 1) on [lo, hi]; return the s with g(s) = eps"""
    pts = [lo, (lo + hi) / 2, hi]
    Am = [[s, ONE, -g(s) * s] for s in pts]
    bv = [g(s) for s in pts]
    al, be, ga = solve(Am, bv)
    return (eps - be) / (al - eps * ga)


def sup_level(g, bps, eps):
    """sup{ s >= 0 : g(s) <= eps } for g continuous, nondecreasing, Moebius between the break points and
    constant after the last one. No use of the closed forms of the text."""
    bps = sorted(set(b for b in bps if b > 0))
    last = bps[-1] if bps else F(0)
    if g(last) <= eps:
        return INF
    prev = F(0)
    for b in bps:
        if g(b) > eps:
            return mobius_root(g, prev, b, eps)
        prev = b
    raise RuntimeError


def s_star_closed(eps, Lr, LP, dl):
    c = cval(dl)
    tau = 2 * eps * (1 - dl)
    if eps >= c or (Lr == 0 and (LP == 0 or tau >= dl)):
        return INF, "inf"
    if LP * (tau - dl) <= 2 * (1 - dl) * Lr:
        return tau * (1 - dl) / (2 * (1 - dl) * Lr + dl * (1 - tau) * LP), "first"
    return (tau - dl) / (2 * (1 - dl) * Lr), "second"


def s_plug_closed(eps, Lr, LP, dl):
    c = cval(dl)
    tau = 2 * eps * (1 - dl)
    if eps >= c or (Lr == 0 and (LP == 0 or tau >= 2 * dl)):
        return INF, "inf"
    if LP * (tau - 2 * dl) <= 4 * (1 - dl) * Lr:
        return tau * (1 - dl) / (2 * (1 - dl) * Lr + dl * (1 - tau / 2) * LP), "first"
    return (tau - 2 * dl) / (2 * (1 - dl) * Lr), "second"


def s_star_indep(eps, Lr, LP, dl):
    bps = ([1 / (2 * Lr)] if Lr > 0 else []) + ([1 / LP] if LP > 0 else [])
    return sup_level(lambda s: rho_J(s, Lr, LP, dl), bps, eps)


def s_plug_indep(eps, Lr, LP, dl):
    c = cval(dl)
    if eps >= c:
        return INF                       # min{c, B} <= c <= eps everywhere
    bps = ([1 / Lr] if Lr > 0 else []) + ([2 / LP] if LP > 0 else [])
    return sup_level(lambda s: Bf(s, Lr, LP, dl), bps, eps)   # for eps < c, min{c,B} <= eps iff B <= eps


def sec_G(rng):
    section("G. Proposition 5 (a), (b), (c): closed forms against an independent solution")
    cases = []
    Lrs = [F(0), F(1, 100), F(1, 10), F(1), F(7)]
    LPs = [F(0), F(1, 100), F(1, 2), F(1), F(5), F(40)]
    for dl in DELTAS:
        taus = {F(0), F(1, 1000), F(1, 20), dl / 2, dl, (1 + dl) / 2, F(99, 100), F(1), F(3, 2), dl + (1 - dl) / 1000}
        if 2 * dl < 1:
            taus |= {2 * dl, 2 * dl + (1 - 2 * dl) / 3, F(3, 2) * dl}
        for tau in sorted(taus):
            for Lr in Lrs:
                lps = set(LPs)
                if Lr > 0 and dl < tau < 1:
                    lps.add(2 * (1 - dl) * Lr / (tau - dl))            # boundary of the branch of (b), exactly
                    lps.add(2 * (1 - dl) * Lr / (tau - dl) * F(11, 10))
                if Lr > 0 and 2 * dl < tau < 1:
                    lps.add(4 * (1 - dl) * Lr / (tau - 2 * dl))        # boundary of the branch of (c), exactly
                    lps.add(4 * (1 - dl) * Lr / (tau - 2 * dl) * F(11, 10))
                for LP in sorted(lps):
                    cases.append((dl, tau, Lr, LP))
    for it in range(3000):
        dl = F(rng.randint(1, 99), 100)
        tau = F(rng.randint(0, 120), 100)
        cases.append((dl, tau, rng.choice([F(0), F(rng.randint(1, 300), 100)]), rng.choice([F(0), F(rng.randint(1, 900), 100)])))
    hit = {}
    hitp = {}
    for dl, tau, Lr, LP in cases:
        c = cval(dl)
        eps = tau * c
        chk(tau == 2 * eps * (1 - dl), "tau = 2 eps (1 - delta) = eps / c")
        sc, br = s_star_closed(eps, Lr, LP, dl)
        si = s_star_indep(eps, Lr, LP, dl)
        key = br
        if br == "inf":
            key = "inf: " + ("eps>=c" if eps >= c else ("L_r=L_P=0" if LP == 0 else ("L_r=0, tau=delta" if tau == dl else "L_r=0, tau>delta")))
        elif Lr > 0 and LP * (tau - dl) == 2 * (1 - dl) * Lr:
            key = "branch boundary (both formulas)"
            chk(sc == (tau - dl) / (2 * (1 - dl) * Lr), "(b): the two formulas agree on the boundary")
        hit[key] = hit.get(key, 0) + 1
        chk(sc == si, "(b): closed form of s* = independent solution  [%s; delta=%s tau=%s Lr=%s LP=%s]" % (br, dl, tau, Lr, LP))
        pc, brp = s_plug_closed(eps, Lr, LP, dl)
        pi_ = s_plug_indep(eps, Lr, LP, dl)
        keyp = brp
        if brp == "inf":
            keyp = "inf: " + ("eps>=c" if eps >= c else ("L_r=L_P=0" if LP == 0 else ("L_r=0, tau=2delta" if tau == 2 * dl else "L_r=0, tau>2delta")))
        elif Lr > 0 and LP * (tau - 2 * dl) == 4 * (1 - dl) * Lr:
            keyp = "branch boundary (both formulas)"
            chk(pc == (tau - 2 * dl) / (2 * (1 - dl) * Lr), "(c): the two formulas agree on the boundary")
        hitp[keyp] = hitp.get(keyp, 0) + 1
        chk(pc == pi_, "(c): closed form of s_plug = independent solution  [%s; delta=%s tau=%s Lr=%s LP=%s]" % (brp, dl, tau, Lr, LP))
        # (a) and (c): the level sets, by direct evaluation
        for s_val, g, lab in ((sc, lambda s: rho_J(s, Lr, LP, dl), "rho_J"), (pc, lambda s: min(c, Bf(s, Lr, LP, dl)), "min{c,B}")):
            if s_val == INF:
                big = max([F(1)] + [10 / L for L in (Lr, LP) if L > 0])
                chk(all(g(big * k) <= eps for k in (F(1, 7), 1, 1000)), lab + " <= eps everywhere when the step is infinite")
            else:
                chk(g(s_val) == eps, lab + "(s) = eps at the closed form")
                for fr in (F(0), F(1, 3), F(999, 1000), F(1)):
                    chk(g(s_val * fr) <= eps, lab + " <= eps on [0, s]")
                for fr in (F(1001, 1000), F(3, 2), F(10)):
                    pt = s_val * fr if s_val > 0 else F(1, 10 ** 6) * fr
                    chk(g(pt) > eps, lab + " > eps beyond s")
                if s_val == 0:
                    chk(eps == 0, "s = 0 only for eps = 0")
        # special cases
        if eps < c and LP == 0 and Lr > 0:
            chk(sc == eps * (1 - dl) / Lr, "reward channel alone")
            chk(pc == sc, "reward channel alone: plug-in step equals s*")
        if Lr == 0 and LP > 0 and tau < dl:
            chk(sc == 2 * eps * (1 - dl) ** 2 / (dl * LP * (1 - 2 * eps * (1 - dl))), "transition channel alone")
            chk(LP * sc == tau * (1 - dl) / (dl * (1 - tau)), "metric-free form L_P s*")
        # sandwich and ratio
        half, _ = s_star_closed(eps / 2, Lr, LP, dl)
        chk(le_ext(half, pc) and le_ext(pc, sc), "s*(eps/2) <= s_plug(eps) <= s*(eps)")
        if br == "first" and brp == "first" and pc > 0:
            ratio = sc / pc
            chk(1 <= ratio <= (1 - tau / 2) / (1 - tau), "ratio of the two first formulas")
            chk(ratio == (2 * (1 - dl) * Lr + dl * (1 - tau / 2) * LP) / (2 * (1 - dl) * Lr + dl * (1 - tau) * LP), "ratio formula")
    # sensitivity: the branch condition matters (the other formula is wrong off its branch)
    wrong1 = wrong2 = tot1 = tot2 = 0
    for dl, tau, Lr, LP in cases:
        eps = tau * cval(dl)
        sc, br = s_star_closed(eps, Lr, LP, dl)
        if br == "second":
            tot2 += 1
            if tau * (1 - dl) / (2 * (1 - dl) * Lr + dl * (1 - tau) * LP) != sc:
                wrong2 += 1
        if br == "first" and Lr > 0 and LP * (tau - dl) != 2 * (1 - dl) * Lr:
            tot1 += 1
            if (tau - dl) / (2 * (1 - dl) * Lr) != sc:
                wrong1 += 1
    chk(wrong1 == tot1 and wrong2 == tot2, "sensitivity: each formula is wrong off its own branch")
    say("  sensitivity: first formula used on the second branch differs in", wrong2, "of", tot2,
        "cases; second on the first branch in", wrong1, "of", tot1)
    say("  cases:", len(cases))
    say("  branches of s*    :", dict(sorted(hit.items())))
    say("  branches of s_plug:", dict(sorted(hitp.items())))
    # small tau
    for dl in DELTAS:
        for Lr, LP in [(F(1, 10), F(1, 2)), (F(0), F(1)), (F(3), F(0))]:
            eps = F(1, 10 ** 9)
            sc, _ = s_star_closed(eps, Lr, LP, dl)
            approx = eps * (1 - dl) ** 2 / ((1 - dl) * Lr + dl * LP / 2)
            chk(abs(sc / approx - 1) < F(1, 10 ** 4), "first-order form for small eps")


# ========================================================================================
def min_plan(m, start, target, cert):
    """brute force over all sequences: breadth-first search on sets of deployed points"""
    st = frozenset([start])
    seen = {st: 0}
    dq = deque([st])
    while dq:
        Sset = dq.popleft()
        n = seen[Sset]
        for lam in range(m):
            if lam in Sset:
                continue
            if cert(Sset, lam):
                if lam == target:
                    return n + 1
                S2 = Sset | {lam}
                if S2 not in seen:
                    seen[S2] = n + 1
                    dq.append(S2)
    return None


def ceil_frac(x):
    return -((-x.numerator) // x.denominator)


def sec_H(rng):
    section("H. Proposition 5 (d): number of steps, brute force on small spaces")
    n_eq = 0
    n_gen = 0
    for it in range(260):
        dl = rng.choice([F(1, 2), F(9, 10), F(19, 20)])
        Lr = rng.choice([F(0), F(1, 4), F(1)])
        LP = rng.choice([F(0), F(1, 2), F(2)])
        if Lr == 0 and LP == 0:
            LP = F(1)
        if it % 2 == 0:
            # a line, with the points of the text
            D = F(rng.randint(3, 12), 12)
            want = rng.randint(1, 5)
            # choose eps so that s* is near D / want
            starget = D / want * F(rng.randint(85, 115), 100)
            eps = rho_J(starget, Lr, LP, dl)
            sc, br = s_star_closed(eps, Lr, LP, dl)
            if sc == INF:
                continue
            Nc = ceil_frac(D / sc)
            if Nc > 6:
                continue
            pts = [D * F(i, Nc) for i in range(Nc + 1)]
            extra = [F(rng.randint(0, 24), 24) for _ in range(max(0, 7 - len(pts)))]
            allp = list(pts)
            for e in extra:
                if e not in allp:
                    allp.append(e)
            m = len(allp)
            dist = [[abs(a - b) for b in allp] for a in allp]
            start, target = 0, Nc
            cert = lambda Sset, lam: rho_J(min(dist[lam][j] for j in Sset), Lr, LP, dl) <= eps
            Nmin = min_plan(m, start, target, cert)
            chk(all(dist[i][i + 1] <= sc for i in range(Nc)), "equally spaced points are within s*")
            chk(Nmin == Nc, "line: fewest deployments = ceil(D/s*)")
            n_eq += 1
        else:
            dist, name, dep, tgt = rnd_instance(rng, METRICS[it % len(METRICS)])
            m = len(dist)
            start, target = dep[0], tgt
            D = dist[start][target]
            sizes = sorted(set(dist[i][j] for i in range(m) for j in range(m) if i != j))
            starget = rng.choice(sizes) * rng.choice([F(9, 10), F(1), F(11, 10)])
            eps = rho_J(starget, Lr, LP, dl)
            sc, br = s_star_closed(eps, Lr, LP, dl)
            cert = lambda Sset, lam: rho_J(min(dist[lam][j] for j in Sset), Lr, LP, dl) <= eps
            Nmin = min_plan(m, start, target, cert)
            if sc == INF:
                chk(Nmin == 1, "infinite step: one deployment")
                continue
            # (a): certifiable iff distance <= s*
            chk(all((rho_J(dist[i][j], Lr, LP, dl) <= eps) == (dist[i][j] <= sc) for i in range(m) for j in range(m) if i != j),
                "(a): certifiable iff distance <= s*")
            if Nmin is not None:
                chk(Nmin >= ceil_frac(D / sc), "every plan has N >= ceil(D/s*)")
                chk(D <= Nmin * sc, "chain: D <= N s*")
            n_gen += 1
    say("  line instances with equality:", n_eq, " general metric instances:", n_gen)

    section("H2. Proposition 5 (e): one constant environment; steps certified by the data")
    mus = [F(0), F(2, 5), F(1)]
    used = {}
    nbfs = [0, 0]
    for it in range(400):
        dist, name, dep, tgt = rnd_instance(rng, METRICS[it % len(METRICS)])
        used[name] = used.get(name, 0) + 1
        m = len(dist)
        dl = rng.choice(DELTAS)
        sizes = sorted(set(dist[i][j] for i in range(m) for j in range(m) if i != j))
        base = rng.choice(sizes)
        Lr, LP = rng.choice(CR) / base, rng.choice(CP) / base
        if Lr == 0 and LP == 0:
            Lr = 1 / (4 * base)
        # eps below c, so that s* is finite or the case is skipped
        eps = rho_J(base * F(rng.randint(2, 9), 10), Lr, LP, dl)
        sc, br = s_star_closed(eps, Lr, LP, dl)
        if sc == INF:
            continue
        d0 = sc * F(rng.randint(101, 160), 100)
        chk(rho_J(d0, Lr, LP, dl) > eps, "rho_J(d0) > eps for d0 > s*")
        u0 = min(Lr * d0, HALF)
        e0 = min(LP * d0, ONE)
        q0 = e0 / 2
        Sdep = dep
        mp = b_maps(dist, Sdep, Lr, LP, u0, q0)
        S = rng.randint(2, 4)
        A = rng.randint(1, 2)
        grp, fA, fG = rnd_groups(rng, S)
        fam = {sg: [chain_env(S, A, grp, fA, fG, *mp[sg][i]) for i in range(m)] for sg in mp}
        chk(family_lipschitz(fam[+1], dist, Lr, LP) and family_lipschitz(fam[-1], dist, Lr, LP), "(e): both maps in the class")
        E0 = chain_env(S, A, grp, fA, fG, u0, 1 - u0, q0, q0)
        chk(all(fam[sg][j] == E0 for sg in mp for j in Sdep), "(e): both maps equal E0 on S")
        pi = rnd_policy(rng, S, A)
        for i in range(m):
            if i in Sdep:
                continue
            t = min(dist[i][j] for j in Sdep)
            Vp = values(fam[+1][i], pi, dl)[0]
            Vm = values(fam[-1][i], pi, dl)[0]
            gaps = [Vp[s] - Vm[s] for s in range(S)]
            if t >= d0:
                chk(mp[+1][i] == (2 * u0, ONE, e0, F(0)) and mp[-1][i] == (F(0), 1 - 2 * u0, F(0), e0), "(e): the maps at t >= d0")
                chk(all(g == 2 * rho_J(d0, Lr, LP, dl) for g in gaps), "(e): gap 2 rho_J(d0) from every state")
                chk(all(g > 2 * eps for g in gaps), "(e): gap above 2 eps: not certified by the data")
            else:
                hg = (min(u0, Lr * t) + dl * min(q0, LP * t / 2) * (1 - 2 * u0) / (1 - dl + dl * e0)) / (1 - dl)
                chk(all(g == 2 * hg for g in gaps), "(e): the half-gap formula at t < d0")
                chk(hg <= rho_J(t, Lr, LP, dl), "(e): half-gap <= rho_J(t)")
        # the exact identified set under E0 with two states and one action (a box), and the count
        def half_len(t):
            box = [(max(F(0), v - Lc * t), min(ONE, v + Lc * t)) for v, Lc in
                   ((u0, Lr), (1 - u0, Lr), (q0, LP / 2), (q0, LP / 2))]
            verts = [VA_VG(*v, dl) for v in itertools.product(*box)]
            out = []
            for mu in mus:
                vv = [mu * a + (1 - mu) * g for a, g in verts]
                out.append((max(vv) - min(vv)) / 2)
            return out
        for i in range(m):
            for j in range(i + 1, m):
                t = dist[i][j]
                hl = half_len(t)
                chk(all(h <= rho_J(t, Lr, LP, dl) for h in hl), "(e): exact half-length <= rho_J(t)")
                if t >= d0:
                    chk(all(h > eps for h in hl), "(e): exact half-length > eps at distance >= d0, every initial distribution")
        if it % 4 == 0 and m <= 7:
            start, target = dep[0], tgt
            D = dist[start][target]
            cache = {}

            def cert(Sset, lam):
                t = min(dist[lam][j] for j in Sset)
                if t not in cache:
                    cache[t] = half_len(t)[1] <= eps
                return cache[t]
            Nmin = min_plan(m, start, target, cert)
            nbfs[0] += 1
            if Nmin is not None:
                nbfs[1] += 1
                chk(D < Nmin * d0, "(e): D < N d0 for every data-certified plan under E0")
                chk(Nmin >= (D / d0).numerator // (D / d0).denominator + 1, "(e): N >= floor(D/d0) + 1")
    say("  metrics used:", used, " brute-force searches under E0:", nbfs[0], "of which the target was reached:", nbfs[1])
    # the count: floor(D/d0) + 1 = ceil(D/s*) for d0 close to s*
    for it in range(3000):
        sc = F(rng.randint(1, 400), 400)
        D = sc * rng.randint(1, 9) if it % 3 == 0 else F(rng.randint(1, 400), 100)
        target = ceil_frac(D / sc)
        # every d0 in (s*, D/(target-1)] works (every d0 > s* when target = 1)
        if target == 1:
            d0 = sc * F(rng.randint(101, 5000), 100)
        else:
            hi = D / (target - 1)
            chk(hi > sc, "the interval (s*, D/(N-1)] is not empty")
            d0 = sc + (hi - sc) * F(rng.randint(1, 100), 100)
        fl = (D / d0).numerator // (D / d0).denominator
        chk(fl + 1 == target, "floor(D/d0) + 1 = ceil(D/s*) for d0 close to s*")
        d1 = sc * F(rng.randint(101, 900), 100)                       # any d0 > s*
        fl1 = (D / d1).numerator // (D / d1).denominator
        chk(fl1 + 1 <= target, "floor(D/d0) + 1 <= ceil(D/s*) for every d0 > s*")


# ========================================================================================
def sec_I():
    section("I. Numbers of the examples (Sections 4 and 6), exact")
    # Example 1
    dl, Lr, LP, eps, D = F(95, 100), F(0), HALF, HALF, ONE
    chk(1 / (1 - dl) == 20 and 2 * eps * (1 - dl) == F(1, 20) and eps / (1 / (1 - dl)) == F(25, 1000), "Ex 1: range 20, tau 1/20, 2.5 percent")
    sc, _ = s_star_closed(eps, Lr, LP, dl)
    pc, _ = s_plug_closed(eps, Lr, LP, dl)
    chk(sc == F(2, 361) and round(float(sc), 6) == 0.005540, "Ex 1: s* = 2/361 = 0.005540")
    chk(ceil_frac(D / sc) == 181 and ceil_frac(F(361, 2)) == 181, "Ex 1: 181 deployments")
    chk(pc == F(4, 741) and round(float(pc), 6) == 0.005398 and ceil_frac(D / pc) == 186, "Ex 1: s_plug = 4/741, 186")
    chk(LP * sc == F(1, 361), "Ex 1: L_P s* = 1/361")
    chk(rho_J(sc, Lr, LP, dl) == eps and Bf(pc, Lr, LP, dl) == eps, "Ex 1: rho_J(s*) = eps, B(s_plug) = eps")
    say("  Example 1: s* =", sc, " steps", ceil_frac(D / sc), " s_plug =", pc, " steps", ceil_frac(D / pc))
    # Example 2
    dl, Lr, LP, eps = F(99, 100), F(1, 10), HALF, F(5, 2)
    chk(1 / (1 - dl) == 100 and 2 * eps * (1 - dl) == F(1, 20) and eps / 100 == F(25, 1000), "Ex 2: range 100, tau 1/20")
    sc, _ = s_star_closed(eps, Lr, LP, dl)
    pc, _ = s_plug_closed(eps, Lr, LP, dl)
    s0, _ = s_star_closed(eps, F(0), LP, dl)
    chk(sc == F(2, 1889) and round(float(sc), 6) == 0.001059 and ceil_frac(1 / sc) == 945, "Ex 2: s* = 2/1889, 945")
    chk(pc == F(4, 3877) and round(float(pc), 6) == 0.001032 and ceil_frac(1 / pc) == 970, "Ex 2: s_plug = 4/3877, 970")
    chk(s0 == F(2, 1881) and ceil_frac(1 / s0) == 941, "Ex 2: without rewards 2/1881, 941")
    fo = eps * (1 - dl) ** 2 / ((1 - dl) * Lr + dl * LP / 2)
    chk(round(float(fo), 6) == 0.001006, "Ex 2: first-order formula 0.001006")
    chk(rho_J(sc, Lr, LP, dl) == eps and Bf(pc, Lr, LP, dl) == eps, "Ex 2: rho_J(s*) = eps, B(s_plug) = eps")
    say("  Example 2: s* =", sc, " steps", ceil_frac(1 / sc), " s_plug =", pc, " steps", ceil_frac(1 / pc),
        " no rewards:", s0, ceil_frac(1 / s0), " first order:", float(fo), " ratio Ex1/Ex2:", float(F(2, 361) / sc))
    # Section 6, one state
    G = lambda Dv, ds, ns, L=ONE: sum(n * max(F(0), Dv - L * d) ** 2 for d, n in zip(ds, ns))
    chk(G(F(15, 100), [F(3, 10), F(1, 10)], [1000, 100]) == F(1, 4), "Sec 6: D_{1/4} = 0.15")
    chk(F(15, 100) <= F(3, 10), "Sec 6: far deployment gets weight zero")
    # second variant: D = (260 + sqrt(940))/2200 solves 1100 D^2 - 260 D + 15.15 = 0
    Dv = (260 + math.sqrt(940)) / 2200
    chk(abs(1000 * (Dv - 0.12) ** 2 + 100 * (Dv - 0.1) ** 2 - 0.25) < 1e-12 and Dv > 0.12 and abs(Dv - 0.132) < 5e-4, "Sec 6: second D")
    # exact: (2200 D - 260)^2 = 940
    chk(260 ** 2 - 4 * 1100 * (F(1000 * 144, 10000) + 1 - F(1, 4)) == 940, "Sec 6: discriminant 940")
    # Section 6, two states
    dl, Lr, LP, d = F(9, 10), F(0), HALF, F(1, 10)
    chk(min(LP * d, ONE) == F(1, 20), "Sec 6: e = 0.05")
    chk(rho_J(d, Lr, LP, dl) == F(45, 29) and Bf(d, Lr, LP, dl) == F(90, 49) and Gam(d, Lr, LP, dl) == F(9, 4), "Sec 6: 45/29, 90/49, 9/4")
    say("  Section 6: rho_J =", rho_J(d, Lr, LP, dl), " B =", Bf(d, Lr, LP, dl), " Gam =", Gam(d, Lr, LP, dl))
    # Remark after Theorem 1
    L = ONE
    lo = max(F(0), max(F(0) - L * 1, ONE - L * F(9, 10)))
    hi = min(ONE, min(F(0) + L * 1, ONE + L * F(9, 10)))
    chk((lo, hi) == (F(1, 10), ONE) and abs(F(0) - ONE) > L * F(1, 10), "Remark: [0.1, 1] from data outside the class")


# ========================================================================================
def sec_J(rng):
    section("J. Theorems 1 and 2 with a general metric; Section 5 remark")
    used = {}
    for it in range(500):
        dist, name, dep, tgt = rnd_instance(rng, METRICS[it % len(METRICS)])
        used[name] = used.get(name, 0) + 1
        m = len(dist)
        dj = [dist[tgt][j] for j in dep]
        d = min(dj)
        L = rng.choice([F(0), F(1, 4), F(1), F(3)]) / d
        # an L-Lipschitz map into [0, 1]
        if it % 5 == 0:
            mm = [HALF] * m
        else:
            b = F(rng.randint(0, 12), 12)
            sg = rng.choice([-1, 1])
            z = rng.randrange(m)
            kap = L * F(rng.randint(0, 4), 4)
            mm = [min(ONE, max(F(0), b + sg * kap * dist[i][z])) for i in range(m)]
        chk(all(abs(mm[i] - mm[j]) <= L * dist[i][j] for i in range(m) for j in range(m)), "data come from the class")
        lo = max([F(0)] + [mm[j] - L * dist[tgt][j] for j in dep])
        hi = min([ONE] + [mm[j] + L * dist[tgt][j] for j in dep])
        up = [min([ONE] + [mm[j] + L * dist[i][j] for j in dep]) for i in range(m)]
        dn = [max([F(0)] + [mm[j] - L * dist[i][j] for j in dep]) for i in range(m)]
        for f in (up, dn, [(a + 2 * b) / 3 for a, b in zip(up, dn)]):
            chk(all(0 <= v <= 1 for v in f), "T1: extremal map in [0,1]")
            chk(all(abs(f[i] - f[j]) <= L * dist[i][j] for i in range(m) for j in range(m)), "T1: extremal map is L-Lipschitz (all pairs)")
            chk(all(f[j] == mm[j] for j in dep), "T1: passes through the data")
        chk(up[tgt] == hi and dn[tgt] == lo and lo <= mm[tgt] <= hi, "T1: end points attained; truth inside")
        chk((hi - lo) / 2 <= min(HALF, L * d), "T1: half-width <= min{1/2, L d}")
        if it % 5 == 0:
            chk((hi - lo) / 2 == min(HALF, L * d), "T1: half-width = min{1/2, L d} for m_j = 1/2")
    say("  Theorem 1 instances: 500, metrics:", used)
    # Theorem 1 by brute force: all functions on a grid of values, small spaces
    nb = 0
    for it in range(60):
        while True:
            dist, name, dep, tgt = rnd_instance(rng, METRICS[(it % (len(METRICS) - 1)) + 1])    # not a line
            if len(dist) <= 5:
                break
        m = len(dist)
        gridv = [F(i, 6) for i in range(7)]
        scale = min(dist[i][j] for i in range(m) for j in range(m) if i != j)
        L = rng.choice([F(1, 6), F(1, 3), F(1, 2), F(1)]) / scale
        free = [i for i in range(m) if i not in dep]
        # data: values on the grid, compatible
        while True:
            dat = {j: rng.choice(gridv) for j in dep}
            if all(abs(dat[i] - dat[j]) <= L * dist[i][j] for i in dep for j in dep):
                break
        attained = set()
        for vals in itertools.product(gridv, repeat=len(free)):
            f = dict(dat)
            f.update(zip(free, vals))
            if all(abs(f[i] - f[j]) <= L * dist[i][j] for i in range(m) for j in range(i + 1, m)):
                attained.add(f[tgt])
        lo = max([F(0)] + [dat[j] - L * dist[tgt][j] for j in dep])
        hi = min([ONE] + [dat[j] + L * dist[tgt][j] for j in dep])
        chk(all(lo <= v <= hi for v in attained), "T1 brute force: nothing outside the interval")
        # every grid value inside the interval is attained by the Lipschitz extension through (data, value)
        for v in gridv:
            if lo <= v <= hi:
                pts_ = dict(dat)
                pts_[tgt] = v
                ext = [min([ONE] + [pts_[j] + L * dist[i][j] for j in pts_]) for i in range(m)]
                okext = all(abs(ext[i] - ext[j]) <= L * dist[i][j] for i in range(m) for j in range(m)) and all(ext[j] == pts_[j] for j in pts_)
                chk(okext, "T1 brute force: every value of the interval is attained")
        nb += 1
    say("  Theorem 1 brute-force instances (non-line metrics):", nb)
    # Theorem 2: the two maps of the lower bound on a general metric; algebra with a rational D
    for it in range(400):
        dist, name, dep, tgt = rnd_instance(rng, METRICS[it % len(METRICS)])
        m = len(dist)
        dj = [dist[tgt][j] for j in dep]
        d = min(dj)
        L = rng.choice([F(0), F(1, 4), F(1), F(3)]) / d
        nj = [rng.randint(1, 60) for _ in dep]
        G = lambda Dv: sum(n * max(F(0), Dv - L * dd) ** 2 for n, dd in zip(nj, dj))
        # lower bound maps with a rational Dl <= 1/4
        Dl = min(F(1, 4), L * d + F(rng.randint(1, 20), 80))
        mp_ = [HALF + max(F(0), Dl - L * dist[i][tgt]) for i in range(m)]
        mm_ = [HALF - max(F(0), Dl - L * dist[i][tgt]) for i in range(m)]
        for f in (mp_, mm_):
            chk(all(F(1, 4) <= v <= F(3, 4) for v in f), "T2: lower-bound map in [1/4, 3/4]")
            chk(all(abs(f[i] - f[j]) <= L * dist[i][j] for i in range(m) for j in range(m)), "T2: lower-bound map is L-Lipschitz")
        chk(mp_[tgt] - mm_[tgt] == 2 * Dl, "T2: gap 2 Dl at the target")
        # upper bound: any rational D with G(D) >= 1/4 gives root mean squared error at most D
        Dv = L * d + F(rng.randint(1, 40), 40)
        while G(Dv) < F(1, 4):
            Dv += F(1, 8)
        cc = G(Dv)
        aj = [max(F(0), Dv - L * dd) for dd in dj]
        Ssum = sum(n * a for n, a in zip(nj, aj))
        w = [n * a / Ssum for n, a in zip(nj, aj)]
        chk(sum(w) == 1, "T2: weights sum to 1")
        chk(L * sum(wi * dd for wi, dd in zip(w, dj)) == Dv - cc / Ssum, "T2: bias identity")
        chk(sum(wi * wi / (4 * n) for wi, n in zip(w, nj)) == cc / (4 * Ssum ** 2), "T2: variance identity")
        # exact mean squared error at an admissible map
        b = F(rng.randint(0, 12), 12)
        sg = rng.choice([-1, 1])
        z = rng.randrange(m)
        mmap = [min(ONE, max(F(0), b + sg * L * dist[i][z])) for i in range(m)]
        bias = sum(wi * (mmap[j] - mmap[tgt]) for wi, j in zip(w, dep))
        var = sum(wi * wi * mmap[j] * (1 - mmap[j]) / n for wi, j, n in zip(w, dep, nj))
        chk(abs(bias) <= Dv - cc / Ssum and var <= cc / (4 * Ssum ** 2), "T2: bias and variance bounds")
        chk(bias * bias + var <= Dv * Dv, "T2: exact mean squared error <= D^2 when G(D) >= 1/4")
        # scaling
        t = F(rng.randint(10, 40), 10)
        chk(G(t * Dv) >= t * t * G(Dv), "T2: G(tD) >= t^2 G(D)")
    # Le Cam step: exact total variation on small designs, G(Dl) <= 1/32
    ntv = 0
    for it in range(40):
        k = rng.randint(1, 2)
        nj = [rng.randint(1, 10) for _ in range(k)]
        Ld = [F(rng.randint(0, 10), 100) for _ in range(k)]
        Dl = max(Ld)
        G = lambda Dv: sum(n * max(F(0), Dv - x) ** 2 for n, x in zip(nj, Ld))
        step = F(1, 200)
        while Dl + step <= F(1, 4) and G(Dl + step) <= F(1, 32):
            Dl += step
        aj = [max(F(0), Dl - x) for x in Ld]
        pm_p = [binom_pmf(n, HALF + a) for n, a in zip(nj, aj)]
        pm_m = [binom_pmf(n, HALF - a) for n, a in zip(nj, aj)]
        tv = F(0)
        for cnt in itertools.product(*[range(n + 1) for n in nj]):
            pp = ONE
            pq = ONE
            for i, c in enumerate(cnt):
                pp *= pm_p[i][c]
                pq *= pm_m[i][c]
            tv += abs(pp - pq)
        tv /= 2
        chk(G(Dl) <= F(1, 32) and tv <= HALF, "T2: exact total variation <= 1/2 when G(Dl) <= 1/32")
        ntv += 1
    for i in range(1, 250):
        a = i / 1000.0
        kl = 2 * a * math.log((1 + 2 * a) / (1 - 2 * a))
        chk(kl <= 16 * a * a, "T2: Kullback-Leibler bound on (0, 1/4]")
    say("  exact total-variation designs:", ntv)

    # Section 5 remark, two states: every member of C extends to a map of the class (any metric)
    for it in range(250):
        dist, name, dep, tgt = rnd_instance(rng, METRICS[(it % (len(METRICS) - 1)) + 1])
        m = len(dist)
        dj = [dist[tgt][j] for j in dep]
        d = min(dj)
        Lr, LP = rng.choice(CR) / d, rng.choice(CP) / d
        A = rng.randint(1, 2)
        fam = rnd_class_family(rng, dist, 2, A, Lr, LP)
        data = [fam[j] for j in dep]
        mem = sample_C(rng, fam[tgt], data, dj, Lr, LP, rng.choice([-1, 1]))
        chk(in_C(mem, data, dj, Lr, LP), "S5: member of C")
        known = {j: fam[j] for j in dep}
        known[tgt] = mem
        ext = []
        for i in range(m):
            if i in known:
                ext.append(known[i])
                continue
            r = [[min([ONE] + [known[j][0][s][a] + Lr * dist[i][j] for j in known]) for a in range(A)] for s in range(2)]
            P = []
            for s in range(2):
                row = []
                for a in range(A):
                    q1 = min([ONE] + [known[j][1][s][a][1] + LP / 2 * dist[i][j] for j in known])
                    row.append([1 - q1, q1])
                P.append(row)
            ext.append((r, P))
        chk(family_lipschitz(ext, dist, Lr, LP), "S5: two states: the member of C extends to a map of the class")
    # on a line with three or four states: interpolation between neighbouring points
    for it in range(250):
        m = rng.randint(4, 8)
        dist, name = metric_line(rng, m)
        # recover positions up to reflection: use signed coordinate via distances to two points
        far = max(range(m), key=lambda i: dist[0][i])
        coord = [(dist[0][far] ** 2 + dist[0][i] ** 2 - dist[i][far] ** 2) / (2 * dist[0][far]) for i in range(m)]
        chk(all(abs(coord[i] - coord[j]) == dist[i][j] for i in range(m) for j in range(m)), "line coordinates")
        idx = list(range(m))
        rng.shuffle(idx)
        k = rng.randint(1, 3)
        dep, tgt = idx[:k], idx[k]
        dj = [dist[tgt][j] for j in dep]
        d = min(dj)
        Lr, LP = rng.choice(CR) / d, rng.choice(CP) / d
        S = rng.randint(3, 4)
        A = rng.randint(1, 2)
        fam = rnd_class_family(rng, dist, S, A, Lr, LP)
        data = [fam[j] for j in dep]
        mem = sample_C(rng, fam[tgt], data, dj, Lr, LP, rng.choice([-1, 1]))
        known = {j: fam[j] for j in dep}
        known[tgt] = mem
        order = sorted(known, key=lambda j: coord[j])
        ext = []
        for i in range(m):
            if i in known:
                ext.append(known[i])
                continue
            left = [j for j in order if coord[j] < coord[i]]
            right = [j for j in order if coord[j] > coord[i]]
            if not left:
                ext.append(known[right[0]])
            elif not right:
                ext.append(known[left[-1]])
            else:
                l, r_ = left[-1], right[0]
                th = (coord[i] - coord[l]) / (coord[r_] - coord[l])
                ext.append(mix_env(known[l], known[r_], th))
        chk(family_lipschitz(ext, dist, Lr, LP), "S5: on a line the member of C extends by interpolation")
    # three states off the line: a member of C that does NOT extend (so the robust set is an outer set there)
    LP = ONE
    e1, e2, e3 = [F(1), F(0), F(0)], [F(0), F(1), F(0)], [F(0), F(0), F(1)]
    # points: lam_1, lam_2 (deployed), lam* and a fourth point z; pairwise distance 2 among the first three, 1 to z
    dist = [[F(0), F(2), F(2), F(1)], [F(2), F(0), F(2), F(1)], [F(2), F(2), F(0), F(1)], [F(1), F(1), F(1), F(0)]]
    chk(is_metric(dist), "S5 example: a metric")
    chk(all(sum(abs(x - y) for x, y in zip(e3, ej)) <= LP * 2 for ej in (e1, e2)), "S5 example: the row e3 at lam* is in C")
    # a row Q at z would need ||Q - e_i||_1 = 2 (1 - Q_i) <= 1 for i = 1, 2, 3, that is Q_i >= 1/2 three times
    feasible = False
    for cnt in compositions(24, 3):
        Q = [F(c, 24) for c in cnt]
        if all(sum(abs(x - y) for x, y in zip(Q, ei)) <= 1 for ei in (e1, e2, e3)):
            feasible = True
    chk(not feasible, "S5 example: no row at the fourth point (grid search; the reason is Q_i >= 1/2 three times)")
    say("  Section 5: two-state extension and line interpolation hold on all draws; a 3-state, 4-point example where a member of C does not extend")


# ========================================================================================
def main():
    t0 = time.time()
    say("check_reader2.py, second check of the statements of the paper")
    say("start (UTC):", time.strftime("%Y-%m-%d %H:%M:%S", time.gmtime()))
    say("python:", sys.version.split()[0], " platform:", sys.platform, " pid:", os.getpid())
    pc = set_below_normal()
    say("priority class after SetPriorityClass: %s (0x4000 = BELOW_NORMAL)" % (hex(pc) if pc is not None else "n/a"))
    chk_prio = (pc == 0x4000)
    seeds = {"A": 4120401, "B": 4120402, "C": 4120403, "D": 4120404, "E": 4120405, "F": 4120406, "G": 4120407,
             "H": 4120408, "J": 4120410}
    say("seeds:", seeds)
    sec_A(random.Random(seeds["A"]))
    sec_B(random.Random(seeds["B"]))
    sec_C(random.Random(seeds["C"]))
    sec_D(random.Random(seeds["D"]))
    sec_E(random.Random(seeds["E"]))
    sec_F(random.Random(seeds["F"]))
    sec_G(random.Random(seeds["G"]))
    sec_H(random.Random(seeds["H"]))
    sec_I()
    sec_J(random.Random(seeds["J"]))
    say("")
    say("=== summary")
    tot = 0
    for k, v in CNT.items():
        say("  %-95s %8d" % (k, v))
        tot += v
    say("  total checks:", tot, " failures:", len(FAIL))
    say("  below-normal priority took effect:", chk_prio)
    say("end (UTC):", time.strftime("%Y-%m-%d %H:%M:%S", time.gmtime()), " seconds:", round(time.time() - t0, 1))
    if FAIL:
        say("READER2 CHECK: FAILURES (%d)" % len(FAIL))
        seen = {}
        for s, l in FAIL:
            seen[(s, l)] = seen.get((s, l), 0) + 1
        for (s, l), n in list(seen.items())[:60]:
            say("   ", n, "x", s, "|", l)
    else:
        say("READER2 CHECK: ALL PASSED")
    OUT.close()
    return 1 if FAIL else 0


if __name__ == "__main__":
    sys.exit(main())
