# -*- coding: utf-8 -*-
"""
Checks for the statements of the paper: every formula of Theorems 1 to 4 and of Proposition 5.

Pure Python 3.11, no third-party package. Exact rational arithmetic (fractions.Fraction) wherever the
statement is rational; floating point only where a logarithm, a square root or an exponential enters.
Policy spaces used in the tests: a grid on the line, points of the plane with the maximum norm, and
random weighted trees with the path metric (to test "any metric on policies").

Run (one process, below-normal priority is set by the program itself):
    python -X utf8 -B check_all_v2.py
Output is printed and written to check_all_v2_output.txt in this folder.
Expected last line:  CHECK V2: ALL PASSED
"""
import sys, os, math, random, itertools
from fractions import Fraction as F

SEEDS = {"T1": 126101, "T2": 126102, "LP": 126103, "T3b": 126104, "T3c": 126105, "T4": 126106, "P5": 126107}
HERE = os.path.dirname(os.path.abspath(__file__))
_log = open(os.path.join(HERE, "check_all_v2_output.txt"), "w", encoding="utf-8")
INF = float("inf")


def out(*a):
    s = " ".join(str(x) for x in a)
    print(s)
    _log.write(s + "\n")
    _log.flush()


def low_priority():
    try:
        import ctypes
        from ctypes import wintypes
        k = ctypes.WinDLL("kernel32", use_last_error=True)
        k.GetCurrentProcess.restype = wintypes.HANDLE
        k.SetPriorityClass.argtypes = [wintypes.HANDLE, wintypes.DWORD]
        k.SetPriorityClass.restype = wintypes.BOOL
        k.GetPriorityClass.argtypes = [wintypes.HANDLE]
        k.GetPriorityClass.restype = wintypes.DWORD
        ok = k.SetPriorityClass(k.GetCurrentProcess(), 0x00004000)   # BELOW_NORMAL_PRIORITY_CLASS
        now = k.GetPriorityClass(k.GetCurrentProcess())
        out("process priority: below normal" if (ok and now == 0x00004000) else "process priority NOT changed (class 0x%x)" % now)
    except Exception as ex:
        out("process priority not changed:", ex)


COUNT = {}
FAILS = []


def chk(tag, cond, info=""):
    COUNT[tag] = COUNT.get(tag, 0) + 1
    if not cond:
        FAILS.append((tag, info))
        if len(FAILS) <= 40:
            out("   FAIL", tag, info)


# ------------------------------------------------------------------------------------------------
# linear algebra and values
# ------------------------------------------------------------------------------------------------
def solve(A, b):
    n = len(A)
    M = [list(A[i]) + [b[i]] for i in range(n)]
    for c in range(n):
        p = max(range(c, n), key=lambda r: abs(M[r][c]))
        if M[p][c] == 0:
            raise ZeroDivisionError("singular")
        M[c], M[p] = M[p], M[c]
        inv = 1 / M[c][c]
        M[c] = [x * inv for x in M[c]]
        for r in range(n):
            if r != c and M[r][c] != 0:
                f = M[r][c]
                M[r] = [x - f * y for x, y in zip(M[r], M[c])]
    return [M[i][n] for i in range(n)]


def value_vec(r, P, pi, delta):
    """State values of the stationary policy pi[s][a] in the environment (r[s][a], P[s][a][s'])."""
    S = len(r)
    A = len(r[0])
    rp = [sum(pi[s][a] * r[s][a] for a in range(A)) for s in range(S)]
    Pp = [[sum(pi[s][a] * P[s][a][t] for a in range(A)) for t in range(S)] for s in range(S)]
    one = F(1) if isinstance(delta, F) else 1.0
    M = [[(one if s == t else 0 * one) - delta * Pp[s][t] for t in range(S)] for s in range(S)]
    return solve(M, rp), rp, Pp


def value(r, P, pi, delta, mu):
    V, _, _ = value_vec(r, P, pi, delta)
    return sum(mu[s] * V[s] for s in range(len(V)))


def clip(x, lo=F(0), hi=F(1)):
    return max(lo, min(hi, x))


def rand_dist(rng, k, zeros=True):
    while True:
        c = [rng.choice([0, 0, 1, 2, 3, 5]) if zeros else rng.randint(1, 5) for _ in range(k)]
        if sum(c) > 0:
            return [F(x, sum(c)) for x in c]


def rand_env(rng, S, A):
    r = [[F(rng.randint(0, 10), 10) for _ in range(A)] for _ in range(S)]
    P = [[rand_dist(rng, S) for _ in range(A)] for _ in range(S)]
    return r, P


def mix_env(e0, e1, t):
    r0, P0 = e0
    r1, P1 = e1
    S, A = len(r0), len(r0[0])
    r = [[(1 - t) * r0[s][a] + t * r1[s][a] for a in range(A)] for s in range(S)]
    P = [[[(1 - t) * P0[s][a][u] + t * P1[s][a][u] for u in range(S)] for a in range(A)] for s in range(S)]
    return r, P


def env_dist(e0, e1):
    r0, P0 = e0
    r1, P1 = e1
    S, A = len(r0), len(r0[0])
    er = max(abs(r0[s][a] - r1[s][a]) for s in range(S) for a in range(A))
    eP = max(sum(abs(P0[s][a][u] - P1[s][a][u]) for u in range(S)) for s in range(S) for a in range(A))
    return er, eP


def two_group_env(S, A, ones, zstar, ostar, rA, rG, q, p):
    """States in `ones`: reward rG, jump to zstar with probability p, else stay.
    Other states: reward rA, jump to ostar with probability q, else stay. Actions play no role."""
    r = [[rG if s in ones else rA] * A for s in range(S)]
    P = []
    for s in range(S):
        row = [F(0)] * S
        if s in ones:
            row[s] += 1 - p
            row[zstar] += p
        else:
            row[s] += 1 - q
            row[ostar] += q
        P.append([row] * A)
    return r, P


def two_state_values(rA, rG, q, p, delta):
    """Closed form for the two-state chain: (value from A, value from G)."""
    den = (1 - delta) * (1 - delta + delta * (p + q))
    return (rA * (1 - delta + delta * p) + delta * q * rG) / den, (rG * (1 - delta + delta * q) + delta * p * rA) / den


# ------------------------------------------------------------------------------------------------
# the formulas of the paper
# ------------------------------------------------------------------------------------------------
def Nf(a, x, delta):
    """Lobel-Parr bound in the form used: a = reward distance (<= 1), x = half the l1 distance (<= 1)."""
    return ((1 - delta) * a + delta * x) / ((1 - delta) * (1 - delta + delta * x))


def Bup(Lr, LP, d, delta):
    return Nf(min(Lr * d, 1), min(LP * d / 2, 1), delta)


def Gam(Lr, LP, d, delta):
    return min(1 / (1 - delta), Lr * d / (1 - delta) + delta * LP * d / (2 * (1 - delta) ** 2))


def rho_r(Lr, d, delta):
    return min(F(1, 2), Lr * d) / (1 - delta)


def rho_P(LP, d, delta):
    e = min(LP * d, 1)
    return delta * e / (2 * (1 - delta) * (1 - delta + delta * e))


def rho_J(Lr, LP, d, delta):
    u = min(Lr * d, F(1, 2))
    e = min(LP * d, 1)
    return ((1 - delta) * u + delta * e / 2) / ((1 - delta) * (1 - delta + delta * e))


def cap(delta):
    return 1 / (2 * (1 - delta))


def s_star(eps, Lr, LP, delta):
    """Largest step with rho_J(step) <= eps."""
    if eps >= cap(delta):
        return INF
    tau = 2 * eps * (1 - delta)
    if Lr == 0 and (LP == 0 or tau >= delta):
        return INF
    if LP * (tau - delta) <= 2 * (1 - delta) * Lr:
        return tau * (1 - delta) / (2 * (1 - delta) * Lr + delta * (1 - tau) * LP)
    return (tau - delta) / (2 * (1 - delta) * Lr)


def s_plug(eps, Lr, LP, delta):
    """Largest step with B(step) <= eps (the plug-in certificate), for eps below the cap."""
    if eps >= cap(delta):
        return INF
    tau = 2 * eps * (1 - delta)
    if Lr == 0 and (LP == 0 or tau >= 2 * delta):
        return INF
    if LP * (tau - 2 * delta) <= 4 * (1 - delta) * Lr:
        return tau * (1 - delta) / (2 * (1 - delta) * Lr + delta * (1 - tau / 2) * LP)
    return (tau - 2 * delta) / (2 * (1 - delta) * Lr)


# ------------------------------------------------------------------------------------------------
# finite metric spaces of policies
# ------------------------------------------------------------------------------------------------
def metric_line(rng, n=21):
    pts = [F(i, n - 1) for i in range(n)]
    return "line", [[abs(a - b) for b in pts] for a in pts]


def metric_plane(rng, n=16):
    pts = rng.sample([(F(i, 8), F(j, 8)) for i in range(9) for j in range(9)], n)
    return "plane(max norm)", [[max(abs(a[0] - b[0]), abs(a[1] - b[1])) for b in pts] for a in pts]


def metric_tree(rng, n=14):
    D = [[None] * n for _ in range(n)]
    for i in range(n):
        D[i][i] = F(0)
    for i in range(1, n):
        j = rng.randrange(i)
        w = F(rng.randint(1, 10), 20)
        D[i][j] = D[j][i] = w
    for k in range(n):
        for i in range(n):
            if D[i][k] is None:
                continue
            for j in range(n):
                if D[k][j] is not None and (D[i][j] is None or D[i][k] + D[k][j] < D[i][j]):
                    D[i][j] = D[i][k] + D[k][j]
    return "tree(path metric)", D


def rand_metric(rng, it):
    return (metric_line, metric_plane, metric_tree)[it % 3](rng)


def mcshane(rng, D, L, n_anchor=3):
    """A random L-Lipschitz map into [0,1] on the finite metric space with distance matrix D."""
    n = len(D)
    anc = [(rng.randrange(n), F(rng.randint(0, 12), 12), rng.choice([1, -1])) for _ in range(n_anchor)]
    f = []
    for i in range(n):
        v = sum(s * L * D[i][a] for a, c, s in anc) / n_anchor + anc[0][1]
        f.append(clip(v))
    return f


def lipschitz(f, D, L):
    n = len(D)
    return all(abs(f[i] - f[j]) <= L * D[i][j] for i in range(n) for j in range(i + 1, n))


def pick(rng, n, kmax=4):
    k = rng.choice([1, 1, 2, 3, kmax])
    idx = rng.sample(range(n), k + 1)
    return idx[0], idx[1:]


DELTAS = [F(1, 100), F(1, 10), F(1, 3), F(1, 2), F(2, 3), F(9, 10), F(99, 100), F(999, 1000)]
LVALS = [F(0), F(1, 20), F(1, 4), F(1, 2), F(1), F(2), F(7, 3), F(5), F(10), F(40)]


# ------------------------------------------------------------------------------------------------
# Theorem 1
# ------------------------------------------------------------------------------------------------
def t1_formula(L, dj, m):
    lo = max([F(0)] + [m[j] - L * dj[j] for j in range(len(m))])
    hi = min([F(1)] + [m[j] + L * dj[j] for j in range(len(m))])
    return lo, hi


def t1_shortest_paths(L, D, data, star):
    """Second method: difference constraints on the finite metric space; None if infeasible."""
    n = len(D)
    z = n
    d = [[None] * (n + 1) for _ in range(n + 1)]

    def edge(b, a, w):  # m_a - m_b <= w
        if d[b][a] is None or w < d[b][a]:
            d[b][a] = w

    for i in range(n + 1):
        d[i][i] = F(0)
    for a in range(n):
        for b in range(n):
            if a != b:
                edge(b, a, L * D[a][b])
        edge(z, a, F(1))
        edge(a, z, F(0))
    for (i, mj) in data:
        edge(z, i, mj)
        edge(i, z, -mj)
    for k in range(n + 1):
        dk = d[k]
        for i in range(n + 1):
            dik = d[i][k]
            if dik is None:
                continue
            di = d[i]
            for j in range(n + 1):
                if dk[j] is not None:
                    v = dik + dk[j]
                    if di[j] is None or v < di[j]:
                        di[j] = v
    if any(d[i][i] < 0 for i in range(n + 1)):
        return None
    return -d[star][z], d[z][star]


def part_t1():
    out("\n== Theorem 1 (sharp interval; known result), exact, three kinds of metric ==")
    rng = random.Random(SEEDS["T1"])
    cov = {"line": 0, "plane(max norm)": 0, "tree(path metric)": 0, "k=1": 0, "data at 0 or 1": 0, "L=0": 0, "truncation active": 0}
    n_inst = 240
    for it in range(n_inst):
        name, D = rand_metric(rng, it)
        n = len(D)
        L = rng.choice([F(0), F(1, 4), F(1, 2), F(1), F(2), F(7, 3), F(10)])
        star, dep = pick(rng, n)
        mm = mcshane(rng, D, L)
        chk("T1 test map is L-Lipschitz into [0,1]", lipschitz(mm, D, L) and all(0 <= v <= 1 for v in mm))
        m = [mm[i] for i in dep]
        dj = [D[star][i] for i in dep]
        d = min(dj)
        lo, hi = t1_formula(L, dj, m)
        sp = t1_shortest_paths(L, D, [(dep[j], m[j]) for j in range(len(dep))], star)
        chk("T1 formula = shortest-path interval", sp == (lo, hi), (it, sp, lo, hi))
        chk("T1 true value inside", lo <= mm[star] <= hi)
        up = [min([F(1)] + [m[j] + L * D[i][dep[j]] for j in range(len(dep))]) for i in range(n)]
        dn = [max([F(0)] + [m[j] - L * D[i][dep[j]] for j in range(len(dep))]) for i in range(n)]
        for f, end in ((up, hi), (dn, lo)):
            chk("T1 extremal map: Lipschitz (all pairs), in [0,1], through data, attains the end",
                lipschitz(f, D, L) and all(0 <= v <= 1 for v in f) and all(f[dep[j]] == m[j] for j in range(len(dep))) and f[star] == end)
        chk("T1 half-width <= min(1/2, L d)", (hi - lo) / 2 <= min(F(1, 2), L * d))
        lo2, hi2 = t1_formula(L, dj, [F(1, 2)] * len(dep))
        chk("T1 all data 1/2: half-width = min(1/2, L d)", (hi2 - lo2) / 2 == min(F(1, 2), L * d))
        cov[name] += 1
        cov["k=1"] += (len(dep) == 1)
        cov["data at 0 or 1"] += any(v in (0, 1) for v in m)
        cov["L=0"] += (L == 0)
        cov["truncation active"] += (lo == 0 or hi == 1)
    out("   instances:", n_inst, " coverage:", cov)
    # inconsistent data: the formula does not detect it
    name, D = metric_line(rng)
    lo, hi = t1_formula(F(1), [F(1), F(9, 10)], [F(0), F(1)])
    sp = t1_shortest_paths(F(1), D, [(0, F(0)), (2, F(1))], 20)
    chk("T1 remark: inconsistent data infeasible, formula still gives [1/10, 1]", sp is None and (lo, hi) == (F(1, 10), F(1)))


# ------------------------------------------------------------------------------------------------
# Theorem 2
# ------------------------------------------------------------------------------------------------
def G(D, n, Ld):
    return sum(nj * max(D - x, 0) ** 2 for nj, x in zip(n, Ld))


def bracket(c, n, Ld, iters=70):
    lo = min(Ld)
    hi = lo + 1
    while G(hi, n, Ld) < c:
        hi += 1
    for _ in range(iters):
        mid = (lo + hi) / 2
        if G(mid, n, Ld) < c:
            lo = mid
        else:
            hi = mid
    return lo, hi


def binom_pmf(n, p):
    return [math.comb(n, x) * p ** x * (1 - p) ** (n - x) for x in range(n + 1)]


def part_t2():
    out("\n== Theorem 2 (finite samples, one state; instance of a known theory) ==")
    rng = random.Random(SEEDS["T2"])
    ns = [1, 2, 5, 10, 37, 100, 1000, 5000]
    worst_ratio = 0.0
    n_inst = 300
    for it in range(n_inst):
        name, Dm = rand_metric(rng, it)
        npts = len(Dm)
        L = rng.choice([F(0), F(1, 10), F(1, 2), F(1), F(3), F(10)])
        star, dep = pick(rng, npts, kmax=5)
        n = [rng.choice(ns) for _ in dep]
        dj = [Dm[star][i] for i in dep]
        Ld = [L * x for x in dj]
        d = min(dj)
        lo4, hi4 = bracket(F(1, 4), n, Ld)
        lo32, hi32 = bracket(F(1, 32), n, Ld)
        chk("T2 G zero at L d and D_c > L d", G(L * d, n, Ld) == 0 and hi32 > L * d and lo32 >= L * d)
        a_, b_ = sorted([L * d + F(rng.randint(1, 400), 100), L * d + F(rng.randint(1, 400), 100)])
        chk("T2 G strictly increasing beyond L d", a_ == b_ or G(a_, n, Ld) < G(b_, n, Ld))
        Dq = hi4
        a = [max(Dq - x, 0) for x in Ld]
        S = sum(nj * aj for nj, aj in zip(n, a))
        c = G(Dq, n, Ld)
        w = [nj * aj / S for nj, aj in zip(n, a)]
        Bias = L * sum(wj * x for wj, x in zip(w, dj))
        Var = sum(wj ** 2 / (4 * nj) for wj, nj in zip(w, n))
        chk("T2 weights sum to 1", sum(w) == 1)
        chk("T2 identity: L sum w d = D - c/S", Bias == Dq - c / S)
        chk("T2 identity: sum w^2/(4n) = c/(4 S^2)", Var == c / (4 * S * S))
        chk("T2 bias bound + sd bound <= D (exact: (D - Bias)^2 >= Var, c >= 1/4)", c >= F(1, 4) and Dq - Bias >= 0 and (Dq - Bias) ** 2 >= Var)
        maps = [[clip(m0 + s * L * Dm[i][star]) for i in range(npts)] for s in (1, -1) for m0 in (F(0), F(1, 2), F(1))]
        maps += [mcshane(rng, Dm, L) for _ in range(4)]
        for mm in maps:
            b = sum(wj * mm[i] for wj, i in zip(w, dep)) - mm[star]
            v = sum(wj ** 2 * mm[i] * (1 - mm[i]) / nj for wj, i, nj in zip(w, dep, n))
            chk("T2 exact |bias| <= bound, variance <= bound, MSE <= D^2", abs(b) <= Bias and v <= Var and b * b + v <= Dq * Dq)
        t = F(rng.randint(10, 60), 10)
        Dr = L * d + F(rng.randint(0, 300), 100)
        chk("T2 (tD - Ld)_+ >= t (D - Ld)_+ and G(tD) >= t^2 G(D), t >= 1",
            all(max(t * Dr - x, 0) >= t * max(Dr - x, 0) for x in Ld) and G(t * Dr, n, Ld) >= t * t * G(Dr, n, Ld))
        chk("T2 D_{1/4} <= sqrt(8) D_{1/32} (exact: lo4^2 <= 8 hi32^2)", lo4 ** 2 <= 8 * hi32 ** 2)
        up = min(float(hi4), 0.5)
        lw = 0.5 * min(float(lo32), 0.25)
        chk("T2 chain: lower <= upper <= 4 sqrt2 * lower", lw <= up * (1 + 1e-12) and up <= 4 * math.sqrt(2) * lw * (1 + 1e-9))
        worst_ratio = max(worst_ratio, up / lw)
        if L == 0:
            Nn = sum(n)
            chk("T2 L=0: D_c = sqrt(c / sum n)", lo4 ** 2 * Nn <= F(1, 4) <= hi4 ** 2 * Nn and lo32 ** 2 * Nn <= F(1, 32) <= hi32 ** 2 * Nn)
        nnear = max(nj for nj, x in zip(n, dj) if x == d)
        chk("T2 D_c - L d <= sqrt(c / n_nearest)", (lo4 - L * d) ** 2 * nnear <= F(1, 4))
    out("   instances:", n_inst, " largest ratio upper/lower found: %.4f (4 sqrt 2 = %.4f)" % (worst_ratio, 4 * math.sqrt(2)))
    worst = 0.0
    for i in range(1, 20001):
        a = 0.25 * i / 20000
        kl = 2 * a * math.log((1 + 2 * a) / (1 - 2 * a))
        chk("T2 KL <= 16 a^2 on (0, 1/4]", kl <= 16 * a * a)
        worst = max(worst, kl / (a * a))
    out("   sup of KL/a^2 on (0, 1/4]: %.6f (8 ln 3 = %.6f)" % (worst, 8 * math.log(3)))
    for (L, dj, n) in [(F(1), [F(1, 10), F(3, 10)], [15, 6]), (F(1, 2), [F(1, 5), F(1, 4)], [9, 20]),
                       (F(0), [F(1, 5), F(1, 4)], [12, 12]), (F(1), [F(1, 10), F(1, 10)], [1, 1]), (F(2), [F(1, 5), F(3, 10)], [1, 1])]:
        Ld = [L * x for x in dj]
        lo32, hi32 = bracket(F(1, 32), n, Ld)
        H = min(lo32, F(1, 4))
        a = [max(H - x, 0) for x in Ld]
        klsum = sum(nj * (2 * float(aj) * math.log((1 + 2 * float(aj)) / (1 - 2 * float(aj)))) for nj, aj in zip(n, a))
        pm = [binom_pmf(nj, F(1, 2) + aj) for nj, aj in zip(n, a)]
        mn = [binom_pmf(nj, F(1, 2) - aj) for nj, aj in zip(n, a)]
        tv = F(0)
        for xs in itertools.product(*[range(nj + 1) for nj in n]):
            p = F(1)
            q = F(1)
            for j, x in enumerate(xs):
                p *= pm[j][x]
                q *= mn[j][x]
            tv += abs(p - q)
        tv /= 2
        chk("T2 Le Cam: KL <= 16 G <= 1/2, exact TV <= 1/2, TV <= sqrt(KL/2), H(1-TV) >= H/2",
            klsum <= 16 * float(G(H, n, Ld)) + 1e-15 and G(H, n, Ld) <= F(1, 32) and tv <= F(1, 2)
            and float(tv) <= math.sqrt(klsum / 2) + 1e-12 and H * (1 - tv) >= H / 2)
    out("   Le Cam step: exact total variation below 1/2 on 5 small designs")


# ------------------------------------------------------------------------------------------------
# The Lobel-Parr inequality and Theorem 3 (a)
# ------------------------------------------------------------------------------------------------
def part_lp():
    out("\n== Theorem 3 (a): the Lobel-Parr inequality in the form used, and its first-order corollary; exact ==")
    rng = random.Random(SEEDS["LP"])
    worst = F(0)
    n_inst = 400
    for it in range(n_inst):
        S, A = rng.randint(1, 4), rng.randint(1, 3)
        delta = rng.choice(DELTAS)
        e0 = rand_env(rng, S, A)
        e1 = mix_env(e0, rand_env(rng, S, A), rng.choice([F(1), F(1), F(1, 2), F(1, 10), F(1, 100)]))
        pi = [rand_dist(rng, A) for _ in range(S)]
        V, rp, Pp = value_vec(e0[0], e0[1], pi, delta)
        W, rq, Pq = value_vec(e1[0], e1[1], pi, delta)
        er, eP = env_dist(e0, e1)
        x = eP / 2
        chk("LP distances in range: eps_R <= 1, eps_T <= 2", er <= 1 and eP <= 2)
        # policy averages do not increase the distances
        chk("LP averaged rewards and rows are within the same distances",
            all(abs(rp[s] - rq[s]) <= er for s in range(S)) and all(sum(abs(Pp[s][u] - Pq[s][u]) for u in range(S)) <= eP for s in range(S)))
        # the steps of the proof at each state
        Dplus = max(V[s] - W[s] for s in range(S))
        for s in range(S):
            m = [min(Pp[s][u], Pq[s][u]) for u in range(S)]
            kap = sum(abs(Pp[s][u] - Pq[s][u]) for u in range(S)) / 2
            chk("LP overlap has mass 1 - kappa, excesses have mass kappa",
                sum(m) == 1 - kap and sum(Pp[s][u] - m[u] for u in range(S)) == kap == sum(Pq[s][u] - m[u] for u in range(S)))
            lhs = sum(Pp[s][u] * V[u] - Pq[s][u] * W[u] for u in range(S))
            chk("LP step: P V - P' V' <= (1 - kappa) D+ + kappa/(1-delta)", lhs <= (1 - kap) * Dplus + kap / (1 - delta))
            chk("LP step: replace kappa by x", (1 - kap) * Dplus + kap / (1 - delta) <= (1 - x) * Dplus + x / (1 - delta))
        bound = Nf(er, x, delta)
        chk("LP |V - V'| <= N(eps_R, eps_T/2) at every state", all(abs(V[s] - W[s]) <= bound for s in range(S)), (it,))
        chk("LP N <= 1/(1-delta) and N <= eps_R/(1-delta) + delta eps_T/(2(1-delta)^2)",
            bound <= 1 / (1 - delta) and bound <= er / (1 - delta) + delta * eP / (2 * (1 - delta) ** 2))
        chk("LP N = 1/(1-delta) - (1-eps_R)/(1-delta(1-eps_T/2))", bound == 1 / (1 - delta) - (1 - er) / (1 - delta * (1 - x)))
        if bound > 0:
            worst = max(worst, max(abs(V[s] - W[s]) for s in range(S)) / bound)
    out("   random pairs of environments:", n_inst, " largest (difference)/N: %.4f" % float(worst))
    # monotonicity, subadditivity, tightness example
    for it in range(3000):
        delta = F(rng.randint(1, 999), 1000)
        a1, a2 = sorted([F(rng.randint(0, 100), 100), F(rng.randint(0, 100), 100)])
        x1, x2 = sorted([F(rng.randint(0, 100), 100), F(rng.randint(0, 100), 100)])
        chk("LP N nondecreasing in both arguments on [0,1]^2", Nf(a1, x1, delta) <= Nf(a2, x1, delta) <= Nf(a2, x2, delta))
        chk("LP N subadditive", Nf(a1 + a2, x1 + x2, delta) <= Nf(a1, x1, delta) + Nf(a2, x2, delta))
        chk("LP N(a,0) = a/(1-delta), N(0,x) = 1/(1-delta) - 1/(1-delta+delta x), N(1,x) = 1/(1-delta)",
            Nf(a1, F(0), delta) == a1 / (1 - delta) and Nf(F(0), x1, delta) == 1 / (1 - delta) - 1 / (1 - delta + delta * x1)
            and Nf(F(1), x1, delta) == 1 / (1 - delta))
        # tightness: state G reward 1, stays; in the other model reward 1-a and a leak x to an absorbing state of reward 0
        vG = value([[F(0)], [F(1)]], [[[F(1), F(0)]], [[F(0), F(1)]]], [[F(1)], [F(1)]], delta, [F(0), F(1)])
        wG = value([[F(0)], [1 - a1]], [[[F(1), F(0)]], [[x1, 1 - x1]]], [[F(1)], [F(1)]], delta, [F(0), F(1)])
        chk("LP bound attained by the two-state example", vG - wG == Nf(a1, x1, delta))
    # Theorem 3 (a) on Lipschitz families over the three kinds of metric
    worstB = F(0)
    n_fam = 150
    for it in range(n_fam):
        name, D = rand_metric(rng, it)
        n = len(D)
        S, A = rng.randint(1, 4), rng.randint(1, 3)
        delta = rng.choice(DELTAS)
        e0, e1 = rand_env(rng, S, A), rand_env(rng, S, A)
        kappa = rng.choice([F(1, 10), F(1, 2), F(1), F(3), F(10)])
        anchor = rng.randrange(n)
        t = [min(F(1), kappa * D[i][anchor]) for i in range(n)]      # kappa-Lipschitz weight in [0,1]
        er, eP = env_dist(e0, e1)
        Lr, LP = kappa * er, kappa * eP
        envs = [mix_env(e0, e1, t[i]) for i in range(n)]
        if it < 30:
            ok = True
            for i in range(n):
                for j in range(i + 1, n):
                    a, b = env_dist(envs[i], envs[j])
                    ok = ok and a <= Lr * D[i][j] and b <= LP * D[i][j]
            chk("T3a test family is in the class (all pairs)", ok)
        star, dep = pick(rng, n)
        pi = [rand_dist(rng, A) for _ in range(S)]
        mu = rand_dist(rng, S)
        Vs = value(*envs[star], pi, delta, mu)
        for j in dep:
            dj = D[star][j]
            U = value(*envs[j], pi, delta, mu)
            Bj = Bup(Lr, LP, dj, delta)
            chk("T3a |V(lam*) - U(lam*, lam_j)| <= B(d_j) <= Gam(d_j)", abs(Vs - U) <= Bj <= Gam(Lr, LP, dj, delta), (it,))
            if Bj > 0:
                worstB = max(worstB, abs(Vs - U) / Bj)
    out("   Lipschitz families:", n_fam, " largest |V - U|/B: %.4f" % float(worstB))


# ------------------------------------------------------------------------------------------------
# Theorem 3 (b): the joint two-state construction
# ------------------------------------------------------------------------------------------------
def joint_families(D, dep, d, Lr, LP):
    n = len(D)
    dist = [min(D[i][j] for j in dep) for i in range(n)]
    u = min(Lr * d, F(1, 2))
    e = min(LP * d, F(1))
    q0 = e / 2
    fam = {}
    for sg, name in ((1, "+"), (-1, "-")):
        fam["rA" + name] = [u + sg * min(u, Lr * t) for t in dist]
        fam["rG" + name] = [(1 - u) + sg * min(u, Lr * t) for t in dist]
        fam["q" + name] = [q0 + sg * min(q0, LP / 2 * t) for t in dist]
        fam["p" + name] = [e - (q0 + sg * min(q0, LP / 2 * t)) for t in dist]
    return fam, u, e, q0


def part_t3b():
    out("\n== Theorem 3 (b): joint construction (reward and leak at once), exact ==")
    rng = random.Random(SEEDS["T3b"])
    cov = {"L_r d >= 1/2": 0, "L_P d >= 1": 0, "L_r = 0": 0, "L_P = 0": 0, "k=1": 0, "states > 2": 0}
    n_draw = 300
    for it in range(n_draw):
        name, D = rand_metric(rng, it)
        n = len(D)
        star, dep = pick(rng, n)
        d = min(D[star][j] for j in dep)
        delta = rng.choice(DELTAS)
        Lr, LP = rng.choice(LVALS), rng.choice(LVALS)
        if it % 7 == 1:
            LP = 1 / d
        if it % 7 == 2:
            Lr = 1 / (2 * d)
        fam, u, e, q0 = joint_families(D, dep, d, Lr, LP)
        for key, f in fam.items():
            chk("T3b family in [0,1]", all(0 <= v <= 1 for v in f), key)
            if key[0] == "r":
                chk("T3b reward family L_r-Lipschitz (all pairs of the metric space)", lipschitz(f, D, Lr), key)
            else:
                chk("T3b kernel row L_P-Lipschitz in l1 (all pairs): 2|q - q'| <= L_P rho", lipschitz(f, D, LP / 2), key)
        chk("T3b the two maps coincide at EVERY deployed point",
            all(fam[k + "+"][j] == fam[k + "-"][j] for k in ("rA", "rG", "q", "p") for j in dep))
        chk("T3b at the target: (rA, rG, q, p) = (2u, 1, e, 0) and (0, 1-2u, 0, e)",
            (fam["rA+"][star], fam["rG+"][star], fam["q+"][star], fam["p+"][star]) == (2 * u, F(1), e, F(0)) and
            (fam["rA-"][star], fam["rG-"][star], fam["q-"][star], fam["p-"][star]) == (F(0), 1 - 2 * u, F(0), e))
        rJ = rho_J(Lr, LP, d, delta)
        S = rng.choice([2, 2, 3, 4, 5])
        A = 2
        ones = set(rng.sample(range(S), rng.randint(1, S - 1)))
        zeros = [s for s in range(S) if s not in ones]
        zs, os_ = rng.choice(zeros), rng.choice(sorted(ones))
        pi = [rand_dist(rng, A) for _ in range(S)]
        mu = rand_dist(rng, S, zeros=False)
        Vp, _, _ = value_vec(*two_group_env(S, A, ones, zs, os_, 2 * u, F(1), e, F(0)), pi, delta)
        Vm, _, _ = value_vec(*two_group_env(S, A, ones, zs, os_, F(0), 1 - 2 * u, F(0), e), pi, delta)
        chk("T3b values differ by exactly 2 rho_J from EVERY state", all(Vp[s] - Vm[s] == 2 * rJ for s in range(S)), (it,))
        chk("T3b hence for every initial distribution", sum(mu[s] * (Vp[s] - Vm[s]) for s in range(S)) == 2 * rJ)
        ap, gp = two_state_values(2 * u, F(1), e, F(0), delta)
        am, gm = two_state_values(F(0), 1 - 2 * u, F(0), e, delta)
        chk("T3b closed forms of the four values",
            gp == 1 / (1 - delta) and am == 0 and gm == (1 - 2 * u) / (1 - delta + delta * e) and
            ap == (2 * u + delta * e * (1 - 2 * u) / (1 - delta + delta * e)) / (1 - delta) and
            all(Vp[s] == (gp if s in ones else ap) and Vm[s] == (gm if s in ones else am) for s in range(S)))
        # the general two-state closed form against the solver, random parameters
        rA, rG, q, p = (F(rng.randint(0, 10), 10) for _ in range(4))
        Vx, _, _ = value_vec(*two_group_env(2, A, {1}, 0, 1, rA, rG, q, p), [rand_dist(rng, A), rand_dist(rng, A)], delta)
        chk("T3b general two-state value formula", tuple(Vx) == two_state_values(rA, rG, q, p, delta))
        rr, rp_ = rho_r(Lr, d, delta), rho_P(LP, d, delta)
        chk("T3b rho_J = rho_r + (1 - 2u) rho_P >= max(rho_r, rho_P)", rJ == rr + (1 - 2 * u) * rp_ and rJ >= max(rr, rp_))
        chk("T3b rho_J = N(2u, e)/2 = half the Lobel-Parr bound at twice the distance",
            2 * rJ == Nf(2 * u, e, delta) == Nf(min(2 * Lr * d, F(1)), min(2 * LP * d, F(2)) / 2, delta))
        chk("T3b rho_J <= 1/(2(1-delta)), with equality iff L_r d >= 1/2", rJ <= cap(delta) and ((rJ == cap(delta)) == (Lr * d >= F(1, 2))))
        if LP == 0:
            chk("T3b L_P = 0: rho_J = rho_r", rJ == rr)
        if Lr == 0:
            chk("T3b L_r = 0: rho_J = rho_P", rJ == rp_)
        cov["L_r d >= 1/2"] += (Lr * d >= F(1, 2))
        cov["L_P d >= 1"] += (LP * d >= 1)
        cov["L_r = 0"] += (Lr == 0)
        cov["L_P = 0"] += (LP == 0)
        cov["k=1"] += (len(dep) == 1)
        cov["states > 2"] += (S > 2)
    out("   draws:", n_draw, " coverage:", cov)


# ------------------------------------------------------------------------------------------------
# Theorem 3 (c): exact minimax identification error; the plug-in
# ------------------------------------------------------------------------------------------------
def part_t3c():
    out("\n== Theorem 3 (c): R_id = rho_J; the plug-in has worst error B(d) <= 2 rho_J ==")
    rng = random.Random(SEEDS["T3c"])
    # (i) inequalities between the formulas, exact
    vals = [F(0), F(1, 1000), F(1, 100), F(1, 20), F(1, 10), F(1, 4), F(1, 2), F(3, 4), F(1), F(3, 2), F(2), F(5), F(100)]
    cnt = 0
    for delta in DELTAS + [F(1, 1000), F(3, 4)]:
        for x in vals:          # L_r d
            for y in vals + [1 - delta]:      # L_P d
                cnt += 1
                rJ = rho_J(x, y, F(1), delta)
                B = Bup(x, y, F(1), delta)
                c = cap(delta)
                chk("T3c rho_J <= min(c, B)", rJ <= min(c, B), (delta, x, y))
                chk("T3c B <= 2 rho_J", B <= 2 * rJ, (delta, x, y))
                chk("T3c B <= Gam (first-order bound)", B <= Gam(x, y, F(1), delta))
                chk("T3c max(rho_r, rho_P) <= rho_J", max(rho_r(x, F(1), delta), rho_P(y, F(1), delta)) <= rJ)
                if x <= F(1, 2) and y <= 1:
                    chk("T3c uncapped range: B/rho_J = (1-delta+delta e)/(1-delta+delta e/2)",
                        (x == 0 and y == 0) or B * (1 - delta + delta * y / 2) == rJ * (1 - delta + delta * y))
                if x == 0 and y == 0:
                    chk("T3c fixed environment: all zero", rJ == 0 and B == 0)
    for it in range(4000):
        delta = F(rng.randint(1, 999), 1000)
        x = F(rng.randint(0, 3000), 1000) * rng.choice([F(1), F(1, 100), 1 - delta])
        y = F(rng.randint(0, 3000), 1000) * rng.choice([F(1), F(1, 100), 1 - delta, F(10)])
        rJ, B = rho_J(x, y, F(1), delta), Bup(x, y, F(1), delta)
        chk("T3c random: rho_J <= min(c, B) <= B <= 2 rho_J and B <= Gam",
            rJ <= min(cap(delta), B) <= B <= 2 * rJ and B <= Gam(x, y, F(1), delta))
    chk("T3c factor 2 is reached: L_r = 0, L_P d >= 2, delta <= 1/2",
        min(cap(F(1, 3)), Bup(F(0), F(2), F(1), F(1, 3))) == 2 * rho_J(F(0), F(2), F(1), F(1, 3)))
    out("   exact grid points:", cnt, " and 4000 random points")
    # (ii) the plug-in is exactly B(d) wrong on a map of the class (every start state)
    for it in range(150):
        name, D = rand_metric(rng, it)
        n = len(D)
        star, dep = pick(rng, n)
        near = min(dep, key=lambda j: D[star][j])
        d = D[star][near]
        delta = rng.choice(DELTAS)
        Lr, LP = rng.choice(LVALS), rng.choice(LVALS)
        a, x = min(Lr * d, F(1)), min(LP * d / 2, F(1))
        tr = [min(a, Lr * D[i][near]) for i in range(n)]
        tp = [min(x, LP / 2 * D[i][near]) for i in range(n)]
        fams = {"rA": [a - v for v in tr], "rG": [1 - v for v in tr], "q": [x - v for v in tp], "p": tp}
        chk("T3c plug-in example is in the class",
            all(0 <= v <= 1 for f in fams.values() for v in f) and lipschitz(fams["rA"], D, Lr) and lipschitz(fams["rG"], D, Lr)
            and lipschitz(fams["q"], D, LP / 2) and lipschitz(fams["p"], D, LP / 2))
        Un = two_state_values(fams["rA"][near], fams["rG"][near], fams["q"][near], fams["p"][near], delta)
        Vs = two_state_values(fams["rA"][star], fams["rG"][star], fams["q"][star], fams["p"][star], delta)
        chk("T3c plug-in error = B(d) from both states", Un[0] - Vs[0] == Un[1] - Vs[1] == Bup(Lr, LP, d, delta), (it,))
    # (iii) two states, one action: the identified set is a box; its value range is attained at vertices
    worst = F(0)
    n_box = 250
    eq_cases = 0
    for it in range(n_box):
        name, D = rand_metric(rng, it)
        n = len(D)
        star, dep = pick(rng, n)
        d = min(D[star][j] for j in dep)
        delta = rng.choice(DELTAS)
        Lr, LP = rng.choice(LVALS[1:]), rng.choice(LVALS[1:])
        mu = rand_dist(rng, 2)
        worst_data = (it % 4 == 0)
        if worst_data:
            u, e = min(Lr * d, F(1, 2)), min(LP * d, F(1))
            data = {"rA": [u] * n, "rG": [1 - u] * n, "q": [e / 2] * n, "p": [e / 2] * n}
        else:
            data = {"rA": mcshane(rng, D, Lr), "rG": mcshane(rng, D, Lr), "q": mcshane(rng, D, LP / 2), "p": mcshane(rng, D, LP / 2)}
        box = {}
        for key, f in data.items():
            Lc = Lr if key[0] == "r" else LP / 2
            box[key] = t1_formula(Lc, [D[star][j] for j in dep], [f[j] for j in dep])
            chk("T3c box contains the truth", box[key][0] <= f[star] <= box[key][1])
        vals_ = []
        for corner in itertools.product((0, 1), repeat=4):
            pa = [box[k][c] for k, c in zip(("rA", "rG", "q", "p"), corner)]
            va, vg = two_state_values(*pa, delta)
            vals_.append(mu[0] * va + mu[1] * vg)
        lo, hi = min(vals_), max(vals_)
        for _ in range(6):   # interior points do not leave the vertex range
            pa = [box[k][0] + F(rng.randint(0, 10), 10) * (box[k][1] - box[k][0]) for k in ("rA", "rG", "q", "p")]
            va, vg = two_state_values(*pa, delta)
            chk("T3c value over the box stays within the vertex range", lo <= mu[0] * va + mu[1] * vg <= hi)
        rJ = rho_J(Lr, LP, d, delta)
        chk("T3c radius of the identified set <= rho_J(d)", (hi - lo) / 2 <= rJ, (it,))
        if worst_data:
            chk("T3c worst data: radius = rho_J(d) exactly", (hi - lo) / 2 == rJ, (it,))
            eq_cases += 1
        if rJ > 0:
            worst = max(worst, (hi - lo) / 2 / rJ)
    out("   two-state boxes:", n_box, "(worst data in %d of them): largest radius/rho_J = %.4f" % (eq_cases, float(worst)))
    # (iv) general states and actions: any two environments compatible with the data are within 2 rho_J in value
    pairs = 0
    worstp = F(0)
    for it in range(120):
        name, D = rand_metric(rng, it)
        n = len(D)
        S, A = rng.randint(2, 4), rng.randint(1, 2)
        delta = rng.choice(DELTAS)
        e0, e1 = rand_env(rng, S, A), rand_env(rng, S, A)
        kappa = rng.choice([F(1, 2), F(1), F(3)])
        anchor = rng.randrange(n)
        envs = [mix_env(e0, e1, min(F(1), kappa * D[i][anchor])) for i in range(n)]
        er, eP = env_dist(e0, e1)
        Lr, LP = kappa * er, kappa * eP
        star, dep = pick(rng, n)
        d = min(D[star][j] for j in dep)
        near = min(dep, key=lambda j: D[star][j])
        cands = [envs[star]]
        for trial in range(18):
            base = rng.choice([envs[star], envs[near]])
            cand = mix_env(base, rand_env(rng, S, A), rng.choice([F(0), F(1, 50), F(1, 10), F(1, 4), F(1, 2), F(1)]))
            ok = True
            for j in dep:
                a, b = env_dist(cand, envs[j])
                ok = ok and a <= Lr * D[star][j] and b <= LP * D[star][j]
            if ok:
                cands.append(cand)
        pi = [rand_dist(rng, A) for _ in range(S)]
        Vs = [value_vec(c[0], c[1], pi, delta)[0] for c in cands]
        rJ = rho_J(Lr, LP, d, delta)
        for i in range(len(cands)):
            for j in range(i + 1, len(cands)):
                a, b = env_dist(cands[i], cands[j])
                chk("T3c compatible environments are within (2 L_r d, 2 L_P d) of each other", a <= min(2 * Lr * d, 1) and b <= min(2 * LP * d, 2))
                gap = max(abs(Vs[i][s] - Vs[j][s]) for s in range(S))
                chk("T3c their values differ by at most 2 rho_J(d)", gap <= 2 * rJ, (it,))
                pairs += 1
                if rJ > 0:
                    worstp = max(worstp, gap / (2 * rJ))
    out("   general environments: %d compatible pairs, largest gap/(2 rho_J) = %.4f" % (pairs, float(worstp)))
    # (v) one state
    chk("T3c one state: Theorem 1 with data 1/2 gives radius rho_r (kernel channel absent)",
        (t1_formula(F(2), [F(1, 10)], [F(1, 2)])[1] - t1_formula(F(2), [F(1, 10)], [F(1, 2)])[0]) / 2 / (1 - F(9, 10)) == rho_r(F(2), F(1, 10), F(9, 10)))
    # (vi) floating-point search for the largest ratios
    top1 = top2 = 0.0
    for it in range(300000):
        delta = rng.uniform(0.001, 0.999)
        x = 10 ** rng.uniform(-4, 1.5)
        y = 10 ** rng.uniform(-4, 1.5)
        if it % 3 == 0:
            x = 0.0
        u, e = min(x, 0.5), min(y, 1.0)
        rJ = ((1 - delta) * u + delta * e / 2) / ((1 - delta) * (1 - delta + delta * e))
        a, xx = min(x, 1.0), min(y / 2, 1.0)
        B = ((1 - delta) * a + delta * xx) / ((1 - delta) * (1 - delta + delta * xx))
        top1 = max(top1, B / rJ)
        top2 = max(top2, min(1 / (2 * (1 - delta)), B) / rJ)
    chk("T3c search: B/rho_J <= 2", top1 <= 2 + 1e-9)
    out("   search (300000 points): largest B/rho_J = %.4f, largest min(c, B)/rho_J = %.4f (bound 2)" % (top1, top2))


# ------------------------------------------------------------------------------------------------
# Theorem 4
# ------------------------------------------------------------------------------------------------
def compositions(n, k):
    if k == 1:
        yield (n,)
        return
    for i in range(n + 1):
        for rest in compositions(n - i, k - 1):
            yield (i,) + rest


def part_t4():
    out("\n== Theorem 4 (generative samples) ==")
    rng = random.Random(SEEDS["T4"])
    for it in range(500):
        S, A = rng.randint(1, 12), rng.randint(1, 6)
        n = rng.choice([1, 10, 100, 5000, 10 ** 6])
        eta = rng.choice([0.5, 0.1, 0.05, 0.01, 1e-6])
        er = math.sqrt(math.log(4 * S * A / eta) / (2 * n))
        eP = math.sqrt(2 * (S * math.log(2) + math.log(2 * S * A / eta)) / n)
        fail_r = S * A * 2 * math.exp(-2 * n * er * er)
        fail_P = S * A * (2 ** S - 2) * math.exp(-n * eP * eP / 2)
        chk("T4 reward failure = eta/2, kernel failure <= eta/2", abs(fail_r - eta / 2) <= 1e-9 * eta and fail_P <= eta / 2 * (1 + 1e-9))
        dl = rng.choice([0.01, 0.5, 0.9, 0.99])
        Lrd, LPd = rng.choice([0, 0.01, 0.3, 2.0]), rng.choice([0, 0.01, 0.3, 3.0])

        def Nn(a, x):
            return ((1 - dl) * a + dl * x) / ((1 - dl) * (1 - dl + dl * x))

        one = Nn(min(Lrd + er, 1), min((LPd + eP) / 2, 1))
        two = Nn(min(Lrd, 1), min(LPd / 2, 1)) + Nn(min(er, 1), min(eP / 2, 1))
        three = min(1 / (1 - dl), Lrd / (1 - dl) + dl * LPd / (2 * (1 - dl) ** 2)) + (er + dl * eP / (2 * (1 - dl))) / (1 - dl)
        chk("T4 chain: single formula <= B + N(stat) <= Gam + first-order statistical term",
            one <= two * (1 + 1e-12) and two <= three * (1 + 1e-12))
    for it in range(2000):   # the two facts behind the chain, exact
        delta = F(rng.randint(1, 999), 1000)
        a1, a2, x1, x2 = (F(rng.randint(0, 150), 100) for _ in range(4))
        chk("T4 exact: N(min(a1+a2,1), min(x1+x2,1)) <= N(min(a1,1), min(x1,1)) + N(min(a2,1), min(x2,1))",
            Nf(min(a1 + a2, 1), min(x1 + x2, 1), delta) <= Nf(min(a1, 1), min(x1, 1), delta) + Nf(min(a2, 1), min(x2, 1), delta))
    # l1 deviation inequality and Hoeffding, exact enumeration
    worst = 0.0
    ncase = 0
    for S in (2, 3, 4):
        plist = [[1.0 / S] * S, [0.9] + [0.1 / (S - 1)] * (S - 1), [0.5, 0.5] + [0.0] * (S - 2)]
        for _ in range(4):
            c = [rng.random() ** 2 for _ in range(S)]
            plist.append([x / sum(c) for x in c])
        for p in plist:
            for n in ([1, 2, 3, 5, 8, 13, 21, 34] if S < 4 else [1, 2, 3, 5, 8, 13]):
                rows = []
                for xs in compositions(n, S):
                    pr = math.factorial(n)
                    for x in xs:
                        pr //= math.factorial(x)
                    pr = float(pr)
                    for x, pj in zip(xs, p):
                        pr *= pj ** x
                    if pr > 0:
                        rows.append((sum(abs(x / n - pj) for x, pj in zip(xs, p)), pr))
                rows.sort(reverse=True)
                tail = 0.0
                i = 0
                while i < len(rows):
                    eps = rows[i][0]
                    while i < len(rows) and rows[i][0] >= eps - 1e-13:
                        tail += rows[i][1]
                        i += 1
                    if eps > 1e-12:
                        b = (2 ** S - 2) * math.exp(-n * eps * eps / 2)
                        chk("T4 l1 deviation inequality (exact enumeration)", tail <= b * (1 + 1e-9))
                        worst = max(worst, tail / b)
                ncase += 1
    out("   l1 deviation inequality: %d cases enumerated, largest tail/bound = %.4f" % (ncase, worst))
    worst = 0.0
    for p in (0.5, 0.3, 0.1, 0.02, 0.9):
        for n in (1, 2, 5, 10, 30, 100):
            pmf = [math.comb(n, x) * p ** x * (1 - p) ** (n - x) for x in range(n + 1)]
            for x0 in range(n + 1):
                t = abs(x0 / n - p)
                if t > 1e-12:
                    tail = sum(pmf[x] for x in range(n + 1) if abs(x / n - p) >= t - 1e-13)
                    chk("T4 Hoeffding (exact enumeration)", tail <= 2 * math.exp(-2 * n * t * t) * (1 + 1e-9))
                    worst = max(worst, tail / (2 * math.exp(-2 * n * t * t)))
    out("   Hoeffding: largest tail/bound = %.4f" % worst)
    # Monte Carlo of the whole upper bound (single formula)
    S, A, n, eta, reps = 3, 2, 200, 0.1, 300
    viol = 0
    worst = 0.0
    for fam in range(3):
        delta = [0.5, 0.8, 0.9][fam]
        e0 = rand_env(rng, S, A)
        e1 = mix_env(e0, rand_env(rng, S, A), F(1, 5))
        Lr, LP = (float(v) for v in env_dist(e0, e1))      # linear family on [0,1] between e0 and e1
        lj, ls = F(3, 10), F(1, 2)
        dj = float(abs(ls - lj))
        envj, envs = mix_env(e0, e1, lj), mix_env(e0, e1, ls)
        pi = [rand_dist(rng, A) for _ in range(S)]
        mu = rand_dist(rng, S)
        Vstar = float(value(*envs, pi, F(delta).limit_denominator(100), mu))
        er = math.sqrt(math.log(4 * S * A / eta) / (2 * n))
        eP = math.sqrt(2 * (S * math.log(2) + math.log(2 * S * A / eta)) / n)
        a, x = min(Lr * dj + er, 1.0), min((LP * dj + eP) / 2, 1.0)
        bound = ((1 - delta) * a + delta * x) / ((1 - delta) * (1 - delta + delta * x))
        rj = [[float(v) for v in row] for row in envj[0]]
        Pj = [[[float(v) for v in dist] for dist in row] for row in envj[1]]
        pif = [[float(v) for v in row] for row in pi]
        muf = [float(v) for v in mu]
        for _ in range(reps):
            rh = [[sum(1 for _ in range(n) if rng.random() < rj[s][a_]) / n for a_ in range(A)] for s in range(S)]
            Ph = []
            for s in range(S):
                row = []
                for a_ in range(A):
                    draws = rng.choices(range(S), weights=Pj[s][a_], k=n)
                    row.append([draws.count(u) / n for u in range(S)])
                Ph.append(row)
            err = abs(value(rh, Ph, pif, delta, muf) - Vstar)
            viol += (err > bound)
            worst = max(worst, err / bound)
    chk("T4 Monte Carlo: violation frequency <= eta", viol / (3 * reps) <= eta, viol)
    out("   Monte Carlo (3 families, %d runs each, n=%d, eta=%.2f): violations %d, largest error/bound = %.4f" % (reps, n, eta, viol, worst))
    # lower bound, third term: rewards free of state and action give n |St| |Ac| draws
    Sx, Ax, nx, delta, Lr, dd = 3, 2, 50, F(9, 10), F(1), [F(1, 10), F(3, 10)]
    lo32, hi32 = bracket(F(1, 32), [nx * Sx * Ax] * 2, [Lr * x for x in dd])
    third = min(lo32, F(1, 4)) / (2 * (1 - delta))
    chk("T4 lower bound, statistical term in range", 0 < third <= 1 / (8 * (1 - delta)))
    out("   third term, example (|St|=3, |Ac|=2, n=50, L_r=1, d=(0.1,0.3), delta=0.9): %.4f" % float(third))


# ------------------------------------------------------------------------------------------------
# Proposition 5: the largest certifiable step
# ------------------------------------------------------------------------------------------------
def part_p5():
    out("\n== Proposition 5 (how far one step can go), exact ==")
    rng = random.Random(SEEDS["P5"])
    branch = {"B": 0, "C": 0, "infinite": 0}
    branchp = {"B'": 0, "C'": 0, "infinite": 0}
    n_draw = 3000
    for it in range(n_draw):
        delta = rng.choice(DELTAS + [F(1, 20), F(19, 20), F(3, 10)])
        Lr = rng.choice([F(0), F(0), F(1, 100), F(1, 10), F(1, 2), F(1), F(5)])
        LP = rng.choice([F(0), F(1, 10), F(1, 2), F(1), F(5), F(50)])
        c = cap(delta)
        eps = c * rng.choice([F(k, 40) for k in range(0, 41)] + [F(1, 1000), F(999, 1000), delta, delta / 2, F(3, 2)])
        tau = 2 * eps * (1 - delta)
        s = s_star(eps, Lr, LP, delta)
        # definition: s* = sup of the steps with rho_J <= eps
        if s == INF:
            branch["infinite"] += 1
            for t in (F(1, 100), F(1), F(100), F(10 ** 6)):
                chk("P5 s* infinite: rho_J(t) <= eps for all t", rho_J(Lr, LP, t, delta) <= eps, (delta, Lr, LP, eps))
        else:
            in_B = LP * (tau - delta) <= 2 * (1 - delta) * Lr
            branch["B" if in_B else "C"] += 1
            chk("P5 rho_J(s*) = eps", rho_J(Lr, LP, s, delta) == eps, (delta, Lr, LP, eps))
            chk("P5 at s*: L_r s* <= 1/2 and (branch B: L_P s* <= 1; branch C: L_P s* >= 1)",
                Lr * s <= F(1, 2) and ((LP * s <= 1) if in_B else (LP * s >= 1)))
            for k in range(0, 31):
                t = s * F(k, 10)
                chk("P5 rho_J(t) <= eps exactly when t <= s*", (rho_J(Lr, LP, t, delta) <= eps) == (t <= s), (delta, Lr, LP, eps, k))
            t = s + F(1, 10 ** 9)
            chk("P5 just beyond s* the error exceeds eps", rho_J(Lr, LP, t, delta) > eps)
            if LP * (tau - delta) == 2 * (1 - delta) * Lr and Lr > 0:
                chk("P5 the two branches agree on their border", (tau - delta) / (2 * (1 - delta) * Lr) == s == 1 / LP)
        if eps < c and LP == 0 and Lr > 0:
            chk("P5 reward channel alone: s* = eps (1-delta)/L_r", s == eps * (1 - delta) / Lr)
        if eps < c and Lr == 0 and LP > 0 and tau < delta:
            chk("P5 transition channel alone: s* = 2 eps (1-delta)^2/(delta L_P (1 - 2 eps (1-delta)))",
                s == 2 * eps * (1 - delta) ** 2 / (delta * LP * (1 - 2 * eps * (1 - delta))))
        # the plug-in certificate
        sp = s_plug(eps, Lr, LP, delta)
        if sp == INF:
            branchp["infinite"] += 1
            for t in (F(1, 100), F(1), F(100), F(10 ** 6)):
                chk("P5 s_plug infinite: min(c, B(t)) <= eps for all t", min(c, Bup(Lr, LP, t, delta)) <= eps)
        else:
            in_B = LP * (tau - 2 * delta) <= 4 * (1 - delta) * Lr
            branchp["B'" if in_B else "C'"] += 1
            chk("P5 B(s_plug) = eps", Bup(Lr, LP, sp, delta) == eps, (delta, Lr, LP, eps))
            for k in range(0, 31):
                t = sp * F(k, 10)
                chk("P5 B(t) <= eps exactly when t <= s_plug", (Bup(Lr, LP, t, delta) <= eps) == (t <= sp))
            chk("P5 just beyond s_plug the plug-in bound exceeds eps", Bup(Lr, LP, sp + F(1, 10 ** 9), delta) > eps)
        # sandwich
        shalf = s_star(eps / 2, Lr, LP, delta)
        chk("P5 s*(eps/2) <= s_plug(eps) <= s*(eps)", shalf <= sp <= s, (delta, Lr, LP, eps))
        if s != INF and sp != INF and tau > 0 and LP * (tau - delta) <= 2 * (1 - delta) * Lr and LP * (tau - 2 * delta) <= 4 * (1 - delta) * Lr:
            ratio = s / sp
            chk("P5 ratio s*/s_plug = [2(1-d)L_r + d L_P (1-tau/2)]/[2(1-d)L_r + d L_P (1-tau)] <= (1-tau/2)/(1-tau)",
                ratio == (2 * (1 - delta) * Lr + delta * LP * (1 - tau / 2)) / (2 * (1 - delta) * Lr + delta * LP * (1 - tau))
                and 1 <= ratio <= (1 - tau / 2) / (1 - tau))
        # number of steps on a line of length Dlen
        if s != INF and s > 0:
            Dlen = F(rng.randint(1, 500), 100)
            N = math.ceil(Dlen / s)
            chk("P5 ceil(D/s*) equal steps of length D/N are certifiable", Dlen / N <= s and rho_J(Lr, LP, Dlen / N, delta) <= eps)
            chk("P5 fewer steps cannot cover D", (N - 1) * s < Dlen)
    out("   draws:", n_draw, " branches of s*:", branch, " branches of s_plug:", branchp)
    # chain lemma in a metric space: distance from the start <= sum of the step lengths
    for it in range(300):
        name, D = rand_metric(rng, it)
        n = len(D)
        order = rng.sample(range(n), rng.randint(2, min(n, 10)))
        steps = [min(D[order[i]][order[j]] for j in range(i)) for i in range(1, len(order))]
        chk("P5 chain lemma: rho(lam_0, lam_N) <= sum of step lengths", D[order[0]][order[-1]] <= sum(steps))
        chk("P5 chain lemma for every intermediate point", all(D[order[0]][order[i]] <= sum(steps[:i]) for i in range(1, len(order))))
    # part (e): one constant environment under which no step of length >= d0 can be certified at any stage
    n_e = 200
    for it in range(n_e):
        name, D = rand_metric(rng, it)
        n = len(D)
        delta = rng.choice(DELTAS)
        Lr, LP = rng.choice(LVALS), rng.choice(LVALS)
        d0 = rng.choice([F(1, 20), F(1, 8), F(1, 4), F(1, 2)])
        u0, e0 = min(Lr * d0, F(1, 2)), min(LP * d0, F(1))
        q0 = e0 / 2
        star, dep = pick(rng, n)
        dist = [min(D[i][j] for j in dep) for i in range(n)]
        d = dist[star]
        fam = {}
        for sg, nm in ((1, "+"), (-1, "-")):
            fam["rA" + nm] = [u0 + sg * min(u0, Lr * t) for t in dist]
            fam["rG" + nm] = [(1 - u0) + sg * min(u0, Lr * t) for t in dist]
            fam["q" + nm] = [q0 + sg * min(q0, LP / 2 * t) for t in dist]
            fam["p" + nm] = [q0 - sg * min(q0, LP / 2 * t) for t in dist]
        chk("P5(e) the two maps are in the class (all pairs) and equal the constant environment at every deployed point",
            all(0 <= v <= 1 for f in fam.values() for v in f)
            and all(lipschitz(fam[k], D, Lr) for k in ("rA+", "rA-", "rG+", "rG-"))
            and all(lipschitz(fam[k], D, LP / 2) for k in ("q+", "q-", "p+", "p-"))
            and all((fam["rA" + nm][j], fam["rG" + nm][j], fam["q" + nm][j], fam["p" + nm][j]) == (u0, 1 - u0, q0, q0) for nm in "+-" for j in dep))
        Vp = two_state_values(fam["rA+"][star], fam["rG+"][star], fam["q+"][star], fam["p+"][star], delta)
        Vm = two_state_values(fam["rA-"][star], fam["rG-"][star], fam["q-"][star], fam["p-"][star], delta)
        v, y = min(u0, Lr * d), min(q0, LP * d / 2)
        h = (v + delta * y * (1 - 2 * u0) / (1 - delta + 2 * delta * q0)) / (1 - delta)
        chk("P5(e) half-gap formula h(d) from both states", Vp[0] - Vm[0] == Vp[1] - Vm[1] == 2 * h, (it,))
        chk("P5(e) h(d) <= rho_J(d) (consistent with Theorem 3 (c))", h <= rho_J(Lr, LP, d, delta))
        if d >= d0:
            chk("P5(e) for a step of length >= d0 the half-gap is exactly rho_J(d0)", h == rho_J(Lr, LP, d0, delta), (it,))
        # the constant map itself is in the class and the solver agrees with the closed form (states 2..4)
        S = rng.choice([2, 3, 4])
        ones = set(rng.sample(range(S), rng.randint(1, S - 1)))
        zeros = [s for s in range(S) if s not in ones]
        pi = [rand_dist(rng, 2) for _ in range(S)]
        zs, os_ = rng.choice(zeros), rng.choice(sorted(ones))
        Wp, _, _ = value_vec(*two_group_env(S, 2, ones, zs, os_, fam["rA+"][star], fam["rG+"][star], fam["q+"][star], fam["p+"][star]), pi, delta)
        Wm, _, _ = value_vec(*two_group_env(S, 2, ones, zs, os_, fam["rA-"][star], fam["rG-"][star], fam["q-"][star], fam["p-"][star]), pi, delta)
        chk("P5(e) the same gap from every state of a larger state space", all(Wp[s] - Wm[s] == 2 * h for s in range(S)))
    out("   part (e): %d draws on the three kinds of metric" % n_e)
    # counting argument of part (e): floor(D/d0) + 1 = ceil(D/s*) for d0 slightly above s*
    for it in range(500):
        s = F(rng.randint(1, 400), 1000)
        Dlen = F(rng.randint(1, 3000), 1000) if it % 3 else s * rng.randint(1, 9)
        d0 = s * (1 + F(1, 10 ** 7))
        chk("P5(e) floor(D/d0) + 1 = ceil(D/s*) for d0 just above s*", math.floor(Dlen / d0) + 1 == math.ceil(Dlen / s))


# ------------------------------------------------------------------------------------------------
# Numbers of the worked examples
# ------------------------------------------------------------------------------------------------
def part_numbers():
    out("\n== Numbers of the worked examples ==")
    n, Ld = [1000, 100], [F(3, 10), F(1, 10)]
    chk("EX one state: G(0.15) = 1/4 so D_{1/4} = 0.15; 0.15 = 0.10 + 0.05", G(F(15, 100), n, Ld) == F(1, 4) and F(15, 100) == F(1, 10) + F(1, 20))
    lo, hi = bracket(F(1, 4), n, [F(12, 100), F(1, 10)])
    root = (260 + math.sqrt(940)) / 2200
    chk("EX one state, second case: D_{1/4} = (260 + sqrt 940)/2200 = 0.13212, both used", abs(float(lo) - root) < 1e-12 and lo > F(12, 100))
    out("   one state: D_{1/4} = 0.15 exactly; second case %.6f" % float(lo))
    delta, LP, d = F(9, 10), F(1, 2), F(1, 10)
    rJ, B, Gm = rho_J(F(0), LP, d, delta), Bup(F(0), LP, d, delta), Gam(F(0), LP, d, delta)
    chk("EX two states (delta 0.9, L_P 0.5, d 0.1): R_id = 45/29, plug-in bound 90/49, first-order bound 9/4",
        rJ == F(45, 29) and B == F(90, 49) and Gm == F(9, 4))
    out("   two states: R_id = rho_J = %s = %.4f; plug-in B = %s = %.4f; first-order Gam = %s = %.2f; B/rho_J = %.4f"
        % (rJ, float(rJ), B, float(B), Gm, float(Gm), float(B / rJ)))
    # safe-step example 1 (annual): delta 0.95, L_r 0, L_P 1/2, eps = 1/2 = 2.5 percent of the value range 20
    delta, Lr, LP, eps = F(19, 20), F(0), F(1, 2), F(1, 2)
    s, sp = s_star(eps, Lr, LP, delta), s_plug(eps, Lr, LP, delta)
    chk("EX step 1: value range 20, eps is 2.5 percent, tau = 1/20", 1 / (1 - delta) == 20 and eps * (1 - delta) == F(1, 40) and 2 * eps * (1 - delta) == F(1, 20))
    chk("EX step 1: s* = 2/361, s_plug = 4/741", s == F(2, 361) and sp == F(4, 741))
    chk("EX step 1: 181 steps necessary and sufficient for length 1; 186 with the plug-in", math.ceil(1 / s) == 181 and math.ceil(1 / sp) == 186)
    chk("EX step 1: rho_J(s*) = eps, B(s_plug) = eps", rho_J(Lr, LP, s, delta) == eps and Bup(Lr, LP, sp, delta) == eps)
    chk("EX step 1: kernel movement per step L_P s* = 1/361", LP * s == F(1, 361))
    out("   step example 1: s* = %s = %.6f (%d steps for length 1), s_plug = %s = %.6f (%d steps), L_P s* = %s"
        % (s, float(s), math.ceil(1 / s), sp, float(sp), math.ceil(1 / sp), LP * s))
    # safe-step example 2 (quarterly): delta 0.99, L_r 1/10, L_P 1/2, eps = 5/2 = 2.5 percent of the value range 100
    delta, Lr, LP, eps = F(99, 100), F(1, 10), F(1, 2), F(5, 2)
    s, sp = s_star(eps, Lr, LP, delta), s_plug(eps, Lr, LP, delta)
    chk("EX step 2: value range 100, eps is 2.5 percent, tau = 1/20", 1 / (1 - delta) == 100 and eps * (1 - delta) == F(1, 40))
    chk("EX step 2: s* = 2/1889, s_plug = 4/3877", s == F(2, 1889) and sp == F(4, 3877))
    chk("EX step 2: 945 steps necessary and sufficient; 970 with the plug-in", math.ceil(1 / s) == 945 and math.ceil(1 / sp) == 970)
    chk("EX step 2: rho_J(s*) = eps, B(s_plug) = eps", rho_J(Lr, LP, s, delta) == eps and Bup(Lr, LP, sp, delta) == eps)
    s0 = s_star(eps, F(0), LP, delta)
    chk("EX step 2 without the reward channel: s* = 2/1881, 941 steps", s0 == F(2, 1881) and math.ceil(1 / s0) == 941)
    out("   step example 2: s* = %s = %.6f (%d steps), s_plug = %s = %.6f (%d steps); with L_r = 0: s* = %s (%d steps)"
        % (s, float(s), math.ceil(1 / s), sp, float(sp), math.ceil(1 / sp), s0, math.ceil(1 / s0)))
    # small-tau approximation quoted in the text
    approx = eps * (1 - delta) ** 2 / ((1 - delta) * Lr + delta * LP / 2)
    chk("EX step 2: first-order formula eps (1-delta)^2/((1-delta) L_r + delta L_P/2) is within 6 percent below s*",
        approx <= s <= approx * F(106, 100))
    out("   first-order formula for example 2: %.6f (exact %.6f)" % (float(approx), float(s)))


def main():
    low_priority()
    out("python", sys.version.split()[0], " seeds:", SEEDS)
    part_t1()
    part_t2()
    part_lp()
    part_t3b()
    part_t3c()
    part_t4()
    part_p5()
    part_numbers()
    out("\n== Summary ==")
    groups = {}
    for k, v in COUNT.items():
        groups[k.split()[0]] = groups.get(k.split()[0], 0) + v
    out("   checks by group:", groups)
    out("   distinct check names:", len(COUNT), " total checks:", sum(COUNT.values()), " failures:", len(FAILS))
    if FAILS:
        for f in FAILS[:60]:
            out("   FAILED:", f)
        out("CHECK V2: FAILURES")
    else:
        out("CHECK V2: ALL PASSED")


if __name__ == "__main__":
    main()
