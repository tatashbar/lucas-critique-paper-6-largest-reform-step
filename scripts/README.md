# Programs

Python 3.11. No third-party package. Run in this folder. Each program runs in one process, sets its own priority
to below normal, prints its seeds, and writes everything it prints to a text file next to itself
(`check_all_v2_output.txt`, `check_reader2_output.txt`). The saved outputs of the runs of 4 December 2026 are in
`outputs/`, with the times of the runs in `outputs/run_times.txt`.

| Command | What it checks | Expected last line | Time |
|---|---|---|---|
| `python -X utf8 -B check_all_v2.py` | every formula of Theorems 1 to 4 and of Proposition 5, and every number of the examples; 275,537 checks, seeds 126101 to 126107 | `CHECK V2: ALL PASSED` | about 2 minutes |
| `python -X utf8 -B check_reader2.py` | the same statements again, written independently of the first program for the second reading of the proofs; 346,273 checks, seeds 4120401 to 4120408 and 4120410 | `READER2 CHECK: ALL PASSED` | about 3 minutes |

Arithmetic: exact rational (`fractions.Fraction`) wherever the statement is rational; floating point only where a
logarithm, a square root or an exponential enters.

Policy spaces in the tests: finite metric spaces, with the Lipschitz conditions tested for all pairs of points.
First program: a grid on the line, points of the plane with the maximum norm, random weighted trees with the path
metric. Second program: the line, the plane with the sum norm and with the maximum norm, random shortest-path
metrics, star metrics, the Hamming cube, the discrete metric.

## Names used inside the programs

The statements have the same numbers in the programs and in the paper (Theorems 1 to 4, Proposition 5, facts N1
to N3). The section numbers printed by the programs differ from those of the paper:

| In the programs | In the paper |
|---|---|
| Section 1 (setting, `N(a, x)`, facts N1 to N3) | Section 2 |
| Section 4, Examples 1 and 2 | Section 4 |
| Section 5, the remark on the robust interval | Section 7, "Robust evaluation" |
| Section 6, worked examples | Section 7, worked examples |

In the programs `Gam` is the bound written with the capital Greek letter gamma in the paper, `lam` is the policy,
`St` and `Ac` are the state and action spaces.

## What each part of `check_all_v2.py` checks

| Part | Statement | What is checked |
|---|---|---|
| `part_t1` | Theorem 1 | 240 instances on the three metrics. The two extremal maps are Lipschitz, lie in `[0, 1]`, pass through the data and attain the end points. The interval is recomputed by a second method (shortest paths in the system of constraints). Half-width. The remark on data outside the class |
| `part_t2` | Theorem 2 | 300 instances. The solution of `G(D) = c'`. Exact identities for the bias and the variance of the linear estimator. Exact mean squared error at 10 admissible maps per instance. The scaling step `G(tD) >= t^2 G(D)`. The chain with the factor `4 sqrt 2`. The Kullback-Leibler bound on a grid. Exact total variation on 5 small designs (the Le Cam step). Limits |
| `part_lp` | Theorem 3 (a), facts N1 to N3 | 400 random pairs of environments with 2 to 5 states, random policies, values solved exactly: every step of the proof and the bound at every state. The two forms of `N`. Monotonicity, subadditivity, the first-order bound and the example that attains the bound on 3000 exact draws. 150 Lipschitz families on the three metrics |
| `part_t3b` | Theorem 3 (b) | 300 draws on the three metrics. The eight functions lie in `[0, 1]`, are Lipschitz for all pairs of points, and agree at every deployed point. Chains with 2 to 5 states solved exactly under random policies: the values differ by `2 rho_J(d)` from every state. The identities for `rho_J` |
| `part_t3c` | Theorem 3 (c) | The chain `rho_J <= min{c, B} <= B <= 2 rho_J` on 1820 exact grid points and 4000 exact random points; the factor 2 at the stated point. 150 maps on which the plug-in is wrong by exactly `B(d)`. 250 two-state instances in which the set of compatible environments is a box and the range of values is computed exactly. 8624 pairs of compatible environments with 2 to 4 states. A search of 300,000 points for the largest ratio `B/rho_J` |
| `part_t4` | Theorem 4 | The constants and the union bound on 500 settings. The chain of three lines. The two concentration inequalities by exact enumeration (154 cases). A Monte Carlo run of the whole bound (3 families, 300 runs each). The lower-bound formula |
| `part_p5` | Proposition 5 | 3000 exact draws over all branches of the closed forms: `rho_J(s*) = eps`; `rho_J(t) <= eps` exactly when `t <= s*`; the same for the plug-in; the sandwich and the ratio; the special cases. The chain lemma of (d) on 300 random sequences; the counts on a line. Part (e): 200 draws; the formula for the half-gap at shorter distances |
| `part_numbers` | Examples | Every number of the examples, as fractions |

## What `check_reader2.py` adds

- Theorem 3 (a): an exhaustive search over all 25,200 pairs of a two-state grid for two discount factors, and a
  hill-climbing search with three states.
- Theorem 3 (c): 10,500 pairs of environments compatible with random data (the largest gap equals `2 rho_J(d)`);
  the exact identified set for two states and one action on a grid of data points.
- Proposition 5 (b), (c): `s*` and `s_plug` computed without the closed forms and compared with them on 6,194
  parameter sets, with every branch, every case of infinity and the branch boundaries.
- Proposition 5 (d), (e): brute force over all sequences of deployments on small spaces.
- The remark of Section 7 of the paper on the robust interval: the two cases in which it holds, and a three-state
  example in which a compatible environment does not extend.

## Not checked by program

- The Lipschitz property between the points of a continuous policy space. It rests on the proofs (minima, maxima
  and truncations of Lipschitz functions). The tests use finite metric spaces.
- The Le Cam two-point inequality itself (Theorem 2); the programs confirm the total variation bound on small
  designs only.
- The inequality of Weissman et al. (2003) beyond the enumerated cases.
- The "if" part of Proposition 5 (d) on a general geodesic space (checked on a line only).
- The Monte Carlo run for Theorem 4 covers three small families, and the bound is far from tight there (largest
  error/bound 0.2155). It cannot detect a small error in the constants; the algebra checks do that.
- Credits and the search of the literature.
