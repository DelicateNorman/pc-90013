# PC-90013 research log

16 December 2026, UTC. Times refer to the accompanying redacted research record.

11:14–11:19. Read the statement and contribution (b) of #290,
searched open and closed issues, read the earlier solution claims
and checked the fixed #1065 report, hashes and replay. It returns
11.935 in 114 leaves. Also checked the original path identities
in the #311 and #396 manuscripts and the distinct linear question
in Ait-Haddou, Theorems 1.3 and 4.2. The local optimum in #456
does not provide a global upper comparator. The submission #1413
concerns feasibility rather than unrestricted exclusion.

11:19. Starting from the fixed #1065 system, tried minimizing its
last mixed row over the other conditions with SciPy linprog.
The initial dual export had a sign error on tiny multipliers
(rejected); removed negative inequality weights. The root at 11.935
is quite loose: in the diagnostic minimizer the stage-7 main group
had model mixed mass about 1.566 versus a reconstructed 0.302.
This is a point of a linear relaxation, not a tableau. Tried lifting
the mixed product in every group. For fixed d, (a-k)d(d-a)
has a computable maximum on the branch interval. This gives
nontrivial supporting planes even when that group can have zero mass.

11:20–11:22. Used highspy with a zero objective for candidate dual
rays. Tested dropping internal rank inequalities (P), all-group
mixed rows (M), extra caps (C), selected prefix variance tests (D)
and increment tests (V). Several representative branches remained
feasible even with the extra rows; other runs returned unknown.
Only the MP version is used. Split on the monotone prefix ratio
and propagate the threshold in both directions. Low stages have
small initial intervals; splits start at stage 7 or later.
Solver failures produce more splits, never a proof of infeasibility.
Saved the proof multipliers for each successful box.

11:22–11:25. First complete search at 11.920; tried a lower radius
11.900. Added solver iteration/time limits after a slow LP.
Rewrote the replay from scratch with a different moment basis and
symbolic columns. Matched rows using unordered coefficient/variable
pairs and RHS, checked the candidate integer combinations in the
search system, then reduced the multiplier precision per leaf
subject to a second exact check. Both trees closed (139 and 311 leaves).
Tested negative controls at 11.900. Started a larger tree at 11.875.
The site listed #1065, #396, #311 and #456 for this problem.

11:25–11:29. Checked a separate binomial-moment elimination over
the rationals. Tested group inequalities on exact laws, one
contiguous block covering a pivot and independent choices in two
regions, each with its own pivot. Imposed no fictitious RK
variance equalities on these synthetic data. Also checked a
ten-stage example: reconstructed its Butcher array, tested all
eight equations, then enumerated decreasing walks at 6, 3 and
7/11. All three order-variance sums agreed exactly. Drafted
the proof with the 11.875 target while the search was running.
A comparison search at 11.890 finished too, but is not needed.

11:29–11:30. 11.875 closed in 1,972 leaves. Converted the search
data into the new column and row convention (initial batch
1,768 leaves, then the remainder). Exact boxed residuals passed
after rounding to smaller integers. The proof data need no
numerical solver or intermediate research files. Final compressed
file SHA-256:
174fc4069f7045065b02cef86915e0730bc0c6c07b05ef1b885149f67c48798f.
Ran python3 -ISB verify.py, python3 -B audit.py and python3 -ISB
paths.py. The first accepts 1,430,648 row terms. The audit
has 94 distinct vertices amongst 8,568 supports and checks
469,248 + 119,688 rows. Nine malformed or misplaced witnesses
were rejected. See check_output.txt. Rechecked zero-mass groups,
the endpoints of every split, the signs of both denominator
choices, all powers of the clearing factor and the compactness
step. No optimality or lower bound is claimed.
