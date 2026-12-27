Verification code for "Threshold graphs cospectral for 2A+cJ: a classification of the parameters" (E. Guzey, A. Sharma, R. Vaity, S. Loke).
Requirements: Python 3 with sympy, mpmath, numpy and python-flint, and a C compiler (gcc). Run each command from the
folder named in it. Every Python script ends with "ALL OK" if its checks pass and stops with an AssertionError otherwise.

REQUIRED FOR RESULTS IN THE PAPER
  smallest/                     Proposition 4.4 (pairs with at most five blocks, order <= 130).
     sh run.sh                  compiles search45.c, regenerates pairs130.txt and search45.log (about a minute on two
                                cores), then runs summary.py and verify_pairs.py.            expected: ALL OK twice
     python3 brute_small.py 20  brute-force comparison without the invariants, orders <= 20 (a few minutes);
                                log brute20.log.                                             expected: ALL OK
  python3 seeds.py              Remark 5.6: 2504 seeds in seeds.txt (all P/Q, 2<=Q<P<=92), each checked against
                                Lemma 5.4 and for exact cospectrality, also after one Pell step (Thm 5.5). expected: ALL OK

SUPPORTING CHECKS (the proofs are by hand)
  fiveblock/check_fixed_root.py Theorem 4.6: the fixed root of M for every five-block graph in a pair of Proposition 4.4
                                (2179 cases) is the one predicted in Step 2 (run from fiveblock/). expected: ALL OK
  fiveblock/check_steps.py      Theorem 4.6, Steps 3-4: root positions and the values n(mu_j) on random real tuples,
                                double precision with a 60-digit recheck.                    expected: ALL OK
  fiveblock/check_minus_one.py  Theorem 4.6, Step 4 for graphs with mu_3 = -1, and the least block count at c = -1
                                (orders <= 12).                                              expected: ALL OK
  fiveblock/plot_roots.py F.pdf draws Figure 1 (needs matplotlib) and prints where the trace meets a root of M.
  beyondfive/                   Remark 4.7: relaxk.py, relaxsum.py, relaxsum2.py (real counts for k = 5, 6, 7; logs
                                relax_counts*.log); six.c (gcc -O3 -o six six.c; ./six 7 50 8 20 > pairs.txt) and
                                ver6.py pairs.txt (exact check; log six_verify.log, data six_pairs_n7-50.txt).
  python3 construct_sym.py      Theorem 5.8 (C,S,T here are Gamma,Sigma,Theta there): identities, symbolic.  expected: ALL OK
  python3 construct_check.py    Theorems 5.7-5.8: hypotheses for all coprime 1<=Q<P<=120, six end-to-end pairs.
  python3 seidel.py             Example 5.11 (c = -1).                                       expected: ALL OK
  python3 seidelclasses/seidel_classes.py 16   Seidel classes of all connected threshold graphs of order <= 16
                                (text after Proposition 3.4); log seidel16.log.             expected: ALL OK
  python3 families.py           Sections 4-5: invariants (4.1), Tables 2-3, Theorem 4.5, Props 4.8-4.9, Pell pairs
                                (it also checks a density example that is not in the paper). expected: ALL OK
  python3 classes.py            exhaustive small-order tests of Theorems 1.2, 3.7, 4.1 and Prop 3.4 (it also tests the
                                eccentricity bound treated in a separate paper).                  expected: ALL OK
  seedsearch.c                  program that found the seeds in seeds.txt.
  lemma.py                      older symbolic check of Lemma 5.4.
