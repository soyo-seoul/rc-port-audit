# Passive matrix certificates and 468 projection checks

**[soyo-seoul](https://github.com/soyo-seoul)** · [Research release](https://github.com/soyo-seoul/rc-port-audit/releases/tag/research-matrix-v1) · [Citation](CITATION.cff) · [Results](AE-reviewed.csv)

The target is the worst relative port voltage error for the same current, measured by the spectral norm of (Zb−Za)Za⁻¹ with Z = Bᵀ(G+jωC)⁻¹B. Two distinct experiments address this question.

## General matrix reference

[Derivation and singular C limit](MATRIX.md). The small dense reference ad_infinite.py accepts two triples of nested lists with aligned ports. G must be symmetric positive definite, C symmetric positive semidefinite, and B full column rank. The number of states can differ. Pass hi=None to include the reciprocal tail to infinity or specify a finite angular frequency. The independent finite-band implementation ad_reviewed.py uses a different return format. Both concern the actual stored inputs. Do not silently repair asymmetric matrices.

    from fractions import Fraction
    from ad_infinite import certify
    a = ([[1]], [[0]], [[1]])
    b = ([[1]], [[Fraction(1,10**12)]], [[1]])
    print(certify(a, b, 6300000000, Fraction(1,10)))  # PASS
    print(certify(a, b, None, Fraction(1,10)))        # FAIL

## Finite-band projection benchmark

[Projection bound and numerical assumptions](PROJECTION.md). The test covers DC to 6.3 billion rad/s at 10% tolerance. The original models are 156 extracted OpenRCX trees of 37–206 nodes with up to 89 ports. See the [input selection and quiet-neighbor assumptions](../residual/README.md). These are three reductions per net. This experiment makes no claim above the specified band.

| Method | PASS | FAIL | INCONCLUSIVE |
|---|---:|---:|---:|
| PRIMA one block |155|1|0|
| PRIMA two blocks |156|0|0|
| SparseRC tree partition |155|1|0|

Both violations are on mgmt_core16 at the upper endpoint. Lower bounds exceed 10.9802% and 10.0780% respectively. PASS requires complete interval coverage, FAIL a violation and INCONCLUSIVE gives no guarantee. The certificate concerns exact projection onto the computed basis span. Rounding exported matrices separately may change the system. The code assumes conventional binary64 BLAS and normal ranges as detailed in the derivation. Setup uses dense eigensolves. Scalability beyond these sizes is untested.

The PRIMA variants use DC block Krylov projection. The tree adaptation of SparseRC keeps ports and branch points as separators with DC harmonic extension. These are independent implementations. Related work includes [PRIMA](https://doi.org/10.1109/43.712097), [SparseRC](https://research.tue.nl/en/publications/sparserc-sparsity-preserving-model-reduction-for-rc-circuits-with/), [validated norm computation](https://doi.org/10.1016/j.jsc.2005.11.005) and [FlexRC](https://arxiv.org/abs/2607.05934). No priority claim is made.

## Reproduce

Run from this directory. The two reference tests use Python only. For the benchmark follow the [residual replay instructions](../residual/README.md) through both extraction commands, producing nets.jsonl and extra-nets.jsonl in research/AA-inputs. NumPy and SciPy are required. Tested with Python 3.13, NumPy 2.5.4 and SciPy 1.18.1.

    python ad_infinite.py
    python -c "from ad_reviewed import run_tests; print([x['status'] for x in run_tests()])"
    python ae_reviewed.py --check > replay.csv
    python compare.py replay.csv

The archived max_center diagnostic is rounded. It is called center_estimate on replay. Compare decisions and dimensions by ID and method. Timing and basis choices can vary by platform.

## Attribution

Cite soyo-seoul, RC Port Audit, research-matrix-v1. Project direction, validation priorities and release authorization by soyo-seoul. Claude Opus and Gemini Neon contributed mathematical derivations, code and reciprocal reviews. Codex assembled the changes and ran the benchmarks. These are AI-assisted research prototypes without external peer review or formal verification.
