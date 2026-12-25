# Second-order multiport certificates for RC trees

**[soyo-seoul](https://github.com/soyo-seoul)** · [Research release](https://github.com/soyo-seoul/rc-port-audit/releases/tag/research-residual-v1) · [Citation](CITATION.cff) · [Derivation](BOUND.md)

On 156 extracted nets, a tree-compatible TICER variant produced 107 certified reductions with the earlier check and 150 with the adaptive verifier. The latter proved violations for the remaining six. It also cost more computation. The release covers the certificate, its implementation and the matched-partition comparison.

Project direction and release by soyo-seoul. Gemini Neon and Claude Opus assisted with algorithms, implementations, literature and cross-review. Codex integrated and ran the experiments. These are research results without external peer review.

## Attribution and overlap

No exact match identified in a limited search. Priority remains open. Do not claim invention of the resolvent expansion, H-matrix comparison, moment recurrences, compression, adaptive subdivision or verified matrix arithmetic. Candidate contribution is their specific combination for two independently supplied grounded RC trees, especially retaining the relative error through the linear term and bounding the remaining error uniformly by B and C. The best evidence for C is the matched partition experiment below.

- [Neumaier, opening theorem discussion](https://arnold-neumaier.at/scan/46.pdf) attributes inverse domination to Ostrowski. Monotonicity with the lower band edge comes from diagonal nonnegative capacitance.
- [Apkarian and Noll, pp. 4–5](https://www.math.univ-toulouse.fr/~noll/PAPERS/boundary_control.pdf#page=5) already use first derivative bounds to control frequency sampling for H-infinity performance. The object to compare is the explicit quadratic residual for the relative matrix, not adaptive sampling alone.
- [TICER](https://websrv.cecs.uci.edu/~papers/compendium94-03/papers/1999/iccad99/pdffiles/03d_1.pdf) and [patent discussion](https://patents.google.com/patent/US7243313B1/en) describe local elimination. The code uses only degree 1 and 2. This is a tree-compatible variant. No comparison to full TICER, PACT, PRIMA, SparseRC or a commercial extractor is established.
- AWE/RICE and shifted moments are close prior art. At zero center the majorant specializes to a classical second moment. Full-text comparison of certified MOR and interval Taylor methods remains open. This is not patent clearance.

Require a DC path to ground, distinct aligned ports and nonnegative grounded C. Use transpose in Y', include the quadratic cross term with Yb' E1, use C only for rho < 1, and omit the reciprocal port-capacitance bound at zero denominator. No general logarithmic band count or decay for zero-capacitance nodes. No formal verification.

## Protocol

AA-sources.json pins six downloads. Compare SHA256 against the manifests. Extract from each SPEF independently, counting raw resistor lines, keeping the first 32 largest in each pin bin (2–32 and 33–96, file order breaks ties). Take first eligible per bin. Additional exploratory sample after pilot uses next 50 eligible low-bin nets per physical design from top 96, with no overlap. IDs end 0 and 1 for pilot low and high, then 2 through 51 in manifest order per physical design. 150 of 156 physical observations are additional low-bin examples. Excludes 101 nets above 96 pins across all files. No claim of a random sample or independence of repeated layouts.

Unique driver (*I O or *P I), every connection protected. Contract zero ohms, require distinct terminals and connected resistive tree after contraction. Ground external coupling at full value for a quiet neighbor. Reject surviving mutual C. Add synthetic 50 ohms to ground at the port farthest in resistance from the driver. This is a single-net test, excluding switching aggressors, cell characteristics and whole-chip coupling. Test ||Zb Ya - I||₂ ≤ 0.1 from DC to 6.3e9 rad/s. Nine equally spaced floating samples are diagnostics only.

One fixed setting per reducer, no tuning. TICER2 uses hi*tau ≤ 0.05, quantized C split conserving total C, no exact Elmore claim. Rcontract is a heuristic with 1 ohm aggregate cluster cap. Scalar is rc-port-audit c3b503b reduce_ac with default retries. All candidates checked by both T (earlier DC expansion) and Z (adaptive A/B/C). Only a PASS with fewer nodes counts as a reduction, else retain original. Methods can produce similar or identical networks.

## Outcomes

OpenRCX caravel_core, mgmt_core, RAM256. 156 nets, 9593 initial nodes per method.

| method | unchanged | Z reduced PASS | Z reduced FAIL | removed with T | removed with Z |
|---|---:|---:|---:|---:|---:|
| TICER2 |0|150|6|1331|2638|
| scalar |72|80|4|767|795|
| Rcontract |60|61|35|56|91|

TICER2 alone had 107 T passes. Of 49 undecided, Z passed 43 (36 mgmt_core, 4 caravel_core, 3 RAM256) and proved 6 violations. Matched final bands on these 43 show A alone covered all bands in 0, B in 30, C in 42. In 13 even A or B per band was insufficient without C. This tests the actual accepted partitions only. More subdivisions could change the result. Largest physical example mgmt_core 206 nodes, 89 ports to 176, T upper 20.82%, Z upper 4.521% rounded up.

TICER2 generation took 0.16 s summed. T checks 12.70 s, Z 67.18 s. T then Z on undecided would sum to 53.75 s using measured calls. Single-run elapsed times per call with four workers, concurrent workloads, not serial wall time. Across all 336 changed physical candidates the 72 undecided became 62 passes and 10 violations. No opposite definitive decisions.

TAU generator inputs aes_core, des_perf, vga_lcd from OpenTimer separately. Six nets, 3343 nodes. T and Z agreed on all 18 decisions. TICER2 removed 2696 nodes, scalar 1757, Rcontract zero after rejection. Largest vga_lcd net_25675 went 1116 to 177 with 90 ports. This is not a 1000-node physical extraction.

## Replay

Use Python 3.13 with NumPy and SciPy from this directory in a disposable checkout. Running the benchmark overwrites the CSV files. Run python aa_stats.py first to check the archived decisions. Download each URL in AA-sources.json to ../AA-inputs/KEY.spef using the corresponding JSON key. Check each digest against AA-manifest.csv. Set OPENBLAS_NUM_THREADS=1.

    python aa_extract.py
    python aa_extract.py --extra
    python aa_run.py
    python aa_run.py --extra
    python aa_stats.py
    python aa_parts.py

Compare by ID and method. Row order and time vary. AA-parts.csv records coverage on the same final bands. The last column permits either A or B independently on each band. aa_parts.py instruments the local verifier in memory. Use trusted source files only.
