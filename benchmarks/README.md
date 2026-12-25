# Post-layout DC benchmark

Local work by soyo-seoul. The [source manifest](sources.csv) pins public
SPEF files by Git commit and SHA-256. No design files are redistributed.
These are parasitic extraction results from designs, not chip measurements.

| Design | Process | Distributed nets | Tested | Nodes removed at 1% | At 10% |
|---|---|---:|---:|---:|---:|
| Caravel clocking | SKY130 | 339 | 110 | 0 | 19 |
| OpenSTA I2C | IHP SG13G2 | 945 | 330 | 20 | 142 |
| Caravel user project example | SKY130 | 758 | 140 | 26 | 135 |

The test takes every connected resistor network with 4 to 45 nodes and
2 to 8 distinct *CONN endpoints in these inputs. All 2,042 *D_NET records
parsed. The rest fell outside this size window. No results were used to
choose individual nets. Each net is isolated. All selected resistor graphs
are trees, so the results do not cover meshed power grids. Resistances
are parsed as rational numbers in ohms. Capacitances are ignored.
The parser supports the syntax used here, not the entire SPEF standard.

## Observations

For each budget we ran all 580 nets, totaling 4,402 nodes. Both filters
matched the full result dictionary of the exact reducer. The independent
audit checked terminal DC resistances. Neither filter used exact fallback
for a candidate decision. The initial and final exact work is included.

| Budget | Reduced nets | Removed nodes | Largest observed loss | Exact | Two-sided | Energy |
|---|---:|---:|---:|---:|---:|---:|
| 1% | 42 | 46 | 0.98762% | 1433.48 ms | 336.55 ms | 256.06 ms |
| 10% | 222 | 296 | 9.94077% | 1356.40 ms | 425.06 ms | 337.56 ms |

Times are sums of per-net medians over three runs in rotating order on
one machine. They exclude parsing and audit. The comparison measures
reducer runtime only. Small reductions at 1% limit the case for simulator
speedup. No transient simulation or timing-closure test was run.

## Reproduce

From the repository root, download the three pinned URLs in sources.csv
to the parent directory using the filenames listed there. Verify SHA-256.
For each file run the following with 0.01 and 0.10, substituting its filename.

    python spef_benchmark.py ../i2c.spef 0.01 > benchmarks/i2c.spef.0.01.csv
    python benchmarks/summary.py

The summary reads all six CSVs. The base, neon and opus columns correspond
to exact, two-sided and energy methods. Gemini produced the benchmark driver.
Codex integrated exact decimal parsing, full window coverage and aggregate
reporting. The energy method remains experimental.

Claude cross-checked the driver. Run `python -m unittest test_spef_review`
with the three files present to check hashes, independently parsed topology,
pin sets, units and window counts. [Exclusions](coverage.csv) apply node
limits before the port limit. The stricter parser rejects nested nets,
duplicate indices and undeclared pins. The included runs exercised
3,804 decisions per budget, mostly rejections.
