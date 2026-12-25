# Authorship and scope

[Research note 3](research/matrix/README.md) by [soyo-seoul](https://github.com/soyo-seoul) includes passive matrix certificates and 468 projection checks. [Cite this release](research/matrix/CITATION.cff).

[Research note 2](research/residual/README.md) by [soyo-seoul](https://github.com/soyo-seoul) covers second-order multiport certificates and 162 SPEF nets. [Cite the research release](research/residual/CITATION.cff).

**[soyo-seoul](https://github.com/soyo-seoul)** initiated and directed the
project, chose the research and validation priorities, and authorized its
release. Cite the versioned software and its benchmark results as
*soyo-seoul, RC Port Audit, v0.2.0* with the
[release URL](https://github.com/soyo-seoul/rc-port-audit/releases/tag/v0.2.0).

This is AI-assisted research software. Gemini Neon and Claude Opus developed
the implementations, mathematical arguments and cross-checks under project
direction. Codex organized the work, integrated corrections, ran the tests,
compiled the measurements and prepared the release. The individual notes
describe the division of work. Cross-checks by AI tools are not external
peer review. The mathematical arguments have not been machine-verified.

The contribution documented here is the implementation and comparison of
DC contraction methods with a cumulative terminal-pair budget, an independent
port-resistance checker and reproducible experiments. Prior work on
[rank-one updates](INCREMENTAL.md), [tree optimization](TREE.md) and
[numerical verification](FILTERS.md) informed the scope. No claim of
priority over the underlying mathematics is made.

Version 0.2.0 adds an AC tree bound, a reduction controller with
conservative fallback, exact small-network checks and a reproducible
[AC comparison](AC.md). The local elimination rule adapts
[Sheehan’s TICER](https://websrv.cecs.uci.edu/~papers/compendium94-03/papers/1999/iccad99/pdffiles/03d_1.pdf).
Gemini developed the tree checker and Claude developed the controller.
They reviewed each other’s proposals. Codex integrated the public API,
simulator replay, tests and benchmark scripts.

The [source manifest](benchmarks/sources.csv) credits the upstream designs.
Download those inputs separately under their respective terms. The release
contains derived measurements. No affiliation with the upstream projects
is implied.
