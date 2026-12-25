# AURIS.jl

AURIS.jl is MIT licensed. It provides VLA calibration pipeline functions in new code.

## Clean-room rule

The NRAO pipeline is LGPL-3.0-or-later, and CASA and casacore include copyleft code.
Code translated from them cannot be released here under MIT.

- Do not translate or paraphrase source code from the CASA pipeline, casatools,
  casatasks or casacore into this repository.
- While working on AURIS, do not open that source, or any port of it. If it has
  already been read in the current session, say so and write the affected
  algorithm in a new session.
- "Port X from CASA" means: implement X independently, from the sources below.

## Allowed sources

- Published papers and textbooks.
- NRAO documentation: guides, memos and descriptions of the pipeline stages.
- Observed behaviour: outputs, logs, plots and calibration tables from running
  CASA on the same data.

Name the paper or document an algorithm comes from in its docstring.

## Other code

Permissively licensed code, such as XRADIO and AstroVIPER (BSD-3-Clause), may be
ported if its copyright and licence notice are kept. Check the licence of the
version used first.

## Validation

Compare results with CASA on the same data, for example the gains written by
`export_gains`.
