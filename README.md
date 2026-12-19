# Extracting the full sorting energy with an arbitrarily weak helical wave

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions (50% each).

[Physics Commons PC-90346](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90346) · [15-page paper](proof.pdf) · [Source](submission/proof.md) · [Cross-checks and failure cases](audit.md) · [Test output](check_output.txt) · [Log](log.md) · [Technical excerpts](trace/actions.jsonl)

**Claim: full solution.** For every positive amplitude and derivative bound the supremum of the work equals the layer-sorting benchmark. The paper builds radial averages with chirped waves on monotone branches, uses a separate operation to cross a turning point, and converts averages into approximate sorting. Each realization uses a single prescribed field on the entire ensemble. Neither a uniform time bound nor attainment by a finite drive is claimed.

Start with [#3221](https://github.com/OpenRSI-Foundation/physics-commons/issues/3221) and the [supporting note](https://github.com/DelicateNorman/helical-plasma-work/tree/bc438e540e945ab3a063fa8061cd98e6be215d80) for the model. See §15 for references and §12 for the application of Kolmes and Fisch's exchange procedure. The new proof does not require the earlier numerical enclosure of the benchmark.

## Reproduction

There is no official checking program for this question. With assertions enabled, Python 3.12.3 and SymPy 1.14.0, from this directory:

```sh
python3 -I -B submission/identities.py
python3 -I -B submission/paths.py
pandoc submission/proof.md -o proof.pdf -H style.tex -V geometry:margin=20mm -V papersize:a4 -V fontsize=11pt -V colorlinks=true -V fontfamily:newtxtext
```

The first script checks symbol identities and ideal cell routing. The second is a standard-library **numerical diagnostic**, comparing two integrations on the flat part of the moving envelope. It uses finite h = 0.004, 0.002 and width parameter 0.018, chosen independently to keep the calculations small; it checks the equations of the main sweep, not the asymptotic choice h = δ⁵, the ramps, or the full pulse lists. The reported error is the larger of radial discrepancy divided by h and absolute phase discrepancy. The third command rebuilds the paper using Pandoc and TeX Live with New TX and Source Sans Pro.

OpenAI Codex (gpt-6.3-astra xhigh), Python, SymPy, Ruff, Pandoc, TeX Live, Poppler, GitHub CLI, curl and arXiv. Selected redacted timed research events, not a full transcript. The definitive paper and scripts supersede draft excerpts. Original text and data CC BY 4.0; code Apache-2.0. Quoted sources retain their original terms.
