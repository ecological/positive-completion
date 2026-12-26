# Positive Completion of Four-Planes in the Tree Amplituhedron

**Randal Pope** · Preprint · 25 December 2026 · Version 1.0

[Read the paper](positive_completion.pdf) · [LaTeX source](positive_completion.tex) · [Exact checks](completion_checks.py) · [Recorded output](completion_results.txt)

A four-plane meeting the tree-level sign-flip conditions with r flips admits a positive completion of dimension r + 4. The paper gives a proof using Galashin’s ambient tiling theorem and a separate constructive induction. Theorem 2 describes the interior and closure for fixed positive external data. The general transfer in Proposition 18 requires the same collection of cells to tile for every positive choice of external data.

This preprint awaits specialist review. The manuscript describes the use of AI in the development of the paper and its companion program.

## Reproduce the calculations

Use Python 3.10 or later with the standard library. Keep assertions enabled. From this directory run

```sh
python3 completion_checks.py example
python3 completion_checks.py all > reproduced.txt
diff -u completion_results.txt reproduced.txt
```

The full run takes several minutes. The modes `exhaustive`, `walk` and `signs` can also be run separately. The seeds, input boxes and acceptance rules are in the script. The walk counts include repeated states. The test driver stops if a local perturbation search exhausts its budget. Remark 13 of the paper gives a separate termination argument.

The checks cover the worked example, 54,988 admissible small matrices, 4,200 walk observations and 391,250 comparisons of the sign-flip and variation conditions. Table 1 counts 2,688,936 final maximal minors. The Python implementation tests finite examples and does not establish the general theorem.

To compute a certificate for your own admissible input, supply a list of integer column four-tuples in the orientation of equation (1).

```python
from completion_checks import EXAMPLE, complete

C, Z = complete(EXAMPLE)
print(C)
print(Z)
```

The output matrices are given by rows. Certificates need not be unique. The example mode separately verifies the particular matrices printed in Section 6.

## Build the paper

Use a TeX distribution with pdfLaTeX, Latin Modern, AMS-LaTeX, TikZ and the packages listed in the preamble. The diagram and bibliography are included in the source.

```sh
pdflatex -halt-on-error positive_completion.tex
pdflatex -halt-on-error positive_completion.tex
```

The file `SHA256SUMS` records the distributed files before rebuilding. To verify a fresh copy on a system with GNU coreutils, run `sha256sum -c SHA256SUMS`.
