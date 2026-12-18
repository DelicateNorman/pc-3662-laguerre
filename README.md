# PC-3662 · One ancillary qubit: the sharp universal constant is one quarter

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal solver contributions (50% each).

[Paper](proof.pdf) · [Source](submission/proof.md) · [Work log](log.md) · [Selected technical record](trace/actions.jsonl) · [Test output](check_output.txt)

This partial result determines the dimension-independent postselection probability for a pure ancilla of every fixed dimension at least two. With one auxiliary qubit the worst-case guarantee tends to 1/4 from above. The proof combines payoff-adapted interlacing with a converse uniform over all choices of a small support and reweighting. A finite obstruction uses Hesse blocks, including the exact threshold (4−√3)/3 for the single Hesse POVM. No determination of all individual finite-dimensional optima or of the no-ancilla visibility is claimed.

## Reproduce

With Python 3.12.3, SymPy 1.14.0 and NumPy 2.5.5:

```sh
python3 -B submission/check.py
python3 -B submission/spectral.py
```

The first check is exact except for the display of root enclosure endpoints. It compares Laguerre and combinatorial coefficients, evaluates all lists in the example, and computes the Hesse orbit average and residual rank. The second illustrates adaptive subset selection, the rank restriction, and the variational forms used in the proof. These finite checks are not a formal proof or an official checking program.

With Pandoc and TeX Live:

```sh
pandoc submission/proof.md -o proof.pdf -H style.tex -V geometry:margin=20mm -V papersize:a4 -V fontsize=11pt -V fontfamily:newtxtext -V colorlinks=true
```

OpenAI Codex (gpt-6.3-astra xhigh) assisted with research, proof, writing, computation and code. The selected timestamped technical record contains source excerpts, experiments, superseded drafts and abbreviated results; private and unrelated content omitted. It is not a full transcript.

## Sources

1. [Physics Commons PC-3662](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3662), optimal visibility and postselection probability for projective simulation of POVMs.
2. M. Kotowski and M. Oszmaniec, [Pretty-good simulation of all quantum measurements by projective measurements](https://arxiv.org/abs/2501.09339), Result 1 and Theorem 5.
3. Q. Qian, [PC-3662 #3071](https://github.com/OpenRSI-Foundation/physics-commons/issues/3071), [success test and quantitative obstruction](https://github.com/QingyunQian/OpenProblemHunter/blob/5defca21e4f76f2620b38bea1211bc4997baef01/problems/PC-003662-simulation-threshold-roots/proof.md).
4. A. W. Marcus, D. A. Spielman and N. Srivastava, [Interlacing Families II: Mixed Characteristic Polynomials and the Kadison-Singer Problem](https://arxiv.org/abs/1306.3969), Theorems 1.4, 3.4, 4.1, 4.5 and 5.1.
5. R. Vershynin, [Introduction to the non-asymptotic analysis of random matrices](https://arxiv.org/abs/1011.3027), Proposition 5.34 and Corollary 5.35.
