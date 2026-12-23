# Simultaneous rational splitting of equal-moment pairs on coefficient lines and polynomial paths

[Manuscript (PDF, 28 pages)](paper/main.pdf) · [TeX source](paper/main.tex) · [Proof checklist](PROOF-CHECKLIST.md) · [Cite by title](CITATION.bib)

For a pair of monic degree-$n$ polynomials whose difference depends only on the parameter, when do both split into rational linear factors for infinitely many rational parameter values? The paper gives sharp thresholds on coefficient lines, classifies the sextic case and bounds $n$ for polynomial paths.

In particular, on a nonconstant path of parameter degree at most two, a pair of degree eleven can split simultaneously at only finitely many rational parameters. The argument allows fixed factors and repeated roots. It gives no general height bound for these parameters and leaves the existence of an unrestricted ideal Prouhet–Tarry–Escott pair of size eleven open.

## Bounds on the degree in the root variable

| Hypothesis | Consequence for an infinite set of rational split parameters |
|---|---|
| Nonstationary polynomial path, maximum parameter degree k | n ≤ 6k + 1, also n ≤ 6 deg(P−Q) + 4 min(degₜ P, degₜ Q) |
| Same, k ≥ 2 and no common rational reflection | n ≤ 6k |
| Parameter degree at most two | n ≤ 10 |
| Unrestricted line | n ≤ 6 |
| Both rows moving on a line, at least one free of fixed roots | n ≤ 4 |
| Both moving and both free on a line | n ≤ 3 |

Theorem 7.2 identifies the critical reflection and one fixed root on each side. Section 8 treats all quadratic paths, including repeated and fixed factors. Section 1 gives the separate lattice thresholds. The size bound controls n only. Some finiteness proofs invoke Faltings, so the effective sextic criterion and integral algorithm are stated separately.

## Reproduction

Run from this directory using Python 3.12 or later, SymPy 1.14 and PARI/GP on PATH. The native command is `gp -f -q`. A compatible Python PARI driver can be passed as `--gp-python PATH`. The full run executes 23 programs and compares transcripts after converting CRLF to LF. Do not use Python optimization.

    python -B checks/harmonics.py
    python -B replay.py

The first command is standard-library only. It tests the Laurent coefficient identity and finite cases of Newton recovery and the moment budget. The quantifiers over all k and over rational parameters are proved in the text. The proof is in [harmonics.tex](paper/harmonics.tex). The contact comparison, the trace elimination and the marked small-kernel analysis can be read independently of the tests.

For a standard TeX installation enter paper/ and run pdflatex -no-shell-escape main.tex, bibtex main, then two more identical pdflatex passes. The SHA256SUMS paths are relative to this directory.

## Separate note

[The MSS calculation](notes/mss/README.md) concerns exactly two earlier six-term constructions. Its two commands and transcript are supplied separately. No assertion in this manuscript depends on that calculation.

## Version and citation

The 24 December 2026 preprint is unsigned. Please cite it by title using the [BibTeX entry](CITATION.bib) and identify the commit used for any computation. AI assistance was used in developing the proofs, checking and exposition. The scripts verify finite computations. The general arguments are given in the manuscript. No peer review or proof-assistant verification is claimed.

Run `sha256sum -c SHA256SUMS` from a clean checkout to verify the distributed files.
