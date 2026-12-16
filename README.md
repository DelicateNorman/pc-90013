# A mixed variance bound for seventeen-stage SSP Runge–Kutta methods

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST).
Equal contributions (50% each): supervision and computational resources.
OpenAI Codex (gpt-6.3-astra xhigh) assisted with research, computation,
derivation, validation and writing.

[Paper](proof.pdf) · [Markdown](proof.md) · [Integer proof](proof.json.gz) ·
[Replay](verify.py) · [Output](check_output.txt) · [Work log](log.md) ·
[Redacted research calls and outputs](trace/actions.jsonl)

[PC-90013](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90013),
[part (b), #290](https://github.com/OpenRSI-Foundation/physics-commons/issues/290).
We prove that the exact global nonlinear SSP optimum is **strictly
less than 11.875**. This lowers [#1065](https://github.com/OpenRSI-Foundation/physics-commons/issues/1065)
by 0.060. We keep the product of the conditional mean deficit
and variance mass in every upper-deficit group and constrain it
using the exact maximum of a concave quadratic for each lower deficit.
The optimum and the construction problem remain open here.

## Replay

Use Python 3.12 from this directory. No installation, LP solver,
network access, prior certificate or third-party library is needed.

```sh
python3 -ISB verify.py
python3 -B audit.py
python3 -ISB paths.py
```

The first command checks the entire proof data (about a minute
and 270 MiB on the test system). It requires every integer margin
to be strictly positive. The other commands are diagnostics:
rational elimination, exact test laws and rejection controls;
then direct walk counts for a ten-stage example. They use assertions.
The proposal's numerical tableau checker applies only to part (a).
The optional paper build used Pandoc and TeX Live:

```sh
pandoc proof.md -o proof.pdf -H style.tex -V geometry:margin=23mm -V papersize:a4 -V fontsize=11pt -V fontfamily:newtxtext -V colorlinks=true
```

For the search, we used the [fixed #1065 verifier](https://github.com/renasagiri/pc90013-ssp17-global-upper-11935/tree/3e56a07bc7c8fff27b2dd189d6fc049a81b65283)
as a starting point, with NumPy 2.5.5, SciPy 1.18.1 and highspy
1.16.1. The verification code here is a separate implementation.
The record includes search programs, failed attempts, the proof
development and test runs. Mixed calls and long third-party
documents are excerpted; private information, unrelated work,
administration and redundant progress polls are omitted. The
trace is a research record, not an executable installer.
