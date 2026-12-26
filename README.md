# Throughput gains from shaping a high-order nulling array

At fixed outer radius and total collection weight, put ideal point collectors anywhere in a disk. Reject all pupil polynomials of degree below n and sum the light in the remaining outputs. Does the optimal normalized small-angle gain over uniform rim collection, multiplied by n, have a finite limit?

The [research note](proof.pdf) proposes an upper bound, a positive quadrature construction and an exact formula for its response. The question remains open.

![Scaled gain and a trial array of order eight](gain.png)

## Reproduce

Tested with Python 3.12.3, python-flint 0.9.0, NumPy 2.5.5 and SciPy 1.18.1. Only python-flint is needed for the main certificate and rational trial checks. Run in this directory.

```sh
python3 -B certify.py
sh run.sh > result.txt
diff -u output.txt result.txt
```

Each record of [designs.json](designs.json) has five fields. The amplitude order n ranges from 2 to 200 in the checker. Lists s and w are squared radii and ring weights in units of 10^(-17). Use floor(n/2)+1 distinct increasing nodes ending at one. Include the origin precisely for even orders. The positive weights must sum to one. Integer lo and hi give strict bounds on the dimensionless optimum in units of 10^(-10), with an allowed width of at most 100 such units. This record shape suffices for these two-sided certificates. It imposes no restriction on competing layouts.

- [certify.py](certify.py) bounds the optimum on the whole disk. It solves the projection equations with Arb and proves an upper bound from cosine coefficients. Inconclusive precision or a loose interval does not pass.
- [trial.py](trial.py) checks the response formula with rational determinants. [quad.py](quad.py) constructs explicit nodes and compares a second projection with that formula.
- [controls.py](controls.py) compares small orders with integer determinants and Cartesian projections. It also tests altered records.
- [search.py](search.py) is an optional damped Newton search. Try `python3 -B search.py 8 17 32 > new.json` then `python3 -B certify.py new.json`. The numerical search can stall or fail to meet the interval tolerance. The archived arrays suffice without rerunning it.
- [figure.py](figure.py) needs Matplotlib (tested with 3.11.2). Run `python3 -B figure.py` and `latexmk -pdf proof.tex` with TeX Live and newtx to regenerate the illustration and paper.

See the [audit](audit.md), [development record](log.md) and [selected excerpts](actions.jsonl).

## Credit and reuse

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST) contributed equally as proposers, 50% each, including supervision and computing resources. OpenAI Codex (gpt-6.3-astra high) assisted with research, derivations, checks, programming, graphics and writing.

Original text, data and figures are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
