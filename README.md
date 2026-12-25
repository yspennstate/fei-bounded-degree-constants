# Explicit Fourier entropy–influence constants for Boolean functions of bounded degree

Zenodo: [doi:10.5281/zenodo.24453739](https://doi.org/10.5281/zenodo.24453739) (all versions).

Yitzchak Shmalo

[Paper (PDF)](paper/main.pdf) · [LaTeX source](paper/main.tex) · [Declarations](DECLARATIONS.md)

For a Boolean function $f$ of Fourier degree at most $d$ the paper proves $H(f)\le C_d\,I(f)$ with

$$C_d\le 2\log_2(d/\ln d)+2+\frac{2}{e\ln 2}\qquad(d\ge2),$$

and gives interval-certified values of the best constant the method yields for each small degree. In particular $H(f)<(2+4/\ln2)\,I(f)$ for every nonconstant Boolean function of degree at most 41, and up to degree 53, 50 and 54 for odd, even and balanced even functions. Here $H$ is the Fourier entropy and $I$ the total influence; logarithms in $H$ are to base 2.

## Computations

The constants are of the form $R_{J,c}=\inf_t\max_{j\in J}\{2-c/j+\tfrac{2}{j\ln2}\beta_j(t)\}$ (Section 2 of the paper). Every positive $t$ gives a valid upper bound, so `certify.py` finds multipliers by equalising the terms of the maximum, rounds them to 30-digit decimals and evaluates the maximum in outward-rounded interval arithmetic (`mpmath.iv`, 60 digits). It also evaluates, in the same arithmetic, the ratio of the explicit level profile $W_d=1$, $W_k=\frac{t_k}{1-t_k}\sum_{j>k}\binom jkW_j$, which is a rigorous lower bound on $R_{J,c}$. Printed upper bounds are rounded up and printed lower bounds rounded down.

| script | what it checks | output |
|---|---|---|
| `computations/table1.py` | Table 1: $R_d$ for $2\le d\le10$, the bound $d-1+1/\ln2$ and the closed form (3), each printed entry against its own computation | `computations/outputs/table1.txt` |
| `computations/table2.py` | Table 2: for all, odd, even and balanced even functions, the certified upper bound at the last degree below $2+4/\ln2$ and the profile lower bound at the next admissible degree | `computations/outputs/table2.txt` |
| `computations/small_level_sets.py` | the level sets $\{1,3\}$ and $\{2,4\}$ that occur at four variables, to 25 digits | `computations/outputs/small_level_sets.txt` |
| `computations/four_variables.py` | all 65,536 Boolean functions of four variables against Lemma 2.1, inequality (2), Lemma 2.2, Theorem 2.3 and Corollary 2.5 (floating point) | `computations/outputs/four_variables.txt` |

Run from the `computations` directory:

```sh
python3 table1.py
python3 table2.py
python3 small_level_sets.py
python3 four_variables.py
```

The first two exit with status 1 if any printed entry of the paper disagrees with the computation, and `four_variables.py` exits with status 1 if any inequality fails. The saved outputs were produced with Python 3.9.6, mpmath 1.3.0, NumPy 2.0.2 and SciPy 1.13.1 on macOS (arm64); `table2.py` takes about a minute and the others a few seconds. Only `four_variables.py` needs NumPy and SciPy.

The interval computations certify the numbers in the tables; the four-variable enumeration is a floating-point consistency check. The proofs are analytical and do not depend on the enumeration.

Build the paper with a standard TeX Live installation:

```sh
cd paper
pdflatex main.tex
pdflatex main.tex
```

## Related paper

[Fourier entropy of threshold functions and their compositions](https://github.com/yspennstate/fourier-entropy-threshold-functions) bounds the spectral entropy without the empty-set term by $(2+4/\ln2)(I(f)-\mathrm{Var}(f))$ for every Boolean function of degree at most two and every gate of fan-in at most three, under every product measure. Lemma 2.2 of this paper with $d=2$ and $t_1=1$ is the uniform case of its Lemma 7.7.

## Citation

Yitzchak Shmalo. *Explicit Fourier entropy–influence constants for Boolean functions of bounded degree*. Preprint, November 2026.
