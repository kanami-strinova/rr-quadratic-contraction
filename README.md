# Random reshuffling for convex quadratics

[Read the preprint](paper/reshuffling.pdf) · [LaTeX source](paper/reshuffling.tex) · [中文说明](README.zh-CN.md)

**Research draft, 17 December 2026.** This AI-assisted manuscript is open for scrutiny. It has not been peer reviewed. No claim of priority is made.

Can a single random pass contract the expected squared distance exponentially in the number of components, even when their Hessians do not commute? The draft gives a proof by tracking what changes when subsets of previously visited components are deleted. These extra quantities are needed only in the proof.

## Main results

Use a fresh uniform permutation each epoch, a fixed step $0<\eta<2$, and Hessians $0\preceq P_i\preceq I$. Assume the average Hessian is nonzero. If it vanishes and the average objective has a minimum, the objective is constant. Let $\bar\mu$ be the least positive eigenvalue of the average Hessian, $\lambda=\eta(2-\eta)$ and $e_t$ the error projected orthogonally to the common kernel.

**Common minimizer.** Theorem 1 gives the following bounds after any prefix and after one complete epoch, respectively.

$$
\mathbb E\|e_t\|^2\leq (1+\lambda\bar\mu/L)^{-t}\|e_0\|^2,\qquad
\mathbb E\|e_n\|^2\leq \exp(-a\lambda n\bar\mu)\|e_0\|^2.
$$

For $\eta\leq1$ take $L=5$ and $a=0.3$. For $\eta>1$ take $L=9$ and $a=3-2\sqrt{2}$. At unit step, $n$ rows forming a unit-norm tight frame in dimension $d$ give a one-epoch factor of at most $\exp(-0.3 n/d)$. The initial error is fixed before the order is drawn. These estimates do not establish a universal ordering between sampling laws.

**Different component minimizers.** Theorem 3 gives squared-distance bounds for the last iterate and a separate objective bound for the arithmetic mean of the pre-update iterates from $\lfloor T/2\rfloor$ through $T-1$. Both results cover all fixed horizons. The two distance noise estimates can be combined at epoch boundaries. No average is ever fed back into the algorithm.

For $0<\eta\leq1$, the additive term in the suffix objective bound is at most

$$
252\sigma^2\min\{\eta,n\bar L\eta^2\},
$$

where $\bar L$ is the average of the component Hessian norms and $\sigma^2$ is the mean squared component gradient at an optimum. Corollary 4 restores the original units.

## How this relates to prior work

[Kim, Cha and Yun, Theorem 3 and Proposition 11](https://opt-ml.org/papers/2026/paper166.pdf) give small-step bounds for more general components, including a geometrically weighted average without restarts. Their step restriction includes $1/(2n\bar\mu)$. [Liu, Sections 3 and 4](https://arxiv.org/abs/2611.07406) develops the two noise regimes and a restarted guarantee under quadratic growth.

Our focus is the contraction proof over the entire normalized step interval and its consequences for quadratics. Section 11 explains the overlap. The broader question for nonlinear smooth components remains open in this work.

## Reproduce the checks

Python 3.10 or later is sufficient. No third-party libraries are needed for verification. Run this command from the repository root.

~~~sh
python verify.py
~~~

| Program | What it checks |
| --- | --- |
| [Scalar margins](checks/check_constants.py) | Exact quadratic Bernstein coefficients for the step and noise inequalities in Sections 3, 4 and 7–9 |
| [Deletion potential](checks/check_deletion.py) | Rational matrix inequalities, polynomial recursions and the moving-weight derivative at five times |
| [Affine recursion](checks/check_noise.py) | Two noise estimates, the position swap, conditional variance and contraction of the corrected potential |
| [Independent two-epoch enumeration](checks/check_epochs.py) | Direct products of every pair of permutations in six small problems, for six step sizes and all 204 prefix horizons |

The final program checks the quadratic forms for every initial vector and noise scaling in its examples. It also checks a slightly stronger rational surrogate for the exponential epoch factor. Finite examples can expose mistakes but cannot prove the universal inequalities.

## Paper build

The source compiles with Tectonic. Run the following command from the root to build a separate native TeX copy.

~~~sh
tectonic paper/reshuffling.tex --outdir .
~~~

The checked-in PDF uses the same source and [a separate layout script](paper/render.py) with ReportLab 5.1.3, Matplotlib 3.10.8, Times New Roman and Calibri on Windows. The two builds have different pagination. The proof is organized by section and theorem number.

## Review targets

Particularly useful checks are the multiplicities in Section 2, the arrival-time cross term in Section 4 and the switch between error representations at epoch boundaries in Section 9. Counterexamples, corrections and pointers to closer prior results are welcome.
