# Random orders, projection products and repeated measurements

**Research notes, 17 December 2026.** Both manuscripts were developed with AI assistance. They are drafts for independent scrutiny. The literature search does not establish priority.

## One random pass for every input

[Paper 1](simultaneous.pdf) · [LaTeX](simultaneous.tex)

A unit-norm tight frame has $\sum_i u_i u_i^*=rI$ with $r=n/d$. Each of its $n$ labelled rows is used once in a uniform random order. Write $T$ for the product of the complementary projections.

* Theorem 1 bounds $\mathbb E\|T\|_{\rm op}^2$ by $d\,2^{-r}$. The proof first bounds the norm of an average projection product on a Hilbert space. It then applies this result to the maps $X\mapsto Q_iXQ_i$ on matrices.
* If $\max_i\sum_j|\langle u_i,u_j\rangle|^4=o(r)$, the upper bound improves to $d\exp[-(1-o(1))r]$. This includes frames whose largest off-diagonal absolute inner product tends to zero as $r\to\infty$.
* With integer $r\to\infty$ below $(1-\varepsilon)\log d$, there are frames with $\mathbb E\|T\|_{\rm op}^2\to1$ while $\|\mathbb E T^*T\|_{\rm op}\to0$. Arbitrarily small rotations can make every $d$ rows independent. Nearly parallel rows are still allowed.
* Theorem 2 gives a sharp exponential rate for the largest probability of retaining a prescribed fraction of the squared norm. It covers blocks of fixed dimension $b$ and growing dimension with $b^3=o(r)$ for fixed target fractions.

**Open case.** In general dimensions the necessary and sufficient leading coefficients have a gap from 1 to $1/\log 2$. The proof under a local fourth-moment condition establishes sufficiency. The lower construction has dense clusters and does not establish necessity under that condition.

## How large can the expected squared error be?

[Paper 2](symmetrized.pdf) · [LaTeX](symmetrized.tex)

For a uniform permutation of $n$ labelled factors satisfying $\sum_i A_i^*A_i=nI$, independent sampling would give $\mathbb E T^*T=I$. For the permutation, define $U=n^n/n!$. The supremum of $\|\mathbb E T^*T\|$ in unrestricted finite dimension depends strongly on the factors.

| Factors | Full-length supremum | Proof |
| --- | --- | --- |
| Commuting positive matrices | $1$ | Scalar AM–GM |
| Positive definite matrices | $U\exp[-\Theta(\sqrt n)]$ | Sections 3 and 5 |
| Self-adjoint matrices | $\prod_{j=1}^n t_j=\Theta(U/n)$ | Sections 6 and 7, with the exact capped formula in Theorem 4 |
| General matrices | $U$ | Cyclic state update in Section 8, scaled by $\sqrt n$ |

Dividing the middle column by $U$ gives the largest probability of seeing every outcome once in $n$ consecutive uses of the same instrument, with one Kraus matrix per outcome and no reset. Positive factors correspond to the Lüders update.

### What the prior results already imply

[Recht and Ré, equation (3.2)](https://arxiv.org/pdf/1202.4184#page=6) formulate the squared-product comparison. [De Sa, Section 2.2](https://proceedings.neurips.cc/paper/2020/file/42299f06ee419aa5d9d07798b56779e2-Paper.pdf#page=4) gives a normalized example with a ten-factor eigenvalue above 1. Applying that example to separate tensor factors already yields some exponential growth. [Zehua Liu, Theorem 5.3](https://arxiv.org/pdf/2611.07649#page=6) obtains a sharp leading exponent for the expectation of the product norm. Here the maximization over the input is performed after averaging squared errors of fixed inputs.

The targets in the second note are the square-root order of the logarithmic loss under positivity and the exact finite self-adjoint optimum. The proposed upper bound of [Albar, Junge and Zhao, version 1, Theorems 1.2 and 2.9](https://arxiv.org/pdf/1803.02435v1#page=7) would rule out the exponential growth. Section 7 explains the issue and supplies an independent, exactly checkable example. The example requires very high dimension. It does not refute a bound restricted to single-row Kaczmarz updates.

## Verification

Run these commands here with Python 3.10+ and Tectonic. Python checks use only the standard library. The PDF builds require a TeX bundle.

~~~sh
python -ISB check_contraction.py
python -ISB check_witness.py
python -ISB check_tree.py
tectonic simultaneous.tex
tectonic symmetrized.tex
~~~

| Script | Scope |
| --- | --- |
| [check_contraction.py](check_contraction.py) | Exact conditional means by enumeration, derivative identities, trace estimates and three rational tests of Lemma 3 |
| [check_witness.py](check_witness.py) | Floating-point checks of tightness and retention on constructed orders in dimensions 2, 3, 4 and 7 |
| [check_tree.py](check_tree.py) | Exact small-tree identities, every prefix of the capped construction for $n=2,\ldots,6$, and a scalar certificate for the positive definite example at $n=128$ |

The scripts test finite instances. The centered tree bound and the asymptotic upper estimates rely on the written proofs. Useful independent review targets include the weighted matrix estimate in Paper 1, Section 4, and the neighboring-level Gram bound and deletion induction in Paper 2, Sections 3 and 5.
