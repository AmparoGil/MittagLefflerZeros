# MittagLefflerZeros

MATLAB codes for the computation and continuation of the zeros of the
two-parameter Mittag-Leffler function

$$E_{\alpha,\beta}(z)=\sum_{k=0}^{\infty}\frac{z^k}{\Gamma(\alpha k+\beta)},\qquad 0<\alpha<2,\ \beta\in\mathbb{R},$$

accompanying the paper

> A. Gil, T. Neuschel, J. Segura, N. M. Temme,
> *Numerical algorithms for the computation and continuation of zeros of the
> two-parameter Mittag-Leffler function* (submitted to SIAM J. Sci. Comput.).

## Installation

MATLAB, no toolboxes needed. Add the folder and its subfolder
`continuation` to the path:

```matlab
addpath('MittagLefflerZeros'); addpath('MittagLefflerZeros/continuation');
```

## Functions

| Function | Purpose |
|---|---|
| `ml_mb(alpha, beta, z)` | $E_{\alpha,\beta}(z)$ and its derivatives $E'$, $E''$, $\partial_\alpha E$, $\partial_\beta E$, $\partial_\alpha E'$, $\partial_\beta E'$ (`ml_mb(alpha, beta, z, 'E')` computes only $E$). |
| `ml_zeros(alpha, beta, N)` | Complex zeros in the upper half-plane up to index `N`, and all the real zeros. With `'check', true` the result is checked by the argument principle. |
| `ml_count_zeros(alpha, beta, R)` | Number of zeros in $\lvert z\rvert<R$. |
| `ml_follow_zero` | Continuation of a zero as the parameters vary. |
| `ml_double_root` | Real double root along a path $\beta=\beta(\alpha)$. |
| `ml_branch_switch` | The two zeros beyond a double root. |
| `ml_bif_locus` | Continuation of the curves of double roots (bifurcation locus). |

Type `help <function>` for details.

## Example

```matlab
R = ml_mb(1.5, 1.2, -10 + 2i);              % R.E, R.Ep, R.Epp, ...
[zc, zr] = ml_zeros(1.5, 1.2, 15);          % complex and real zeros
[zc, zr, info] = ml_zeros(1.5, 1.2, 15, 'check', true);

% beta = alpha: follow the first complex zero to a double root
bf = @(a) a;
[zc, ~] = ml_zeros(1.30, 1.30, 4);
zp = ml_follow_zero(1.30, 1.9, bf, zc(end));
[as, xs] = ml_double_root(real(zp(end,1)), bf, real(zp(end,2)));
```

## Range of validity

The evaluation of $E_{\alpha,\beta}$ has been validated for
$0.01\le\alpha\le1.995$ and $r=\lvert z\rvert^{1/\alpha}\le550$, with median
relative errors of a few times $10^{-15}$. The zero algorithms have been
tested for $0.1\le\alpha\le1.995$; `ml_zeros` issues a warning for
$\alpha<0.1$ or when a zero lies beyond $r=550$. Zeros close to a double root, or
very close to the lines $\beta=\alpha j-\ell$, are computed with the accuracy
allowed by their conditioning. See the paper for details.

## Tests

Run `run_all_tests` (folder `tests`).

## License

BSD 3-Clause License; see the file `LICENSE`.

## Contact

Amparo Gil (Universidad de Cantabria), amparo.gil@unican.es
