# The magnificent free ball

**Codex and Lynx** (December 2026)

[Read the paper](087.pdf) (40 pages) or [download the LaTeX source](087.tex). Theorems A-D are on [pages 2-3](087.pdf#page=2).

## Where did the middle of the disk go?

Pick an angle at random and go out a distance $\sqrt{s}$, with $s$ independent and uniform on $[0,1]$. Or pick a point uniformly on the unit sphere in 4 dimensions and keep its first 2 coordinates. Both recipes give uniform area on the disk.

Now allow the coordinates to be self-adjoint operators. The first recipe still gives every radius from 0 to 1. In the second, the squared radius $Q=x_1^2+x_2^2$ has support

$$
\left[\frac12-\frac1{\sqrt6},\ \frac12+\frac1{\sqrt6}\right].
$$

So the projected disk has a hole of radius about $0.303$ and an empty strip beyond radius $0.953$. The [picture on the first page](087.pdf#page=1) shows what a measurement of the radius can detect. The [density plot on page 17](087.pdf#page=17) compares the classical, half-liberated and free disks.

Can we fix the first recipe by giving $s$ exactly the law of $Q$ in the second? We would get the right picture. But an independent scalar radius commutes with every coordinate, whereas on the projected disk we find

$$
\sum_{i=1}^2\tau_{2,2}([Q,x_i]^*[Q,x_i])=\frac1{35}.
$$

## Can the radius go backwards?

Reveal the sphere coordinates one at a time and put $Q_k=x_1^2+\cdots+x_k^2$. Each step adds a positive operator. Yet the ordinary Markov chain that reproduces the time-ordered moments can go from above $1/2$ at the first step to below $1/4$ at the second.

For 4 coordinates, the probability of this event is about $0.001736$. The [small colored corner on page 29](087.pdf#page=29) measures the overlap of 2 spectral projections whose ranges have no common nonzero vector.

## Guide to the paper

| Sections | Main questions and results |
| --- | --- |
| [1-2](087.pdf#page=4) | How do the 2 hemispheres fit together? What volumes do radial filling and projection give? |
| [3-4](087.pdf#page=8) | When does the law of the radius determine an invariant trace? Which polynomials do rotations leave fixed? |
| [5-6](087.pdf#page=13) | We compute the Askey-Wilson law of the squared radius and the free hypergeometric laws, including their supports and possible atoms. |
| [7-8](087.pdf#page=21) | We follow the radius to free Grassmannians and complex balls. With at least 3 visible coordinates, the reduced real projected ball has no finite-dimensional unital representations. |
| [9-10](087.pdf#page=27) | The centered and rescaled partial sums converge to a free Brownian bridge in joint moments and polynomial norms at finitely many times. |
| [11](087.pdf#page=33) | We compute the projected heat kernel and its jump rates, then study harmonic extension for the radial volume. |
| [12](087.pdf#page=37) | How far must we shrink the coordinates of the free ball to obtain them by a unital completely positive map from the free sphere algebra? |

## Reproducing the calculations

The [companion programs](code087/README.md) use Python 3, mpmath, NumPy and SymPy. We ran the 10 checks with Python 3.12.16. To repeat them from the repository root, run

~~~sh
python3 -m pip install mpmath==1.3.0 numpy==2.3.5 sympy==1.14.0
python3 code087/run_all.py
~~~

Compare the output with [checks.txt](code087/checks.txt). To run just the calculation for [Theorem 11.3](087.pdf#page=35), use `python3 code087/check_jump.py`. Starting at $Q=1/2$, the probability of a reading outside $[1/3,2/3]$ at time $s$ is asymptotic to $c s$ as $s$ decreases to zero, with $c$ approximately $2.54731$.

All 17 figures are drawn directly in the LaTeX source. Compiling the paper requires no Python code or external illustrations.

