# The magnificent free ball

The code087 folder contains the checks for 087.tex. The figures are drawn
directly in TeX. Compilation requires no Python code or external illustrations.

## Running the checks

Use Python 3 with mpmath, NumPy and SymPy. From this directory run

    python3 check_jump.py

for the new calculation, or

    python3 run_all.py

for all 10 checks. The file checks.txt contains the output of a full run.
Small numerical differences in the last digits are normal.

## The jump rate in Theorem 11.3

The script check_jump.py derives the 2 eigenvalues from the gap formula
and checks the exact polynomial identity for the mass of R(a,b) dnu(b).
For the disk it uses the centered Jacobi matrix, the 5 diagonals of the
double commutator and the Askey-Wilson weight in the angular variable.
It integrates over both tails by symmetry. The truncations at degrees 12,
24 and 36 check the second and fourth moment slopes against 10/33 and
310/23001. The estimated rate for |Q_s - 1/2| > 1/6 from Q_0 = 1/2 is
2.5473130683. These numerical comparisons illustrate the proof.

## Claude's checks

The review directory contains Claude's original Python files from the
referee report on draft 3. The 9 checks concern the following results,
whose numbering is unchanged. The Askey-Wilson parameter h in the review
is called eta in 087.tex. The new jump kernel was added after the report.

- check_shells.py covers the two-shell construction and the star.
- check_radius_law.py compares the recurrence and the Haar moments.
- check_askey_wilson.py checks the parameters, density and supports.
- check_closed_forms.py verifies the products and the weight at zero.
- check_hypergeometric.py checks rectangular sums and the magic unitary.
- check_markov.py checks conditional expectations, variance and kernels.
- corner_probability.py integrates the colored corner in Section 9.
- check_heat.py verifies the eigenvalues and slopes in Proposition 11.2.
- check_disk_dilation.py tests Theorem 12.4 on 200 random disk points.

The shared modules are freeortho.py and recurrences.py.
