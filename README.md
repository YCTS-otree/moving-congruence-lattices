# Successive minima of moving congruence lattices

[Preprint (PDF)](slopes.pdf) · [LaTeX source](slopes.tex) · [Finite checks](verify.py) · [Checksums](SHA256SUMS)

30 December 2026 · Anonymous AI-assisted preprint · Version 1.9.1

Fix coprime integers $p>q\ge2$, a positive integer $B$ and a $b$ by $a$ integer polynomial matrix $V$. At step $m$ consider all pairs of integer vectors $D,Z$ of dimensions $a,b$ satisfying

$$
p^m Z + V((q/p)^m)D \equiv 0 \pmod{q^{Bm}}.
$$

Write $\lambda_i(m)$ for the smallest sup norm bound that admits $i$ linearly independent pairs. The index of the lattice controls the product of these numbers. The question here is how each number grows along this particular sequence of matrices.

## Results

**Theorem 1** gives the limit of $\log\lambda_i(m)/m$ for every $i$. The rates are the slopes of a lower convex polygon. Formula (2) assigns a cost to each subspace over $\mathbb Q(z)$ using polynomial minors and Smith orders at zero. At an interior vertex, the corresponding subspace is unique. Specializing it at $(q/p)^m$ identifies the span of the short vectors in the coordinates $(D,p^m Z)$.

**Theorem 6** gives a finite algorithm for a single multiplier $D$. Compute the rational block Hankel ranks in (9), recover the shifted degrees by differences and form the lower hull in (7) together with the origin. The first minimum equals the smallest joint height with $D>0$, even when $D$ shares factors with $q$.

**Corollary 7** shows that the first rate is at most $B^2\log q/(B+1)$. Equality holds exactly when the first $B$ coefficient vectors of $V$ are independent. Section 6 gives a condition under which ordinary prefix ranks determine all the rates. The examples $V=1$ and $V=1+z^2$ at $p=9,q=8,B=4$ have identical prefix ranks but different limiting rates.

The proof uses Schlickewei's Subspace Theorem for fixed linear forms. It gives no effective convergence threshold. The rectangular formula is variational. The finite rank algorithm applies to $a=1$. Throughout the limit the data are fixed, with a separate observation on duplicate components and finite lists in Section 6.

## Reproduce the finite checks

Use Python 3.10 or later with assertions enabled. Only the standard library is required. Run the following command in this directory and compare the output with [verify.stdout.txt](verify.stdout.txt).

~~~sh
python -I -S -B verify.py
~~~

The script uses exact arithmetic for the following tests.

- Two ways of computing shifted degrees on 722 coefficient arrays and 2,764 truncations. These include all binary arrays with $1\le B,b\le4$ and $Bb\le8$ in the scalar case.
- The lower hull and the support identity (12) for 2,166 combinations of arrays and bases, including 195 distinct profile and base pairs. Comparisons of logarithmic expressions use integer powers.
- Full finite lists of successive minima by two methods on seven scalar and two rectangular examples. A separate scalar check at $m=1$ gives $(9,410)$ for $V=1$, $B=4$, $p=9$, $q=8$.
- Low and high pivot sums in Lemma 3 for a polynomial matrix and its reversal at eight shift lengths. The examples exhibit nonzero bounded errors.
- Exact first heights for 54 finite instances, with witnesses and exclusion of smaller boxes.

The entries in the last output table are coefficient vectors in increasing order of the power of $z$. The script reports the coefficients of $\log p$ and $\log q$ in the predicted first rate, then finite heights starting at $m=1$. These checks do not establish the limiting statements.

## Rebuild the preprint

With Tectonic and its TeX resources available locally, run

~~~sh
mkdir build
tectonic --untrusted --only-cached --keep-logs --outdir build slopes.tex
~~~

The supplied PDF was built with Tectonic 0.17.0. The SHA-256 manifest covers all distributed files except itself. Rebuilt PDF metadata can differ.

AI assistance included mathematical development, drafting and verification. Review has been internal only. There has been no external peer review or formal verification. No priority claim is made.
