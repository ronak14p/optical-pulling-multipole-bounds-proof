# Verification receipt

December 13, 2026 · CPython 3.14.8 · Standard library only

Both commands ran from the repository root with assertions enabled. Each rejected one mutation per certificate field, for 24 rejections in total. The certificate was unchanged.

| Program | Exit | Entries checked | Mutations rejected | True divisions audited | Float results |
|---|---:|---:|---:|---:|---:|
| verify_primary.py | 0 | 9,216 | 12/12 | 6,876 | 0 |
| verify_independent.py | 0 | 9,216 | 12/12 | 23,494 | 0 |

A separate in-memory syntax-tree audit checked imports and found no floating-point literals. It instrumented each true division and reproduced the original output exactly.

~~~text
$ python3 -B verify_primary.py
GL x Fourier: exact entries 9216
PASS continuants, roots, cap counterexample, cone identities/resultant, tangent bound
REJECT first entry +1 (roots L6 lower +1, grid underorder, counter p=1/2): roots grid branches switch cross res dip counter sample asym diag off
PASS grazing primal/dual and passivity, dipole branches, finite cap moment tests
PASS exact parity obstruction ratios and hypergeometric shift
PASS mixed cone q=1/5, equal dual values and opposite primal deficits

$ python3 -B verify_independent.py
PASS Padé GL and Fourier pairs 9216
PASS Jacobi primitive polynomials, LDL inertia all blocks, rational cone identities, norm resultant, Schur enclosure
REJECT last entry -1 (roots L3 constant -1, grid degree 2n, counter r=1): roots grid branches switch cross res dip counter sample asym diag off
PASS grazing reflection, dipole and finite cap tests
PASS Cramer ratios at grazing, incompatible powers, shift differences
PASS mixed cone radical equality and active slope signs
~~~

## Manuscript checks

Chromium rendered the manuscript with KaTeX 0.16.11 from the same content used to prepare the LaTeX source. The PDF contains nine US Letter pages. Text extraction found no raw formula delimiters, commands or error messages. All pages were inspected as 130 dpi images and checked for red error pixels. The LaTeX source was not separately compiled.

The checks cover selected finite algebra and certificate consistency. Section 9 distinguishes them from the analytical proofs.

To verify the distributed files, run the following command from the repository root.

~~~sh
sha256sum -c SHA256SUMS.txt
~~~
