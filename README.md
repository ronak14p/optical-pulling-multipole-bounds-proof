# Optical pulling at finite multipole order

**Ronak Patel (Avon Labs) · December 13, 2026**

[Read the paper](paper/optical-pulling-multipole-bounds.pdf) · [LaTeX source](paper/optical-pulling-multipole-bounds.tex) · [Verification receipt](RUN_RECEIPT.md)

A beam confined to one cone has a sharp pulling threshold. A coherent beam filling even a narrow range of angles can evade it. Two waves can keep the electric dipole excitation fixed while changing its axial momentum transfer. This makes the force per unit extinction unbounded, even though the force per unit incident power remains bounded.

The results assume a passive scattering operator at one frequency and an exact cutoff at multipole order $L$. Write $q=\sqrt{1-\mathrm{NA}^2}$ for the cone cosine or the lower limit of a cap, and $\alpha$ for the absorbed fraction of extinction.

| Result | Sharp statement | Section |
|---|---|---|
| Scattered axial cosine | $g_L$ is the largest zero of $P_L^{(0,2)}$. Exactly two helicity blocks win. | 3 |
| Single cone | The supremum of $-cF_z/P_{\rm ext}$ is $(1-\alpha)g_L-q$ for $0\leq\alpha<1$. | 4 |
| Positive-width cap | Extinction-normalized pulling is unbounded. Equation (4) gives the finite incident-power optimum. | 4–5 |
| Ring cross-section | At $L=2$, both $j=0,1$ are necessary for $0<q<1/\sqrt5$. The switch occurs at $\mathrm{NA}=2/\sqrt5$. Grazing and the switch have separate equality cases. | 6 |
| Isotropic diagonal response | The order-two maximum falls strictly below the full passive optimum throughout the pulling range. | 7 |

These bounds concern local axial force. Attaining operators need not correspond to a realizable material body. Section 8 compares prior work, including [Wu and Novitsky (2026)](https://doi.org/10.1364/JOSAB.612750), for which the comparison is limited to the abstract. No priority claim rests on that comparison.

## Reproduce the finite checks

Run each command from the repository root with Python 3 and assertions enabled. Both scripts use the standard library and read the same [certificate](certificates/data.json).

~~~sh
python3 -B verify_primary.py
python3 -B verify_independent.py
~~~

Each program checks 9,216 matrix entries and rejects mutations of all twelve certificate fields. The printed REJECT line records successful negative controls. The primary calculation uses associated Legendre differentiation and polynomial reduction. The independent calculation uses Jacobi coefficients and a quadrature generating function. Both use exact arithmetic. The all-order arguments remain analytical proofs.

AI tools assisted the derivations, implementation and writing. An independent Gemini review of the Codex-assisted work prompted stronger negative controls and boundary checks. A second review found no remaining blockers. This cross-family AI review does not constitute human peer review.

[License](LICENSE) covers code and certificate data under MIT and the manuscript under CC BY 4.0.
