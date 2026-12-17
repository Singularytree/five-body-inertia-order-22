# A five-body motion with inertia first changing at order 22

[Singularitree](https://github.com/Singularytree) · Research note · v1.0.0

**Can five bodies change shape while the first 21 derivatives of their moment of inertia vanish at one instant?**

Yes. In this example every pair of bodies changes its separation. Each body also changes its distance from the centre of mass. Yet the first sign of change in the Taylor series of the moment of inertia appears at degree **22**.

[**Read the three-page paper (PDF)**](Saari5_Order22.pdf) · [Detailed proof](RESULT.md) · [Reproduce the checks](VERIFY.md)

## Why it matters

A rigidly rotating configuration keeps all separations fixed. Could we recognise it from inertia derivatives at a single instant? This example rules out any test based solely on the first 21 derivatives vanishing that is meant to work for **all** choices of five positive masses.

## Precise result

For one positive mass vector, a planar Newtonian solution exists on a collision-free open interval about zero. Its centre-of-mass moment of inertia satisfies

$$
I(t)=I(0)+\alpha t^{22}+O(t^{24}), \qquad
\frac{22496}{231}<\alpha<\frac{22497}{231}.
$$

The 22nd derivative is $22!\alpha>0$. The solution has a strict local minimum of inertia, and all ten pair distances and five centred radii are nonconstant.

**Scope.** Saari's conjecture concerns inertia constant throughout an interval. This example neither proves nor refutes it. If a universal finite derivative cutoff for rigidity exists, it must be at least 22. We do not establish that 22 suffices, address equal masses, or claim priority.

## Reproduce the result

Run from the extracted research folder with Python 3.10 or later. No third-party packages are required.

| System | Command |
| --- | --- |
| Windows PowerShell | `py -3 -I -B verify.py` |
| Linux or macOS | `python3 -I -B verify.py` |

The runner checks file hashes and compares both interval certificates, the direct expansion and a deliberately perturbed input test with the [recorded output](expected.txt). Its final line on success is `PASS. All four outputs match expected.txt.`

The argument is computer-assisted. The analytic deductions and the translation of the equations into code require human scrutiny. No proof assistant was used.

## Credits and review

Singularitree presents the five-body construction and its reproducible certificates. Donald Saari posed the original constant-inertia question. See [related work](RESULT.md#6-related-work) and [credits and AI contributions](NOTICE.md).

Please use the repository's Issues tab to report counterexamples, implementation errors or earlier work on the same question. Include the relevant equation, source or reproducible command where possible.
