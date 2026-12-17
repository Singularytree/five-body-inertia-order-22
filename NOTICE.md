# Credits and research status

Singularitree is the public author of this research note and accompanying verification package. The project concerns one five-body construction and its certificates.

Donald Saari posed the constant-inertia conjecture. The proof uses Newtonian dynamics, the classical Lagrange–Jacobi identity, Taylor series, interval arithmetic and the contraction mapping theorem. The work of Schmah and Stoica on generic vector fields and the four-body project of Mitra and Cao provide context. See [the bibliography and scope comparison](RESULT.md#6-related-work).

## AI contribution and review

Singularitree directed the research question, requested additional checking and selected the result for publication. ChatGPT contributed substantially to the mathematical approach, numerical search, derivations, implementation of the two certificates, testing, drafting and release preparation. The two included implementations share the initial data and project history.

A separate AI-assisted review reported a further check from the same input using 800-bit Arb arithmetic through python-flint 0.9.0. That script and report are outside this distribution. Neither is needed for either included certificate. No independent human peer review or formal proof-assistant verification is claimed.

## Materials and rights

The four project checkers, box data and recorded output are preserved as reviewed. This edition adds a verification runner, updates the exposition and supplies citation and integrity files. No third-party article, software distribution, external reviewer script or external dataset is included. Python is obtained separately under its own licence. References remain subject to their authors' rights.

No new licence is granted with this release.
