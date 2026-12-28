**Topological Metastability and Variational Existence for a Framed Filament**, version 1.0.0, by James Alexander Usmar ([ORCID 0009-0001-2491-1066](https://orcid.org/0009-0001-2491-1066)). DOI: [10.5281/zenodo.25478423](https://doi.org/10.5281/zenodo.25478423).

This is a mathematics paper about one reduced model: a closed elastic loop in three-dimensional space that cannot pass through itself and carries a single field of arrows at right angles to it, scored by one energy.

What it shows:

- **Existence.** In every knot type the energy has a shape of lowest energy (Theorem 3.1).
- **Round loops.** The circular equilibria are given in closed form, with two exact tests, one for the size of the arrows and one for bending, that decide whether the energy rises under every small change (Theorem 4.1).
- **The barrier.** At the paper's settings, with the self-repulsion term switched on, changing the linking number from +1 or −1 to 0 must raise the energy by more than 1.6419, and one explicit path raises it by less than 2.447613 (Theorem 4.4).
- **Local minimisers.** At the same settings a computer-assisted proof shows that the loops with linking number −1, 0 and +1 are strict local minimisers, once moving the loop, relabelling its points and turning all its arrows together are set aside (Proposition 4.5).

What it does not claim:

- One stability estimate (Proposition 4.3) is conditional on a bound and an extension that are assumed, not proved.
- Words from physics name targets only. The paper derives, recovers and predicts nothing in physics, and its two research annexes set out what is missing.
- The computations check the mathematics; they are not empirical evidence.
- The paper has not been peer reviewed.

Files:

- `framed-filament-v1.0.0.pdf`: the paper, 38 pages, with 23 figures.
- `framed-filament-v1.0.0-latex.zip`: its LaTeX and the pictures it includes, which compile on their own.
- `value_ledger.csv`: every number the build placed in the text, with the parameter or result it was read from.
- `build_manifest.json`: the commit and the hashes of what the build wrote.
- `LICENSE-paper` and `LICENSE`: the paper, its LaTeX and the pictures of its figures are under CC BY 4.0; the code is under the MIT Licence.
- `SHA256SUMS.txt`: the checksum of each file above.

To build the paper from its code, follow the README: `python -m filament build`.
