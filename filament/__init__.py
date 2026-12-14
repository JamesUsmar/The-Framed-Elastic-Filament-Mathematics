"""The build system of the paper *Topological Metastability and Variational Existence for an Abelian–Higgs Framed
Filament* by James Alexander Usmar.

What it is for: every number of the paper is declared in ``params/`` or computed into ``results/`` by this package,
placed in the LaTeX by the build, and checked before the PDF is made. Run ``python -m filament --help`` for the
commands. The modules are:

* ``paths``: where things are, and the small helpers shared by the rest;
* ``params``: reads the declared parameters, with their units and sources;
* ``circle``: the closed-form circular equilibria of Theorem 4.1, their criteria and the stability windows;
* ``hessian``: the discretised functional F_C and the Fourier-block Hessians that Table 1 reports;
* ``barrier``: the lower bound of Theorem 4.4 and the circular phase-slip saddle;
* ``results``: writes ``results/`` from ``params/`` and checks it;
* ``values``: the registry of the numbers the paper prints, and their formatting;
* ``assemble``: builds the LaTeX from ``paper/``, applying the open choices of ``registers/decisions.csv``;
* ``checks``: the checks that stop the build;
* ``latex``: compiles the LaTeX to PDF and reads its log.
"""
