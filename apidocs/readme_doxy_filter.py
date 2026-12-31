#!/usr/bin/env python3
"""Doxygen INPUT_FILTER for README.md: strip GitHub picture block and inject doxyYoda hero."""

from __future__ import annotations

import re
import sys
from pathlib import Path

HERO_BLOCK = """\\htmlonly
<section class="doxyyoda-hero" aria-label="featom overview">
  <div class="doxyyoda-hero__copy">
    <div class="doxyyoda-hero__brand">
      <span class="doxyyoda-hero__eyebrow">High-Order Atomic FEM</span>
    </div>
    <p class="doxyyoda-hero__lead">Radial Schrödinger and squared-Hamiltonian Dirac finite element solvers achieving 1e-8 Ha accuracy across Z = 1..92 with high-order Gauss-Jacobi and Gauss-Lobatto quadrature.</p>
    <div class="doxyyoda-hero__actions">
      <a class="doxyyoda-btn doxyyoda-btn--primary" href="https://doi.org/10.1016/j.cpc.2023.109051">CPC 2024 Paper</a>
      <a class="doxyyoda-btn doxyyoda-btn--ghost" href="https://github.com/atomic-solvers/featom">GitHub</a>
    </div>
  </div>
  <div class="doxyyoda-hero__media">
    <img src="featom-hero.svg" alt="Uranium Z=92 exponential radial finite-element mesh with singular Gauss-Jacobi nodes and spectral p-convergence"/>
  </div>
</section>
\\endhtmlonly
"""


def main() -> int:
    if len(sys.argv) != 2:
        sys.stderr.write("usage: readme_doxy_filter.py <README.md>\n")
        return 2
    sys.stdout.reconfigure(encoding="utf-8")
    text = Path(sys.argv[1]).read_text(encoding="utf-8")
    text = re.sub(
        r'\A\s*<p align="center">\s*<picture>.*?</picture>\s*</p>\s*',
        "",
        text,
        count=1,
        flags=re.DOTALL,
    )
    heading = "# featom: Finite Element Solvers for Atomic Structure Calculations\n"
    if heading in text and "doxyyoda-hero" not in text:
        text = text.replace(heading, heading + "\n" + HERO_BLOCK + "\n", 1)
    sys.stdout.write(text)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
