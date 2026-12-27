# Three localized pulses in a mass dimer

[23-page note](proof.pdf) · [Source](proof.md) · [Main verification](certify.py)

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributors. See §2 for the fixed-speed accumulation question from the literature and §23 for attribution. The computer-assisted result offered for review proves three individual mass intervals at speed 32 and local continuation, not accumulation or stability. These are quadratic FPUT springs, not uncompressed Hertz contacts. Localization refers to strain and velocity.

## Reproduce

Tested with Python 3.12.3, NumPy 2.5.5, python-flint 0.9.0 and SciPy 1.18.1. Run here with assertions enabled. The first two commands only need NumPy and python-flint in addition to Python.

~~~sh
python3 -I certify.py
python3 -I negative.py
python3 -I audit.py
python3 -I variation.py
~~~

- **certify.py**: exact rational decimal centers are enclosed using Arb real balls at 210 bits. All three cases run by default. A single data file can also be given as an argument. The displayed Y and Z correspond to y and z-star of §10. The estimates are for the infinite lattice. No data from the trial generating program are trusted beyond the supplied centers; the derivative inverse is computed and verified again. Failure means a ball has not been validated. The acceptance conditions are for this proof only, not for the limiting question.
- **negative.py**: three expected failures at the residual test after perturbing the reciprocal mass, a strain or a velocity by 1e-20. Intermediate Y and Z values refer to altered inputs.
- **audit.py**: periodic ring, a two-site shift after two time units, energy, momentum, optical cancellation and area identity. The second run for each input perturbs the inverse mass and no longer matches the shift. These are numerical cross-checks.
- **variation.py**: rechecks the certificates and independently compares all 29 core derivative columns on a larger periodic box via complex perturbations. It tests the indexing and weight conventions without using the interval Taylor recurrence in the comparison solver.

| JSON label | Approximate mass ratio | Upper bound on Y | Upper bound on Z |
|---|---:|---:|---:|
| [3](case3.json) | 0.330837331054 | 1.66e-48 | 0.346 |
| [8](case8.json) | 0.119021973612 | 1.85e-44 | 0.349 |
| [14](case14.json) | 0.067987536619 | 2.54e-42 | 0.508 |

Each file is a list of 29 strings: 14 unweighted scaled strains, 14 unweighted scaled velocities, then reciprocal mass. The remaining initial entries at the center are zero, and the orbit enclosure allows nonzero tails. The article gives all transformations and constants.

## Discovery and records

The initial guesses were found on shorter finite chains, first at speed 10. A common Gaussian input did not reliably converge when changing speed. **seed.py** starts separately from those three approximate profiles, and **generate.py** performs further high-precision refinement with a numerical inverse. For optional regeneration, copy the two files to a scratch folder and run `python3 generate.py` there; it writes three JSON files. Last digits can change. Verification uses the pinned files, not a regenerated example.

[Development excerpts](development.jsonl) include selected public progress notes in Chinese, initial code and proof drafts, and [technical checks](trace.jsonl). Earlier snippets and approximations are superseded by the final source and note. These are not a complete export.

To typeset using Pandoc and TeX Live:

~~~sh
pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=1.15in -V papersize:a4 -V fontsize=12pt -V colorlinks=true -V fontfamily=newtxtext
~~~

Text and data: CC BY 4.0. Code: Apache-2.0.
