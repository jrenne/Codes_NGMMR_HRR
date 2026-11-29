# Supplementary technical note

`Technical_note.pdf` contains the full probability allocations, monthly linear
programs, numerical implementation details, alternative spot targets and earlier
consumption calibrations, plus the saved-result fit-illustration check and a detailed threshold source audit
(Section S7).
The comment retains a short identification construction and the complete proofs
of its monthly-model solution, pricing and historical-moment inversion.

To rebuild this note from this directory with a LaTeX installation:

```sh
latexmk -pdf -interaction=nonstopmode -outdir=build HRR_comment/Technical_note.tex
```

The source uses the supplied bibliography fragment and the unchanged figure
assets in `../manuscript/`. It requires no research workspace, downloads or
fresh parameter estimation. Section and object numbers beginning with S refer
to this note; other numbered references refer to the accompanying comment.
