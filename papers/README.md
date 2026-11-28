# Papers on drimmR (not included in the package build: see ../.Rbuildignore)

* `joss/` — Journal of Open Source Software paper: `paper.md`, `paper.bib`, `paper.pdf`.
  Build with `./joss/build.sh` (JOSS template of the R package rticles:
  `rmarkdown::render("paper.md")`); the outputs shown in `paper.md` are reproduced by
  `Rscript joss/check_outputs.R`.

Synchronization rule: every change of the package must be reflected in the vignette and in
the JOSS paper. After a change: `R CMD build` and `R CMD INSTALL` the package, run
`Rscript joss/check_outputs.R`, update `joss/paper.md` if needed, then `./joss/build.sh`.
