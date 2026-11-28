# Contributing to drimmR

Thank you for your interest in `drimmR`. The reference repository is on
[PLMLab](https://plmlab.math.cnrs.fr/lmrs/statistique/drimmR); it is mirrored on
[GitHub](https://github.com/nicolasv-dev/drimmR), where anyone can open an issue.

## Reporting a problem or asking a question

Open an issue on GitHub: <https://github.com/nicolasv-dev/drimmR/issues>.
Please give a short, reproducible example (the model, the data or `data(lambda)`, the
call and the output or error message) and the output of `sessionInfo()`.

You can also write to the maintainer, Nicolas Vergne (<nicolas.vergne@univ-rouen.fr>).
The package is maintained by researchers of the LMRS (University of Rouen Normandy) on a
best-effort basis: we try to answer within a few weeks.

## Contributing code or documentation

1. Please first open an issue to discuss the change you wish to make.
2. Changes are proposed as pull requests on GitHub (or merge requests on PLMLab for
   members of the project). They are reviewed and integrated in the PLMLab repository,
   which is then mirrored on GitHub; please do not expect a pull request to be merged
   directly on GitHub.
3. Before proposing a change, please check that:
   * the unit tests pass and the package check is clean:
     `R CMD build .` then `R CMD check --as-cran drimmR_*.tar.gz`;
   * new features or bug fixes come with tests in `tests/testthat`;
   * the documentation (roxygen comments, then `roxygen2::roxygenise()`), the vignette
     and `NEWS.md` are updated.

## Code of Conduct

This project follows the [Contributor Covenant](https://www.contributor-covenant.org/),
version 1.4. In short: be respectful and welcoming, accept constructive criticism, and
focus on what is best for the community. Harassment and personal attacks are not
tolerated.

Project maintainers may remove, edit or reject comments, commits, code, issues and other
contributions that are not aligned with this Code of Conduct. Unacceptable behavior may be
reported to the maintainer (<nicolas.vergne@univ-rouen.fr>); all complaints will be
reviewed and kept confidential.
