# Contributing to cutoffbias

## Questions and problems

Open an issue at https://github.com/qili3613/cutoffbias/issues. For a problem, include

- a short example that shows it, with made up counts if the real ones are private
- what you expected and what happened
- the output of `sessionInfo()`

Issues are answered as time allows, usually within two weeks.

## Changes

1. Open an issue first for anything larger than a small fix.
2. Fork the repository and make the change on a new branch.
3. Add a test in `tests/testthat` that fails without the change.
4. Update the help page in `man/` if the behaviour changes. The help pages are written by hand.
5. Run `devtools::check()`.
6. Open a pull request that says what changed and why.

The tests compare the results with stored values from the code of the article. A change that alters these values needs a reason in the pull request and a line in `NEWS.md`.

Please be kind and respectful to everyone who takes part.
