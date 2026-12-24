## caustests 1.1.8

This release corrects two silent faults: caustests() joined the periods around a missing value, and xtpcmg(effects = "twoways") used the standard errors of the one-way model. Other results do not change.

## Test environments

* Linux, R 4.5.3, R CMD check --as-cran

## R CMD check results

0 errors | 0 warnings | 1 note

The note is about the incoming checks, which need Internet access to CRAN; it was not available on the test machine.
