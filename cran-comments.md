# skyscapeR 2.0.0 submission comments (working draft)

## Submission history

I request restoration of skyscapeR to CRAN. CRAN's incoming check records
that version 1.0.0 was archived on 24 October 2025 for a policy violation
concerning Internet access. The 10 October message requested corrections by
24 October. I left Bournemouth University in 2025 and had not updated my
maintainer email address promptly. I remain the maintainer. Please use
fsilva@stonexsky.com for future correspondence.

Installation and package loading require no downloads. Users who need
ephemeris files can install swephRdata explicitly or set SE_EPHE_PATH to
existing files. HeyWhatsThat requests are made by explicit user calls and
use HTTPS with timeouts. Network-dependent examples are skipped during checks.

## Changes

This release revises orientation-distribution tests and the propagation of
measurement uncertainty. It adds terrain and sky reconstruction tools and
updates astronomical event calculations. NEWS.md summarises changes affecting
published analyses. The README contains migration instructions.

The package unpacks its stellar catalogue in session-temporary storage.
Bundled data credits and terms are documented in COPYRIGHTS.

## Preparation checks

On 28 November 2026 the 2.0.0 source package built and installed on Linux
with R 4.5.3. The vignette rebuilt with swephRdata available.
All 78 Rd help files parsed successfully. The manual coverage check passed
for 76 function entries, 523 formal arguments and 23 vignette topics.
The validation register's 156 study/function associations have help links.

## R CMD check results

### macOS (28 November 2026)

R CMD check --as-cran skyscapeR_2.0.0.tar.gz:

- R 4.6.2 (2026-10-29).
- Platform: aarch64-apple-darwin23 (Apple Silicon).
- Running under macOS Golden Gate 27.0.1.
- Result: 0 ERRORs, 0 WARNINGs, 1 NOTE.

All examples, all ten test scripts, vignette checks and rebuilding, and
PDF and HTML manual checks passed.

The single NOTE is from CRAN incoming feasibility. It identifies this as a
new submission of an archived package and lists swephRdata as a suggested
package outside mainstream repositories. The archive history and Internet
access changes are explained above. swephRdata is available from
https://rstub.r-universe.dev via Additional_repositories; the incoming check
confirmed its availability. It supplies optional ephemeris data and is not
a required installation dependency.

### Windows R-release (28 November 2026)

win-builder checked skyscapeR_2.0.0.tar.gz:

- R 4.6.2 (2026-10-29 ucrt).
- Platform: x86_64-w64-mingw32.
- Running under Windows Server 2022 x64 (build 20348).
- Result: 0 ERRORs, 0 WARNINGs, 1 NOTE.

Examples, all ten test scripts, vignette checks and rebuilding, and PDF and
HTML manual checks passed. swephRdata was not installed on the checking
machine (reported as INFO), although its availability in the additional
repository was confirmed. Checks requiring that optional data therefore
cannot be assumed to have exercised the same paths as the macOS checks.

The single incoming-feasibility NOTE includes the archive status and
swephRdata repository described above. It also flags these correctly spelt
words in DESCRIPTION: Lomsdalen (an author's surname) and Skyscape (the
subject of the package).

The NOTE additionally reports that the University of Malta reference URL
https://www.um.edu.mt/library/oar/handle/123456789/12032 in the vignette
exceeded the checker's limit of ten redirects.
Both vignette links have now been replaced with the article DOI,
https://doi.org/10.1177/002182869302400302. Confirmation from a check of the
rebuilt tarball is pending.

### Outstanding release checks

Windows R-devel results are pending. The macOS and Windows R-release
results above precede the documentation-index patch adding access to the
online technical manual. Rebuild and check the final source tarball after
applying that patch and the DOI link correction.

## Reverse dependencies

A search of the CRAN source package index retrieved on 20 November 2026
found no packages listing skyscapeR in Depends, Imports, LinkingTo,
Suggests or Enhances. [Refresh at submission if the index has changed.]
