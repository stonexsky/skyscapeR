# skyscapeR 2.0.0 submission comments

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

## Check results

skyscapeR 2.0.0 was checked on 28 November 2026 in these environments:

- macOS: R 4.6.2 (2026-10-29), aarch64-apple-darwin23, macOS Golden Gate
  27.0.1; local R CMD check --as-cran after rebuilding the source package.
- Windows R-release (win-builder): R 4.6.2 (2026-10-29 ucrt).
- Windows R-devel (win-builder): R Under development (2026-11-17 r90926 ucrt).

Both Windows checks used x86_64-w64-mingw32 on Windows Server 2022 x64
(build 20348). All three checks returned 0 ERRORs, 0 WARNINGs and 1 NOTE
(CRAN incoming feasibility). Examples, all ten test scripts, vignette checks
and rebuilding, and PDF and HTML manual checks passed in all three
environments. No invalid URLs were reported.

## Explanation of the NOTE

- New submission / archived package: this is a request for restoration;
  the archive history and Internet access changes are explained above.
- Possible misspellings (Windows checks): Lomsdalen is an author's surname; Skyscape is the
  subject of the package. Both are correctly spelt.
- swephRdata is an optional suggested package hosted at
  https://rstub.r-universe.dev, declared in Additional_repositories.
  All three incoming checks confirmed its availability there. It provides
  ephemeris data and is not required for package installation or loading.

win-builder also reported as INFO that swephRdata was not installed on the
checking machines. Checks requiring that optional data are skipped when
it is unavailable.

## Reverse dependencies

The CRAN source package index retrieved on 28 November 2026 contained no
packages listing skyscapeR in Depends, Imports, LinkingTo, Suggests or Enhances.
