## New version submission

CRAN flagged the C++11 requirement and the `LazyData` field without a data directory. DtD 0.2.3 removes both declarations and builds with R’s default C++ standard.

## Test environments

All checks reported 0 errors and 0 warnings. The only note was the **archive note**. The CRAN incoming check recorded that DtD was archived on 2025-12-25. ASan, UBSan, and Valgrind reported 0 errors.

**Test environment**

The regular hosted checks used `--as-cran --no-manual` with the incoming check disabled.

- Debian 13 (x86_64), R 4.6.2, GCC and G++ 14.2.0, `--as-cran`. Archive note.
- Ubuntu 26.04.1 LTS (x86_64), R 4.5.3, R 4.6.2, and R-devel r90998, GCC and G++ 15.2.0. 0 notes.
- macOS 26.7.2 (arm64), R 4.6.2, Apple Clang 21.0.0. 0 notes.
- Windows Server 2025 (x86_64), R 4.6.2 (UCRT), GCC and G++ 14.3.0. 0 notes.
- Fedora Linux 44 (x86_64), R-devel r90998, GCC and G++ 16.2.1, ASan and UBSan with leak detection disabled. The check used `--as-cran --no-manual --no-build-vignettes`. 0 notes.
- Fedora Linux 44 (x86_64), R-devel r90991, GCC and G++ 16.2.1, Valgrind 3.27.1 with origin tracking and full leak checks. 0 notes.
- Ubuntu 26.04.1 LTS (x86_64), R-devel r90991, Clang 23.1.6. One check used ASan and UBSan with leak detection disabled. The other used UBSan. Both reported 0 notes.
- macOS 15.2 (arm64), R 4.6.2, Apple Clang 17.0.0 and GNU Fortran 14.2.0. 0 notes.
- devtools::check_win_devel(), devtools::check_win_release(), and devtools::check_win_oldrelease(). Archive note. 
