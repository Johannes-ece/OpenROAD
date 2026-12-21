# Speed-up identity check

`.github/workflows/speedup-check.yml` builds the patched OpenROAD and OpenSTA
with the LibreLane 3.1.0.dev4 recipe
(Johannes-ece/librelane, `contrib/opensta-crpr-speedup`). It runs each
module's Tcl tests with the release's OpenROAD and with the patched one, and
compares all outputs (`compare_tests.sh`). It also runs OpenSTA's regression
suite with both `sta` binaries. A speed-up passes only if every output is the
same.
