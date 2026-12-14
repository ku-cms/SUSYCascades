# Patch changelog — audit fixes on `fix/audit-2026-12`

One entry per commit, newest last. Each entry states the problem and its root cause
(`file:line` on the parent commit), the effect on physics or data, the fix and why it is
correct, and the exact check that was run.

Base: `origin/master` at `ccb1f3e3` (2026-12-13).

Standalone checks live in `tests/audit/` and need only ROOT:

    tests/audit/run.sh            # builds with -Wall -Wextra, ASan + UBSan, and runs every test

"Output change" below means a change in the reduced ntuple for valid input. Fixes that only
replace undefined behaviour say so explicitly.

---
