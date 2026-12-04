# Reference outputs for merging jplace files

Generated with `tools/merge/seppJsonMerger.jar` (sha256
`cd70b6228e16dab8f8ab8db1214bde877ed218485f650d51980be2b4ead9a161`) at `smirarab/sepp` `ae9a28d`,
before that jar was replaced by a Python module. Tests compare the module's output with these
files as parsed JSON.

| Files | Input | Placements |
|---|---|---|
| `tempmerge.expected.json` | `../tmp/tempmerge`, its `data/tmp/` paths made absolute | 87 |
| `empty.input.txt`, `empty.expected.json` | the main tree of `tempmerge`, then an empty line: no subsets | 0 |
| `tiny-alpha13/` | SEPP's merge input from CI's functional test: `sepp-package/run-sepp.sh` on `../q2-fragment-insertion/` with `-x 2 -b 1`, using the bundled pplacer 1.1.alpha13 (macOS build) | 10 |
| `tiny-alpha17/` | the same run with pplacer 1.1.alpha17 (Linux release build), as in CI's second functional test | 10 |

In `tiny-alpha13/` and `tiny-alpha17/`:
- `merge.input.txt` is the text SEPP piped to the jar, captured by a `java` wrapper on `PATH`.
  Each jplace path in it is replaced by the name of a copy in the same folder, `jplace.<i>.json`.
  Resolve those names against the folder before merging.
- `expected.json` is the jar's output, SEPP's `funcTest_placement.json`.
- The jplace files' `metadata.invocation` held host paths; they were made relative. The jar
  ignores that field, and re-running it on these files reproduced `expected.json` byte for byte.
