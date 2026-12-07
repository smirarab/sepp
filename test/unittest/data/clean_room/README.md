# Reference outputs for the clean-room rewrite (SPEC-2 and SPEC-3)

These files record what SEPP's **original** code did. The clean-room setup (milestone M5)
generated them before the SATé-derived functions in `sepp/tree.py`, `sepp/alignment.py`,
`sepp/filemgr.py` and `sepp/__init__.py` were replaced by stubs that raise
`NotImplementedError`. Tests of the rewrite load them and compare.

Until `get_logger` exists again, every `sepp` submodule fails to import, so the existing test
suite fails in this commit. `import sepp` alone succeeds.

## Provenance

- **Code:** `smirarab/sepp` `master` at `e1e5dc6`. Its four stubbed files equal those of
  `ae9a28d`, the commit the specs were written against, except for `sepp/__init__.py`'s
  `version` line.
- **Environments:** Python 3.12.16 on macOS (arm64), with DendroPy 4.6.0 and with DendroPy 5.1.3.
- **Generated** on 2026-12-07. The generators are kept outside this repository; you don't need
  them to use these files.
- **Reproducibility:** four runs gave byte-identical files: two under each DendroPy version, with
  different `random` seeds and different `PYTHONHASHSEED` values.
- **Recorded values only.** An exception is recorded as its type and message (some records keep
  only the type), never as a traceback.

## Messages

Exception messages and printed text are recorded **as observed**. The specs say which parts are
required. For example, SPEC-3 A-1 requires only that the `TypeError` for an unknown source
include `src`. A test should check what the spec requires, and need not copy the original
wording.

## Format

- **Encoding:** every `*.json.gz` is gzipped UTF-8 JSON, written compactly.
- **Exceptions:** `{"type": <class name>, "message": <str>}`. The message is omitted where only
  the type was kept.
- **`<tmp>`:** in paths and messages, this stands for the temporary directory a case ran in.
- **`digest(x)`:** the SHA-256 hex digest of `json.dumps(x, ensure_ascii=True, separators=(",",
  ":"))`, encoded as ASCII.

### `spec3/fasta_cases.json.gz`: A-1, and `read_filepath`

One entry per case:
- **`input`:**
  - **`kind: "text"`:** `content` was written to `<tmp>/<case>.fasta` as its UTF-8 bytes, with
    no newline translation.
  - **Other kinds:** described in place.
    - `io.StringIO`: holding `content`.
    - `open(path)`: the `multi_line` case's file, opened for text reading.
    - A missing `str` path.
    - The `int` `42`.
    - `None`.
    - A `pathlib.Path` to the `multi_line` case's file.
- **`read_fasta`:** the outcome of `list(_read_fasta(src))`.
  - `result`: a list of `[name, sequence]`, or `exception`.
  - `stdout`: what was printed.
  - `closed_after`: for the `open(path)` case, whether the file was closed afterwards.
- **`read_filepath`:** the outcome of `MutableAlignment().read_filepath(path[, file_format])`.
  - `returns_self`.
  - `result`: the alignment's items in order, as `[name, sequence]`, or `exception`.

### `spec3/fasta_repo_files.json.gz`: every FASTA file under `test/unittest/data/`

These are the files whose first non-blank character is `>`, excluding `clean_room/`. Each was
read with `MutableAlignment().read_filepath(path)`. The record is keyed by its path relative to
the repository's root:
- **`file_sha256`:** of the file's bytes.
- **`n_sequences`** and **`total_length`**.
- **`names_sha256`:** `digest(names)`, in item order.
- **`content_sha256`:** `digest([[name, sequence], …])`, in item order.
- **`first`** and **`last`:** up to three `[name, length]` pairs.

### `spec3/alignment.json.gz`: A-2 and A-3

- **`A-2`:** each subject's `input` gives `items`, the entries in order, and `sub_keys`. They
  build a `MutableAlignment`. When `sub_keys` is a list, the subject is instead
  `get_soft_sub_alignment(sub_keys)` of that alignment, a `ReadonlySubalignment`.
  - `get_num_taxa`, `is_empty` and `is_aligned` each record `{"value": …}` or
    `{"exception": …}`.
- **`A-3.init`:** properties of a fresh `MutableAlignment()`.
- **`A-3.get_hard_sub_alignment`:**
  - **The base** is built from `input.items`; its `datatype` attribute is set when
    `input.datatype` isn't null.
  - **The call** is `base.get_hard_sub_alignment(sub_keys)`. `sub_keys` is a list, or a tuple
    when `sub_keys_type` is `tuple`.
  - **Recorded:** `result` (class, items, `datatype`, `is_new_object`) or `exception`, and
    `base_after`, the base's items after the call.

### `spec3/helpers.json.gz`: H-1, H-2, H-3

- **`H-1`:** `open_with_intermediates(path, mode)`.
  - `path` is under `<tmp>`. For `bare_file_name`, it is a bare name, opened with the current
    directory set to `<tmp>`.
  - **Before the call:** `existing_directory` first creates `<tmp>/existing/`.
    `parent_is_file` and `ancestor_is_file` first create a regular file at `<tmp>/afile` and
    `<tmp>/afile2`.
  - **After a successful open,** `x` (`b"x"` in binary mode) was written and the file closed.
  - **Recorded:** the result's class and mode, or the exception; `parent_is_dir_after`; and
    `file_exists_after`.
- **`H-2`:** one entry per `SEPP_DEBUG` value (unset, `true`, `TRUE`, `false`, `1`). Each comes
  from a fresh interpreter, with the current directory at `<tmp>`, running a script named
  `h2_probe.py` that does this in order:
  1. `import sepp`; `default_name` is `sepp.get_logger().name`.
  2. `sepp.get_logger("m5.probe")` three times. It records:
     - `same_object`, whether the first and third results are the same object;
     - `handlers_after_three_calls`, `handler_classes`, `logger_level`, `handler_levels` and
       `propagate`.
  3. `set_loggers_is_set` and `set_loggers`: whether `sepp.__dict__["__set_loggers"]` is a
     `set`, and its sorted contents.
  4. On that logger, `info("probe info message")` and then `debug("probe debug message")`.
     Each line on stderr gives a `log_lines` entry:
     - `shows_time_hh_mm_ss`, `shows_file_name` (`h2_probe.py`) and `shows_line_number`, the
       line of that call;
     - `masked`, the line with the time, file name and line number replaced.
  5. `import sepp.alignment, sepp.filemgr, sepp.tree`. It records
     `sepp_alignment_handlers_before_reset`, the handlers on `logging.getLogger("sepp.alignment")`.
  6. `sepp.reset_loggers()`, with its printed output discarded. It records:
     - `sepp_alignment_handlers_after_reset`;
     - `alignment_LOG_is_logger`, whether `sepp.alignment._LOG` is that logger;
     - `set_loggers_after_reset`.
- **`H-3`:** `log_exception` inside an `except` block, with `SEPP_DEBUG` unset.
  - **`inside_except_debug_logger`:** a plain `logging.getLogger("m5.h3.debug")`, set to DEBUG,
    with `propagate = False` and a handler that collects records. It runs inside
    `except ValueError` after `raise ValueError("boom")`.
  - **`inside_except_get_logger_default_level`:** `sepp.get_logger("m5.h3.configured")` with the
    same collecting handler. It runs after `raise KeyError("k")`.
  - **Recorded:** the number of records and their levels, and whether the message has a
    `Traceback (most recent call last)` header and the exception's line.

### `spec2/`: the trees, how they are prepared, and what is recorded

- **Fixtures:**
  - the repository's
    `q2-fragment-insertion/reference_phylogeny_tiny.nwk`, `simulated/test.tree`,
    `upp/test.tree`, `mock/pyrg/sate.tre` and `mock/rpsS/sate.tre`, all under
    `test/unittest/data/`;
  - the synthetic `trees/*.nwk`, made from a fixed seed with the standard library only:
    - `balanced_64`: perfectly balanced, with every edge length 1.0;
    - `caterpillar_50`;
    - `polytomies_40`: 12 nodes with 3 to 5 children;
    - `zero_and_missing_lengths_40`: 16 edges of length 0.0 and 12 with no length.

  A file's key is its path below `test/unittest/data/` with `/` turned into `__` and the
  extension dropped (`mock__pyrg__sate`), or its base name for a synthetic tree.
- **Loaded as SEPP does:**
  1. `PhylogeneticTree(dendropy.Tree.get_from_stream(open(path), schema="newick",
     preserve_underscores=True))`;
  2. `tree.get_tree().resolve_polytomies()`;
  3. `tree.lable_edges()`.

  This loaded tree is the **base**.
- **Prepared tree:** `PhylogeneticTree(Tree(base.den_tree))`, then `.get_tree().deroot()`, as
  `decompose_tree` does before bisecting.
- **Newick:** `tree.as_string(schema="newick", suppress_rooting=True,
  suppress_internal_node_labels=True).strip()`.
- **Edge labels in postorder:** `[e.label for e in tree.postorder_edge_iter()]`.
- **Edge descriptor:**
  - `label`, the edge's label from `lable_edges`;
  - `n_below`, the number of leaves below the edge's head;
  - `head_leaves_sha256`, `digest(sorted taxon labels below the head)`;
  - `head_leaves`, that sorted list, when it has at most 32 names.

  A null descriptor means the function returned `None`.

### `spec2/decompositions/<fixture>.json.gz`: the golden decompositions

`combinations` is keyed `<decomp_strategy>/<strategy>/<maxSize>`. It covers:
- `decomp_strategy` in {`normal`, `hierarchical`, `centroid`, `midpoint`};
- `strategy` in {`centroid`, `longest`};
- `maxSize` in {5, 10, 25, 50}.

Each combination ran `PhylogeneticTree(Tree(base.den_tree)).decompose_tree(maxSize,
strategy=strategy, minSize=maxSize / 4, tree_map={}, pdistance=1,
decomp_strategy=decomp_strategy, distances=None, maxDiam=None)` on a freshly loaded base.
`subsets` lists the returned map's entries in key order, each with:
- `key`;
- `leaf_node_names` (`leaf_node_names()`);
- `newick`;
- `edge_labels_postorder`.

`n_subsets` and `sizes` summarize them. None of the 288 combinations raised.

### `spec2/functions.json.gz`: function-level goldens

**`T-9_is_valid_tree`:** hand-built trees.
- **Built** with a new `TaxonNamespace` and `Tree(taxon_namespace=…)`, with `is_rooted` as given.
- **Root's children:** from `input.root_children`. A string is a leaf with that taxon label; a
  list is an internal node whose children are built the same way, in order (`new_child`).
- **Recorded:** `value` or `exception` (type only).

**Per fixture** (keyed as above):
- **`T-1`:** a `PhylogeneticTree` built on `Tree(base.den_tree)` with `map_internal_node_names`
  `True` and `False`. Recorded: whether it keeps the same `Tree` object, `n_leaves`, the root
  edge's tail and length after construction, the source's root edge length before, and whether
  `_namemap` is `None`. `non_tree_argument` is a string passed instead of a tree (type only).
- **`T-2_count_leaves` and `T-3_leaf_node_names`:** on a prepared tree.
- **`T-4_calc_splits`:** on a prepared tree after `calc_splits()`. Recorded: the number of edges
  carrying the leaf-count cache, how many are wrong against a fresh count, and the root edge's
  count.
- **`T-5_get_centroid_edge`:**
  - `get_centroid_edge(minSize)` on a fresh prepared tree. The `minSize` values are 1, 1.25, 2,
    5, 12.5, n/4, n/2, n−1 and n, where n is the leaf count;
  - `,after_calc_splits`: `calc_splits()` was called first;
  - `minSize=None`: the call with `None`.
- **`T-6_get_longest_edge`:** `get_longest_edge(minSize)` on a fresh prepared tree, for `None`
  and the same values.
- **`T-8_bipartition_by_edge`:** on a fresh prepared tree.
  - **`with_cache`:** `calc_splits()` was called before the edge was chosen and cut;
    `no_cache`: it wasn't.
  - **The chosen edges:**

    | Case | Edge |
    |---|---|
    | `centroid_edge_min1` | `get_centroid_edge(1)` |
    | `longest_edge_min_none` | `get_longest_edge(None)` |
    | `first_root_child_edge` | the edge of the root's first child |
    | `last_root_child_edge` | the edge of the root's last child |
    | `first_leaf_edge` | the first edge in postorder |
    | `first_internal_edge_below_a_root_child` | the first edge in postorder whose tail is neither `None` nor the root, and whose head is internal |
    | `middle_internal_edge_below_a_root_child` | of those edges, in postorder, the one at index `len // 2` |

  - **Recorded:**
    - the edge's descriptor, its index in postorder, and whether its tail is the root;
    - for each of `t1` and `t2` from `bipartition_by_edge(e)`: `n_leaves`, the root's child
      count, `newick`, `edge_labels_postorder`, and `cache` (the edges carrying the cache, and
      how many are wrong against a fresh count);
    - `n1_plus_n2_equals_n`.
- **`get_breaking_edge`:**
  - `get_breaking_edge(option, 5)` on a fresh prepared tree, for several spellings of
    `centroid`, `longest` and `clade`, and for `nonsense`;
  - the `clade` option on `PhylogeneticTree(Tree(base.den_tree))` without `deroot()`, which
    records its root's child count.

## Coverage

| Spec item | Where |
|---|---|
| SPEC-3 §5, FASTA cases: multi-line; header with spaces and a tab; lowercase, `-`, `.`, `*` and spaces; `\r\n`; empty file; lines before the first header; bare `>`; duplicate names through `read_filepath`; a file object; a missing path, with its stdout; an `int` source | `spec3/fasta_cases.json.gz`: `multi_line`, `header_spaces_and_tab`, `sequence_characters`, `crlf_line_endings`, `empty_file`, `lines_before_first_header`, `bare_header`, `bare_header_last`, `duplicate_names`, `file_object_stringio`, `file_object_open_text`, `missing_path`, `int_source` (with more cases) |
| SPEC-3 §5, every FASTA file under `test/unittest/data/` through `read_filepath` | `spec3/fasta_repo_files.json.gz` (27 files, 41,618 sequences) |
| SPEC-3 §5, A-2 and A-3 on small alignments: the empty case; `get_hard_sub_alignment` with all-gap columns and a missing key | `spec3/alignment.json.gz` |
| SPEC-3 §5, H-1: nested new directories; an existing directory; a parent that is a file; a bare file name | `spec3/helpers.json.gz` `H-1` |
| SPEC-3 §5, H-2: one handler after repeated calls; the level by `SEPP_DEBUG`; `reset_loggers()` still reconfigures; the format shows the file name and line number | `spec3/helpers.json.gz` `H-2` |
| SPEC-3 §5, H-3: a traceback logged at DEBUG inside an `except` block | `spec3/helpers.json.gz` `H-3` |
| SPEC-2 §5, the fixtures, five in the repository and four synthetic | `spec2/decompositions/`, and `trees/` |
| SPEC-2 §5, golden decompositions: `centroid` and `longest`; `maxSize` 5, 10, 25, 50 with `minSize = maxSize / 4`; `normal`, `hierarchical`, `centroid` and `midpoint` | `spec2/decompositions/*.json.gz` |
| SPEC-2 §5, T-5 and T-6 across `minSize` values, including `None` and the `AssertionError` case | `spec2/functions.json.gz`: `T-5_get_centroid_edge`, `T-6_get_longest_edge` |
| SPEC-2 §5, T-8 on chosen edges: both Newicks and their child order; the cache invariant; n(t1) + n(t2) = n | `spec2/functions.json.gz` `T-8_bipartition_by_edge` |
| SPEC-2 §5, T-9 on hand-built trees covering every branch | `spec2/functions.json.gz` `T-9_is_valid_tree` |
| SPEC-2 §5, `get_breaking_edge` with mixed-case names and an unknown name | `spec2/functions.json.gz` `get_breaking_edge` |
| SPEC-2 T-1 to T-4 | `spec2/functions.json.gz`: `T-1`, `T-2_count_leaves`, `T-3_leaf_node_names`, `T-4_calc_splits` |
