# Third-party notices for the bundled tools

The programs in this folder are not part of SEPP. They are separate programs, written and
copyrighted by others, which SEPP and UPP run as subprocesses. Each is distributed under its own
licence, the GNU General Public License, version 3 (GPL-3.0), and not under SEPP's licence. The
full text of the GPL-3.0 is in `LICENSE-GPL-3.0.txt`, next to this file.

`config_sepp` copies the programs for your platform, this notice and the licence text into
`~/.sepp/bundled-v<version>/`, or into `.sepp/bundled-v<version>/` with `config_sepp -c`. There
the Linux programs lose their `-64` suffix.

## HMMER 3.1b2

- **Files:** `Darwin/hmmalign`, `Darwin/hmmbuild`, `Darwin/hmmsearch`, `Linux/hmmalign-64`,
  `Linux/hmmbuild-64` and `Linux/hmmsearch-64`.
- **Copyright:** Copyright (C) 2015 Howard Hughes Medical Institute, as the programs state it.
- **Licence:** GPL-3.0. The programs state: "Freely distributed under the GNU General Public
  License (GPLv3)."
- **Website:** <http://hmmer.org/>
- **Source:** <http://eddylab.org/software/hmmer/hmmer-3.1b2.tar.gz>

## pplacer and guppy v1.1.alpha13

- **Files:** `Darwin/pplacer`, `Darwin/guppy`, `Linux/pplacer-64` and `Linux/guppy-64`.
- **Version:** v1.1.alpha13, commit `1ec7786`. The programs report `v1.1.alpha13-0-g1ec7786`.
- **Copyright:** Copyright 2011, Erick Matsen and Aaron Gallagher, as pplacer's documentation
  states it. pplacer's `AUTHORS` file lists its authors.
- **Licence:** GPL-3.0.
- **Website:** <https://github.com/matsen/pplacer>
- **Source:** the tag `v1.1.alpha13` of <https://github.com/matsen/pplacer>, as an archive:
  <https://github.com/matsen/pplacer/archive/refs/tags/v1.1.alpha13.tar.gz>
- **Libraries:** the programs include other libraries, linked statically, under their own
  licences. Among them are the GNU Scientific Library and, in guppy, cddlib (Copyright (C) 1996,
  Komei Fukuda; GPL-2.0-or-later), whose source is in pplacer's `cdd_src/`. The Linux programs are
  linked statically throughout, and also include zlib, SQLite and the GNU C Library. pplacer's
  build file, `_tags`, names the libraries it uses.
