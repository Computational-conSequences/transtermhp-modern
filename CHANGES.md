# Changes

This file lists the changes made to TransTermHP 2.09 in this repository. The
git history keeps the upstream source, the Debian fixes and each later change
as separate commits.

## 2.09-modern.2 (2026-12-04)

By Gabriel Moreno-Hagelsieb, developed with the help of Claude (Anthropic).

- **Same output on every platform.** The original code sorted terminators,
  genes and gene/terminator events with `std::sort`, which may put tied
  elements in any order. GNU libstdc++ (Linux) and LLVM libc++ (macOS) break
  those ties differently, so the same input could give slightly different
  output on Linux and on a Mac. In our tests:
  - the terminator calls themselves (coordinates, strand, region, confidence,
    scores) were identical;
  - the print order of opposite-strand terminator pairs at the same position
    differed;
  - one candidate was counted in a different region in the summary statistics
    lines.

  Using `std::stable_sort` (seq.cc, search.cc, analysis.cc) makes the output
  identical on all platforms. Compared with earlier Linux runs, only that print
  order and those summary counts can change.
- The test script now works with BSD/macOS `grep` and `sed` as well as the
  GNU versions; the test suite passes on Linux and macOS in CI.
- Added `CITATION.cff` (citation metadata for GitHub and Zenodo).
- Version banner: `TransTermHP v2.09-modern.2`.

## 2.09-modern.1 (2026-12-04)

Modifications by Gabriel Moreno-Hagelsieb, developed with the help of Claude
(Anthropic).

### New input formats
- **GenBank** (`.gbff`, `.gbk`, `.gb`, `.genbank`) and **EMBL** (`.embl`,
  `.emb`) flat files. These contain the sequence and the annotation, so no
  FASTA file is needed.
  - Every record is analysed and named by its accession.version.
  - If a FASTA file with a sequence of the same name is given first, the flat
    file supplies only the annotation, and the lengths must agree.
  - Locations understood: `join`, `order`, `complement`, the partial-end
    markers `<` and `>`, and lines that continue onto the next line.
  - Parts of a location that point to another record (`ACC:1..100`) are
    ignored.
  - Features with parts on both strands are skipped with a warning.
  - Records without a sequence (CONTIG or WGS master records) are rejected
    with an explanation.
- **GFF3** (`.gff`, `.gff3`) and **GTF/GFF2** (`.gtf`, `.gff2`).
  - A feature written on several lines with the same ID (or `transcript_id` /
    `gene_id` in GTF) is merged into one gene.
  - Features that wrap around the origin are skipped with a warning.
  - `%XX` escapes are decoded, and CRLF line endings are accepted.
  - A GFF3 file with an embedded `##FASTA` section can be used on its own.
- **BED** (`.bed`).
- Sequence names are matched even if a `.version` suffix differs
  (`NC_000913` vs `NC_000913.3`).

### Gene types
- New option `--features=TYPE,...` (alias `--gff-features`) selects which
  feature types are used as genes.
- The default is `CDS,tRNA,rRNA,tmRNA`. `.ptt` files only contained
  protein-coding genes; with RNA genes included, terminators inside RNA genes
  are treated as in-gene, and terminators after rRNA operons and tRNA genes
  get the correct gene context.
- `--features=CDS` reproduces results from `.ptt`-based runs.
- The active value is printed in the output header.

### gzip
- Every input file may be gzip compressed: the FASTA, all annotation formats,
  the `-p` data file and 2ndscore's input. A trailing `.gz` is ignored when
  the format is chosen.
- This uses a new header, `gzstream.h`, built on zlib. Linking now needs
  `-lz`.

### Fixes and small changes
- Fixed a one-byte heap overflow in `read_seq()` (seq.cc). It happened when a
  sequence was exactly 1,000,000 bp long (`INIT_SEQ_ALLOC`) or reached a later
  doubling of that buffer; AddressSanitizer confirmed it.
- A single input file is now accepted on the command line.
- The version banner reads `TransTermHP v2.09-modern.1`. The upstream
  2.09 binary printed `v2.08`.
- `make test` runs the new regression tests in `tests/`. It replaces an old
  test target that depended on files not included in the release.

## Debian build fixes (transtermhp 2.09-5)

From the Debian Med team's packaging (GPL-2.0+):
- `read_seq` returns `NULL` instead of `false`. This was the build failure
  with modern GCC. (Fabian Klötzl)
- The Makefile no longer overwrites `CXXFLAGS`. (Fabian Klötzl)
- The Makefile passes `LDFLAGS` when linking. (Andreas Tille)
- `make_expterm.py` was ported to Python 3. (Nilesh Patra)

## Upstream

For the history of TransTermHP up to 2.09, see
[RELEASE-NOTES.txt](RELEASE-NOTES.txt).
