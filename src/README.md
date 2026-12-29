# Source and deterministic build

This directory contains everything needed to rebuild the released ST131Finder
file byte for byte.

| File | Description |
|---|---|
| `app.html` | The source template: the complete application with four placeholders (`__DBZ_BASE64__`, `__VER__`, `__BUILT__`, `__ALGO__`, `__DB__`) that the builder fills in |
| `db.json.gz` | The compressed database exactly as embedded in the release; committed so that the build does not depend on the zlib implementation of the build host |
| `db.json` | The reference database: PubMLST *Escherichia coli* #1 (Achtman) scheme, ResFinder, and the ECTyper O- and H-antigen allele set, all retrieved August 2026 |
| `build_release.py` | The deterministic release builder |

## Rebuilding

Python 3.9 or later, no third-party packages:

```bash
cd src
python3 build_release.py
```

This writes `st131finder-v1.4.0.html` and prints the three digests.

## Verifying the published release

```bash
cd src
python3 build_release.py --check ../st131finder-v1.4.0.html
```

Expected output:

```
release file  a0b55ebc3b6f7bb382ec429c19c9c50a65ca30d01fc54faaf451ec643bcdc6c1
algorithm     8a5f90054d040866c2d7226ea726ea48b77f899545fddb875813c00b512f7999
db.json       89e9166a635090c044669978cc47568d73595e044e403542b7ceb9a6f3f2479a

OK: rebuild is byte-identical to ../st131finder-v1.4.0.html
```

These are the digests reported in the accompanying paper.

## How determinism is achieved

A gzip stream ordinarily records the modification time of the input and the
operating system of the machine that produced it, so the same input compressed
on two machines yields two different files. The builder pins both: the
modification timestamp is set to zero and the OS byte to `0xFF` ("unknown").
Compression level is fixed at 9. The result is that `db.json` always encodes to the same bytes.
That is still not enough across hosts: zlib and zlib-ng emit different, equally valid deflate
streams for the same input, so from version 1.4.0 the compressed blob is committed as
`db.json.gz` and embedded verbatim, with its decompressed digest checked at build time.

The algorithm digest covers the release script from the assay-definition marker
to the end of that script. The version block — which carries the digests
themselves — sits above that marker, so stamping the version can never perturb
the region being hashed. The digest is in any case computed before stamping.

## Reference data

`db.json` is provided directly rather than as a download script. The upstream
databases are living resources that change without notice, so a script that
re-fetched them would not reproduce the build that generated the results in the
paper. The copy here is the exact database used, and its SHA-256 digest is
published with the release.

Source databases and their retrieval dates:

- PubMLST *Escherichia coli* #1 (Achtman) scheme — August 2026
- ResFinder — August 2026
- ECTyper O- and H-antigen allele set — August 2026
- O25b: *pabB* PCR of Clermont et al. 2008, *J Antimicrob Chemother* 61:1024

Each is redistributable under its own terms; check the current terms before
redistributing a rebuilt database.

## Tests

```bash
node ../tests/verify_corrections.mjs ../st131finder-v1.4.0.html
```

Twenty checks covering the corrections introduced in v1.4.0 and the clade decision pathway. The
same suite can be pointed at an earlier release, where nine of them fail.
