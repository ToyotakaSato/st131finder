# ST131Finder

A single-file web tool that assigns clade and subclade to *Escherichia coli* ST131 assemblies.
Everything runs in the browser — sequence data never leaves the machine. The only external
resource the page requests is a web-font stylesheet, fetched once at load; it works offline
without it, using system fonts.

[![DOI](https://zenodo.org/badge/1372266641.svg)](https://doi.org/10.5281/zenodo.22780646)

▶ **Run it now, no installation:** https://toyotakasato.github.io/st131finder/

Every isolate is reported under each of the five studies that define ST131 population
structure, so a result can be quoted in whichever nomenclature a manuscript uses.

| Study | Nomenclature |
|---|---|
| Price LB et al. *mBio* 2013;4:e00377-13 | H30 / H30R / H30Rx |
| Petty NK et al. *PNAS* 2014;111:5694 | clades A / B / C |
| Ben Zakour NL et al. *mBio* 2016;7:e00347-16 | B0 / B1–B5, C0, the intermediate clade |
| Stoesser N et al. *mBio* 2016;7:e02162-15 | C1 / C2 |
| Matsumura Y et al. *AAC* 2017;61:e00179-17 | C0 / C1-nM27 / C1-M27 / C2 |

## Output

| Section | Content |
|---|---|
| Clade | A / B0 / B1 / B / C0/C3 / C1-M27 / C1-nM27 / C2 / Unclassified / non-ST131 |
| In silico PCR | The seven Table 1 primer pairs plus the *aer* SNP assay, the O25b *pabB* PCR and the Johnson *fimH*/*ybbW*/*rfb*/*fliC*/*plsB*/*nupC* assays, with product sizes and primer alignments |
| MLST | Achtman scheme, seven allele numbers and the ST |
| Lineage | The isolate's label under each of the five studies above, with a note on what each label means |
| fimH | *fimH*30 / 22 / 27 / 35 / 41 by allele-specific PCR |
| Serotype | O and H antigens from allele matching plus the *rfb* and *pabB* PCRs |
| QRDR | GyrA 83/87 and ParC 80/84 |
| Resistance genes | ResFinder panel — β-lactamases, PMQR, aminoglycoside, sulfonamide and others, with percent identity |

**Download CSV** and **Download JSON** save the whole run to disk; **Show as text** opens the
same content for copy-paste when a viewer blocks downloads. A clade C isolate negative for
both C1 and C2 is reported as **C0/C3** — the position Ben Zakour et al. defined as C0, the
ancestor of C1 and C2, from which Matsumura et al. later split C3. The assay cannot separate
C0 from C3, and the result says so.

## Version and provenance

**v1.4.0.** This release corrects three implementation defects found by independent testing of
v1.3.0, and withdraws one inference that rested on an uninformative negative result. Each
correction has a test in `tests/` that fails on v1.3.0 and passes here.

- **Seed search.** Candidate primer sites were generated from three 11-nt seeds at the 5' end, so
  a mismatch inside the region those seeds share suppressed a site that the band-calling rule
  admits. The primer is now split into three disjoint windows, so a site carrying at most the two
  permitted mismatches always leaves one window intact. Across every non-3' position of every
  forward primer, 134/134 single-substitution sites are recovered (71/134 before).
- **Missing QRDR loci.** A locus that could not be read contributed zero substitutions, so an
  assembly with neither *gyrA* nor *parC* recovered was reported as susceptible. Observed residues
  and genotype inference are now separate, and the inference returns *indeterminate*.
- **Resistance genes.** Hits were grouped by gene name, so several reference alleles at one locus
  were reported as separate genes. One call is now reported per genomic locus, with contig,
  coordinates, strand, identity and reference length, and other alleles at the same locus listed
  as alternatives.
- **Clade B.** B0 rested on a negative *plsB* result together with a positive *nupC* result at a
  different locus. The B0/B1 subdivision is withheld unless *plsB* is positive, and the result
  states which *plsB* primer sites were found.

v1.3.0 derived the Price et al. label from the clade rather than from the *ybbW* marker. v1.2.0
accepts an isolate as ST131 on either the region 19 amplicon or in silico MLST. v1.1.0 added the
*plsB* and *nupC* assays. v1.0.1 changed only the displayed name and the export labels.

All published validation figures were generated with **v1.0.0**. Its release file was lost, but its
algorithm region — the code that determines every result — was recovered by reverse-applying the
archived v1.0.0-to-v1.3.0 diff, and its digest reproduces the published value exactly. It is kept
as `src/algorithm_region_v1.0.0.js`, with a runnable reconstruction in `releases/`.

| Component | sha256 |
|---|---|
| `st131finder-v1.4.0.html` (current) | `a0b55ebc3b6f7bb382ec429c19c9c50a65ca30d01fc54faaf451ec643bcdc6c1` |
| algorithm source (v1.4.0) | `8a5f90054d040866c2d7226ea726ea48b77f899545fddb875813c00b512f7999` |
| `src/db.json` reference database | `89e9166a635090c044669978cc47568d73595e044e403542b7ceb9a6f3f2479a` |
| `st131finder-v1.3.0.html` | `97114e1c8e6b9b7106a8f9699125ea0bcbf93e073f3e2f2478953a57b3a52ab0` |
| algorithm source (v1.3.0) | `c775cb3c1f9b275e5b89bd4d8bc5c2d883decb84cd9af4ce34c9e6b8fa5cf76d` |
| algorithm source (v1.0.0, validated, recovered) | `b2c66eaded52ebe38896961dd2cce4d26ec32e1312e02c49efebb3e78e41f1c7` |

The version and both component hashes are printed at the foot of the page and written into every
CSV and JSON export. A file cannot contain its own hash, so the release digest is published in
`CHECKSUMS.txt`. The build is byte-for-byte reproducible: `python3 src/build_release.py --check
st131finder-v1.4.0.html` rebuilds the released file and compares it. From v1.4.0 the compressed
database is committed as `src/db.json.gz` and embedded verbatim, so the build no longer depends on
the zlib implementation of the build host.

**Development and validation.** Version 1.0.0 was finalised against 200 whole-genome-sequenced
isolates from Maeda et al. (*Antimicrob Agents Chemother* 2026;70:e00007-26), which served as the
**development set**. An independent validation set of 133 isolates was analysed without further
changes to that frozen build. Clade assignment is the only function evaluated against published
reference assignments; MLST, serotype, QRDR and resistance gene outputs are reported as outputs
whose completeness, not accuracy, was measured.

## Reading the results

The most recently analysed isolate appears at the top, so a long batch reads newest first.
Each card carries its run number: analysing A, B, C puts C at the top with run number 03.
When two or more isolates are loaded, a run summary table sits above the cards in the same order.

Browsers hand over multi-file selections in an unpredictable order, so files are sorted by
name (numeric-aware) before analysis. Analysis order, run numbers and display order therefore
always agree.

## How a band is called

The published primers are allele-specific and carry deliberate internal mismatches — the
clade C forward primer, for example, mismatches every template four bases from its 3′ end.
Exact matching is therefore the wrong test. A product is called when:

1. the 3′-terminal base matches exactly (the discriminating SNP sits there),
2. no more than two mismatches occur anywhere in the primer, and
3. the product falls within 25 bp of the expected size.

These thresholds were calibrated on three sequenced isolates spanning clades B and C1-M27,
with no false positives and no false negatives.

## Deployment

One file, no server.

**Run the hosted copy** — https://toyotakasato.github.io/st131finder/ — nothing to install.

**Locally / offline** — download `st131finder-v1.4.0.html` and double-click it. The reference
database is embedded, so no network access is needed.

**Host your own copy on GitHub Pages** — put a byte-identical copy of the release file at the
repository root named `index.html`, then set Settings → Pages to branch `main`, folder
`/ (root)`. The tool is then served at `https://<user>.github.io/<repo>/` with no running costs
and nothing to maintain.

## Building from source

Everything needed to rebuild the released file byte for byte is in `src/`.

```bash
cd src
python3 build_release.py --check ../st131finder-v1.4.0.html
```

```
release file  a0b55ebc3b6f7bb382ec429c19c9c50a65ca30d01fc54faaf451ec643bcdc6c1
algorithm     8a5f90054d040866c2d7226ea726ea48b77f899545fddb875813c00b512f7999
db.json       89e9166a635090c044669978cc47568d73595e044e403542b7ceb9a6f3f2479a

OK: rebuild is byte-identical to ../st131finder-v1.4.0.html
```

Python 3.9 or later; no third-party packages. See `src/README.md` for how the
build is made deterministic and why `db.json` is shipped directly rather than
re-downloaded.

Twenty checks covering the v1.4.0 corrections and the clade decision pathway:

```bash
node tests/verify_corrections.mjs
```

The same suite can be pointed at an earlier release, where nine of them fail.

## Requirements

Current Chrome, Edge, Firefox or Safari. Uses `DecompressionStream` (Safari 16.4+).
About 3–4 seconds per 5 Mb genome. File size 1.29 MB including all reference data.

## Reference data

- PubMLST *Escherichia coli* #1 (Achtman) scheme — retrieved August 2026
- ResFinder — retrieved August 2026
- ECTyper O- and H-antigen allele set — retrieved August 2026
- O25b: *pabB* PCR of Clermont et al. 2008, *J Antimicrob Chemother* 61:1024

Databases are embedded in the HTML as gzip + Base64. To refresh them, rebuild `db.json`
and swap the Base64 payload in the `<script id="dbz">` block.

## Cross-framework consistency

Because these frameworks rest on different markers, the tool checks them against each
other and warns when they disagree — for example when *fimH*30 is positive but the clade
assay calls B, or when a C2 isolate lacks the *ybbW* SNP, as Matsumura et al. reported for
one genome. Clade C isolates normally carry *fimH*30, but alternative alleles occur, so the
clade call is never inferred from *fimH* and vice versa.

## Assay sources

- Johnson JR, Johnston BD, Porter SB, et al. *Microbiol Spectr* 2022;10:e01064-22 — *fimH*, *ybbW*, *rfb* and *fliC* primers
- Banerjee R, Johnston B, Lohse C, et al. *Antimicrob Agents Chemother* 2013;57:6385 — H30Rx *ybbW* SNP
- Clermont O, Dhanji H, Upton M, et al. *J Antimicrob Chemother* 2008;61:1024 — O25b *pabB* PCR

## Limitations

- Clade B is reported as B1 only when the *plsB* amplicon is recovered. B0 is not reported: it would rest on a negative *plsB* result, and recovery of *nupC* at a different locus does not show that the *plsB* target region is present in a draft assembly. Ben Zakour et al. resolved clade B proper into five subclades (B1-B5); the assay cannot resolve B1 from B2-B5, and the B1 label follows Johnson et al.
- An isolate is accepted as ST131 on either the region 19 amplicon or an exact seven-locus MLST profile, so a fragmented region 19 locus no longer costs the clade call.
- In draft assemblies an amplicon that straddles a contig boundary is scored negative. When M27PP1 is negative but the *aer* SNP assay is positive, the isolate is still called C1-M27 and a warning explains why.
- The Price et al. label is derived from the clade assignment, not from the *ybbW* marker. A clade C2 isolate is reported as H30Rx even when the *ybbW* SNP is absent, and the result records that absence; 2 of 42 C2 genomes in the validation collection lacked the marker.
- These are in silico calls, not a guarantee of what a gel will show. Confirm clade assignment by core-genome phylogeny for epidemiological work.
- Research use. Not intended for diagnostic purposes.
