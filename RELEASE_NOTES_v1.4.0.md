# ST131Finder v1.4.0

This release corrects three implementation defects and one unsupported inference identified by
independent testing of v1.3.0, and makes the build reproducible independently of the compression
library. Every correction has a test in `tests/verify_corrections.mjs` that fails on v1.3.0 and
passes here (`node tests/verify_corrections.mjs` — 20 pass on v1.4.0, 9 fail on v1.3.0).

## Corrections

**Seed search.** Candidate primer sites were generated from three 11-nt seeds at the 5′ end, so a
mismatch inside the region those seeds share suppressed a site that the band-calling rule admits.
A synthetic region 19 amplicon with a single substitution at forward position 6 was scored
negative despite an exact 3′ base and correct product length. The primer is now split into three
disjoint windows; a site carrying at most the two permitted mismatches always leaves one window
intact. Across every non-3′ position of every forward primer, 134/134 single-substitution sites
are recovered (71/134 before). The wider search adds about 40% to the in-silico PCR stage.

**Missing QRDR loci.** A locus that could not be read contributed zero substitutions, so an
assembly with neither *gyrA* nor *parC* recovered was labelled "susceptible". Observed residues
and genotype inference are now separate fields and the inference returns "indeterminate", naming
the missing locus.

**Resistance gene reporting.** Hits were grouped by gene name, so several reference alleles at one
locus were reported as separate genes — up to seven *bla*TEM labels for one segment. Verified hits
are now grouped by overlapping coordinates on one contig; one call is reported per locus with
contig, start, end, strand, identity and reference length, and other alleles at the same locus are
listed as alternatives.

**Clade B subdivision.** B0 rested on a negative *plsB* result together with a positive *nupC*
result at a different locus, which does not establish that the *plsB* target region is represented
in the assembly. The B0/B1 subdivision is now withheld unless *plsB* is positive, and the result
states which *plsB* primer sites were found. No genome in the published collections is affected.

## Exports and provenance

The CSV carried no digests and the JSON carried two of three. A file cannot contain its own hash,
so the algorithm and database digests are embedded and written to both exports and the release
digest is published in `CHECKSUMS.txt`. Exports additionally carry the *fimH* group, per-locus
resistance gene detail, the QRDR interpretation and any warnings raised during the run.

## Reproducibility

Pinning the gzip timestamp and OS byte is not sufficient across hosts: zlib and zlib-ng emit
different deflate streams for the same input. The compressed database is now committed as
`src/db.json.gz` and embedded verbatim, with its decompressed digest checked at build time.

## Clade calls

No clade assignment in the published collections changes. The decision pathway is unchanged and is
covered by regression tests in the same suite.
