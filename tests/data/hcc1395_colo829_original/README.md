# Bounded HCC1395/BL and COLO829/BL Original-Read Fixtures

Offline matched-normal cancer cell line fixtures mirrored verbatim from
`openvax/isovar` (`tests/data/hcc1395_colo829_original/`, Isovar PR #540) to
exercise Vaxrank's end-to-end somatic mutant-protein ranking, provenance,
no-RNA-support boundaries, and native replay across independent public cancer
benchmarks ([openvax/vaxrank#658](https://github.com/openvax/vaxrank/issues/658)).

## 1. HCC1395 vs HCC1395BL (Breast Cancer Reference Line)

- **Somatic calls:** SEQC2 high-confidence GRCh38.d1.vd1 truth set
  (`hcc1395_selected.vcf`: `COSM32736` OSTC p.F9L at `chr4:108650682 C>G` and
  `COSM32759` PRDX5 p.F157L at `chr11:64320895 T>C`; Fang et al., *Nature
  Biotechnology* 2021, PMC8532138).
- **RNA alignments (PRJNA934933):**
  - `hcc1395_srr23456710.bam` (ONT cDNA): yields **22** alternate reads / **22**
    alternate fragments (62 overlapping reads total; **6** supporting reads /
    **6** supporting fragments) under current Isovar `ReadCollector` defaults at
    `PRDX5` (`chr11:64320895 T>C`), reconstructing local mutant protein
    `GKVRLLADPTGALGKETDLLLDDSL` (`L` at `[12, 13)`). (The earlier Isovar PR #540
    summary cited 24 alt reads prior to later default alignment filtering.)
    `OSTC` has 2 alt reads / 2 alt fragments and no default translated protein
    in this slice.
  - `hcc1395_srr23456709.bam` (ONT direct RNA): yields **18** alternate reads /
    **18** alternate fragments at `PRDX5` and **9** / **9** at `OSTC`, with zero
    default Isovar translations — used to test Vaxrank's explicit
    no-RNA-translation boundary.
- **Independent proteogenomics comparison:** A separate HCC1395 proteogenomics
  study (PMC12853167) reports mutant PRDX5/OSTC/SEC22B peptides from the SEQC2
  truth set. That comparison is external to these RNA reads; RNA fragment
  support does not establish protein translation, abundance, or HLA presentation.

## 2. COLO829 vs COLO829BL (Melanoma Reference Line)

- **Somatic calls:** SMaHT matched-normal GRCh38 benchmark truth set
  (`colo829_selected.vcf`, 8 high-confidence somatic SNVs including `NAXD`
  p.P205S at `chr13:110634738 C>T`, `SMG5`, `ARHGAP5`, `SEMA4C`, `TNPO1`,
  `EPB41L2`, `SYT14`, and `SH3BP4`).
- **RNA alignments:** Original CCLE paired-end RNA-seq (`SRR8615617`,
  `colo829_srr8615617.bam`): yields **94** alternate reads / **78** alternate
  fragments (231 overlapping reads total; **67** supporting reads / **59**
  supporting fragments) under current Isovar `ReadCollector` defaults at `NAXD`
  (`chr13:110634738 C>T`), reconstructing local mutant protein
  `LWLVAQQPALIHGYRKAVLTSNHVEFSRLYDAV` (`S` at `[20, 21)`), along with 6
  additional RNA-supported mutant proteins and 1 untranslated variant
  (`SH3BP4`). (The earlier Isovar PR #540 summary reported 81 merged
  `AlleleRead` records derived from the same 94 source BAM alignments.)
- **Culture and assay separation:** The SMaHT DNA truth set, CCLE short-read
  RNA (`SRR8615617`), and published TAGET PacBio polished representatives
  (Zenodo 8319497) come from distinct cultures/passages and platforms. Their
  counts are never pooled or treated as replicate measurements of one library.
  Reconstructed Isovar sequences are local mutant protein fragments, not
  full-length isoforms or demonstrated MHC ligands.
