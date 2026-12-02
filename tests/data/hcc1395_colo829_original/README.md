# Bounded HCC1395/BL and COLO829/BL Original-Read & Comparator Fixtures

Offline matched-normal cancer cell line fixtures mirrored verbatim from
`openvax/isovar` (`tests/data/hcc1395_colo829_original/` from PR #540,
`tests/data/hcc1395_whole_run/` from PR #546, and
`tests/data/colo829_polished/` from PR #539) to exercise Vaxrank's end-to-end
somatic mutant-protein ranking, provenance, no-RNA-support boundaries,
independent proteomics separation, orthogonal polished-representative sequence
comparison, reference/passage mismatch exclusions, and native replay across
independent public cancer benchmarks
([openvax/vaxrank#658](https://github.com/openvax/vaxrank/issues/658)).

## 1. HCC1395 vs HCC1395BL (Breast Cancer Reference Line)

- **Somatic calls:** SEQC2 high-confidence GRCh38.d1.vd1 truth set
  (Fang et al., *Nature Biotechnology* 2021, PMC8532138):
  - `hcc1395_selected.vcf`: `COSM32736` (`OSTC` p.F9L, `chr4:108650682 C>G`)
    and `COSM32759` (`PRDX5` p.F157L, `chr11:64320895 T>C`).
  - `hcc1395_whole_run_selected.vcf`: the 5 SEQC2 GRCh38.d1.vd1 somatic calls
    covered by Isovar PR #546 (`OSTC` `COSM32736`, `PRDX5` `COSM32759`,
    translated indel `chr8:123220221 A>AGGGCTAC`, reference-only
    `chr2:46384706 C>G`, and no-alignment `chr1:877772 G>C`).
- **RNA alignments (PRJNA934933):**
  - `hcc1395_srr23456710.bam` (ONT cDNA): yields **22** alternate reads / **22**
    alternate fragments (**6** supporting fragments) at `PRDX5`
    (`chr11:64320895 T>C`), reconstructing local mutant protein
    `GKVRLLADPTGALGKETDLLLDDSL` (`L` at `[12, 13)`). `OSTC` has 2 alt reads
    and no default translated protein in this slice.
  - `hcc1395_srr23456709.bam` (partial ONT direct RNA slice, PR #540): yields
    **18** alternate reads at `PRDX5` and **9** at `OSTC`, with zero default
    Isovar translations — used to test Vaxrank's explicit no-RNA-translation
    boundary.
  - `hcc1395_srr23456709_whole_run.bam` (bounded selection from the complete
    1,049,452-read ONT direct RNA run `SRR23456709`, mirrored verbatim from
    Isovar PR #546, SHA-256
    `c04f29e2e9f6b6fe719ae215ebb10d753aa724741c47ae0bf6f7b4a3c9978412`):
    - `OSTC` (`COSM32736`): 60 alt reads / 5 supporting fragments, local mutant
      protein `METLYRVPLLVLECPNLKLKKPPWL` (`L` at `[8, 9)`).
    - `PRDX5` (`COSM32759`): 193 alt reads / 6 supporting fragments, local
      mutant protein `VRLLADPTGALGKETDLLLD` (`L` at `[10, 11)`).
    - `C8orf76` (`chr8:123220221 A>AGGGCTAC`): 3 alt reads / 2 supporting
      fragments, local mutant protein `HPEVKCVGSVARSPDCLGDCILRRI` (`[11, 25)`).
    - `chr2:46384706 C>G`: reference-only (28 ref reads, 0 alt reads, no
      translation).
    - `chr1:877772 G>C`: no alignment overlap (0 reads, no translation).
    - `POU2F1-NME7` SV: contains single split-read alignment candidate
      `SRR23456709.320596` across `chr1:157982048-157983049` and
      `chr1:169156760-169157761` without a resolved junction or fusion protein.
- **Independent proteogenomics comparison:** A separate HCC1395 proteogenomics
  study (PMC12853167) reports mutant `PRDX5`, `OSTC`, and `SEC22B` peptides
  from the SEQC2 truth set. That comparison is external to these RNA reads;
  RNA fragment support does not establish protein translation, abundance, or
  HLA presentation, and SEQC2 normal DNA VAF (`NVAF`) stays distinct from RNA
  and proteomics evidence.

## 2. COLO829 vs COLO829BL (Melanoma Reference Line)

- **Somatic calls:** SMaHT matched-normal GRCh38 benchmark truth set
  (`colo829_selected.vcf`, 8 high-confidence somatic SNVs including `NAXD`
  p.P205S at `chr13:110634738 C>T`, `SMG5`, `ARHGAP5`, `SEMA4C`, `TNPO1`,
  `EPB41L2`, `SYT14`, and `SH3BP4`).
- **Original short-read RNA alignments:** CCLE paired-end RNA-seq
  (`SRR8615617`, `colo829_srr8615617.bam`): yields **94** alternate reads /
  **78** alternate fragments (**67** supporting reads / **59** supporting
  fragments) at `NAXD` (`chr13:110634738 C>T`), reconstructing local mutant
  protein `LWLVAQQPALIHGYRKAVLTSNHVEFSRLYDAV` (`S` at `[20, 21)`), along with
  6 additional RNA-supported mutant proteins and 1 untranslated variant
  (`SH3BP4`).
- **Orthogonal TAGET PacBio polished representative comparator:**
  `colo829_taget_representatives.bam` (mirrored verbatim from Isovar PR #539,
  SHA-256 `b94f58a456eb6b3533cd8803dc368435b7f9b3d924f418be9c15f4788c249868`,
  derived from Zenodo 8319497 aligned to GRCh38 no-alt) contains three primary
  polished representatives at SMaHT SNV `chr1:948136 G>A`:
  - `PB.7.4`: base `G` (REF=0; TAGET COLO829T FL=68, COLO829BL FL=99)
  - `PB.7.5`: base `A` (ALT=1; TAGET COLO829T FL=2, COLO829BL FL=0)
  - `PB.7.8`: base `A` (ALT=1; TAGET COLO829T FL=7, COLO829BL FL=0)
  These are polished isoform cluster representatives, **not** original
  allele-spanning read counts.
- **Culture, passage, and reference mismatch exclusions:** The SMaHT DNA truth
  set (GRCh38), NYGC COLO829 calls, CCLE short-read RNA (`SRR8615617`), and
  TAGET PacBio polished representatives (Zenodo 8319497) come from distinct
  cultures/passages and platforms. Their counts are never pooled or treated as
  replicate measurements of one library, and reference-assembly or sample
  mismatches (e.g., GRCh37 vs GRCh38, cross-line pairing) are excluded rather
  than merged. Reconstructed Isovar sequences are local mutant protein
  fragments, not full-length isoforms or demonstrated MHC ligands.
