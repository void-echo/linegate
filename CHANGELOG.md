# Changelog

## 0.2.1

- **Package & CLI renamed to `linegate`** (`https://github.com/void-echo/linegate`), aligned with the revised bioRxiv preprint (*Experimental selection amplifies cell line misidentification across public sequencing archives*, `doi:10.64898/2026.11.27.769708`). Legacy `celltag` console command and `import celltag` / `python -m celltag` module paths remain fully supported as backward-compatible shims.
- **Six-channel transition-skew base-conversion diagnostic**: added `linegate transition-skew` and optional `--alleles` / embedded REF/ALT support in `linegate score` to compute strand-folded homozygous substitution asymmetry ($|S_{\text{skew}}| = |\text{share}(\text{A}>\text{G}/\text{T}>\text{C}) - \text{share}(\text{C}>\text{T}/\text{G}>\text{A})|$) and warn against unilateral base-conversion artifacts (4sU/SLAM-seq, ADAR editing, APOBEC/CBE, bisulfite).
- **DNA and chromatin alignment preset**: added `linegate count --dna` using `minimap2 -ax sr -k 14 -w 5` for genomic, ChIP-seq, ATAC-seq and ultra-short DNA/chromatin libraries alongside RNA spliced mode (`-ax splice:sr -k 14 -w 5`).
- **Offline demo fixtures & documentation**: added compact synthetic demo fixtures in `tests/fixtures/demo/` exercising `score`, `f`, `transition-skew` and `species` offline in < 1 second, plus `linegate --version` and complete tested-environment documentation.
- **Public reference bundle (`linegate-reference-v0.2.1.tar.gz`)**: repackaged cleanly under `linegate-reference/` with byte-for-byte identical data files to `celltag-reference-v0.2.0.tar.gz` (preserved untouched on `v0.2.0`).

## 0.2.0

- `rebuild-panel` rebuilds the extended reference of 1,056 entries (1,055 cell lines) from the Broad Institute's CCLE Birdseed archive and the public read-derived bundle. The default build uses, for Kelly, only the array that Broad annotates as Kelly; `--preserve-benchmark-groups` reproduces the reference used for the published benchmarks byte for byte.
- EFO-27 (CVCL_1192) array profile restored under its Cellosaurus accession.
- Scoring and mixture estimation on GRCh37 and GRCh38 coordinates, species screen from 25-mers, low-heterozygosity archive flag, segmented SRA sampling.

## 0.1.0

- `count`, `score`, `f` and `build-ref`.
