# linegate

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Reference Bundle: CC BY 4.0](https://img.shields.io/badge/Reference%20Bundle-CC%20BY%204.0-lightgrey.svg)](https://creativecommons.org/licenses/by/4.0/)
[![Python 3.10–3.12](https://img.shields.io/badge/Python-3.10%20%7C%203.11%20%7C%203.12-blue.svg)](pyproject.toml)
[![Preprint DOI](https://img.shields.io/badge/bioRxiv-10.64898%2F2026.11.27.769708-b31b1b.svg)](https://doi.org/10.64898/2026.11.27.769708)

**`linegate`** (v0.2.1) is an open-world, single-reference verifier that authenticates human cell line sequencing runs from a streamed slice of reads (~84 MB, median 3.6 min per run) using only the claimed line's genotype across 6.86 million common autosomal SNPs on both GRCh37 and GRCh38.

It works uniformly across bulk RNA-seq, single-cell RNA-seq, chromatin assays (ChIP-seq, ATAC-seq, DNase-seq, CUT&RUN) and genomic libraries (WGS/WXS), combining:

- **Open-world identity LLR (`score`)**: an allelic-imbalance-tolerant (60:20:20) Hardy–Weinberg log-likelihood ratio against the claimed line alone, rejecting unlisted human donors, unreferenced contaminants and cross-species runs without assigning them to an innocent panel line.
- **Independent foreign read fraction (`f`)**: profile maximum-likelihood estimation of the foreign read fraction $f \in [0, 1]$ with 95% genomic block-bootstrap confidence bounds strictly at homozygous sites of the claimed line, separating authentic cultures ($f \approx 0$), mixtures ($0.10 \le f < 0.90$) and complete replacements ($f \ge 0.90$).
- **Six-channel transition-skew diagnostics (`transition-skew` / `score --alleles`)**: strand-folded homozygous substitution asymmetry ($|S_{\text{skew}}| = |\text{share}(\text{A}>\text{G}/\text{T}>\text{C}) - \text{share}(\text{C}>\text{T}/\text{G}>\text{A})|$) flagging extreme unilateral base-conversion artifacts (4sU/SLAM-seq, ADAR editing, APOBEC/CBE base editing, bisulfite) to avoid unwarned false rejections.
- **Cross-species & reference-bias QC (`species`, built into `count`/`score`/`f`)**: fast 25-mer human-vs-mouse screening from the first 25,000–50,000 spots and a low-heterozygosity reference-bias archive guard.

> **Note on package rename:** Formerly released as `celltag` (`v0.2.0`) for bioRxiv v1; legacy links (`https://github.com/void-echo/celltag`) redirect automatically, and both the `celltag` CLI command and `import celltag` Python package remain supported as backward-compatible aliases.

---

## System requirements and tested environments

- **Operating systems**: Linux (`x86_64`) and macOS (Apple Silicon)
- **Python**: `>= 3.10` (tested on Python `3.10`, `3.11`, `3.12` and `3.13`)
- **Python dependencies**: `numpy >= 1.24` (optional test suite: `pytest >= 7`, `pandas >= 1.5`)
- **External CLI dependencies** (required only for `count`, and for `--sra`/`--bam` modes of `species`; tested versions):
  - `minimap2 2.31` (supporting `-ax splice:sr` and `-ax sr`)
  - `samtools 1.25` and `bcftools 1.25`
  - `SRA Toolkit 3.4.1` (`fastq-dump`, plus `vdb-dump`, `sra-stat` and `align-info` for `--segments` / aligned cSRA runs)
- **Hardware**: No non-standard hardware (no GPU) is required. Routine verification runs on a standard desktop or laptop CPU with ~84 MB streamed download per SRA run. Rebuilding the full 1,055-line array-backed reference via `rebuild-panel` requires ~12 GB RAM and ~1.5 GB disk space.

---

## Installation

Typical install time on a normal desktop computer is **under 1 minute** via `pip` (excluding installation of external bioinformatics binaries via conda/mamba or Homebrew).

```sh
git clone https://github.com/void-echo/linegate.git
cd linegate
python -m pip install .
```

To verify the installation with the offline test suite:

```sh
python -m pip install '.[test]'
python -m pytest -q
linegate --version
```

The legacy `celltag` executable and Python import path (`import celltag`, `python -m celltag`) are installed alongside `linegate` for backward compatibility.

---

## Quick offline demo (< 5 seconds)

The repository ships with a compact synthetic demo dataset in `tests/fixtures/demo/` (3,200 autosomal SNPs across GRCh37/GRCh38 with embedded REF/ALT alleles, three synthetic cell lines `DEMO_A`/`DEMO_B`/`DEMO_C`, four simulated count files and a 200-read synthetic human FASTQ). It exercises `score`, `f`, `transition-skew` and `species` completely offline in **under 1 second** on a standard desktop CPU (expected total runtime **< 5 seconds**).

### 1. Authentic match (`score`)

```sh
linegate score \
  --counts tests/fixtures/demo/demo_match.npz \
  --reference tests/fixtures/demo/demo_reference.npz \
  --claim DEMO_A --compact
```

Expected key fields:

```json
{
  "sample_id": "demo_match",
  "claim": "DEMO_A",
  "assembly": "GRCh37",
  "n_cov": 3200,
  "low_het_archive_flag": false,
  "het_qc_status": "ok",
  "mouse_fraction": 0.002,
  "species_flag": "human",
  "n_claimed": 3200,
  "llr_claimed": 2372.06,
  "llr_claimed_per_site": 0.7413,
  "call": "consistent",
  "call_ps": "consistent",
  "base_conversion_warning": false,
  "transition_skew_status": "insufficient_sites"
}
```

### 2. Admixture quantification (`f`) on a 30% mixture

```sh
linegate f \
  --counts tests/fixtures/demo/demo_mixture.npz \
  --reference tests/fixtures/demo/demo_reference.npz \
  --claim DEMO_A
```

Expected output:

```json
{
  "n_sites": 1869,
  "n_blocks": 34,
  "f_hat": 0.29,
  "f_lo": 0.28,
  "f_hi": 0.3,
  "judge_f": true,
  "det": true,
  "f_class": "mixture",
  "f_mis": false,
  "low_het_archive_flag": false,
  "mouse_fraction": 0.001,
  "species_flag": "human"
}
```

### 3. Complete replacement (`score`) with symmetric germline spectrum

```sh
linegate score \
  --counts tests/fixtures/demo/demo_swap.npz \
  --reference tests/fixtures/demo/demo_reference.npz \
  --claim DEMO_A --compact
```

Expected key fields (`call` is `rejected`, `identity_ref` is `DEMO_B`, and `base_conversion_warning` stays `false` because natural germline mismatches have balanced `A>G/T>C` and `C>T/G>A` transition shares with $|S_{\text{skew}}| \approx 0.023$):

```json
{
  "sample_id": "demo_swap",
  "claim": "DEMO_A",
  "n_claimed": 3200,
  "llr_claimed": -4890.63,
  "llr_claimed_per_site": -1.5283,
  "call": "rejected",
  "call_ps": "rejected",
  "identity": "Demo-Line-B",
  "identity_ref": "DEMO_B",
  "base_conversion_warning": false,
  "transition_skew_abs": 0.0233,
  "transition_skew_status": "ok"
}
```

### 4. Base-conversion transition-skew warning (`transition-skew`)

```sh
linegate transition-skew \
  --counts tests/fixtures/demo/demo_4su_skew.npz \
  --reference tests/fixtures/demo/demo_reference.npz \
  --claim DEMO_A
```

Expected output (flags extreme unilateral `A>G/T>C` conversion typical of 4sU/SLAM-seq or ADAR hyper-editing):

```json
{
  "sample_id": "demo_4su_skew",
  "claim": "DEMO_A",
  "assembly": "GRCh37",
  "site_source": "strict_homozygous_mask",
  "n_mismatch_sites": 662,
  "ag_tc_share": 0.997,
  "ct_ga_share": 0.0,
  "ti_tv_ratio": 330.0,
  "transition_skew_signed": 0.997,
  "transition_skew_abs": 0.997,
  "transition_asymmetry": 1.0,
  "dominant_transition_channel": "A>G/T>C",
  "base_conversion_warning": true,
  "transition_skew_status": "base_conversion_skew_warning",
  "base_conversion_note": "Extreme unilateral A>G/T>C transition skew at homozygous sites (consistent with 4sU/SLAM-seq or ADAR RNA editing rather than cross-line replacement)"
}
```

### 5. Cross-species 25-mer screen (`species`)

```sh
linegate species --fastq tests/fixtures/demo/demo_reads.fq.gz
```

Expected output:

```json
{
  "n_human_markers": 200,
  "n_mouse_markers": 0,
  "mouse_fraction": 0.0,
  "species_flag": "human"
}
```

---

## Rebuild the 1,055-line pan-assay reference

Download `linegate-reference-v0.2.1.tar.gz` from the [v0.2.1 GitHub Release](https://github.com/void-echo/linegate/releases/tag/v0.2.1) and unpack it, which creates `linegate-reference/`:

```sh
tar -xzf linegate-reference-v0.2.1.tar.gz
```

Verify per-file SHA-256 digests against [`reference_bundle_sha256.tsv`](reference_bundle_sha256.tsv), then build the 1,055-line (1,056-entry, 996-donor) GRCh37/GRCh38 reference:

```sh
linegate rebuild-panel --public-bundle linegate-reference -o reference_v2.npz --threads 4
```

This fetches the Broad Institute's 2013 CCLE Birdseed archive (4.57 GB), verifies its byte length and SHA-256 against `birdseed.json`, and combines the 989 verified array profiles with 67 read-derived profiles (54 CCLE RNA-seq lines and 13 multi-study consensus profiles for widely used non-CCLE lines including HEK293, HEK293T, HEK293-FT, HaCaT, hTERT-RPE1, MCF-10A and IMR-90). Pass `--birdseed-tar PATH` to reuse a local copy or `--birdseed-tar URL` to fetch from a mirror.

- EFO-27 is represented by both its RNA-seq entry (`CVCL_1192`) and its array entry (`CVCL_1192_ARRAY`), sharing Cellosaurus accession and donor group `CVCL_1192`.
- The default Kelly entry uses the single array annotated as Kelly by Broad; pass `--preserve-benchmark-groups` to reproduce the frozen benchmark reference layout (row order, IDs, names, donor groups and the four inactive rows) byte for byte.

---

## Running linegate on your data

### Stream a public SRA run (RNA-seq)

On a standard desktop or server connection, streaming 1,000,000 spots takes a median of **3.6 minutes** and downloads **~84 MB** regardless of total archive size:

```sh
linegate count --sra SRR8615758 --spots 1000000 --fasta GRCh37.fa \
  --panel linegate-reference/panel_sites_v2.npz -o sample.npz
linegate score --counts sample.npz --reference reference_v2.npz --claim CVCL_0031 --compact
linegate f --counts sample.npz --reference reference_v2.npz --claim CVCL_0031
```

### Local FASTQ, BAM, GRCh38, DNA/chromatin and cSRA options

- **Local inputs**: use `--fastq R1.fq.gz R2.fq.gz` (paired-end), `--fastq reads.fq.gz` (single-end) or `--bam aligned.bam` (aligned to the selected assembly).
- **GRCh38 inputs**: pass `--assembly GRCh38` to `count`, `score`, `f` and `transition-skew`. Counts from GRCh37 and GRCh38 map onto the same canonical panel indices.
- **DNA, ChIP-seq, ATAC-seq and ultra-short reads**: pass `--dna` to `count` to align with the genomic short-read preset (`minimap2 -ax sr -k 14 -w 5`) instead of spliced RNA mode (`-ax splice:sr -k 14 -w 5`).
- **Prebuilt minimap2 index**: pass `--index reference.mmi` built with `minimap2 -x splice:sr -k 14 -w 5 -d rna.mmi reference.fa` (RNA) or `minimap2 -x sr -k 14 -w 5 -d dna.mmi reference.fa` (DNA/chromatin).
- **Aligned cSRA and uniform genomic sampling**: pass `--segments` to sample 10 evenly spaced windows spanning 0–100% of total spots; pass `--refseq-dir DIR` to reuse local VDB RefSeq objects offline when decoding cSRA runs; pass `--metrics FILE` to record exact downloaded bytes.
- **Standalone species screening**: `linegate species --fastq R1.fq.gz R2.fq.gz` (also accepts `--sra ACC` or `--bam aligned.bam`). Use `--species-markers FILE` for custom 25-mers or `--no-species-screen` with `count` to skip screening.
- **Transition-skew base-conversion diagnostics**: pass `--alleles FILE` (NPZ, VCF/VCF.GZ or TSV with REF/ALT alleles aligned to the panel, if not already embedded in the reference NPZ) to `score` or run `linegate transition-skew` directly.

### Build a custom reference

Create a tab-separated manifest with required columns `id` and `counts` (paths absolute or relative to the manifest) and optional columns `name`, `group` and `ref_ok` (`1` default, `0` inactive):

```sh
linegate build-ref --panel linegate-reference/panel_sites_v2.npz \
  --manifest refs.tsv -o custom_reference.npz
```

Inputs may be count NPZs or pre-called genotype NPZs (`g` for all panel sites, or sparse `idx` and `g`, plus optional `strict_idx` and `strict_g`).

---

## Subcommands, file formats and JSON output

### Subcommands

| Command | Purpose |
| --- | --- |
| `linegate count` | Stream SRA reads or read local FASTQ/BAM, run 25-mer species screen, align (RNA `-ax splice:sr` or `--dna` `-ax sr` with `-k 14 -w 5`) and count panel SNP alleles. |
| `linegate score` | Compute single-reference identity LLR, low-het reference-bias QC, optional transition-skew diagnostics and panel-wide donor summary. |
| `linegate f` | Estimate foreign read fraction $\hat{f}$ and 95% 10-Mb block-bootstrap bounds ($f_{\text{lo}}, f_{\text{hi}}$) at strictly homozygous claimed-line sites. |
| `linegate transition-skew` | Compute six-channel strand-folded homozygous mismatch spectrum and $|S_{\text{skew}}|$ base-conversion warning. |
| `linegate species` | Fast human-vs-mouse screen via packaged canonical 25-mers or competitive BAM contig counts. |
| `linegate build-ref` | Construct a custom genotype matrix and strict homozygous masks from count or pre-called NPZs. |
| `linegate rebuild-panel` | Reconstruct the 1,055-line pan-assay reference from the public bundle and Broad CCLE Birdseed calls. |

### NPZ file formats

| Archive | Key arrays |
| --- | --- |
| Site panel (`panel_sites_v2.npz`) | `key`: sorted GRCh37 coordinates `(chrom_code << 29) | pos` (1-based). `af`: 1000 Genomes global ALT frequencies. `key_grch38`: matched GRCh38 coordinates (`0` if unmapped). Optional `ref` / `alt` allele arrays. |
| Counts (`sample.npz`) | `idx`: zero-based canonical panel indices. `r`, `a`: REF and non-REF read counts. `panel_id`, `assembly`, `sample_id`, `n_total` and optional species-screen metadata. |
| Reference (`reference_v2.npz`) | `G`: `int8` matrix (`refs × sites`; `-1` missing, `0` hom-REF, `1` het, `2` hom-ALT). `ids`, `names`, `groups`, `ref_ok`, plus strict homozygous masks `idx\|ID` and `g\|ID`. |

### Key JSON output fields

- **`score`**: `llr_claimed`, `n_claimed`, `llr_claimed_per_site`, `call` (`consistent` at $\text{LLR} \ge +20$, `rejected` at $\text{LLR} \le -20$, `grey` in between, `undeterminable` below 500 scored sites, `no_reference` if claimed line unavailable), `call_ps` (per-site call at $\pm 0.2$, `weak` in between), `best_ref`, `identity_ref` (out-of-group match $\ge +20$ after rejection, else `""`), `low_het_archive_flag`, `het_qc_status`, `mouse_fraction`, `species_flag`, `base_conversion_warning`, `transition_skew_abs`, `transition_skew_status` and `transition_skew` (when REF/ALT alleles are provided). Use `--compact` to omit the full per-reference `scores` map.
- **`f`**: `f_hat`, `f_lo`, `f_hi`, `e_hat`, `n_sites`, `n_blocks`, `judge_f` (`n_sites >= 1000`), `det` (`judge_f` and `f_lo >= 0.025`), `f_class` (`undeterminable`, `none`, `mixture`, `replacement`, `unclear`), `low_het_archive_flag`, `mouse_fraction` and `species_flag`.
- **`transition-skew`**: `n_mismatch_sites` (homozygous sites with depth $\ge 4$ and non-claimed allele reads $\ge 2$), `channel_counts`, six strand-folded shares (`ag_tc_share`, `ct_ga_share`, `ac_tg_share`, `at_ta_share`, `ca_gt_share`, `cg_gc_share`), `ti_tv_ratio`, `transition_skew_signed`, `transition_skew_abs` ($|S_{\text{skew}}|$), `transition_asymmetry`, `dominant_transition_channel`, `base_conversion_warning` (`true` when `n_mismatch_sites >= 50`, $\max(\text{A}>\text{G}/\text{T}>\text{C},\, \text{C}>\text{T}/\text{G}>\text{A}) \ge 0.62$ and `transition_asymmetry >= 0.35`), `transition_skew_status` and `base_conversion_note`.

---

## Governance, data sources and licenses

- **Software license**: [MIT License](LICENSE).
- **Open-access reference bundle**: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) (read-derived profiles and reference tables; source accessions listed in `public_reference_sources.tsv`).
- **HeLa data governance**: Consistent with the NIH HeLa Genome Data Use Agreement restricting redistribution of HeLa germline genotypes, `linegate` neither builds, loads nor redistributes a HeLa (`CVCL_0030`) or registered HeLa-derivative genotype reference (enforced in `rebuild-panel`). Open-world 1-vs-1 verification detects HeLa contamination in any non-HeLa culture by rejecting the claimed line's genotype.
- **External reference sources**:
  - Site coordinates and allele frequencies: [1000 Genomes Project Phase 3](https://www.internationalgenome.org/).
  - Cell line accessions, names and donor relationships: [Cellosaurus v57.0](https://www.cellosaurus.org/description.html).
  - Read-derived CCLE RNA-seq profiles: [BioProject PRJNA523380](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA523380) (Ghandi et al., 2019).
  - Species 25-mer markers: Ensembl release 113 human GRCh38 and mouse GRCm39 transcript cDNAs.
  - CCLE Birdseed SNP array calls: downloaded directly by the user from the [Broad Institute CCLE legacy archive](https://data.broadinstitute.org/ccle_legacy_data/dna_copy_number/CCLE_SNP.Birdseed.Calls_2013-07-29.tar.gz) under the [CCLE terms of access](https://depmap.org/portal/ccle/terms_and_conditions).

---

## Citation and funding

If you use `linegate` or the accompanying reference bundle, please cite:

> Wang, D., Jin, J., Qiao, J., Wei, L., Wu, S. & Liu, Q. Experimental selection amplifies cell line misidentification across public sequencing archives. *bioRxiv* (2026). https://doi.org/10.64898/2026.11.27.769708

This work was supported by the Strategic Priority Research Program of the Chinese Academy of Sciences (`XDA0480102`).
