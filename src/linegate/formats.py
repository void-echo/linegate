"""Panel coordinates (GRCh37 and GRCh38), optional REF/ALT alleles, sparse counts, and atomic output."""

import csv
import gzip
import hashlib
import math
import os
import re
from contextlib import contextmanager
from dataclasses import dataclass
from functools import cached_property
from pathlib import Path
from tempfile import NamedTemporaryFile

import numpy as np

BASE_TO_CODE = {"A": 0, "C": 1, "G": 2, "T": 3}
CODE_TO_BASE = np.array(["A", "C", "G", "T"], dtype="U1")

_REFSEQ_AUTOSOMES = (
    {f"NC_{i:06d}.10": i for i in range(1, 23)}
    | {f"CM{662 + i:06d}.1": i for i in range(1, 23)}
    | {f"NC_{i:06d}.11": i for i in range(1, 23)}
    | {f"CM{662 + i:06d}.2": i for i in range(1, 23)}
)


def integers(values, field):
    if values.ndim != 1 or values.dtype.kind not in "iu":
        raise ValueError(f"{field} must be a one-dimensional integer array")
    return values.astype(np.int64, copy=False)


def encode_bases(values, field, allow_missing=False):
    """Encode a 1D array of A/C/G/T characters or 0..3 integer codes into int8 base codes."""
    arr = np.asarray(values)
    if arr.ndim != 1:
        raise ValueError(f"{field} must be a one-dimensional base array")
    if arr.dtype.kind in "iu":
        out = arr.astype(np.int8, copy=False)
        lo = -1 if allow_missing else 0
        if len(out) and (out.min() < lo or out.max() > 3):
            raise ValueError(f"{field} integer codes must lie in [{lo}, 3]")
        return out
    out = np.full(len(arr), -1, dtype=np.int8)
    upper = np.char.upper(arr.astype(str))
    for base, code in BASE_TO_CODE.items():
        out[upper == base] = code
    if not allow_missing and np.any(out < 0):
        raise ValueError(f"{field} must contain only A, C, G, or T bases")
    return out


def normalize_assembly(assembly):
    if assembly is None or str(assembly).strip() == "":
        return "GRCh37"
    token = str(assembly).strip().upper()
    if token in {"GRCH37", "HG19", "B37", "HS37D5"}:
        return "GRCh37"
    if token in {"GRCH38", "HG38"}:
        return "GRCh38"
    raise ValueError(f"unsupported assembly {assembly!r} (expected GRCh37 or GRCh38)")


def _chrom_to_code(chrom):
    token = str(chrom).strip()
    if token in _REFSEQ_AUTOSOMES:
        return _REFSEQ_AUTOSOMES[token]
    raw = re.sub(r"^(hs_|chr)", "", token, flags=re.IGNORECASE)
    if raw.isdigit():
        val = int(raw)
        if 1 <= val <= 22:
            return val
    return None


@dataclass
class Panel:
    key: np.ndarray
    af: np.ndarray
    key_grch38: np.ndarray | None = None
    assembly: str = "GRCh37"
    ref: np.ndarray | None = None
    alt: np.ndarray | None = None

    @classmethod
    def from_archive(cls, archive, assembly="GRCh37"):
        asm = normalize_assembly(assembly)
        key = integers(archive["key"], "key")
        af = archive["af"].astype(np.float64)
        if not len(key) or np.any(key[1:] <= key[:-1]):
            raise ValueError("panel keys must be nonempty, unique and sorted")
        if np.any((key >> 29) < 1) or np.any((key & ((1 << 29) - 1)) == 0):
            raise ValueError("panel keys must encode positive chromosome codes and 1-based positions")
        if af.shape != key.shape or not np.all(np.isfinite(af) & (af >= 0) & (af <= 1)):
            raise ValueError("af must contain one ALT frequency in [0, 1] per panel site")
        k38 = None
        if "key_grch38" in archive.files:
            k38 = integers(archive["key_grch38"], "key_grch38")
            if k38.shape != key.shape:
                raise ValueError("key_grch38 must have the same length as key")
            pos38 = k38[k38 > 0]
            if len(pos38):
                if np.any((pos38 >> 29) < 1) or np.any((pos38 & ((1 << 29) - 1)) == 0):
                    raise ValueError("key_grch38 positive entries must encode chromosome codes and 1-based positions")
                if len(np.unique(pos38)) != len(pos38):
                    raise ValueError("key_grch38 positive entries must be unique")
        if asm == "GRCh38" and k38 is None:
            raise ValueError("panel archive does not contain GRCh38 coordinates (key_grch38)")
        ref_codes = alt_codes = None
        files = set(archive.files)
        ref_key = next((k for k in ("ref", "ref_base", "ref_allele") if k in files), None)
        alt_key = next((k for k in ("alt", "alt_base", "alt_allele") if k in files), None)
        if ref_key is not None and alt_key is not None:
            ref_codes = encode_bases(archive[ref_key], ref_key, allow_missing=True)
            alt_codes = encode_bases(archive[alt_key], alt_key, allow_missing=True)
            if ref_codes.shape != key.shape or alt_codes.shape != key.shape:
                raise ValueError(f"{ref_key} and {alt_key} must match the panel length")
        return cls(key, af, k38, asm, ref_codes, alt_codes)

    @cached_property
    def identifier(self):
        digest = hashlib.sha256()
        for array, dtype in ((self.key, "<i8"), (self.af, "<f8")):
            digest.update(np.ascontiguousarray(array, dtype=dtype))
        return digest.hexdigest()

    def assembly_keys(self, assembly=None):
        """Return (sorted_coord_keys, canonical_panel_indices) for the chosen assembly."""
        asm = normalize_assembly(assembly or self.assembly)
        if asm == "GRCh37":
            return self.key, np.arange(len(self.key), dtype=np.int32)
        if self.key_grch38 is None:
            raise ValueError("panel archive does not contain GRCh38 coordinates (key_grch38)")
        valid = np.flatnonzero(self.key_grch38 > 0).astype(np.int32)
        if not len(valid):
            raise ValueError("panel archive has zero mapped GRCh38 coordinates")
        k38 = self.key_grch38[valid]
        order = np.argsort(k38, kind="stable")
        return k38[order], valid[order]

    @cached_property
    def blocks(self):
        # 10 Mb genomic blocks for block-bootstrap uncertainty estimation.
        active = self.key
        if self.assembly == "GRCh38" and self.key_grch38 is not None:
            active = np.where(self.key_grch38 > 0, self.key_grch38, self.key)
        chrom = (active >> 29).astype(np.int64)
        pos = (active & ((1 << 29) - 1)).astype(np.int64)
        block_bp = 10_000_000
        return np.unique(chrom * 1000 + pos // block_bp, return_inverse=True)[1].astype(np.int32)

    def check_id(self, archive):
        if "panel_id" in archive and str(archive["panel_id"].item()) != self.identifier:
            raise ValueError("panel mismatch: the site coordinates or ALT frequencies differ")

    def check_indices(self, idx):
        if np.any(idx < 0) or np.any(idx >= len(self.key)):
            raise ValueError("site index outside the supplied panel")
        if np.any(idx[1:] <= idx[:-1]) and len(np.unique(idx)) != len(idx):
            raise ValueError("duplicate site index")


def load_alleles(path, panel, assembly=None):
    """Load per-site REF and ALT base codes (0=A, 1=C, 2=G, 3=T, -1=missing) aligned to a Panel.

    Supports NPZ archives (with `ref`/`alt`, `ref_base`/`alt_base`, or `ref_allele`/`alt_allele`,
    optionally sparse via `idx`), VCF/VCF.GZ site tables, and TSV/TSV.GZ tables.
    """
    path = Path(path)
    if not path.is_file():
        raise ValueError(f"alleles file does not exist: {path}")
    n_panel = len(panel.key)

    if path.suffix == ".npz":
        with np.load(path, allow_pickle=False) as archive:
            panel.check_id(archive)
            files = set(archive.files)
            ref_key = next((k for k in ("ref", "ref_base", "ref_allele") if k in files), None)
            alt_key = next((k for k in ("alt", "alt_base", "alt_allele") if k in files), None)
            if ref_key is None or alt_key is None:
                raise ValueError(f"{path}: NPZ archive requires ref and alt base arrays")
            r_in = encode_bases(archive[ref_key], ref_key, allow_missing=True)
            a_in = encode_bases(archive[alt_key], alt_key, allow_missing=True)
            if r_in.shape != a_in.shape:
                raise ValueError(f"{path}: {ref_key} and {alt_key} lengths differ")
            if "idx" in files:
                idx = integers(archive["idx"], "idx")
                panel.check_indices(idx)
                if idx.shape != r_in.shape:
                    raise ValueError(f"{path}: idx length does not match {ref_key}/{alt_key}")
                ref_out = np.full(n_panel, -1, dtype=np.int8)
                alt_out = np.full(n_panel, -1, dtype=np.int8)
                ref_out[idx] = r_in
                alt_out[idx] = a_in
                return ref_out, alt_out
            if len(r_in) != n_panel:
                raise ValueError(f"{path}: alleles length ({len(r_in)}) does not match panel length ({n_panel})")
            return r_in, a_in

    name_lower = path.name.lower()
    opener = gzip.open if name_lower.endswith(".gz") else open
    coord_keys, panel_indices = panel.assembly_keys(assembly)
    ref_out = np.full(n_panel, -1, dtype=np.int8)
    alt_out = np.full(n_panel, -1, dtype=np.int8)

    if name_lower.endswith((".vcf", ".vcf.gz")):
        keys_buf, r_buf, a_buf = [], [], []
        with opener(path, "rt", encoding="utf-8", errors="replace") as handle:
            for line in handle:
                if not line or line.startswith("#"):
                    continue
                parts = line.rstrip("\r\n").split("\t", 5)
                if len(parts) < 5:
                    continue
                code = _chrom_to_code(parts[0])
                if code is None:
                    continue
                rb, ab = parts[3].upper(), parts[4].split(",", 1)[0].upper()
                if rb in BASE_TO_CODE and ab in BASE_TO_CODE and rb != ab:
                    keys_buf.append((code << 29) | int(parts[1]))
                    r_buf.append(BASE_TO_CODE[rb])
                    a_buf.append(BASE_TO_CODE[ab])
        if keys_buf:
            k = np.asarray(keys_buf, dtype=np.int64)
            pos_in_coord = np.searchsorted(coord_keys, k)
            pos_in_coord[pos_in_coord >= len(coord_keys)] = 0
            ok = coord_keys[pos_in_coord] == k
            pidx = panel_indices[pos_in_coord[ok]]
            ref_out[pidx] = np.asarray(r_buf, dtype=np.int8)[ok]
            alt_out[pidx] = np.asarray(a_buf, dtype=np.int8)[ok]
        return ref_out, alt_out

    with opener(path, "rt", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fields = {f.lower(): f for f in (reader.fieldnames or [])}
        ref_col = fields.get("ref") or fields.get("ref_base") or fields.get("ref_allele")
        alt_col = fields.get("alt") or fields.get("alt_base") or fields.get("alt_allele")
        if not ref_col or not alt_col:
            raise ValueError(f"{path}: TSV alleles table requires ref and alt columns")
        idx_col = fields.get("idx")
        chrom_col = fields.get("chrom") or fields.get("chr")
        pos_col = fields.get("pos")
        rows = list(reader)
        if idx_col:
            idx = np.asarray([int(row[idx_col]) for row in rows], dtype=np.int64)
            panel.check_indices(idx)
            ref_out[idx] = encode_bases([row[ref_col] for row in rows], ref_col, allow_missing=True)
            alt_out[idx] = encode_bases([row[alt_col] for row in rows], alt_col, allow_missing=True)
            return ref_out, alt_out
        if chrom_col and pos_col:
            keys_buf, r_buf, a_buf = [], [], []
            for row in rows:
                code = _chrom_to_code(row[chrom_col])
                if code is None:
                    continue
                rb, ab = row[ref_col].strip().upper(), row[alt_col].strip().upper()
                if rb in BASE_TO_CODE and ab in BASE_TO_CODE and rb != ab:
                    keys_buf.append((code << 29) | int(row[pos_col]))
                    r_buf.append(BASE_TO_CODE[rb])
                    a_buf.append(BASE_TO_CODE[ab])
            if keys_buf:
                k = np.asarray(keys_buf, dtype=np.int64)
                pos_in_coord = np.searchsorted(coord_keys, k)
                pos_in_coord[pos_in_coord >= len(coord_keys)] = 0
                ok = coord_keys[pos_in_coord] == k
                pidx = panel_indices[pos_in_coord[ok]]
                ref_out[pidx] = np.asarray(r_buf, dtype=np.int8)[ok]
                alt_out[pidx] = np.asarray(a_buf, dtype=np.int8)[ok]
            return ref_out, alt_out
        if len(rows) != n_panel:
            raise ValueError(f"{path}: positional TSV alleles length ({len(rows)}) does not match panel ({n_panel})")
        return (
            encode_bases([row[ref_col] for row in rows], ref_col, allow_missing=True),
            encode_bases([row[alt_col] for row in rows], alt_col, allow_missing=True),
        )


@dataclass
class Counts:
    idx: np.ndarray
    r: np.ndarray
    a: np.ndarray
    sample_id: str
    mouse_fraction: float | None = None
    species_flag: str = "not_screened"
    n_human_markers: int | None = None
    n_mouse_markers: int | None = None
    assembly: str | None = None

    @classmethod
    def read(cls, path, panel):
        with np.load(path, allow_pickle=False) as archive:
            panel.check_id(archive)
            idx, r, a = (integers(archive[k], k) for k in ("idx", "r", "a"))
            sample = str(archive["sample_id"].item()) if "sample_id" in archive else Path(path).stem
            mf = None
            if "mouse_fraction" in archive.files:
                val = float(archive["mouse_fraction"].item())
                mf = None if math.isnan(val) or val < 0 else val
            sflag = str(archive["species_flag"].item()) if "species_flag" in archive.files else "not_screened"
            nh = int(archive["n_human_markers"].item()) if "n_human_markers" in archive.files else None
            nm = int(archive["n_mouse_markers"].item()) if "n_mouse_markers" in archive.files else None
            asm = str(archive["assembly"].item()) if "assembly" in archive.files else None
        if idx.shape != r.shape or idx.shape != a.shape or np.any(r < 0) or np.any(a < 0):
            raise ValueError(f"{path}: idx, r, a must have equal lengths and nonnegative counts")
        panel.check_indices(idx)
        return cls(idx, r, a, sample, mf, sflag, nh, nm, asm)


@contextmanager
def atomic_output(path, mode="wb"):
    path = Path(path)
    encoding = None if "b" in mode else "utf-8"
    with NamedTemporaryFile(mode=mode, encoding=encoding, dir=path.parent, prefix=f".{path.name}.", delete=False) as tmp:
        try:
            yield tmp
            tmp.close()
            os.replace(tmp.name, path)
        finally:
            Path(tmp.name).unlink(missing_ok=True)


def save_npz(path, **arrays):
    with atomic_output(path) as handle:
        np.savez_compressed(handle, **arrays)
