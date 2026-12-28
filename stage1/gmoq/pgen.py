"""Bounded dosage batches from a PLINK 2 fileset. No conversion to BGEN."""

import logging
import os
from pathlib import Path

import numpy as np

log = logging.getLogger(__name__)


def read_iids(path):
    """Use IID as a single, exact key. The caller rejects duplicate IDs."""
    with open(path, encoding="utf-8-sig") as f:
        for line in f:
            if line.startswith("##") or not line.strip():
                continue
            header = line.lstrip("#").split()
            if not line.startswith("#") or header.count("IID") != 1:
                raise ValueError("Expected a .psam header with one IID column")
            break
        else:
            raise ValueError("Missing .psam header")
        idx = header.index("IID")
        iids = []
        for line in f:
            if not line.strip():
                continue
            fields = line.split()
            if len(fields) != len(header):
                raise ValueError("Malformed .psam row")
            iids.append(fields[idx])
    if not iids:
        raise ValueError("Empty .psam sample list")
    return iids


def default_width(n):
    """Budget up to 256 MiB of double dosages per live buffer."""
    return max(1, min(500, (256 << 20) // (8 * max(1, n))))


class PgenSource:
    def __init__(self, prefix, snps, allow_duplicate_ids):
        try:
            import pgenlib
        except ImportError as exc:
            raise ImportError("--pfile requires the optional pgenlib dependency (install gmoq[pgen])") from exc
        self.lib = pgenlib
        self.path = os.fsencode(prefix + ".pgen")
        pvars = [p for p in (prefix + ".pvar", prefix + ".pvar.zst") if Path(p).is_file()]
        if len(pvars) != 1:
            raise ValueError("--pfile expects exactly one of .pvar and .pvar.zst")
        self.pvar = os.fsencode(pvars[0])
        self.samples = read_iids(prefix + ".psam")
        self.wanted = set(snps) if snps is not None else None
        self.allow_duplicate_ids = allow_duplicate_ids

    def _excluded(self, v):
        if self.allow_duplicate_ids:
            return set()
        seen, repeated = set(), set()
        for j in range(v.get_variant_ct()):
            name = v.get_variant_id(j)
            if self.wanted is not None and name.decode() not in self.wanted:
                continue
            if name in seen:
                repeated.add(name)
            else:
                seen.add(name)
        if repeated:
            log.info("Excluded %d repeated PVAR IDs", len(repeated))
        return repeated

    def _chunks(self, v, width, skipped, normalize_chr):
        excluded = self._excluded(v)
        indices, info, active = [], [], None
        for j in range(v.get_variant_ct()):
            key = v.get_variant_id(j)
            if key in excluded:
                continue
            name = key.decode()
            if self.wanted is not None and name not in self.wanted:
                continue
            if v.get_allele_ct(j) != 2:
                skipped.non_biallelic += 1
                continue
            chrom = normalize_chr(v.get_variant_chrom(j).decode())
            if chrom not in AUTOSOMES:
                raise ValueError("PGEN currently supports diploid autosomes 1-22 only")
            if not name or name == ".":
                raise ValueError("Assign stable variant IDs in the PVAR before analysis")
            if indices and (chrom != active or len(indices) == width):
                yield indices, info, active
                indices, info = [], []
            active = chrom
            indices.append(j)
            info.append((name, chrom, v.get_variant_pos(j), v.get_allele_code(j, 0).decode(),
                         v.get_allele_code(j, 1).decode()))
        if indices:
            yield indices, info, active

    def batches(self, rows, skipped, width, get_buffer, normalize_chr, *, raw_dosages=False):
        # pgenlib accepts strictly increasing sample subsets. Callers supply
        # those indices in file order and keep their own phenotype-order map.
        subset = None if len(rows) == len(self.samples) else np.ascontiguousarray(rows, dtype=np.uint32)
        with self.lib.PvarReader(self.pvar) as v, self.lib.PgenReader(
            self.path, raw_sample_ct=len(self.samples), pvar=v, sample_subset=subset
        ) as reader:
            if reader.get_variant_ct() != v.get_variant_ct():
                raise ValueError("PGEN/PVAR variant count mismatch")
            found = False
            for indices, info, chrom in self._chunks(v, width, skipped, normalize_chr):
                found = True
                # Transposing the column-major kernel buffer gives a writable
                # C-order view. Both formats feed the same REF-oriented scan.
                out = get_buffer()[:, :len(indices)].T
                if indices[-1] - indices[0] + 1 == len(indices):
                    reader.read_dosages_range(indices[0], indices[-1]+1, out, allele_idx=0)
                else:
                    reader.read_dosages_list(np.asarray(indices, dtype=np.uint32), out, allele_idx=0)
                # Only the dedicated pooled kernel accepts pgenlib's -9 sentinel.
                # All other paths, including mixed jobs, still expect NaN.
                if not raw_dosages:
                    # Bound boolean temporaries independently of the batch size.
                    flat = out.reshape(-1)
                    for start in range(0, flat.size, 1 << 18):
                        part = flat[start:start+(1 << 18)]
                        part[part == -9.0] = np.nan
                yield info, chrom, len(indices)
            if not found:
                raise ValueError("No eligible biallelic variants in PGEN selection")


AUTOSOMES = frozenset(str(i) for i in range(1, 23))
