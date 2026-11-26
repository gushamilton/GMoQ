"""Optional, lossless, independently blocked Stage 1 archives.

Version 1 stores canonical printed Z scores as integer thousandths with adjacent
quantile differences and signed prediction from up to 64 previous rows. All
other text is retained verbatim. Unusual rows use a byte-preserving Zstd block.
The footer checks the complete restored TSV with SHA-256.
"""

from __future__ import annotations

import argparse
from contextlib import contextmanager
from functools import lru_cache
import hashlib
import importlib
import os
from pathlib import Path
import re
import struct
import tempfile


_MAGIC = b"GMOQPC01"
_RECORD = struct.Struct("<cQQ32s")  # kind, restored bytes, payload bytes, payload SHA-256
_NUMERIC = struct.Struct("<IIIQQ")  # rows, taus, prediction depth, metadata sizes
_COLUMNS = struct.Struct("<6I")
_FOOTER = struct.Struct("<Q32s")
_BLOCK_ROWS = 16384
_BLOCK_BYTES = 16 * 1024 * 1024
_MAX_PAYLOAD = 4 * _BLOCK_BYTES
_DECIMAL = re.compile(rb"-?(?:0|[1-9][0-9]*)\.[0-9]{3}\Z")
_IDENTITY = [b"snp_id", b"chr", b"bp", b"effect_allele", b"other_allele"]
_I32_MIN, _I32_MAX = -(2**31), 2**31 - 1


class ArchiveError(ValueError):
    """An archive is incomplete, corrupt, or uses an unsupported format."""


def require_codec():
    """Load optional dependencies, or explain how to install them."""
    try:
        return tuple(importlib.import_module(name) for name in (
            "numpy", "pcodec", "pcodec.standalone", "zstandard",
        ))
    except ImportError as exc:
        raise ImportError(
            "Pcodec archives require the optional codec dependencies; "
            "install them with: pip install 'gmoq[pcodec]'"
        ) from exc


@contextmanager
def _atomic_output(path):
    destination = Path(path)
    fd, temporary = tempfile.mkstemp(prefix=f".{destination.name}.", suffix=".tmp",
                                     dir=destination.parent)
    try:
        with os.fdopen(fd, "wb") as stream:
            yield stream
            stream.flush()
            os.fsync(stream.fileno())
        os.replace(temporary, destination)
    finally:
        try:
            os.unlink(temporary)
        except FileNotFoundError:
            pass


def _ending(line):
    if line.endswith(b"\r\n"):
        return line[:-2], 2
    if line.endswith(b"\n"):
        return line[:-1], 1
    return line, 0


def _width(header):
    names = _ending(header)[0].split(b"\t")
    if (len(names) > 6 and names[:5] == _IDENTITY and names[-1] == b"d_resid"
            and all(name.startswith(b"z_tau_") for name in names[5:-1])):
        return len(names) - 6
    return None


def _predict(values, chromosomes, depth, np):
    residual = values.copy()
    selectors = np.zeros(len(values), dtype=np.int8)
    scores = np.abs(values).sum(axis=1)
    for lag in range(1, min(depth, len(values) - 1) + 1):
        same = np.fromiter((a == b for a, b in zip(chromosomes[lag:], chromosomes[:-lag])),
                           dtype=np.bool_, count=len(values) - lag)
        for sign in (1, -1):
            candidate = values[lag:] - sign * values[:-lag]
            cost = np.abs(candidate).sum(axis=1)
            safe = ((candidate >= _I32_MIN) & (candidate <= _I32_MAX)).all(axis=1)
            improve = same & safe & (cost < scores[lag:])
            residual[lag:][improve] = candidate[improve]
            scores[lag:][improve] = cost[improve]
            selectors[lag:][improve] = sign * lag
    return residual, selectors.tobytes()


def _numeric_payload(lines, width, depth, codecs, compressor):
    """Return None when any token needs verbatim fallback, without rounding."""
    np, pcodec, standalone, _ = codecs
    # Bound allocation from the actual block, including malformed narrow rows
    # following a very wide header. Five-digit decimals need six bytes per tau.
    if len(lines) * (6 * width + 5) > sum(map(len, lines)):
        return None
    values = np.empty((len(lines), width), dtype=np.int32)
    columns = [bytearray() for _ in range(6)]
    endings = bytearray()
    signs = bytearray((len(lines) * width + 7) // 8)
    chromosomes = []
    for i, line in enumerate(lines):
        body, ending = _ending(line)
        fields = body.split(b"\t")
        if len(fields) != width + 6:
            return None
        for j, token in enumerate(fields[5:-1]):
            if len(token) > 12 or _DECIMAL.fullmatch(token) is None:
                return None
            value = int(token.replace(b".", b""))
            if not _I32_MIN <= value <= _I32_MAX:
                return None
            values[i, j] = value
            if token == b"-0.000":
                bit = i * width + j
                signs[bit // 8] |= 1 << (bit % 8)
        for column, field in zip(columns, fields[:5] + fields[-1:]):
            column.extend(field)
            column.append(10)
        chromosomes.append(fields[1])
        endings.append(ending)
    differences = values.astype(np.int64)
    differences[:, 1:] -= values[:, :-1]
    if differences.min() < _I32_MIN or differences.max() > _I32_MAX:
        return None
    residual, selectors = _predict(differences, chromosomes, depth, np)
    vector = np.ascontiguousarray(residual.T.reshape(-1), dtype=np.int32)
    numeric = standalone.simple_compress(vector, pcodec.ChunkConfig(compression_level=8))
    metadata = (_COLUMNS.pack(*(len(column) for column in columns))
                + b"".join(columns) + endings + signs + selectors)
    packed = compressor.compress(metadata)
    return (_NUMERIC.pack(len(lines), width, depth, len(metadata), len(packed))
            + packed + numeric)


class _ArchiveWriter:
    def __init__(self, stream, codecs, block_rows, prediction_depth):
        self._stream = stream
        self._codecs = codecs
        self._compressor = codecs[3].ZstdCompressor(level=19, threads=0)
        self._block_rows = block_rows
        self._depth = prediction_depth
        self._lines = []
        self._line_bytes = 0
        self._pending = bytearray()
        self._split_line = False
        self._header_pending = True
        self._width = None
        self._digest = hashlib.sha256()
        self._bytes = 0
        self.closed = False
        stream.write(_MAGIC)

    def _record(self, kind, size, payload):
        self._stream.write(_RECORD.pack(kind, size, len(payload), hashlib.sha256(payload).digest()))
        self._stream.write(payload)

    def _raw(self, raw):
        self._record(b"R", len(raw), self._compressor.compress(raw))

    def _flush_lines(self):
        if not self._lines:
            return
        payload = None
        if self._width is not None:
            payload = _numeric_payload(self._lines, self._width, self._depth,
                                       self._codecs, self._compressor)
        if payload is None:
            self._raw(b"".join(self._lines))
        else:
            self._record(b"N", self._line_bytes, payload)
        self._lines.clear()
        self._line_bytes = 0

    def _line(self, line):
        if self._header_pending:
            self._raw(line)
            self._width = _width(line)
            self._header_pending = False
            return
        if self._line_bytes + len(line) > _BLOCK_BYTES:
            self._flush_lines()
        self._lines.append(line)
        self._line_bytes += len(line)
        if len(self._lines) == self._block_rows:
            self._flush_lines()

    def _piece(self, piece, complete):
        if self._split_line:
            self._raw(piece)
            self._split_line = not complete
            return
        if len(self._pending) + len(piece) > _BLOCK_BYTES:
            self._flush_lines()
            if self._pending:
                self._raw(bytes(self._pending))
                self._pending.clear()
            self._raw(piece)
            self._split_line = not complete
            self._header_pending = False
            return
        self._pending.extend(piece)
        if complete:
            self._line(bytes(self._pending))
            self._pending.clear()

    def write(self, text):
        if self.closed:
            raise ValueError("write to closed archive")
        if not isinstance(text, str):
            raise TypeError("archive_writer.write requires text")
        # Encoding only a bounded slice also handles callers writing a whole batch.
        for offset in range(0, len(text), 65536):
            data = text[offset:offset + 65536].encode("utf-8")
            self._digest.update(data)
            self._bytes += len(data)
            start = 0
            while True:
                end = data.find(b"\n", start)
                if end < 0:
                    if start < len(data):
                        self._piece(data[start:], False)
                    break
                self._piece(data[start:end + 1], True)
                start = end + 1
        return len(text)

    def writelines(self, lines):
        for line in lines:
            self.write(line)

    def flush(self):
        if self.closed:
            raise ValueError("flush of closed archive")
        self._flush_lines()
        self._stream.flush()

    def _finish(self):
        if self._pending:
            self._line(bytes(self._pending))
            self._pending.clear()
        self._flush_lines()
        self._record(b"E", 0, _FOOTER.pack(self._bytes, self._digest.digest()))
        self.closed = True


@contextmanager
def archive_writer(path, *, block_rows=_BLOCK_ROWS, prediction_depth=64):
    """Write UTF-8 TSV text to an atomic ``.stage1.pco`` archive.

    Complete blocks contain at most 16,384 rows and 16 MiB of original text.
    Exception exits remove the temporary file and preserve an old destination.
    """
    if not isinstance(block_rows, int) or not 1 <= block_rows <= _BLOCK_ROWS:
        raise ValueError(f"block_rows must be between 1 and {_BLOCK_ROWS}")
    if not isinstance(prediction_depth, int) or not 0 <= prediction_depth <= 64:
        raise ValueError("prediction_depth must be between 0 and 64")
    codecs = require_codec()
    with _atomic_output(path) as stream:
        writer = _ArchiveWriter(stream, codecs, block_rows, prediction_depth)
        try:
            yield writer
            writer._finish()
        finally:
            writer.closed = True


def _read_exact(stream, size):
    data = stream.read(size)
    if len(data) != size:
        raise ArchiveError("incomplete archive")
    return data


def _unzstd(payload, size, zstd):
    try:
        if zstd.frame_content_size(payload) != size:
            raise ArchiveError("wrong Zstd decoded size")
        raw = zstd.ZstdDecompressor().decompress(payload, max_output_size=max(1, size),
                                               allow_extra_data=False)
    except zstd.ZstdError as exc:
        raise ArchiveError(f"corrupt Zstd block: {exc}") from exc
    if len(raw) != size:
        raise ArchiveError("wrong Zstd decoded size")
    return raw


def _decimal(value):
    whole, fraction = divmod(abs(value), 1000)
    return f"{'-' if value < 0 else ''}{whole}.{fraction:03d}".encode("ascii")


def _decode_numeric(payload, raw_size, codecs):
    np, _, standalone, zstd = codecs
    if len(payload) < _NUMERIC.size:
        raise ArchiveError("incomplete numeric block")
    rows, width, depth, meta_size, packed_size = _NUMERIC.unpack_from(payload)
    if (not 1 <= rows <= _BLOCK_ROWS or width < 1 or depth > 64
            or rows * (6 * width + 5) > raw_size or meta_size > 2 * _BLOCK_BYTES
            or not 0 < packed_size < len(payload) - _NUMERIC.size):
        raise ArchiveError("invalid numeric block dimensions")
    boundary = _NUMERIC.size + packed_size
    metadata = _unzstd(payload[_NUMERIC.size:boundary], meta_size, zstd)
    if len(metadata) < _COLUMNS.size:
        raise ArchiveError("incomplete numeric metadata")
    lengths = _COLUMNS.unpack_from(metadata)
    sign_size = (rows * width + 7) // 8
    if _COLUMNS.size + sum(lengths) + rows * 2 + sign_size != len(metadata):
        raise ArchiveError("wrong numeric metadata size")
    columns = []
    offset = _COLUMNS.size
    for size in lengths:
        parts = metadata[offset:offset + size].split(b"\n")
        if len(parts) != rows + 1 or parts[-1] or any(b"\t" in field for field in parts):
            raise ArchiveError("invalid metadata column")
        columns.append(parts[:-1])
        offset += size
    endings = metadata[offset:offset + rows]
    if any(ending not in (0, 1, 2) for ending in endings) or 0 in endings[:-1]:
        raise ArchiveError("invalid line endings")
    offset += rows
    signs = metadata[offset:offset + sign_size]
    unused = sign_size * 8 - rows * width
    if unused and signs[-1] >> (8 - unused):
        raise ArchiveError("nonzero signed-zero padding")
    offset += sign_size
    selectors = np.frombuffer(metadata[offset:], dtype=np.int8)
    vector = np.empty(rows * width, dtype=np.int32)
    try:
        progress = standalone.simple_decompress_into(payload[boundary:], vector)
    except (TypeError, RuntimeError, ValueError) as exc:
        raise ArchiveError(f"corrupt Pcodec block: {exc}") from exc
    if progress.n_processed != vector.size or not progress.finished:
        raise ArchiveError("wrong Pcodec value count")
    differences = vector.reshape(width, rows).T.astype(np.int64)
    for i, selector in enumerate(selectors):
        lag = abs(int(selector))
        if lag > min(depth, i):
            raise ArchiveError("invalid previous-row predictor")
        if lag:
            if columns[1][i] != columns[1][i - lag]:
                raise ArchiveError("previous-row predictor crosses chromosomes")
            differences[i] += (1 if selector > 0 else -1) * differences[i - lag]
            if differences[i].min() < _I32_MIN or differences[i].max() > _I32_MAX:
                raise ArchiveError("reconstructed quantile difference exceeds int32")
    values = np.cumsum(differences, axis=1, dtype=np.int64)
    if values.min() < _I32_MIN or values.max() > _I32_MAX:
        raise ArchiveError("reconstructed Z score exceeds int32")
    if any(signs):
        bits = np.unpackbits(np.frombuffer(signs, dtype=np.uint8), bitorder="little")
        positions = np.flatnonzero(bits[:rows * width])
        if np.any(values.reshape(-1)[positions] != 0):
            raise ArchiveError("signed-zero marker on a nonzero value")
        negative_positions = iter(positions)
    else:
        negative_positions = iter(())
    next_negative = next(negative_positions, rows * width)
    # Repeated printed thousandths are common. Bound the per-block cache even
    # when an unusual block contains mostly distinct values.
    format_value = lru_cache(maxsize=65536)(_decimal)
    total = 0
    for i, row in enumerate(values):
        tokens = [format_value(value) for value in row.tolist()]
        while next_negative < (i + 1) * width:
            tokens[next_negative - i * width] = b"-0.000"
            next_negative = next(negative_positions, rows * width)
        fields = [column[i] for column in columns[:5]] + tokens + [columns[5][i]]
        line = b"\t".join(fields) + (b"", b"\n", b"\r\n")[endings[i]]
        total += len(line)
        if total > raw_size:
            raise ArchiveError("numeric block exceeds declared decoded size")
        yield line
    if total != raw_size:
        raise ArchiveError("wrong numeric decoded size")


def _same_file(first, second):
    if first.resolve() == second.resolve():
        return True
    try:
        return os.path.samefile(first, second)
    except FileNotFoundError:
        return False


def unpack(input_path, output_path):
    """Restore and verify an archive before atomically replacing a plain TSV."""
    source, destination = Path(input_path), Path(output_path)
    if _same_file(source, destination):
        raise ArchiveError("input and output must be different files")
    codecs = require_codec()
    digest = hashlib.sha256()
    total = 0
    with source.open("rb") as stream, _atomic_output(destination) as output:
        if _read_exact(stream, len(_MAGIC)) != _MAGIC:
            raise ArchiveError("unrecognised archive format/version")
        while True:
            kind, raw_size, packed_size, checksum = _RECORD.unpack(_read_exact(stream, _RECORD.size))
            if kind not in (b"R", b"N", b"E") or packed_size > _MAX_PAYLOAD:
                raise ArchiveError("invalid archive record")
            if ((kind == b"E" and (raw_size != 0 or packed_size != _FOOTER.size))
                    or (kind != b"E" and not 0 < raw_size <= _BLOCK_BYTES)):
                raise ArchiveError("invalid decoded block size")
            payload = _read_exact(stream, packed_size)
            if hashlib.sha256(payload).digest() != checksum:
                raise ArchiveError("archive block checksum mismatch")
            if kind == b"E":
                expected_size, expected_digest = _FOOTER.unpack(payload)
                if total != expected_size or digest.digest() != expected_digest:
                    raise ArchiveError("decoded TSV checksum mismatch")
                if stream.read(1):
                    raise ArchiveError("unexpected trailing archive bytes")
                break
            lines = ((_unzstd(payload, raw_size, codecs[3]),) if kind == b"R"
                     else _decode_numeric(payload, raw_size, codecs))
            for line in lines:
                output.write(line)
                digest.update(line)
                total += len(line)
    return total


def main(argv=None):
    parser = argparse.ArgumentParser(description="Restore a lossless G-MoQ archive to plain TSV.")
    parser.add_argument("input", type=Path, help="input .stage1.pco archive")
    parser.add_argument("output", type=Path, help="plain TSV destination")
    args = parser.parse_args(argv)
    try:
        unpack(args.input, args.output)
    except (ArchiveError, ImportError, OSError, RuntimeError, ValueError) as exc:
        parser.exit(1, f"gmoq-unpack: {exc}\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
