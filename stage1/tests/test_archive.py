"""Small synthetic tests for exact, streamed Stage 1 archives."""

import hashlib
import importlib
import os
import struct

import pytest

from gmoq import archive


@pytest.fixture
def codec():
    pytest.importorskip("pcodec")
    pytest.importorskip("zstandard")


def _header(width, ending="\n"):
    return ("\t".join(["snp_id", "chr", "bp", "effect_allele", "other_allele"]
                      + [f"z_tau_{i / (width + 1):.3f}" for i in range(1, width + 1)]
                      + ["d_resid"]) + ending)


def _row(i, tokens, ending="\n", chromosome="1"):
    return "\t".join([f"rs{i}", chromosome, str(100 + i), "A", "G"]
                     + tokens + ["1.23000000e+02" if i % 2 else "-0"]) + ending


def _roundtrip(tmp_path, text, **options):
    path = tmp_path / "scan.stage1.pco"
    output = tmp_path / "scan.stage1.tsv"
    with archive.archive_writer(path, **options) as writer:
        # Deliberately split lines, numbers and Unicode characters across writes.
        for start in range(0, len(text), 7):
            assert writer.write(text[start:start + 7]) == len(text[start:start + 7])
    assert writer.closed
    assert archive.unpack(path, output) == len(text.encode("utf-8"))
    assert output.read_bytes() == text.encode("utf-8")
    assert sorted(p.name for p in tmp_path.iterdir()) == [path.name, output.name]
    return path, output


def _records(data):
    offset = len(archive._MAGIC)
    result = []
    while offset < len(data):
        kind, raw_size, packed_size, digest = archive._RECORD.unpack_from(data, offset)
        start = offset + archive._RECORD.size
        result.append((kind, raw_size, data[start:start + packed_size], offset))
        offset = start + packed_size
    return result


@pytest.mark.parametrize("width", [1, 3, 51])
@pytest.mark.parametrize("depth", [0, 1, 64])
def test_exact_native_text_and_independent_blocks(tmp_path, codec, width, depth):
    tokens = ["-0.000" if j == 0 else f"{j % 4 - 2}.123" for j in range(width)]
    opposite = ["0.000" if value == "-0.000" else
                value[1:] if value.startswith("-") else "-" + value for value in tokens]
    text = _header(width, "\r\n") + "".join(
        _row(i, tokens if i % 2 else opposite,
             "" if i == 11 else "\r\n" if i % 3 else "\n",
             chromosome="2" if i >= 8 else "1") for i in range(12)
    )
    path, _ = _roundtrip(tmp_path, text, block_rows=5, prediction_depth=depth)
    numeric = [record for record in _records(path.read_bytes()) if record[0] == b"N"]
    assert [archive._NUMERIC.unpack_from(record[2])[0] for record in numeric] == [5, 5, 2]
    assert all(archive._NUMERIC.unpack_from(record[2])[1:3] == (width, depth)
               for record in numeric)


@pytest.mark.parametrize("text", ["", _header(2), _header(2, "")])
def test_empty_and_header_only(tmp_path, codec, text):
    _roundtrip(tmp_path, text)


@pytest.mark.parametrize("token", ["nan", "inf", "-inf", "NA", "1e-3", "+0.001",
                                    "00.001", "0.01", "2147483.648"])
def test_unusual_numbers_preserve_original_bytes(tmp_path, codec, token):
    text = _header(2) + _row(1, ["-0.000", token]) + _row(2, ["0.001", "2.000"])
    path, _ = _roundtrip(tmp_path, text, block_rows=1)
    assert [record[0] for record in _records(path.read_bytes())] == [b"R", b"R", b"N", b"E"]


def test_metadata_unicode_whitespace_and_integer_limits(tmp_path, codec):
    text = (_header(1) + _row(0, ["-2147483.648"]).replace("rs0", "rs é 0")
            + _row(1, ["2147483.647"]).replace("\tA\tG\t", "\t\tG\t"))
    _roundtrip(tmp_path, text)


def test_quantile_difference_overflow_uses_verbatim_fallback(tmp_path, codec):
    path, _ = _roundtrip(tmp_path, _header(2) + _row(1, ["-2147483.648", "2147483.647"]))
    assert [record[0] for record in _records(path.read_bytes())] == [b"R", b"R", b"E"]


def test_batched_write_writelines_and_flush(tmp_path, codec):
    text = _header(2) + _row(1, ["0.001", "-0.000"]) + _row(2, ["1.001", "2.000"])
    path = tmp_path / "scan.stage1.pco"
    with archive.archive_writer(path) as writer:
        writer.write(text[:25])
        writer.flush()
        writer.writelines([text[25:50], text[50:]])
        writer.flush()
    output = tmp_path / "restored.tsv"
    archive.unpack(path, output)
    assert output.read_bytes() == text.encode()
    with pytest.raises(ValueError, match="closed"):
        writer.write("x")


def test_byte_limit_and_long_line_fallback_are_bounded(tmp_path, codec, monkeypatch):
    # Lower the byte limit so only tiny synthetic data exercise oversized rows.
    monkeypatch.setattr(archive, "_BLOCK_BYTES", 96)
    text = (_header(2) + _row(1, ["0.001", "-0.000"])
            + _row(2, ["0.001", "2.000"]).replace("rs2", "x" * 300)
            + _row(3, ["0.002", "2.001"]))
    path, _ = _roundtrip(tmp_path, text)
    assert all(record[1] <= 96 for record in _records(path.read_bytes()))


@pytest.mark.parametrize("failure", ["body", "codec", "text"])
def test_writer_failure_preserves_existing_destination(tmp_path, codec, monkeypatch, failure):
    path = tmp_path / "scan.stage1.pco"
    path.write_bytes(b"prior archive")
    if failure == "codec":
        def fail(*args):
            raise RuntimeError("synthetic codec failure")
        monkeypatch.setattr(archive, "_numeric_payload", fail)
    with pytest.raises((RuntimeError, TypeError)):
        with archive.archive_writer(path) as writer:
            writer.write(_header(1) + _row(1, ["0.001"]))
            if failure == "body":
                raise RuntimeError("synthetic body failure")
            if failure == "text":
                writer.write(b"not text")
    assert path.read_bytes() == b"prior archive"
    assert list(tmp_path.iterdir()) == [path]


def test_missing_codec_is_actionable_without_import_time_dependency(monkeypatch):
    original = importlib.import_module
    def missing(name):
        if name == "pcodec":
            raise ModuleNotFoundError("pcodec")
        if name == "numpy":
            return object()
        return original(name)
    monkeypatch.setattr(archive.importlib, "import_module", missing)
    with pytest.raises(ImportError, match=r"pip install 'gmoq\[pcodec\]'"):
        archive.require_codec()


@pytest.mark.parametrize("damage", ["magic", "truncate", "missing-footer", "trailing",
                                     "payload", "decoded-checksum", "size"])
def test_corruption_preserves_old_output(tmp_path, codec, damage):
    path, output = _roundtrip(tmp_path, _header(2) + _row(1, ["-0.000", "1.234"]))
    data = bytearray(path.read_bytes())
    records = _records(data)
    if damage == "magic":
        data[0] ^= 1
    elif damage == "truncate":
        data = data[:-1]
    elif damage == "missing-footer":
        data = data[:records[-1][3]]
    elif damage == "trailing":
        data += b"extra"
    elif damage == "payload":
        data[records[1][3] + archive._RECORD.size + 1] ^= 1
    elif damage == "size":
        struct.pack_into("<Q", data, records[1][3] + 1, archive._BLOCK_BYTES + 1)
    else:
        # Recompute the encoded record checksum to require the decoded checksum check.
        footer = records[-1]
        payload = bytearray(footer[2])
        payload[-1] ^= 1
        offset = footer[3]
        data[offset:offset + archive._RECORD.size] = archive._RECORD.pack(
            b"E", 0, len(payload), hashlib.sha256(payload).digest())
        data[offset + archive._RECORD.size:] = payload
    path.write_bytes(data)
    output.write_bytes(b"prior TSV")
    with pytest.raises(archive.ArchiveError):
        archive.unpack(path, output)
    assert output.read_bytes() == b"prior TSV"
    assert sorted(p.name for p in tmp_path.iterdir()) == [path.name, output.name]


@pytest.mark.parametrize("alias", ["same", "symlink", "hardlink", "relative"])
def test_decoder_refuses_input_aliases(tmp_path, codec, alias, monkeypatch):
    path = tmp_path / "scan.stage1.pco"
    with archive.archive_writer(path) as writer:
        writer.write(_header(1))
    original = path.read_bytes()
    destination = tmp_path / "alias"
    if alias == "same":
        destination = path
    elif alias == "symlink":
        destination.symlink_to(path)
    elif alias == "hardlink":
        os.link(path, destination)
    else:
        monkeypatch.chdir(tmp_path)
        destination = path.name
    with pytest.raises(archive.ArchiveError, match="different files"):
        archive.unpack(path, destination)
    assert path.read_bytes() == original


def test_decoder_entry_handler(tmp_path, codec, capsys):
    path, output = _roundtrip(tmp_path, _header(1) + _row(1, ["-0.000"]))
    output.unlink()
    assert archive.main([str(path), str(output)]) == 0
    path.write_bytes(b"bad archive")
    with pytest.raises(SystemExit) as failure:
        archive.main([str(path), str(output)])
    assert failure.value.code != 0
    assert "gmoq-unpack:" in capsys.readouterr().err


def test_malformed_row_shape_falls_back_without_header_sized_allocation(tmp_path, codec):
    text = _header(101) + "rs1\t1\t100\tA\tG\tnan\t12\n"
    path, _ = _roundtrip(tmp_path, text)
    assert [record[0] for record in _records(path.read_bytes())] == [b"R", b"R", b"E"]


def test_signed_predictor_uses_both_signs_and_full_64_row_depth(tmp_path, codec):
    # The last row can be predicted exactly only from row zero, 64 rows earlier.
    text = _header(1) + _row(0, ["1.000"])
    text += "".join(_row(i, [f"{i + 10}.000"]) for i in range(1, 64))
    text += _row(64, ["-1.000"])
    path, _ = _roundtrip(tmp_path, text, prediction_depth=64)
    payload = next(record[2] for record in _records(path.read_bytes()) if record[0] == b"N")
    rows, width, depth, size, packed = archive._NUMERIC.unpack_from(payload)
    metadata = archive._unzstd(payload[archive._NUMERIC.size:archive._NUMERIC.size + packed],
                              size, archive.require_codec()[3])
    selectors = struct.unpack(f"{rows}b", metadata[-rows:])
    assert selectors[-1] == -64
    assert any(selector > 0 for selector in selectors)
