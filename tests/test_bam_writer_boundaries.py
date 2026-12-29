import io
import struct
import zlib

import pytest

from bamnostic.bam import BamWriter
from bamnostic.bgzf import BgzfWriter
from tests.test_bgzf_writer import random_bytes


def writer():
    out = io.BytesIO()
    result = BamWriter.__new__(BamWriter)
    BgzfWriter.__init__(result, out)
    return result, out


def blocks(out):
    encoded = out.getvalue()
    offset = 0
    result = []
    while offset < len(encoded):
        size = struct.unpack('<H', encoded[offset + 16:offset + 18])[0] + 1
        result.append(zlib.decompress(encoded[offset:offset + size], 31))
        offset += size
    return result


@pytest.mark.parametrize('sizes', [(65000, 500), (65279, 1), (65280, 1), (100, 65500), (100, 65536)])
def test_records_stay_in_one_block(sizes):
    handle, out = writer()
    records = [bytes(bytearray([65 + i])) * size for i, size in enumerate(sizes)]
    for record in records:
        handle.write(record)
    handle.flush()
    decoded = blocks(out)
    assert b''.join(decoded) == b''.join(records)
    boundaries = set()
    position = 0
    for block in decoded[:-1]:
        position += len(block)
        boundaries.add(position)
    record_boundaries = set()
    position = 0
    for record in records:
        position += len(record)
        record_boundaries.add(position)
    assert boundaries <= record_boundaries


@pytest.mark.parametrize('data', [random_bytes(65536), b'A' * 65537],
                         ids=['incompressible', 'over-uncompressed-limit'])
def test_unrepresentable_record_rejected_without_mutating_output(data):
    handle, out = writer()
    handle.write(b'previous')
    before = handle.tell()
    with pytest.raises(ValueError):
        handle.write(data)
    assert handle.tell() == before
    handle.write(b'next')
    handle.flush()
    assert b''.join(blocks(out)) == b'previousnext'
