# Distributed under the MIT License.
# See LICENSE.txt for details.

"""Fragment decoder for the fixed offline DR4 BINARY2 page profile."""

import base64
import math
import struct

from . import Gaia
from .Gaia import IntegrityError

PAIR = struct.Struct("<qd")
_CONTROL = struct.Struct(">Bqd")
_OK = b'<INFO name="QUERY_STATUS" value="OK"/>'
_END = b"</STREAM></BINARY2></DATA></TABLE>"
_TAIL = b"</RESOURCE></VOTABLE>"


def _header(control):
    fields = Gaia.SCHEMA["fields"]
    tags = []
    for name, kind, unit in fields[:2] if control else fields:
        extra = ' arraysize="*"' if kind == "char" else ""
        tags.append(
            f'<FIELD name="{name}" datatype="{kind}" unit="{unit}"{extra}/>'
        )
    return (
        b'<VOTABLE><RESOURCE type="results">'
        + _OK
        + b"<TABLE>"
        + "".join(tags).encode()
        + b'<DATA><BINARY2><STREAM encoding="base64">'
    )


def _science(buf):
    """Return one canonical row and its length, or wait for more bytes."""
    if len(buf) < Gaia._FIXED.size:
        return None
    bits, *values = Gaia._FIXED.unpack_from(buf)
    if bits & 0xF07F:
        raise IntegrityError("Required field null or nonzero mask padding")
    mask = sum(1 << i for i in range(4, 9) if bits & (32768 >> i))
    for i in range(4, 7):
        if mask & (1 << i):
            values[i] = math.nan
    pos = Gaia._FIXED.size
    for i, names in enumerate(Gaia.SCHEMA["origins"]):
        if len(buf) < pos + 4:
            return None
        n = struct.unpack_from(">I", buf, pos)[0]
        if n > 128:
            raise IntegrityError("Oversized origin")
        pos += 4
        if len(buf) < pos + n:
            return None
        code = 0
        if not mask & (128 << i):
            try:
                code = names.index(buf[pos : pos + n].decode("ascii")) + 1
            except ValueError as error:
                raise IntegrityError("Unknown origin") from error
        values.append(code)
        pos += n
    return pos, Gaia.ROW.pack(*values, mask)


def decode(source, shell, after, top, control, fragment=4093):
    """Accept exactly the documented envelope, including the final status.

    Only return canonical bytes after EOF. No general XML parser, entity
    expansion, optional query echoes or alternative encodings are allowed.
    """
    if not 1 <= fragment <= 8192:
        raise ValueError("Invalid fragment")
    header = _header(control)
    total = 0
    pending = trailer = b""
    buf = bytearray()
    rows = bytearray()
    padded = False
    stride = PAIR.size if control else Gaia.ROW.size
    while block := source.read(fragment):
        total += len(block)
        if total >= Gaia.MAX_BODY:
            raise IntegrityError("Response cap")
        if header:
            size = min(len(header), len(block))
            if header[:size] != block[:size]:
                raise IntegrityError("Unexpected VOTable schema or status")
            header = header[size:]
            block = block[size:]
        if trailer:
            trailer += block
        else:
            text, mark, end = block.partition(b"<")
            trailer = mark + end
            text = pending + text.replace(b"\n", b"")
            size = len(text) // 4 * 4
            pending = text[size:]
            if size:
                if padded:
                    raise IntegrityError("Data after base64 padding")
                padded = b"=" in text[:size]
                try:
                    buf.extend(base64.b64decode(text[:size], validate=True))
                except ValueError as error:
                    raise IntegrityError("Invalid base64") from error
        if len(trailer) > 128:
            raise IntegrityError("Unexpected trailer")
        while buf:
            if control:
                if len(buf) < _CONTROL.size:
                    break
                mask, sid, ra = _CONTROL.unpack_from(buf)
                if mask or not 0 <= ra < 360:
                    raise IntegrityError("Invalid ID/RA control")
                used, row = _CONTROL.size, PAIR.pack(sid, ra)
            else:
                record = _science(buf)
                if record is None:
                    break
                used, row = record
                sid = struct.unpack_from("<q", row)[0]
            if sid <= after:
                raise IntegrityError("Unordered page")
            after = sid
            del buf[:used]
            rows.extend(row)
            if len(rows) // stride > top or len(rows) // stride >= Gaia.MAXREC:
                raise IntegrityError("Saturated page")
    if header or pending or buf:
        raise IntegrityError("Truncated stream")
    if not control:
        Gaia.validate(rows, shell, 0, Gaia.END_ID)
    if trailer == _END + _OK.replace(b"OK", b"OVERFLOW") + _TAIL:
        raise Gaia.Overflow
    if trailer != _END + _OK + _TAIL:
        raise IntegrityError("Missing or failed terminal status")
    return bytes(rows)
