"""Read single arrays (e.g. jump_indices, dq) out of a remote L2 *_cal.asdf with a few HTTP range reads,
instead of downloading the whole ~215 MB file. Relies on the ASDF block index at the end of the file."""
from __future__ import annotations
import re, struct
import numpy as np, yaml
import lz4.block

BLK = b"\xd3BLK"


def _read(f, off, n):
    f.seek(off); return f.read(n)


def _tree_text(f, first=200_000):
    buf = _read(f, 0, first)
    while BLK not in buf:
        first *= 2; buf = _read(f, 0, first)
    return buf[:buf.index(BLK)].decode("utf-8", "replace")


def _block_index(f, size, tail=16384):
    t = _read(f, max(0, size - tail), tail).decode("latin-1")
    i = t.rfind("#ASDF BLOCK INDEX")
    if i < 0:
        raise ValueError("no block index")
    return [int(x) for x in re.findall(r"^- (\d+)", t[i:], re.M)]


def _array_info(tree, name):
    m = re.search(rf"^\s*{name}: !core/ndarray-[\d.]+\n", tree, re.M)
    blk = tree[m.end():m.end() + 400]
    src = int(re.search(r"source: (\d+)", blk).group(1))
    dt = re.search(r"datatype: (\w+)", blk).group(1)
    bo = re.search(r"byteorder: (\w+)", blk).group(1)
    shape = [int(x) for x in re.search(r"shape: \[([^\]]*)\]", blk).group(1).split(",")]
    return src, np.dtype(dt).newbyteorder("<" if bo == "little" else ">"), shape


def _decompress(comp, label, data_size):
    if label.startswith(b"\x00\x00\x00\x00"):
        return comp
    if label.startswith(b"lz4"):
        out = bytearray(); p = 0
        while p < len(comp):
            n = struct.unpack("!I", comp[p:p + 4])[0]; p += 4
            out += lz4.block.decompress(comp[p:p + n]); p += n
        return bytes(out)
    if label.startswith(b"zlib"):
        import zlib; return zlib.decompress(comp)
    raise ValueError(f"compression {label}")


def read_arrays(fs, key, names=("jump_indices",)):
    """Return (dict name->ndarray, meta dict with start/end time, read_pattern, frame_time, detector, filter)."""
    size = fs.size(key)
    with fs.open(key, "rb", cache_type="none") as f:
        tree = _tree_text(f)
        idx = _block_index(f, size)
        out = {}
        for nm in names:
            src, dt, shape = _array_info(tree, nm)
            off = idx[src]
            h = _read(f, off, 6 + 48)
            assert h[:4] == BLK
            hs = struct.unpack(">H", h[4:6])[0]
            flags, comp, alloc, used, dsize = struct.unpack(">I4sQQQ", h[6:6 + 32])
            raw = _read(f, off + 6 + hs, used)
            arr = np.frombuffer(_decompress(raw, comp, dsize), dtype=dt).reshape(shape)
            out[nm] = arr
    meta = {}
    m = re.search(r"read_pattern:\n((?:\s+- .*\n)+)", tree)
    meta["read_pattern"] = [[int(v) for v in re.findall(r"\d+", line)] for line in m.group(1).strip().splitlines()] if m else None
    for k in ("start_time", "end_time"):
        mm = re.search(rf"exposure:(?:.|\n)*?{k}: !time/time-[\d.]+ (\S+)", tree)
        meta[k] = mm.group(1) if mm else None
    mm = re.search(r"frame_time: ([\d.]+)", tree); meta["frame_time"] = float(mm.group(1)) if mm else None
    mm = re.search(r"detector: (WFI\d\d)", tree); meta["detector"] = mm.group(1) if mm else None
    mm = re.search(r"optical_element: (F\d+)", tree); meta["filter"] = mm.group(1) if mm else None
    return out, meta


def resultant_times(read_pattern, frame_time):
    """Mean time (s from exposure start) of each resultant."""
    return np.array([np.mean(r) * frame_time for r in read_pattern])


def read_rows(fs, key, name, y0, y1, _cache={}):  # note: cache holds one file (not thread-safe across files)
    """Read rows [y0, y1) of a 2-D lz4-compressed ASDF array without fetching the whole block.
    ASDF lz4 blocks are a sequence of [4-byte BE length][lz4 frame of <=4 MiB of raw data]."""
    if key not in _cache:
        size = fs.size(key)
        with fs.open(key, "rb", cache_type="none") as f:
            tree = _tree_text(f); idx = _block_index(f, size)
        _cache.clear(); _cache[key] = (tree, idx, {})
    tree, idx, chunkmap = _cache[key]
    src, dt, shape = _array_info(tree, name)
    ny, nx = shape; rowbytes = nx * dt.itemsize
    with fs.open(key, "rb", cache_type="none") as f:
        off = idx[src]
        h = _read(f, off, 6 + 48); hs = struct.unpack(">H", h[4:6])[0]
        flags, comp, alloc, used, dsize = struct.unpack(">I4sQQQ", h[6:6 + 32])
        start = off + 6 + hs
        if not comp.startswith(b"lz4"):
            raw = _read(f, start + y0 * rowbytes, (y1 - y0) * rowbytes)
            return np.frombuffer(raw, dt).reshape(y1 - y0, nx)
        if name not in chunkmap:   # walk chunk headers once
            chunks, p, rawpos = [], 0, 0
            while p < used:
                hb = _read(f, start + p, 8)
                n = struct.unpack("!I", hb[:4])[0]; usize = struct.unpack("<I", hb[4:8])[0]   # lz4.block stored size
                chunks.append((p + 4, n, rawpos, usize)); p += 4 + n; rawpos += usize
            chunkmap[name] = chunks
        b0, b1 = y0 * rowbytes, y1 * rowbytes
        out = bytearray()
        for p, n, rp, us in chunkmap[name]:
            if rp + us <= b0 or rp >= b1: continue
            dec = lz4.block.decompress(_read(f, start + p, n))
            out += dec[max(0, b0 - rp):min(us, b1 - rp)]
        return np.frombuffer(bytes(out), dt).reshape(y1 - y0, nx)
