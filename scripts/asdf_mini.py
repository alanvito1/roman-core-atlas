"""Minimal ASDF reader (no `asdf` package): YAML tree + binary blocks (uncompressed, zlib, bzp2 and lz4 in pure Python).
Returns the tree as dict/list and a getter that decodes ndarray blocks to numpy.
Limitations: unknown YAML tags are ignored; lz4 is a slow pure-Python decoder (fine for incompressible float data)."""
import struct, zlib, bz2


def lz4_block(src, out_size=None):
    """Descompressor LZ4 (formato de bloco) em Python puro."""
    out = bytearray()
    i, n = 0, len(src)
    while i < n:
        tok = src[i]; i += 1
        ll = tok >> 4
        if ll == 15:
            while True:
                b = src[i]; i += 1; ll += b
                if b != 255: break
        out += src[i:i + ll]; i += ll
        if i >= n: break
        off = src[i] | (src[i + 1] << 8); i += 2
        ml = tok & 15
        if ml == 15:
            while True:
                b = src[i]; i += 1; ml += b
                if b != 255: break
        ml += 4
        st = len(out) - off
        if off >= ml:
            out += out[st:st + ml]
        else:  # overlapping copy: repeat the pattern
            pat = out[st:]
            out += (pat * (ml // off + 1))[:ml]
    return bytes(out)


def lz4_asdf(raw):
    """Bloco ASDF lz4: sequencia de [uint32 BE tam. comprimido][uint32 LE tam. original][dados LZ4]."""
    i, parts = 0, []
    while i < len(raw):
        csz = struct.unpack(">I", raw[i:i + 4])[0]; i += 4
        usz = struct.unpack("<I", raw[i:i + 4])[0]   # lz4.block store_size: tamanho original (LE)
        blk = lz4_block(raw[i + 4:i + csz])
        assert len(blk) == usz, (len(blk), usz)
        parts.append(blk); i += csz
    return b"".join(parts)
import numpy as np, yaml

DT = {"int8": "i1", "uint8": "u1", "int16": "i2", "uint16": "u2", "int32": "i4", "uint32": "u4",
      "int64": "i8", "uint64": "u8", "float16": "f2", "float32": "f4", "float64": "f8", "bool8": "?"}


class _L(yaml.SafeLoader):
    pass


def _any(loader, suffix, node):
    if isinstance(node, yaml.MappingNode):
        d = loader.construct_mapping(node, deep=True)
        if "source" in d and "shape" in d and "datatype" in d:
            d["__nd__"] = True
        return d
    if isinstance(node, yaml.SequenceNode):
        return loader.construct_sequence(node, deep=True)
    return loader.construct_scalar(node)


_L.add_multi_constructor("", _any)


def blocks(path):
    raw = open(path, "rb")
    buf = np.memmap(path, dtype="u1", mode="r")
    data = bytes(buf[: min(len(buf), 8_000_000)])
    end = data.find(b"\n...\n")
    if end < 0:
        raise RuntimeError("end of YAML not found in the first 8 MB")
    tree_txt = data[: end + 5].decode("utf8", "replace")
    pos = end + 5
    out = []
    magic = b"\xd3BLK"
    mm = buf
    while pos < len(mm):
        # procura magic
        if bytes(mm[pos:pos + 4]) != magic:
            nxt = bytes(mm[pos:pos + 4096]).find(magic)
            if nxt < 0:
                break
            pos += nxt
        hsz = struct.unpack(">H", bytes(mm[pos + 4:pos + 6]))[0]
        h = bytes(mm[pos + 6:pos + 6 + hsz])
        flags, comp, alloc, used, dsz = struct.unpack(">I4sQQQ", h[:32])
        start = pos + 6 + hsz
        out.append(dict(comp=comp.decode().strip("\0"), alloc=alloc, used=used, dsz=dsz, off=start))
        pos = start + alloc
    return tree_txt, out, mm


def load(path, drop=("data", "dq", "err", "var_poisson", "var_rnoise", "var_flat", "area", "amp33", "dq_border_ref_pix_left",
                     "dq_border_ref_pix_right", "dq_border_ref_pix_top", "dq_border_ref_pix_bottom", "border_ref_pix_left",
                     "border_ref_pix_right", "border_ref_pix_top", "border_ref_pix_bottom")):
    """Devolve (tree, getter) ; getter(nd_dict) -> ndarray."""
    txt, blks, mm = blocks(path)
    tree = yaml.load(txt.split("\n...")[0].replace("%YAML 1.1\n", "").replace("%TAG ! tag:stsci.edu:asdf/\n", ""), Loader=_L)

    def get(nd):
        b = blks[nd["source"]]
        dt = nd["datatype"]
        dt = DT[dt] if isinstance(dt, str) else None
        bo = ">" if nd.get("byteorder", "big") == "big" else "<"
        shape = tuple(nd["shape"])
        if b["comp"] in ("", "\0\0\0\0"):
            a = np.frombuffer(mm[b["off"]:b["off"] + b["used"]], dtype=bo + dt)
        elif b["comp"] == "zlib":
            a = np.frombuffer(zlib.decompress(bytes(mm[b["off"]:b["off"] + b["used"]])), dtype=bo + dt)
        elif b["comp"] == "lz4":
            a = np.frombuffer(lz4_asdf(bytes(mm[b["off"]:b["off"] + b["used"]])), dtype=bo + dt)
        elif b["comp"] == "bzp2":
            a = np.frombuffer(bz2.decompress(bytes(mm[b["off"]:b["off"] + b["used"]])), dtype=bo + dt)
        else:
            raise RuntimeError("unsupported compression: " + b["comp"])
        return a.reshape(shape)
    return tree, get, blks
