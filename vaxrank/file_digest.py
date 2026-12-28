"""SHA-256 identity and validation helpers shared by every provenance record."""

import hashlib
import json
from pathlib import Path


_HEX64 = frozenset("0123456789abcdef")


def is_sha256_digest(value) -> bool:
    """Return True iff ``value`` is a 64-character lowercase hexadecimal string."""
    return isinstance(value, str) and len(value) == 64 and set(value) <= _HEX64


def text_sha256(text: str) -> str:
    """Return the hexadecimal SHA-256 digest of a UTF-8 encoded string."""
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


_CONTAINER_TYPES = (dict, list, tuple)
_CANONICAL_DUMPS = json.dumps
_MIN_SHARED_CONTAINER_LEN = 32


def _find_shared_containers(root):
    """Identify large shared containers and their ancestors in one linear pass.

    Only containers with at least ``_MIN_SHARED_CONTAINER_LEN`` elements (such
    as multi-thousand-row window-selection ``alternatives`` lists) are marked
    shared so small dicts/lists continue to serialize in a single C
    ``json.dumps`` call rather than descending per-element in Python.
    """
    seen: set[int] = set()
    shared: set[int] = set()
    order: list = []
    stack = [root]
    while stack:
        node = stack.pop()
        node_type = type(node)
        if node_type not in _CONTAINER_TYPES:
            continue
        node_id = id(node)
        if node_id in seen:
            if len(node) >= _MIN_SHARED_CONTAINER_LEN:
                shared.add(node_id)
            continue
        seen.add(node_id)
        if not node:
            continue
        order.append(node)
        children = node.values() if node_type is dict else node
        for child in children:
            if type(child) in _CONTAINER_TYPES:
                stack.append(child)
    if not shared:
        return shared, set()
    has_shared: set[int] = set()
    for node in reversed(order):
        children = node.values() if type(node) is dict else node
        for child in children:
            if type(child) in _CONTAINER_TYPES:
                cid = id(child)
                if cid in shared or cid in has_shared:
                    has_shared.add(id(node))
                    break
    return shared, has_shared


def _dumps_canonical_bytes(value) -> bytes:
    return _CANONICAL_DUMPS(
        value, sort_keys=True, separators=(",", ":"), allow_nan=False
    ).encode("utf-8")


def canonical_json_sha256(value) -> str:
    """Return the SHA-256 digest of compact, sorted, strict JSON."""
    if type(value) not in _CONTAINER_TYPES or not value:
        return hashlib.sha256(_dumps_canonical_bytes(value)).hexdigest()
    shared, has_shared = _find_shared_containers(value)
    if not shared:
        return hashlib.sha256(_dumps_canonical_bytes(value)).hexdigest()

    digest = hashlib.sha256()
    encoded: dict[int, bytes] = {}
    key_bytes: dict[str, bytes] = {}
    on_stack: set[int] = set()

    def stream(node, emit):
        node_type = type(node)
        if node_type not in _CONTAINER_TYPES:
            emit(_dumps_canonical_bytes(node))
            return
        node_id = id(node)
        cached = encoded.get(node_id)
        if cached is not None:
            emit(cached)
            return
        if node_id not in has_shared:
            data = _dumps_canonical_bytes(node)
            if node_id in shared:
                encoded[node_id] = data
            emit(data)
            return
        if node_id in on_stack:
            raise _CycleDetected()
        on_stack.add(node_id)
        try:
            if node_id in shared:
                buf = bytearray()
                target = buf.extend
            else:
                buf = None
                target = emit
            if node_type is dict:
                if not all(type(k) is str for k in node):
                    data = _dumps_canonical_bytes(node)
                    if buf is not None:
                        encoded[node_id] = data
                    emit(data)
                    return
                target(b"{")
                first = True
                for key in sorted(node):
                    if first:
                        first = False
                    else:
                        target(b",")
                    kb = key_bytes.get(key)
                    if kb is None:
                        kb = (_CANONICAL_DUMPS(key) + ":").encode("utf-8")
                        key_bytes[key] = kb
                    target(kb)
                    stream(node[key], target)
                target(b"}")
            else:
                target(b"[")
                first = True
                for item in node:
                    if first:
                        first = False
                    else:
                        target(b",")
                    stream(item, target)
                target(b"]")
            if buf is not None:
                data = bytes(buf)
                encoded[node_id] = data
                emit(data)
        finally:
            on_stack.remove(node_id)

    try:
        stream(value, digest.update)
    except _CycleDetected:
        return hashlib.sha256(_dumps_canonical_bytes(value)).hexdigest()
    return digest.hexdigest()


class _CycleDetected(Exception):
    pass


def file_sha256(path, chunk_size=1024 * 1024):
    """Return the hexadecimal SHA-256 digest of a file's bytes.

    The file is read in chunks, so large BAM or reference files are never held
    in memory.

    Parameters
    ----------
    path : str or os.PathLike
        File to digest.
    chunk_size : int, optional
        Number of bytes read per iteration.

    Returns
    -------
    str
        64-character lowercase hexadecimal digest.

    Raises
    ------
    OSError
        If the file cannot be opened or read.
    ValueError
        If chunk_size is not a positive integer.
    """
    if type(chunk_size) is not int or chunk_size <= 0:
        raise ValueError('chunk_size must be a positive integer')
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        while chunk := stream.read(chunk_size):
            digest.update(chunk)
    return digest.hexdigest()
