from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path
from typing import Any


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read_json(path):
    def reject(value):
        raise ValueError(f"Nonfinite JSON number: {value}")
    return json.loads(Path(path).read_text(encoding="utf-8-sig"), parse_constant=reject)


def write_json(path, value):
    path = Path(path)
    temporary = path.with_name(path.name + ".tmp")
    temporary.write_text(json.dumps(value, ensure_ascii=False, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    os.replace(temporary, path)


def sha256(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def object_hash(value: Any):
    return hashlib.sha256(json.dumps(value, sort_keys=True, allow_nan=False).encode()).hexdigest()


def absolute(path, base):
    p = Path(path).expanduser()
    return str((p if p.is_absolute() else Path(base) / p).resolve())


def chain_ids(sequences):
    result = []
    for item in sequences:
        require(isinstance(item, dict) and len(item) == 1, "Each AF3 sequence must have one chain type")
        value = next(iter(item.values()))["id"]
        result.extend([value] if isinstance(value, str) else value)
    require(len(result) == len(set(result)), "Duplicate chain IDs")
    return result
