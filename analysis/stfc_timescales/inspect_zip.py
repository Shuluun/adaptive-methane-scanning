"""Validate the complete Chilbolton ZIP inventory before copying members."""

import argparse
import json
from os.path import isreserved
from pathlib import Path, PurePosixPath, PureWindowsPath
import shutil
import stat
import zipfile


def inventory(archive, destination):
    entries = []
    seen = set()
    for info in archive.infolist():
        name = info.orig_filename
        relative = PurePosixPath(name)
        parts = name.rstrip('/').split('/')
        mode = stat.S_IFMT(info.external_attr >> 16)
        if (
            not name or any(part in ('', '.', '..') for part in parts)
            or any(isreserved(part) for part in parts)
            or any(part.endswith((' ', '.')) for part in parts)
            or any(character in name for character in ('\\', ':', '\x00'))
            or relative.is_absolute() or PureWindowsPath(name).drive
            or mode not in (0, stat.S_IFREG, stat.S_IFDIR)
            or (info.create_system == 0 and info.external_attr & 0x400)
            or info.flag_bits & 1
        ):
            raise ValueError(f'unsafe archive member {name!r}')
        target = destination.joinpath(*relative.parts)
        key = str(relative).casefold()
        if key in seen or not target.resolve().is_relative_to(destination):
            raise ValueError(f'duplicate or exterior archive target {name!r}')
        if info.file_size > 100_000_000:
            raise ValueError(f'oversize archive member {name!r}: {info.file_size}')
        seen.add(key)
        entries.append((info, target))
    if sum(info.file_size for info, _ in entries) > 300_000_000:
        raise ValueError('oversize archive inventory')
    return entries


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('archive', type=Path)
    parser.add_argument('destination', type=Path)
    parser.add_argument('manifest', type=Path)
    args = parser.parse_args()
    if args.destination.exists():
        raise FileExistsError(args.destination)
    with zipfile.ZipFile(args.archive) as archive:
        entries = inventory(archive, args.destination.resolve())
        manifest = [dict(name=info.filename, bytes=info.file_size,
                         compressed_bytes=info.compress_size, crc=f'{info.CRC:08x}')
                    for info, _ in entries]
        with args.manifest.open('x', encoding='utf-8') as handle:
            json.dump(manifest, handle, indent=2)
        bad_member = archive.testzip()
        if bad_member is not None:
            raise ValueError(f'CRC mismatch {bad_member!r}')
        args.destination.mkdir()
        for info, target in entries:
            if info.is_dir():
                target.mkdir(parents=True, exist_ok=True)
            else:
                target.parent.mkdir(parents=True, exist_ok=True)
                with archive.open(info) as src, target.open('xb') as dst:
                    shutil.copyfileobj(src, dst)
        print(f'Validated and extracted {len(entries)} archive members')


if __name__ == '__main__':
    main()
