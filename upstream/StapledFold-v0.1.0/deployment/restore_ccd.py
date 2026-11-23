"""Restore only hash-verified CCD files into the active installed AF3 package."""
import hashlib
import json
import sys
import tarfile
from pathlib import Path

ARCHIVE_SHA256 = '5d19fec8e5bf7bbb8b2a7607f2b0a1eacfa42e64ec91ffdc65f1a4d4ccbe65d4'

def digest(path):
    h = hashlib.sha256()
    with path.open('rb') as stream:
        for chunk in iter(lambda: stream.read(8 * 1024 * 1024), b''):
            h.update(chunk)
    return h.hexdigest()

def main():
    archive = Path(sys.argv[1]).resolve()
    accepted = {ARCHIVE_SHA256}
    download_manifest = Path(__file__).with_name('ccd_download_manifest.json')
    if download_manifest.exists():
        accepted.add(json.loads(download_manifest.read_text())['sha256'])
    if digest(archive) not in accepted:
        raise SystemExit('CCD archive hash mismatch')
    records = json.loads(Path(__file__).with_name('runtime_resources.json').read_text())
    expected = {Path(r['path']).name: r for r in records
                if Path(r['path']).name in {'ccd.pickle', 'chemical_component_sets.pickle', 'components.cif'}}
    if len(sys.argv) > 2 and sys.argv[2] == '--verify-only':
        destination = None
    else:
        import alphafold3.constants.converters
        locations = [Path(p).resolve() for p in alphafold3.constants.converters.__path__]
        prefix = Path(sys.prefix).resolve()
        if len(locations) != 1 or not locations[0].is_relative_to(prefix):
            raise SystemExit('Unexpected converters locations: ' + str(locations))
        destination = locations[0]
    with tarfile.open(archive) as tar:
        for name, record in expected.items():
            member = tar.getmember(name)
            if not member.isfile() or member.size != record['bytes']:
                raise SystemExit('Invalid archive member: ' + name)
            h = hashlib.sha256()
            target = destination / (name + '.restoring') if destination else None
            output = target.open('xb') if target else None
            try:
                with tar.extractfile(member) as stream:
                    for chunk in iter(lambda: stream.read(8 * 1024 * 1024), b''):
                        h.update(chunk)
                        if output:
                            output.write(chunk)
            finally:
                if output:
                    output.close()
            if h.hexdigest() != record['sha256']:
                raise SystemExit('Resource hash mismatch: ' + name)
            if target:
                target.replace(destination / name)
            print('RESOURCE_HASH_PASS', name)
    print('CCD_VERIFY_PASS' if destination is None else 'CCD_RESTORE_PASS')

if __name__ == '__main__':
    main()
