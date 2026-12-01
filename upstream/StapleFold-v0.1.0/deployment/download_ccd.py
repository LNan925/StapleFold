"""Download fixed CCD chunks, verify each chunk and assemble a verified archive."""
import concurrent.futures
import hashlib
import json
import os
import sys
import urllib.request
from pathlib import Path


def digest(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for b in iter(lambda: f.read(8 * 1024 * 1024), b''):
            h.update(b)
    return h.hexdigest()


def main():
    if len(sys.argv) != 2:
        raise SystemExit('Usage: python deployment/download_ccd.py DESTINATION_ARCHIVE')
    manifest = json.loads(Path(__file__).with_name('ccd_download_manifest.json').read_text())
    dest = Path(sys.argv[1]).resolve()
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists():
        if digest(dest) != manifest['sha256']:
            raise SystemExit('Existing archive differs; preserved. Choose a new path.')
        print('CCD_DOWNLOAD_VERIFIED')
        return
    cache = Path(str(dest) + '.parts')
    cache.mkdir(exist_ok=True)
    token = os.environ.get('GH_TOKEN') or os.environ.get('GITHUB_TOKEN')
    private_assets = {}
    if token:
        # This release locator matches the frozen source URLs in
        # ccd_download_manifest.json; preserve it when changing the project name.
        request = urllib.request.Request(
            'https://api.github.com/repos/LNan925/StapledFold/releases/tags/ccd-snapshot-20261020',
            headers={'Authorization': 'Bearer ' + token, 'User-Agent': 'StapleFold'})
        with urllib.request.urlopen(request, timeout=60) as response:
            private_assets = {a['name']: a['url'] for a in json.load(response)['assets']}

    class SafeRedirect(urllib.request.HTTPRedirectHandler):
        def redirect_request(self, req, fp, code, msg, headers, newurl):
            redirected = super().redirect_request(req, fp, code, msg, headers, newurl)
            if redirected:
                redirected.remove_header('Authorization')
            return redirected

    opener = urllib.request.build_opener(SafeRedirect())

    def fetch(part):
        target = cache / part['name']
        if target.is_file() and digest(target) == part['sha256']:
            return target
        partial = cache / (part['name'] + '.partial')
        if token:
            request = urllib.request.Request(private_assets[part['name']], headers={
                'Authorization': 'Bearer ' + token, 'Accept': 'application/octet-stream',
                'User-Agent': 'StapleFold'})
        else:
            request = urllib.request.Request(part['url'])
        with opener.open(request, timeout=180) as source, partial.open('wb') as f:
            for b in iter(lambda: source.read(1024 * 1024), b''):
                f.write(b)
        if partial.stat().st_size != part['bytes'] or digest(partial) != part['sha256']:
            raise ValueError('Chunk checksum mismatch: ' + part['name'])
        partial.replace(target)
        print('CHUNK_VERIFIED', part['name'], flush=True)
        return target

    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
        paths = list(pool.map(fetch, manifest['parts']))
    partial = Path(str(dest) + '.assembling')
    with partial.open('wb') as out:
        for path in paths:
            with path.open('rb') as f:
                for b in iter(lambda: f.read(8 * 1024 * 1024), b''):
                    out.write(b)
    if partial.stat().st_size != manifest['bytes'] or digest(partial) != manifest['sha256']:
        raise SystemExit('Assembled archive checksum mismatch; diagnostic files preserved')
    partial.replace(dest)
    print('CCD_DOWNLOAD_VERIFIED')


if __name__ == '__main__':
    main()
