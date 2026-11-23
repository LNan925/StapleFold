"""Maintainer utility: publish the verified external CCD archive to GitHub Releases."""
import argparse
import getpass
import hashlib
import json
import os
import subprocess
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

SHA = '5d19fec8e5bf7bbb8b2a7607f2b0a1eacfa42e64ec91ffdc65f1a4d4ccbe65d4'
NAME = 'StapledFold_ccd_snapshot.8rfwnbij.tar.gz'
TAG = 'ccd-snapshot-20261020'
REPO = 'LNan925/StapledFold'


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('archive', type=Path)
    a = ap.parse_args()
    h = hashlib.sha256()
    with a.archive.open('rb') as f:
        for b in iter(lambda: f.read(8 * 1024 * 1024), b''):
            h.update(b)
    if h.hexdigest() != SHA:
        raise SystemExit('Archive hash mismatch; nothing published')
    token = os.environ.get('GH_TOKEN') or os.environ.get('GITHUB_TOKEN')
    if not token:
        env = dict(os.environ, GIT_TERMINAL_PROMPT='0', GCM_INTERACTIVE='Never')
        try:
            r = subprocess.run(['git', '-c', 'credential.interactive=false', 'credential', 'fill'],
                               input='protocol=https\nhost=github.com\n\n', text=True,
                               capture_output=True, timeout=15, env=env)
            credentials = dict(x.split('=', 1) for x in r.stdout.splitlines() if '=' in x)
            token = credentials.get('password')
        except (OSError, subprocess.TimeoutExpired):
            pass
    if not token:
        token = getpass.getpass('GitHub token (Contents read/write for StapledFold; input hidden): ')
    if not token:
        raise SystemExit('No GitHub authentication; archive preserved')

    def request(url, data=None, content_type='application/json'):
        headers = {'Authorization': 'Bearer ' + token, 'Accept': 'application/vnd.github+json',
                   'X-GitHub-Api-Version': '2022-11-28', 'User-Agent': 'StapledFold-resource-publisher'}
        if data is not None:
            headers['Content-Type'] = content_type
        with urllib.request.urlopen(urllib.request.Request(url, data=data, headers=headers), timeout=1200) as r:
            return json.load(r)

    api = 'https://api.github.com/repos/' + REPO
    try:
        release = request(api + '/releases/tags/' + TAG)
    except urllib.error.HTTPError as exc:
        if exc.code != 404:
            raise
        commit = subprocess.check_output(['git', 'rev-parse', 'HEAD'], text=True).strip()
        body = {'tag_name': TAG, 'target_commitish': commit, 'name': 'Frozen CCD resource snapshot (2026-10-20)',
                'draft': False, 'prerelease': True,
                'body': 'External CCD snapshot used by the tested installation and feature example. '
                'This resource release does not establish full GPU or cross-server validation. '
                'Contains components.cif, ccd.pickle, chemical_component_sets.pickle and their manifest. '
                'Preserve applicable upstream CCD data terms and provenance.\n\nSHA-256: `' + SHA + '`'}
        release = request(api + '/releases', json.dumps(body).encode())
    assets = [x for x in release.get('assets', []) if x['name'] == NAME]
    if assets:
        asset = assets[0]
        actual = asset.get('digest')
        if actual != 'sha256:' + SHA:
            # Verify older API assets without a digest; never replace an existing asset silently.
            hh = hashlib.sha256()
            with urllib.request.urlopen(asset['browser_download_url'], timeout=1200) as f:
                for b in iter(lambda: f.read(8 * 1024 * 1024), b''):
                    hh.update(b)
            if hh.hexdigest() != SHA:
                raise SystemExit('Existing asset has different bytes; left unchanged')
    else:
        url = release['upload_url'].split('{')[0] + '?name=' + urllib.parse.quote(NAME)
        print('Uploading verified CCD archive (about 197 MiB)...', flush=True)
        asset = request(url, a.archive.read_bytes(), 'application/gzip')
        if asset.get('digest') and asset['digest'] != 'sha256:' + SHA:
            raise SystemExit('Uploaded asset digest mismatch')
    if asset['size'] != a.archive.stat().st_size:
        raise SystemExit('Uploaded asset size mismatch')
    # Independent public download verifies the reader-facing URL and actual bytes.
    hh = hashlib.sha256()
    with urllib.request.urlopen(asset['browser_download_url'], timeout=1200) as f:
        for b in iter(lambda: f.read(8 * 1024 * 1024), b''):
            hh.update(b)
    if hh.hexdigest() != SHA:
        raise SystemExit('Public download hash mismatch')
    print('CCD_RELEASE_DOWNLOAD_VERIFIED')
    print(asset['browser_download_url'])


if __name__ == '__main__':
    main()
