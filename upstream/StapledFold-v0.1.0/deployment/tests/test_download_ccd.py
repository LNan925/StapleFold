import hashlib
import importlib.util
import json
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

spec = importlib.util.spec_from_file_location('download_ccd', Path(__file__).parents[1] / 'download_ccd.py')
d = importlib.util.module_from_spec(spec)
spec.loader.exec_module(d)


class DownloadTests(unittest.TestCase):
    def run_case(self, corrupt=False):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            blobs = [b'first verified block', b'second verified block']
            parts = []
            for i, b in enumerate(blobs):
                source = root / f'source{i}'
                source.write_bytes(b if not corrupt or i else b'changed')
                parts.append(dict(name=f'part{i}', bytes=len(b), sha256=hashlib.sha256(b).hexdigest(), url=source.as_uri()))
            expected = b''.join(blobs)
            manifest = dict(parts=parts, bytes=len(expected), sha256=hashlib.sha256(expected).hexdigest())
            (root / 'ccd_download_manifest.json').write_text(json.dumps(manifest))
            destination = root / 'assembled.tar.xz'
            with patch.object(d, '__file__', str(root / 'download_ccd.py')), patch.object(sys, 'argv', ['download_ccd.py', str(destination)]):
                if corrupt:
                    with self.assertRaises(ValueError): d.main()
                    self.assertFalse(destination.exists())
                else:
                    d.main()
                    self.assertEqual(destination.read_bytes(), expected)
                    with patch.object(d.urllib.request, 'urlopen', side_effect=RuntimeError('should not redownload')):
                        d.main()

    def test_verified_assembly_and_existing_archive(self):
        self.run_case()

    def test_corrupt_chunk_never_publishes_archive(self):
        self.run_case(corrupt=True)


if __name__ == '__main__':
    unittest.main()
