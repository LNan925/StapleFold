# Frozen CCD resource

Release: https://github.com/LNan925/StapledFold/releases/tag/ccd-snapshot-20261020

Download with `bash deployment/download_ccd.sh DESTINATION.tar.xz`.
The archive is split into 17 assets; the downloader verifies every part, assembles
it in order, and verifies the resulting archive. Verified parts can be reused
after an interrupted download. See deployment/ccd_download_manifest.json.

XZ archive: 135377532 bytes.
SHA-256: `7cefb8bce7adfcb16fc6b2b35cf366fa2c912b2e6cb25ca7b1bb32b2df1c477b`.

The original locally distributed gzip archive remains accepted by the installer:
206574452 bytes, SHA-256
`5d19fec8e5bf7bbb8b2a7607f2b0a1eacfa42e64ec91ffdc65f1a4d4ccbe65d4`.
Recompression does not change any internal CCD file. Individual original hashes
are in deployment/runtime_resources.json and checked during restoration.

Contents: components.cif, ccd.pickle, chemical_component_sets.pickle, manifest.json.
Do not substitute build_data with another CIF. Files came from the author's
runtime environment; historical download version and any local modifications
have not been independently reconstructed. This snapshot is not claimed to be
identical to the current wwPDB CCD. Preserve upstream provenance and terms.

If the repository is private, clone requires collaborator access and resource
download requires a GH_TOKEN or GITHUB_TOKEN environment variable with read
access. The downloader sends credentials only to the GitHub API and strips them
on redirects. Never save tokens in scripts or commit them. For a public repository
no token is required. A 404 may indicate missing access rather than missing data.

The legacy publish_ccd_release.py utility can additionally upload the original
gzip archive. The primary distribution used here is the multipart XZ archive.
Resource publication is independent of full GPU inference validation.
