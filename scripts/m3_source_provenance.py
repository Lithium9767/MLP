"""Record the source identity for Git and exported M3 runs."""
from hashlib import file_digest
from pathlib import Path
import re
import subprocess


def source_provenance(source_root, script):
    source_root = Path(source_root).resolve()
    commit_file = source_root.parent / 'source_commit.txt'
    if (source_root / '.git').exists():
        commit = subprocess.check_output(
            ['git', 'rev-parse', 'HEAD'], cwd=source_root, text=True,
        ).strip()
        kind = 'git_head'
    else:
        commit = commit_file.read_text(encoding='utf-8-sig').strip()
        kind = 'archive_base_commit'
    if re.fullmatch(r'[0-9a-f]{40}', commit) is None:
        raise ValueError(f'Invalid M3 source commit: {commit!r}')
    scripts = (Path(script), Path(__file__))
    hashes = {}
    for path in scripts:
        with path.open('rb') as stream:
            hashes[path.name] = file_digest(stream, 'sha256').hexdigest()
    return {'code_commit': commit, 'code_commit_source': kind, 'receipt_script_sha256': hashes}
