"""Rebuild the public research inputs with the Python standard library."""
import argparse
import hashlib
import io
import json
from pathlib import Path, PurePosixPath
import zipfile

ROOT = Path(__file__).resolve().parent
DEFAULT = ROOT.parent / 'local' / '资料库原件'
LOCAL = ('16', '22', '28', '32', '36', '38', '40')


def digest(b):
    return hashlib.sha256(b).hexdigest()


def safe(name):
    p = PurePosixPath(name)
    if not p.parts or p.is_absolute() or '..' in p.parts or '\\' in name or ':' in name:
        raise ValueError(name)
    return p


def build(tree):
    stream = io.BytesIO()
    with zipfile.ZipFile(stream, 'w', compression=zipfile.ZIP_STORED) as bundle:
        for name, entry in sorted(tree.items()):
            safe(name)
            if isinstance(entry, dict):
                data = build(entry)
            else:
                source, checksum = entry
                path = (ROOT / safe(source)).resolve()
                path.relative_to(ROOT)
                data = path.read_bytes()
                if digest(data) != checksum:
                    raise ValueError('Hash mismatch: ' + source)
            member = zipfile.ZipInfo(name, date_time=(1980, 1, 1, 0, 0, 0))
            member.create_system = 3
            member.external_attr = 0o100644 << 16
            bundle.writestr(member, data)
    return stream.getvalue()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('ids', nargs='*', help='Archive numbers such as 08 10 22')
    parser.add_argument('--all', action='store_true', help='Rebuild all available packs')
    parser.add_argument('--output', type=Path, default=DEFAULT, help='Output directory')
    parser.add_argument('--check', action='store_true', help='Verify only, no output files')
    args = parser.parse_args()
    choices = {p.stem: p for p in (ROOT / 'manifests').glob('*.json')}
    ids = sorted(choices) if args.all else args.ids or LOCAL
    for key in ids:
        key = key.zfill(2)
        if key not in choices:
            parser.error('Available archive numbers: ' + ', '.join(sorted(choices)))
        doc = json.loads(choices[key].read_text(encoding='utf-8'))
        name = safe(doc['name'])
        if len(name.parts) != 1 or name.suffix != '.zip':
            raise ValueError(name)
        data = build(doc['files'])
        if digest(data) != doc['public_sha256']:
            raise ValueError('Archive mismatch: ' + str(name))
        if not args.check:
            args.output.mkdir(parents=True, exist_ok=True)
            target = args.output / name
            if target.exists():
                if digest(target.read_bytes()) != digest(data):
                    raise FileExistsError(f'{target} already exists with different contents')
            else:
                with target.open('xb') as f:
                    f.write(data)
        print(key, name, digest(data))


if __name__ == '__main__':
    main()

