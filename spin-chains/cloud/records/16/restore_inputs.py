"""Restore the input archives included alongside this script in the reproduction package."""
from pathlib import Path
from zipfile import ZipFile
from shutil import copyfileobj
here=Path(__file__).resolve().parent
for source,dest in [('XXX_Far_Field_Evidence.zip',here),
                    ('Boundary_Quench_Evidence.zip',here/'old-cert')]:
    with ZipFile(here/'previous-files'/source) as archive:
        for info in archive.infolist():
            target=(dest/info.filename).resolve()
            if not target.is_relative_to(dest.resolve()):raise ValueError(info.filename)
            if info.is_dir() or target.exists():continue
            target.parent.mkdir(parents=True,exist_ok=True)
            with archive.open(info) as first,target.open('xb') as last:
                copyfileobj(first,last)
    print(source,'inputs available')
