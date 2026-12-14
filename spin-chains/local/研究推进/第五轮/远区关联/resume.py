from pathlib import Path
import forward
forward.D=Path(__file__).resolve().parent/'resume'
forward.D.mkdir(exist_ok=True)
forward.run(521,16,2,1,600)

for src in (Path(__file__).resolve().parent/'初次运行').glob('*.csv'):
    assert (forward.D/src.name).read_bytes().startswith(src.read_bytes())
