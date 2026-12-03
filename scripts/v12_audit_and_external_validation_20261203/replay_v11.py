from pathlib import Path
import sys
root=Path.cwd()
sys.path.insert(0,str(root/'reanalysis_20261110/.deps'))
out=root/'manuscript_update_20261203_v12/replay'
for path in sorted((root/'manuscript_update_20261203_complement/code').glob('0[123]*.py')):
    print(f'Replaying {path.name}',flush=True)
    code=path.read_text(encoding='utf-8')
    import re
    code=re.sub(r'^AN_OUT = .+$','AN_OUT = Path('+repr(str(out)).replace(chr(92),chr(92)*2)+')',code,flags=re.M) if False else re.sub(r'^AN_OUT = .+$',lambda _:f'AN_OUT = Path({str(out)!r})',code,flags=re.M)
    exec(compile(code,str(path),'exec'),{'__file__':str(path),'__name__':'__main__'})
