"""Static inventory of the pinned, credited generator; no import or execution."""
import ast,hashlib,json,re
from pathlib import Path
root=Path('frontier-input/source/isr_source')
rows=[]
for p in sorted(root.rglob('*.py')):
    if p.stat().st_size>1000000:continue
    s=p.read_text(errors='replace')
    try:a=ast.parse(s)
    except SyntaxError:continue
    funcs=[]
    for n in ast.walk(a):
        if not isinstance(n,(ast.FunctionDef,ast.ClassDef)):continue
        name=n.name;body=ast.get_source_segment(s,n) or ''
        if re.search(r'div|carry|adder|lend|sqrt|phase|unadd',name,re.I):
            funcs.append(dict(name=name,line=n.lineno,end=n.end_lineno,lines=n.end_lineno-n.lineno+1))
    if funcs:
        row=dict(path=str(p.relative_to(root)),sha256=hashlib.sha256(p.read_bytes()).hexdigest(),functions=funcs)
        rows.append(row)
        print(json.dumps(row),flush=True)
Path('source-map.json').write_text(json.dumps(rows,indent=2))
print('files with arithmetic symbols:',len(rows))
