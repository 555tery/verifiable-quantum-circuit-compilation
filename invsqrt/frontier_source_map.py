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

# Selected exact source spans for the next structural review. Keep in
# transient CI logs/artifacts only; do not copy source into our git tree.
targets={'st_div1','st_divL','div2_input','_fc2_parity_carry','_lend_wires',
         '_install_afflend','_r62_unadd','div2_any','div2_true','div_trace'}
selected=[]
for row in rows:
    p=root/row['path']
    if not any(x in p.name for x in ('invsqrt_fc_g8.py','invsqrt_fc2_patch_h1c.py','r54_inv_tail_dc.py')):continue
    s=p.read_text(errors='replace').splitlines()
    for f in row['functions']:
        if f['name'] not in targets:continue
        record=dict(path=row['path'],sha256=row['sha256'],name=f['name'],
                    start=f['line'],end=f['end'],source='\n'.join(s[f['line']-1:f['end']]))
        selected.append(record)
        print(json.dumps(record),flush=True)
Path('source-map.json').write_text(json.dumps(dict(inventory=rows,selected=selected),indent=2))
print('targeted source functions:',len(selected))

# Active handoff chain and configuration inventory. Exact hashes and
# concrete build invocations, not a guess from similarly named modules.
chain=[]
for p in sorted(root.rglob('*.py')):
    rel=str(p.relative_to(root))
    if not ('/package/build/' in rel and ('/769_' in rel or '/764_' in rel or '/772_' in rel)):continue
    s=p.read_text(errors='replace')
    if len(s)>75000:continue
    row=dict(path=rel,sha256=hashlib.sha256(p.read_bytes()).hexdigest(),source=s)
    chain.append(row)
    print(json.dumps(row),flush=True)
configs=[]
for p in sorted(root.rglob('*.json')):
    rel=str(p.relative_to(root))
    if '/cfg/' not in rel or p.stat().st_size>100000:continue
    try:v=json.loads(p.read_text())
    except Exception:continue
    if not isinstance(v,dict):continue
    scalars={k:x for k,x in v.items() if isinstance(x,(int,float,str,bool,type(None)))}
    shapes={k:len(x) for k,x in v.items() if isinstance(x,(list,dict))}
    row=dict(path=rel,sha256=hashlib.sha256(p.read_bytes()).hexdigest(),scalars=scalars,shapes=shapes)
    configs.append(row)
    print(json.dumps(row),flush=True)
Path('source-map.json').write_text(json.dumps(dict(inventory=rows,selected=selected,active_chain=chain,configs=configs),indent=2))
print('active chain files:',len(chain),'config files:',len(configs))
