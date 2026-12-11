"""Static audit only. Never execute, import, extract to filesystem or commit upstream code."""
import io, json, hashlib, tarfile, zipfile, urllib.request, ast
from pathlib import Path
SLUG='dziyanavalenta/q2026-v155-isr-generator'
EXPECTED='5d34399e677402091cd18505637c88711dcce9a64ad66e594f1dd1e8651ef405'
MAX_BYTES=32*1024*1024
def sha(data):return hashlib.sha256(data).hexdigest()
report={'dataset':SLUG,'expected_sha256':EXPECTED,'attempts':[],'files':[]}
def get(url):
    try:
        req=urllib.request.Request(url,headers={'User-Agent':'public-source-audit/1.0'})
        with urllib.request.urlopen(req,timeout=25) as f:
            data=f.read(MAX_BYTES+1)
            if len(data)>MAX_BYTES:raise ValueError('download exceeds cap')
        report['attempts'].append({'url':url,'bytes':len(data),'sha256':sha(data)})
        if sha(data)==EXPECTED:return data
        if zipfile.is_zipfile(io.BytesIO(data)):
            with zipfile.ZipFile(io.BytesIO(data)) as z:
                for m in z.infolist():
                    if m.filename.rsplit('/',1)[-1]=='isr_source_targz.bin' and m.file_size==2130989:
                        b=z.read(m)
                        if sha(b)==EXPECTED:return b
        return None
    except Exception as e:
        report['attempts'].append({'url':url,'error':str(e)[:250]})
        return None
def inspect(data):
    with tarfile.open(fileobj=io.BytesIO(data),mode='r:gz') as t:
        for i,m in enumerate(t):
            if i>=10000:raise ValueError('member count cap')
            if not m.isfile():continue
            row={'path':m.name,'size':m.size}
            if m.size<=300000 and m.name.endswith(('.py','.md','.txt','.json')):
                b=t.extractfile(m).read();row['sha256']=sha(b)
                s=b.decode('utf-8','replace')
                if m.name.endswith('.py'):
                    try:
                        a=ast.parse(s)
                        row['functions']=[n.name for n in ast.walk(a) if isinstance(n,(ast.FunctionDef,ast.ClassDef))][:100]
                    except SyntaxError:pass
                if m.name.endswith(('README.md','NOTICE','LICENSE','build.py')) or '772_isr_769_dial_w8' in m.name:
                    row['excerpt']=s[:6000]
            report['files'].append(row)
    report['status']='PINNED_SOURCE_STATIC_AUDIT_OK'
try:
    for host in ('https://www.kaggle.com','https://api.kaggle.com'):
        for suffix in ('','/isr_source_targz.bin'):
            data=get(host+'/api/v1/datasets/download/'+SLUG+suffix if 'www.' in host else host+'/v1/datasets/download/'+SLUG+suffix)
            if data is not None:break
        else:continue
        break
    if data is None:report['status']='PUBLIC_DOWNLOAD_UNAVAILABLE_OR_HASH_MISMATCH'
    else:inspect(data)
except Exception as e:report['status']='AUDIT_ERROR';report['error']=str(e)[:300]
finally:
    Path('frontier-audit.json').write_text(json.dumps(report,indent=2))
    print(json.dumps({k:v for k,v in report.items() if k!='files'}),flush=True)
    for f in report['files']:
        if 'excerpt' in f:print(json.dumps(f),flush=True)
    print('Inventory count:',len(report['files']))
