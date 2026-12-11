"""Pinned public research inputs. Do not execute downloads in this script."""
import argparse,hashlib,io,json,tarfile,zipfile,urllib.request
from pathlib import Path,PurePosixPath
V155='5d34399e677402091cd18505637c88711dcce9a64ad66e594f1dd1e8651ef405'
OZ='19ac00a3612d1d20489b842bd9b4796d2a7f8e174d67fe924612db7b58aca7e1'
SLUG='dziyanavalenta/q2026-v155-isr-generator'
CAP=260*1024*1024
def sha(x):return hashlib.sha256(x).hexdigest()
def download(url):
    with urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'public-source-audit/1.0'}),timeout=120) as r:
        data=r.read(CAP+1)
    if len(data)>CAP:raise ValueError('download cap')
    return data
def find(data,expected,depth=0):
    if sha(data)==expected:return data
    if depth>=2 or not zipfile.is_zipfile(io.BytesIO(data)):return None
    with zipfile.ZipFile(io.BytesIO(data)) as z:
        for m in z.infolist():
            if m.file_size>CAP or m.is_dir():continue
            base=m.filename.rsplit('/',1)[-1].lower()
            if base.endswith(('.kmb','.zip','.bin')):
                # Do not unpack other task binaries.
                if base.endswith('.kmb') and 'invsqrt' not in base:continue
                got=find(z.read(m),expected,depth+1)
                if got is not None:return got
def unpack(data,dest):
    dest.mkdir(parents=True,exist_ok=False);names=set();total=0
    with tarfile.open(fileobj=io.BytesIO(data),mode='r:gz') as t:
        for m in t:
            p=PurePosixPath(m.name)
            if p.is_absolute() or '..' in p.parts or m.name in names:raise ValueError('unsafe path')
            names.add(m.name);target=dest.joinpath(*p.parts)
            if m.isdir():target.mkdir(parents=True,exist_ok=True)
            elif m.isfile():
                total+=m.size
                if total>128*1024*1024:raise ValueError('unpacked cap')
                target.parent.mkdir(parents=True,exist_ok=True)
                with target.open('xb') as f:f.write(t.extractfile(m).read())
            else:raise ValueError('unsupported member')
def main():
    p=argparse.ArgumentParser();p.add_argument('lane',choices=['v155','ozertuu']);a=p.parse_args()
    out=Path('frontier-input');out.mkdir(exist_ok=True)
    if a.lane=='v155':
        urls=['https://www.kaggle.com/api/v1/datasets/download/'+SLUG+s for s in ('','/isr_source_targz.bin')]+['https://api.kaggle.com/v1/datasets/download/'+SLUG]
        expected=V155
    else:
        notebooks=['google-quantum-ai-vqcc-33-63202-sota-apex','vqcc-super-sota-verified-portfolio-28-241']
        urls=['https://www.kaggle.com/api/v1/kernels/output/ozertuu/'+s+t for s in notebooks for t in ('?file_name=invsqrt.kmb','')]
        expected=OZ
    receipt={'lane':a.lane,'expected_sha256':expected,'attempts':[]}
    data=None
    for url in urls:
        try:
            blob=download(url);data=find(blob,expected)
            receipt['attempts'].append({'url':url,'bytes':len(blob),'sha256':sha(blob),'pinned_member_found':data is not None})
            if data is not None:break
        except Exception as e:receipt['attempts'].append({'url':url,'error':str(e)[:250]})
    receipt['status']='PINNED_INPUT_FOUND' if data is not None else 'PINNED_INPUT_UNAVAILABLE'
    (out/'acquisition.json').write_text(json.dumps(receipt,indent=2));print(json.dumps(receipt),flush=True)
    if data is None:raise SystemExit('Pinned public input unavailable; no substitution')
    if a.lane=='v155':
        assert len(data)==2130989
        unpack(data,out/'source')
    else:(out/'invsqrt.kmb').write_bytes(data)
if __name__=='__main__':main()
