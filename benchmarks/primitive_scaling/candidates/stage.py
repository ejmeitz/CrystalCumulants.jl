"""Download verified candidate inputs; never launch fitting or benchmarks."""
from pathlib import Path
import argparse,hashlib,json,urllib.request
ROOT=Path(__file__).resolve().parent

def verify(path,item):
    data=path.read_bytes()
    if 'bytes' in item and len(data)!=item['bytes']:
        raise ValueError(f'Unexpected file size: {path}')
    if 'git_blob_sha1' in item:
        digest=hashlib.sha1(f'blob {len(data)}\0'.encode()+data).hexdigest()
        if digest!=item['git_blob_sha1']:
            raise ValueError(f'Git blob checksum mismatch: {path}')
    if 'md5' in item and hashlib.md5(data).hexdigest()!=item['md5']:
        raise ValueError(f'Publisher checksum mismatch: {path}')
    return dict(bytes=len(data),sha256=hashlib.sha256(data).hexdigest())

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--case',action='append',help='Only stage these cases; default all')
    args=parser.parse_args()
    entries=json.loads((ROOT/'sources.json').read_text())['files']
    if args.case:
        unknown=set(args.case)-{x['case'] for x in entries}
        if unknown: parser.error(f'Unknown cases: {unknown}')
        entries=[x for x in entries if x['case'] in args.case]
    results=[]
    for item in entries:
        raw=ROOT/item['case']/'raw'
        for folder in ('raw','prepared','fit','conversion'):
            (raw.parent/folder).mkdir(parents=True,exist_ok=True)
        dest=raw/item['name']
        if not dest.exists():
            print('Downloading',item['case'],item['name'],flush=True)
            request=urllib.request.Request(item['url'],headers={'User-Agent':'IFC-benchmark-staging/1.0'})
            with urllib.request.urlopen(request,timeout=180) as response:
                data=response.read()
            temporary=dest.with_suffix(dest.suffix+'.part')
            temporary.write_bytes(data)
            verify(temporary,item)
            temporary.replace(dest)
        evidence=dict(item,**verify(dest,item))
        results.append(evidence)
        (raw.parent/'download_manifest.json').write_text(json.dumps([r for r in results if r['case']==item['case']],indent=2)+'\n')
        print('Verified',item['case'],item['name'],evidence['bytes'],flush=True)
    print('Staging complete; no fitting or benchmark launched.',flush=True)

if __name__=='__main__': main()
