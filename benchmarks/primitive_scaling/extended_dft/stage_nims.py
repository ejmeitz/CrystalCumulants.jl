"""Download original DFT training data only; retain source pages and hashes."""
from pathlib import Path
from html.parser import HTMLParser
from urllib.request import urlopen, Request
from urllib.parse import urljoin
import hashlib, json, sys, lzma, time

ROOT = Path(__file__).resolve().parent
class Links(HTMLParser):
    def __init__(self):
        super().__init__(); self.links=[]; self.href=None; self.label=''
    def handle_starttag(self, tag, attrs):
        if tag=='a': self.href=dict(attrs).get('href'); self.label=''
    def handle_data(self, data):
        if self.href: self.label+=data
    def handle_endtag(self, tag):
        if tag=='a' and self.href:
            self.links.append((self.label.strip(),self.href)); self.href=None

def get(url):
    for attempt in range(3):
        try:
            with urlopen(Request(url,headers={'User-Agent':'IFC-research-data/1.0'}),timeout=300) as f:
                return f.read()
        except Exception as exc:
            print(url,'attempt',attempt+1,type(exc).__name__,str(exc),flush=True)
            if attempt==2: raise
            time.sleep(5)

def main(names):
    specs=json.loads((ROOT/'sources.json').read_text())
    for name in names or specs:
        spec=specs[name]; raw=ROOT/name/'raw'; raw.mkdir(parents=True,exist_ok=True)
        page=f"https://mdr.nims.go.jp/datasets/{spec['nims_id']}?locale=en"
        hp=raw/'source.html'
        if not hp.exists(): hp.write_bytes(get(page))
        p=Links();p.feed(hp.read_text())
        fn='phonopy_training_dataset.yaml.xz'
        matches=[urljoin(page,h) for label,h in p.links if label==fn]
        if len(set(matches))!=1: raise ValueError((name,'Ambiguous training link',matches))
        url=matches[0]; dest=raw/fn
        if not dest.exists(): dest.write_bytes(get(url))
        data=lzma.decompress(dest.read_bytes())
        (raw/fn.removesuffix('.xz')).write_bytes(data)
        report=dict(spec,case=name,landing_page=page,download_url=url,
                    data_origin='Original VASP/PBEsol DFT training data, not MLP evaluation',
                    source_author='Atsushi Togo / NIMS',license='CC BY 4.0',
                    compressed_bytes=dest.stat().st_size,
                    sha256=hashlib.sha256(dest.read_bytes()).hexdigest())
        (raw/'provenance.json').write_text(json.dumps(report,indent=2)+'\n')
        print(name,len(data),'uncompressed bytes',flush=True)

if __name__=='__main__':main(sys.argv[1:])
