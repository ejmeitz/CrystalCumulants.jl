"""Verify published checksums and extract only requested materials, safely."""
from pathlib import Path
import hashlib, json, tarfile, shutil
ROOT=Path(__file__).resolve().parent
CASES={'252':'BeTe','2741':'CaF2','21855':'Cu3VSe4','8016':'CuAlSe2','989539':'Rb2AlTlH6','3536':'MgAl2O4'}
CHECKSUMS={'dataset.tgz':'ba9b8558535a271309b0d81c719579da','ifc34_dataset_suppl.tgz':'45b04804a4cee271d7b83f8f672903a1'}
def main():
    report={}
    for filename,expected in CHECKSUMS.items():
        source=ROOT/'zenodo/raw'/filename
        if not source.exists(): continue
        with source.open('rb') as f: actual=hashlib.file_digest(f,'md5').hexdigest()
        assert actual==expected,(filename,'Incomplete or changed archive',actual)
        print(filename,'checksum verified',flush=True)
        entries=[]
        with tarfile.open(source) as tar:
            members=tar.getmembers()
            (source.parent/(filename+'.members.txt')).write_text('\n'.join(m.name for m in members)+'\n')
            for member in members:
                if not member.isfile():continue
                parts=Path(member.name).parts
                ids=[s for s in parts if s in CASES]
                if len(ids)!=1:continue
                name=CASES[ids[0]]
                # Copy regular-file payloads only; never honor archive paths or links.
                dest=ROOT/name/'zenodo_raw'/Path(member.name).name
                dest.parent.mkdir(parents=True,exist_ok=True)
                assert not dest.exists() or dest.stat().st_size==member.size
                with tar.extractfile(member) as src,dest.open('wb') as out:shutil.copyfileobj(src,out)
                entries.append(dict(case=name,archive_path=member.name,bytes=member.size,
                    sha256=hashlib.sha256(dest.read_bytes()).hexdigest()))
        report[filename]=dict(md5=actual,source='https://zenodo.org/records/17247230',files=entries)
        print(json.dumps(entries,indent=2),flush=True)
    (ROOT/'zenodo/extraction.json').write_text(json.dumps(report,indent=2)+'\n')
if __name__=='__main__':main()
