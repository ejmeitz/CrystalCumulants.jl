"""Summarize saved Linux process high-water marks without rerunning kernels."""
from pathlib import Path
import json,tomllib
ROOT=Path(__file__).resolve().parent
def build_report(documents):
    rows=[]
    for name,d in documents:
        records=d['records']
        if not records:continue
        peak=max(r['process_memory_bytes']['VmHWM'] for r in records)
        rows.append(dict(case=name,n_primitive=d['primitive_atoms'],status=d['status'],
            saved_repetitions=len(records),peak_process_rss_bytes=peak,peak_process_rss_GiB=peak/2**30,
            maximum_saved_current_rss_bytes=max(r['process_memory_bytes']['VmRSS'] for r in records),
            allocation_traffic_bytes={k:[r['allocated_bytes'] for r in records if r['kernel']==k] for k in ['F1','F2']}))
    rows.sort(key=lambda r:(r['n_primitive'],r['case']))
    largest=max(rows,key=lambda r:r['peak_process_rss_bytes']) if rows else None
    return dict(metric='Linux VmHWM: peak process resident set, recorded in bytes after timed calls',
        interpretation='Whole-process high-water mark including loading, compilation, any reference checks, warmup and both kernels. Not a separate peak for F1 or F2. Not virtual address-space size.',
        allocations_note='Julia allocated_bytes is cumulative allocation traffic during each timed call, not peak resident or live memory.',
        partial_note='An unfinished material may reach a higher peak later. Maximum is taken across saved observations.',
        largest_observed=largest,rows=rows)
def main():
    documents=[]
    for p in sorted((ROOT.parent/'candidates/publication/data').glob('*.toml')):
        documents.append((p.stem,tomllib.loads(p.read_text())))
    for p in sorted((ROOT/'runs/benchmark').glob('*/results.toml')):
        documents.append((p.parent.name,tomllib.loads(p.read_text())))
    report=build_report(documents)
    (ROOT/'memory_progress.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(dict(largest_observed=report['largest_observed'],
        rows=[{k:r[k] for k in ['case','status','peak_process_rss_GiB']} for r in report['rows']]),indent=2))
if __name__=='__main__':main()
