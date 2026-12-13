"""Run the forward experiment. Each subprocess emits aggregate measurements only."""
import argparse, csv, hashlib, io, os, subprocess, time
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, as_completed

ROOT=Path(__file__).resolve().parents[1]
# code, map, rule, adults per source, sex-specific map, max cross probability, populations
CELLS=[
 ('flow','human','rare',8192,0,.05,72),
 ('joint','human','common',4096,0,0,80),
 ('neutral','human','neutral',8192,0,.0223,36),
 ('sex','human','rare',8192,1,.05,28),
 ('entry','human','entry',8192,0,.05,40),
 ('pulse','human','pulse',4096,0,0,32),
 ('toy','toy','common',4096,0,0,96),
 ('coarse','coarse','rare',8192,0,.05,24),
 ('fine','fine','rare',4096,0,.05,24),
 ('jointsex','human','common',4096,1,0,32),
 ('slower','human','rare',8192,0,.02,28),
 ('back','human','back',8192,0,.05,40),
 ('bridge','human','bridge',8192,0,.05,48),
 ('toyflow','toy','rare',8192,0,.05,48)]
def job(exe,folder,i,r):
    label,grid,rule,n,sex,q,_=CELLS[i]
    seed=980203+(0 if rule=="bridge" else 10000*i)+r
    target=folder/f'{label}-{r:03}.tsv'
    if target.is_file(): return
    m='toy' if grid=='toy' else ROOT/'map'/f'{grid}.tsv'
    result=subprocess.check_output([exe,m,rule,str(n),str(seed),str(sex),str(q)],text=True)
    rows=list(csv.DictReader(io.StringIO(result),delimiter='\t'))
    assert len(rows)==21 and all(None not in x and None not in x.values() for x in rows)
    tmp=target.with_suffix('.part')
    tmp.write_text(result)
    tmp.replace(target)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--scratch',type=Path,required=True)
    p.add_argument('--workers',type=int,default=4)
    p.add_argument('--cells',nargs='+',choices=[c[0] for c in CELLS])
    p.add_argument('--limit',type=int)
    a=p.parse_args()
    a.scratch.mkdir(parents=True,exist_ok=True)
    # Prevent silent cache reuse after a change of grid, seeding or simulator.
    digest=hashlib.sha256()
    for f in [Path(__file__),ROOT/'src/forward.cpp',*sorted((ROOT/'map').glob('*.tsv'))]:
        digest.update(f.read_bytes())
    marker=a.scratch/'inputs.sha256'
    if marker.exists():
        if marker.read_text().strip()!=digest.hexdigest():
            p.error("Inputs changed. Please supply a fresh scratch directory.")
    elif any(a.scratch.glob('*.tsv')):
        p.error("Unrecognized cached files. Please supply a fresh scratch directory.")
    else:
        marker.write_text(digest.hexdigest()+'\n')
    exe=(a.scratch/'forward').resolve()
    subprocess.run([os.environ.get('CXX','c++'),'-std=c++17','-O3','-ffp-contract=fast',ROOT/'src/forward.cpp','-o',exe],check=True)
    schedule=[(j,r) for r in range(max(c[-1] for c in CELLS)) for j,c in enumerate(CELLS)
              if r<c[-1] and (not a.cells or c[0] in a.cells) and (not a.limit or r<a.limit)]
    t=time.time()
    with ThreadPoolExecutor(a.workers) as pool:
        fs=[pool.submit(job,exe,a.scratch,j,r) for j,r in schedule]
        for i,f in enumerate(as_completed(fs),start=1):
            f.result()
            if i%10==0 or i==len(fs):print(f'{i}/{len(fs)} in {time.time()-t:.0f} seconds',flush=True)
