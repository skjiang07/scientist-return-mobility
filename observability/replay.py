"""Recompute the eight aggregates for Supplementary Note 40 from protected intermediates.
Default inputs: the prepared baseline work folder, NOT a folder of raw downloads.
Output is a new folder of aggregates. No web access. Nothing is installed by this script.
"""
import os,sys,subprocess,argparse,csv,math
from pathlib import Path
here=Path(__file__).resolve().parent
base=here.parent
def num_equal(x,y):
    if x==y:return True
    try:return math.isclose(float(x),float(y),abs_tol=1.e-8,rel_tol=1.e-10)
    except ValueError:return False
def contents(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.reader(f))
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions are required')
    a=argparse.ArgumentParser()
    a.add_argument('--work',type=Path,required=True)
    a.add_argument('--out',type=Path,required=True)
    opts=a.parse_args()
    work=opts.work.resolve()
    for f in ['people/movers.pq','people/institutions.pq','people/institution_years.pq','people/confirmed_years.pq','compact/institution_region.pq']:
        if not (work/f).is_file():raise FileNotFoundError('Missing baseline intermediate '+f)
    target=opts.out.resolve()
    if target.is_relative_to(base) or target.is_relative_to(work):
        raise ValueError('Use a new folder outside the repository and prepared data.')
    os.umask(0o077)
    target.mkdir(parents=True,exist_ok=False)
    env={k:v for k,v in os.environ.items() if not k.startswith('RETURN_')}
    env.update(RETURN_WORK=str(work),RETURN_RESULTS=str(target),
            PYTHONPATH=os.pathsep.join([str(base/'analysis'),str(base),env.get('PYTHONPATH','')]),
            OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1')
    for name in ['analysis/clean_break.py','analysis/continuous.py','analysis/scale_bridge.py',
                 'checks/recount_clean_break.py','checks/crosscheck.py']:
        print('Running',name,flush=True)
        subprocess.run([sys.executable,'-B',str((base if name in ('analysis/clean_break.py','checks/recount_clean_break.py') else here)/name)],check=True,cwd=here,env=env)
    N=0
    files = [base/'results'/(name+'.csv') for name in
             ('affiliation_records','affiliations_before_return','clean_break','clean_break_counts','yearly_affiliations')]
    files += [here/'results'/(name+'.csv') for name in
              ('corroboration','corroboration_counts','scale_bridge')]
    for f in files:
        r=contents(f);z=contents(target/f.name)
        assert len(r)==len(z)
        for i,(u,v)in enumerate(zip(r,z)):
            assert len(u)==len(v)
            for k,(x,y)in enumerate(zip(u,v)):
                assert num_equal(x,y),(f.name,i,k,x,y)
                N+=1
    print('All eight aggregate tables agree.',N,'cells including headers and blanks.')
