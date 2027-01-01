"""In an isolated copy instrument two sources of exploratory intervals.
Save three deletion SEs, and tail counts for the late-address sensitivity.
Do not alter the estimators, draws, or returned intervals. No person records exported.
"""
from pathlib import Path
def patch(root):
    f=root/'stress20.py';s=f.read_text()
    s=s.replace("return dict(hn=v['N']", "return dict(hse22=v['se22'],hn=v['N']").replace("row=dict(sample=name", "row=dict(cse22=a['se22'],tse22=b['se22'],sample=name")
    assert s.count('se22=')==3
    f.write_text(s)
    f=root/'repo/analysis/late_papers.py';s=f.read_text()
    s=s.replace('    return statistic(**{name: v.sum()', '''    fin=drawn[np.isfinite(drawn)]
    return statistic(**{name: v.sum()''').replace('*np.nanquantile(drawn, [0.025, 0.975])','''*np.nanquantile(drawn, [0.025, 0.975]), k, len(fin), int((fin<=0).sum()), int((fin>=0).sum()), *np.nanquantile(drawn,[.005,.995,.0005,.9995])''')
    s=s.replace('("value", "lo", "hi")','("value", "lo", "hi","clusters","valid","nonpositive","nonnegative","lo99","hi99","lo999","hi999")').replace('% (id, *found, len(d))','% (id, *found[:3], len(d))').replace('save("late_papers.csv")','save("late22.csv")')
    assert 'fin=drawn' in s and 'found[:3]' in s
    (f.parent/'late22.py').write_text(s)
if __name__=='__main__':patch(Path.cwd())
