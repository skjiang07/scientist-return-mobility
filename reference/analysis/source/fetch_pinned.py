from fetch import *
def inventory():
 versions={(r['Key'],r['VersionId']) for r in json.loads((d/'s3_versions.json').read_text())}
 files=[json.loads(f.read_text())for f in sorted(Path('cache/pins').glob('*.json'))]
 return [i for i,m in enumerate(files)if(m['key'],m['vid'])not in versions]
if __name__=='__main__':
 miss=inventory();print('missing',miss)
 sys.argv=['fetch.py']+[str(k) for k in range(1898)if k not in miss]
 main()
