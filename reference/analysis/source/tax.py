from pathlib import Path
import numpy as np,pandas as pd,os
base=Path(os.environ['DATA12'])/'openalex_snapshot_2026-10-14'/'parquet'
q=pd.concat([pd.read_parquet(f,columns=['id','display_name','subfield','field','domain']) for f in sorted((base/'topics').rglob('[!._]*.parquet'))],ignore_index=True)
q['topic']=q.id.str.split('/T').str[-1].astype(int)
for label in ['subfield','field','domain']:
 q[label+'_name']=q[label].str['display_name'];q[label]=q[label].str['id'].str.split('/').str[-1].astype(int)
print(q.shape,q.topic.is_unique,q.topic.min(),q.topic.max(),q.subfield.nunique(),q.field.nunique(),q.domain.nunique())
print(q[['field','domain']].drop_duplicates().shape)
q.sort_values('topic').drop(columns='id').to_csv('m12/downloads/taxonomy.csv',index=False)
