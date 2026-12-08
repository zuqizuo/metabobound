"""Resolve exact source InChIKeys using official UniChem 2.0.

Results are a stricter supplementary audit; the frozen name/mass panel is
retained separately so structure-link availability cannot silently select it.
"""
import concurrent.futures,json,time,urllib.request,hashlib,re
from pathlib import Path
import pandas as pd
from paths import ROOT

def get(key):
 cache=ROOT/'data/reference/unichem';cache.mkdir(exist_ok=True)
 file=cache/(key+'.json')
 if file.exists():return key,json.loads(file.read_text())
 req=urllib.request.Request('https://www.ebi.ac.uk/unichem/api/v1/compounds',
   data=json.dumps(dict(type='inchikey',compound=key)).encode(),headers={'Content-Type':'application/json'})
 try:
  result=json.loads(urllib.request.urlopen(req,timeout=30).read())
  file.write_text(json.dumps(result),encoding='utf-8');return key,result
 except Exception as exc:
  result=dict(error=str(exc),status='unverified_query_failure')
  file.write_text(json.dumps(result),encoding='utf-8')
  return key,result

def main():
 records=[]
 cross=pd.read_csv(ROOT/'data/reference/standard_crosswalk.csv')
 pa=pd.read_csv(ROOT/'data/author/metapone_pathways.csv').fillna('')
 hmdb_kegg={}
 for r in pa.itertuples(index=False,name=None):
  for hmdb in re.split('[;, ]+',str(r[2])):
   hmdb_kegg.setdefault(hmdb,set()).update(m for m in re.split('[;, ]+',str(r[3])) if re.fullmatch('C[0-9]{5}',m))
 keys=sorted({str(k).strip() for k in cross.source_inchikey if isinstance(k,str) and len(k.strip())==27})
 results=dict(concurrent.futures.ThreadPoolExecutor(max_workers=4).map(get,keys))
 for r in cross.itertuples():
  key=str(r.source_inchikey).strip();payload=results.get(key,{})
  sources=[s for compound in payload.get('compounds',[]) if compound.get('standardInchiKey')==key for s in compound.get('sources',[])]
  ids={s['compoundId'] for s in sources if 'kegg' in s.get('shortName','').lower()}
  hmdbids={s['compoundId'] for s in sources if s.get('shortName')=='hmdb'}
  indirect=set().union(*(hmdb_kegg.get(h,set()) for h in hmdbids)) if hmdbids else set()
  candidates=set(str(r.candidate_ids).split(';')) if isinstance(r.candidate_ids,str) else set()
  names=set(str(r.reference_name_ids).split(';')) if isinstance(r.reference_name_ids,str) else set()
  records.append(dict(assay=r.assay,name=r.name,inchikey=key,
    exact_structure_kegg=';'.join(sorted(ids)),structure_ids_in_candidates=';'.join(sorted(ids&candidates)),
    structure_hmdb=';'.join(sorted(hmdbids)),kegg_via_hmdb=';'.join(sorted(indirect)),
    indirect_ids_in_candidates=';'.join(sorted(indirect&candidates)),
    structure_ids_in_name_crosswalk=';'.join(sorted(ids&names)),query_error=payload.get('error',''),
    source_url='https://www.ebi.ac.uk/unichem/api/v1/compounds'))
 out=pd.DataFrame(records);out.to_csv(ROOT/'data/reference/structure_crosswalk.csv',index=False)
 print('Exact structure KEGG cross-references:',sum(out.exact_structure_kegg.str.len()>0),'/',len(out),flush=True)

if __name__=='__main__':main()
