"""Download public processed LC-MS datasets with content hashes and source URLs."""
import hashlib,json,urllib.request,time
from pathlib import Path

SOURCES={
 "ST001849_AN002993.txt":"https://www.metabolomicsworkbench.org/data/study_textformat_view.php?ANALYSIS_ID=AN002993&MODE=d&STUDY_ID=ST001849",
 "ST001637_AN002675.txt":"https://www.metabolomicsworkbench.org/data/study_textformat_view.php?ANALYSIS_ID=AN002675&MODE=d&STUDY_ID=ST001637",
 "ST001637_AN002676.txt":"https://www.metabolomicsworkbench.org/data/study_textformat_view.php?ANALYSIS_ID=AN002676&MODE=d&STUDY_ID=ST001637",
 "SpikePos.RData":"https://raw.githubusercontent.com/cran/BioMark/master/data/SpikePos.RData",
 "SpikeNeg.RData":"https://raw.githubusercontent.com/cran/BioMark/master/data/SpikeNeg.RData",
 "SpikedApple.Rd":"https://raw.githubusercontent.com/cran/BioMark/master/man/SpikedApple.Rd",
}

def main():
 root=Path('data/public');root.mkdir(parents=True,exist_ok=True)
 manifest=[]
 for name,url in SOURCES.items():
  target=root/name
  if not target.exists():
   b=urllib.request.urlopen(url,timeout=120).read();target.write_bytes(b)
  b=target.read_bytes()
  manifest.append(dict(file=name,url=url,bytes=len(b),sha256=hashlib.sha256(b).hexdigest()))
  print(name,len(b),flush=True)
 (root/'manifest.json').write_text(json.dumps(manifest,indent=2),encoding='utf-8')

if __name__=='__main__':main()
