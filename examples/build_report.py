"""Make a shareable, offline report for an output directory from ccss.pilot."""
import csv,json,sys
from pathlib import Path
root=Path(__file__).resolve().parents[1]
source=Path(sys.argv[1]) if len(sys.argv)>1 else root/'results'
with open(source/'summary.csv',encoding='utf8',newline='') as f:
    data=[{k:v if k in ('case','solver') else float(v) for k,v in d.items()} for d in csv.DictReader(f)]
config=json.loads((source/'manifest.json').read_text())
assert len(data)==24 and set(r['case'] for r in data)=={'aligned','balanced'}
template=(root/'examples'/'report_template.html').read_text(encoding='utf8')
for alias,content in [('DATASET',data),('MANIFEST',config)]:
    template=template.replace('@@'+alias+'@@',json.dumps(content,allow_nan=False).replace('<',r'\u003c'))
(source/'CCSS_Phase_Study.html').write_text(template,encoding='utf8')
