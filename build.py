import csv, json, re, gzip, subprocess, datetime, collections
from pathlib import Path
def get(url, name):
    subprocess.run(['curl','--fail','-LsS','--retry','2','--max-time','90',url,'-o',name],check=True)
get('https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt','genes.tsv')
mim={}
aliases=collections.defaultdict(set)
symbols=set()
for row in csv.DictReader(open('genes.tsv'),delimiter='\t'):
    s=row['symbol']
    symbols.add(s)
    if row['omim_id']: mim[s]=re.findall(r'\d{6}',row['omim_id'])
    for old in row['prev_symbol'].split('|'):
        if old: aliases[old].add(s)
if len(mim)<10000: raise ValueError('Incomplete HGNC download')
def current(s):
    return next(iter(aliases[s])) if s not in symbols and len(aliases[s])==1 else s
lines=Path('reference.js').read_text().splitlines()
def line(key,obj):
    return 'const '+key+'='+json.dumps(obj,separators=(',',':'))
source='AutoPVS1 RefSeq snapshot, release unspecified'
try:
    new=[]
    for build in ['38','19']:
        get(f'https://hgdownload.soe.ucsc.edu/goldenPath/hg{build}/database/ncbiRefSeq.txt.gz','ref.gz')
        spans=collections.defaultdict(list)
        for l in gzip.open('ref.gz','rt'):
            f=l.split('\t')
            if re.fullmatch(r'chr([1-9]|1\d|2[0-2]|X|Y)',f[2]) and re.fullmatch(r'[\w.-]+',f[12]):
                spans[f[2][3:],current(f[12])].append((int(f[4])+1,int(f[5])))
        if len(spans)<27000: raise ValueError('Incomplete RefSeq')
        rows=[]
        for (c,s),v in spans.items():
            end=0
            for a,z in sorted(v):
                if a>end: rows.append([s,c,a,z])
                end=rows[-1][3]=max(z,end)
        new.append(line('hg'+build,sorted(rows,key=lambda x:(x[1].zfill(2),x[2]))))
    lines[1:]=new
    source='UCSC NCBI RefSeq'
except Exception as e:
    print('Using bundled coordinates',e)
lines.append(line('omim',mim))
lines.append(line('snapshot',f'{source} · HGNC downloaded {datetime.date.today()} · HPO annotations 2 September 2026. Matched by symbol.'))
Path('public/reference.js').write_text('\n'.join(lines))
with open('public/reference.js','a') as out:
    out.write('\n'+line('conditionNames',json.loads(Path('conditions.json').read_text())))
