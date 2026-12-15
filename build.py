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
byid={r['entrez_id']:r['symbol'] for r in csv.DictReader(open('genes.tsv'),delimiter='\t') if r['entrez_id']}
get('https://ftp.ncbi.nlm.nih.gov/gene/DATA/mim2gene_medgen','ncbi.tsv')
ng=set()
nd=set()
notes={}
somatic=set()
for l in open('ncbi.tsv'):
    n,g,t,src,c,comment=l.rstrip('\n').split('\t')[:6]
    if g not in byid: continue
    if t=='phenotype' and 'GeneMap' in src and comment.strip() not in ('-',''):
        notes[byid[g]+':'+n]=comment.strip()
        if 'somatic' in comment: somatic.add((byid[g],n))
    if t=='gene': ng.add((byid[g],n))
    if t=='phenotype' and 'GeneMap' in src and comment.strip() in ('-',''): nd.add((byid[g],n))
hg={(s,n) for s,nums in mim.items() for n in nums}
prior={(current(s),i[:6]) for s,v in json.loads(lines[0].split('=',1)[1]).items() for i in v}
base='https://github.com/obophenotype/human-phenotype-ontology/releases/latest/download/'
get(base+'phenotype.hpoa','annotations')
get(base+'genes_to_disease.txt','associations')
get(base+'hp.obo','terms')
terms={}
for block in Path('terms').read_text().split('[Term]'):
    code=re.search(r'^id: (HP:\d+)',block,re.M)
    name=re.search('^name: (.+)',block,re.M)
    if code and name: terms[code[1]]=name[1]
names={}
modes=collections.defaultdict(set)
version='latest'
for l in open('annotations'):
    if l.startswith('#version:'): version=l.split(':',1)[1].strip()
    f=l.rstrip('\n').split('\t')
    if not l.startswith('OMIM:') or f[2]=='NOT': continue
    n=f[0][5:]
    names[n]=f[1]
    if f[10]=='I' or f[3]=='HP:0001428':
        label=terms.get(f[3],f[3])
        if re.search(r'autosomal (recessive|dominant)|x-linked|somatic|mitochondrial inheritance|y-linked|digenic|oligogenic|multifactorial|polygenic|inheritance',label,re.I):
            modes[n].add(label)
pairs=set()
for l in open('associations'):
    g,s,t,n,*_=l.rstrip('\n').split('\t')
    if n.startswith('OMIM:') and t=='MENDELIAN':
        pairs.add((byid.get(g.split(':')[-1],current(s)),n[5:]))
if len(pairs)<5000 or len(modes)<5000 or len(nd)<4000: raise ValueError('Incomplete cross-reference data')
print('HPO',version,'prior',len(prior),'now',len(pairs),'added',len(pairs-prior),'removed',len(prior-pairs))
print('Modes',sorted({x for v in modes.values() for x in v}))
lines.append(line('recordNotes',notes))
data=collections.defaultdict(list)
for s,n in sorted(pairs|somatic): data[s].append(n)
lines[0]=line('conditions',data)
lines.append(line('conditionNames',{n:names[n] for s,n in pairs|somatic if n in names}))
lines.append(line('inheritance',{n:sorted(v) for n,v in modes.items()}))
lines.append(line('exceptions',[s+':'+n for s,n in sorted((pairs|somatic)-nd)]))
lines.append(line('geneExceptions',[s+':'+n for s,n in sorted(hg-ng)]))
summary=f'{source} · HGNC and NCBI downloaded {datetime.date.today()} · HPO {version}. NCBI matched {len(hg&ng):,} of {len(hg):,} HGNC gene links and {len(pairs&nd):,} of {len(pairs):,} HPO gene–condition pairs. {len(pairs-prior):,} pairs added and {len(prior-pairs):,} removed since the original snapshot. {len(somatic)} somatic susceptibility links from NCBI.'
print(summary)
lines.append(line('snapshot',summary))
Path('public/reference.js').write_text('\n'.join(lines))
