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

# Independent, on-demand index for Gene Alias Explorer.
def split_names(value):
    return [v for v in value.split('|') if v and v!='-']
catalog={}
for r in csv.DictReader(open('genes.tsv'),delimiter='\t'):
    sym=r['symbol']
    catalog[sym]=[r['entrez_id'],r['hgnc_id'],r['locus_group'],split_names(r['prev_symbol']),split_names(r['alias_symbol'])]
get('https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Mammalia/Homo_sapiens.gene_info.gz','human.gz')
with gzip.open('human.gz','rt') as stream:
    for l in stream:
        f=l.rstrip('\n').split('\t')
        if f[0]!='9606': continue
        gid,sym=f[1:3]
        primary=byid.get(gid,sym)
        if primary in catalog and catalog[primary][0] not in ('',gid): continue
        entry=catalog.setdefault(primary,[gid,'',f[9],[],[]])
        entry[0]=gid
        entry[4]=sorted(set(entry[4]+split_names(f[4])+[sym])-{primary,*entry[3]})
history={}
try:
    get('https://ftp.ncbi.nlm.nih.gov/gene/DATA/gene_history.gz','history.gz')
    with gzip.open('history.gz','rt') as stream:
        for l in stream:
            if l.startswith('9606\t'):
                _,new,old,symbol,_=l.rstrip('\n').split('\t')[:5]
                history[old]=[new,symbol]
except Exception as error:
    print('History unavailable',error)
    history={}
print('Alias index',len(catalog),'genes,',len(history),'historical IDs')
Path('public/aliases.js').write_text(line('geneCatalog',catalog)+'\n'+line('idHistory',history)+'\n'+line('aliasDate',str(datetime.date.today())))

# Positive phenotype annotations only. Preserve direct links and ancestry separately.
parents={}
synonyms={}
for block in Path('terms').read_text().split('[Term]'):
    code=re.search(r'^id: (HP:\d+)',block,re.M)
    if not code or 'is_obsolete: true' in block: continue
    parents[code[1]]=re.findall(r'^is_a: (HP:\d+)',block,re.M)
    synonyms[code[1]]=re.findall(r'^synonym: "([^"]+)" EXACT',block,re.M)
clinical=collections.defaultdict(set)
for l in open('annotations'):
    f=l.rstrip('\n').split('\t')
    if l.startswith('OMIM:') and f[10]=='P' and not f[2].strip() and f[3] in parents:
        clinical[f[0][5:]].add(f[3])
used=set()
todo=[x for v in clinical.values() for x in v]
while todo:
    term=todo.pop()
    if term in used: continue
    used.add(term)
    todo.extend(parents.get(term,[]))
features={k:[terms[k],parents.get(k,[]),synonyms.get(k,[])] for k in sorted(used) if k in terms}
if 'HP:0001263' not in features or len(clinical)<5000: raise ValueError('Missing phenotype data')
print('CMA phenotype index',version,len(features),len(clinical))
Path('public/clinical.json').write_text(json.dumps([features,{k:sorted(v) for k,v in clinical.items()},version],separators=(',',':')))

regions={}
for build in ('37','38'):
    get(f'https://ftp.clinicalgenome.org/ClinGen_region_curation_list_GRCh{build}.tsv','regions.tsv')
    rows=Path('regions.tsv').read_text(encoding='utf-8-sig',errors='replace').splitlines()
    header=next(i for i,l in enumerate(rows) if 'haploinsufficiency score' in l.lower() and 'triplosensitivity score' in l.lower())
    cols=[x.strip().lower() for x in rows[header].split('\t')]
    print('ClinGen',build,cols[:5])
    curated=[]
    for l in rows[header+1:]:
        f=l.split('\t')
        if len(f)<len(cols)-3:continue
        record=dict(zip(cols,f))
        loc=record.get('genomic location',f[2]).replace(',','').strip()
        m=re.fullmatch(r'(?:chr)?([0-9XY]+):(\d+)-(\d+)',loc,re.I)
        if not m:continue
        curated.append([f[0],f[1],m[1].upper(),int(m[2]),int(m[3]),record['haploinsufficiency score'],record['triplosensitivity score'],record.get('date last evaluated','')])
    print('Mapped ClinGen regions',len(curated))
    if len(curated)<100:raise ValueError('Incomplete ClinGen region coordinates')
    regions[build]=curated
with open('public/reference.js','a') as stream:
    stream.write('\n'+line('dosageRegions',regions)+'\n'+line('dosageDate',str(datetime.date.today())))
