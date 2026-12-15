"""Build the normalized, portable SQLite edition from the public atlas snapshot.
Python 3.9+, standard library. Run from any directory. No network access needed.
"""
from pathlib import Path
import sqlite3, json, hashlib, os, re, sys
root=Path(__file__).resolve().parent
web=root/'dist' if (root/'dist').exists() else root
source=web/'data/evocardiogi_atlas_v1.json'
payload=source.read_bytes()
d=json.loads(payload)
p=d['peptides']
target=web/'pepatlas.sqlite'
tmp=target.with_suffix('.building')
if tmp.exists(): tmp.unlink()
db=sqlite3.connect(tmp)
db.executescript("""
PRAGMA foreign_keys=ON;
CREATE TABLE metadata(key TEXT PRIMARY KEY, value);
CREATE TABLE provenance(file TEXT PRIMARY KEY, sha256 TEXT NOT NULL);
CREATE TABLE tissue(name TEXT PRIMARY KEY, compartment TEXT NOT NULL);
CREATE TABLE organ_pair(cv TEXT REFERENCES tissue, gi TEXT REFERENCES tissue, n_dirA INTEGER NOT NULL, n_dirB INTEGER NOT NULL, total INTEGER NOT NULL, PRIMARY KEY(cv,gi), CHECK(total=n_dirA+n_dirB));
CREATE TABLE host(ensg TEXT PRIMARY KEY,symbol TEXT NOT NULL COLLATE NOCASE,host_biotype TEXT,host_track TEXT,mouse_ortholog TEXT);
CREATE INDEX host_symbol_idx ON host(symbol);
CREATE TABLE peptide(orf_id TEXT PRIMARY KEY COLLATE NOCASE,orf_uid TEXT UNIQUE,ensg TEXT NOT NULL UNIQUE REFERENCES host, chrom TEXT,start INTEGER,end INTEGER,strand TEXT,orf_biotype TEXT,evo_tier TEXT,sep_class TEXT,sep_score REAL,aa_len INTEGER,cleavage_site INTEGER,mature_len INTEGER,aa_seq TEXT,mature_seq TEXT,kd8 REAL,is_ms_peptidein INTEGER,in_p1 INTEGER,in_p2_prim INTEGER,tau54 REAL,cv_gi_log2 REAL,top_tissue54 TEXT,heart_ribo REAL,cf_ribo REAL,cf_tgfb_lfc REAL,liver_ribo REAL,liver_te REAL,max_score REAL,sc_ct TEXT,sc_pct REAL,vis_niche TEXT,vis_r REAL, CHECK(length(mature_seq)=mature_len));
CREATE INDEX peptide_rank ON peptide(max_score DESC);
CREATE TABLE expression(ensg TEXT REFERENCES host, tissue TEXT REFERENCES tissue, median_tpm REAL, PRIMARY KEY(ensg,tissue));
CREATE INDEX exp_tissue ON expression(tissue,median_tpm DESC);
CREATE TABLE top_axis(ensg TEXT REFERENCES host,direction TEXT CHECK(direction IN ('A','B')),src TEXT REFERENCES tissue,tgt TEXT REFERENCES tissue,program TEXT,partial_r REAL,bh_fdr REAL,n INTEGER,score REAL,is_gold INTEGER CHECK(is_gold IN (0,1)),PRIMARY KEY(ensg,direction));
CREATE INDEX axis_pair ON top_axis(src,tgt,bh_fdr);
CREATE INDEX axis_gold ON top_axis(is_gold,direction);
CREATE TABLE clinical(ensg TEXT REFERENCES host,cohort TEXT,log2fc REAL,PRIMARY KEY(ensg,cohort));
CREATE TABLE cell_profile(ensg TEXT REFERENCES host, cell_type TEXT, value REAL, PRIMARY KEY(ensg,cell_type));
CREATE TABLE validation(ensg TEXT PRIMARY KEY REFERENCES host,source_json TEXT);
CREATE TABLE feedback(id INTEGER PRIMARY KEY,cardio_organ TEXT REFERENCES tissue,digestive_organ TEXT REFERENCES tissue,n_same_donors INTEGER,cardio_sep_ensg TEXT REFERENCES host,digestive_sep_ensg TEXT REFERENCES host,r_coupled_partial REAL,p_val REAL,fdr_bh REAL,is_gold_pair INTEGER);
CREATE INDEX feedback_pair ON feedback(cardio_organ,digestive_organ);
CREATE VIEW gold_candidates AS SELECT h.ensg,h.symbol,p.orf_id,p.mature_len,a.direction,a.src,a.tgt,a.partial_r,a.bh_fdr,a.n FROM host h JOIN peptide p USING(ensg) JOIN top_axis a USING(ensg) WHERE a.is_gold=1;
CREATE VIEW feedback_details AS SELECT f.*,ca.symbol AS cardio_sep_symbol,cb.symbol AS digestive_sep_symbol,pa.orf_uid AS cardio_sep_orf,pb.orf_uid AS digestive_sep_orf,pa.evo_tier AS cardio_evo_tier,pb.evo_tier AS digestive_evo_tier FROM feedback f JOIN host ca ON ca.ensg=f.cardio_sep_ensg JOIN host cb ON cb.ensg=f.digestive_sep_ensg JOIN peptide pa ON pa.ensg=ca.ensg JOIN peptide pb ON pb.ensg=cb.ensg;
""")
def insert(table,records):
    keys=[r[1] for r in db.execute('PRAGMA table_info('+table+')')]
    db.executemany('INSERT INTO '+table+' VALUES('+','.join('?' for _ in keys)+')',([r[k] for k in keys] for r in records))
db.executemany("INSERT INTO metadata VALUES (?,?)",list(d['meta'].items())+[
    ('source','https://github.com/EvoCardioGI-PepAtlas/evocardiogi-pepatlas.github.io/tree/0e830da3e4d619c53adf85d0f317d17447ba0a29'),
    ('attribution','EvoCardioGI-PepAtlas Research Team, Z. Yu et al. 2026. Data CC BY 4.0, upstream terms apply.'),
    ('edition','Reconstructed SQLite export of the core public JSON. No additional unpublished rows.')])
db.execute('INSERT INTO provenance VALUES(?,?)',(source.name,hashlib.sha256(payload).hexdigest()))
db.executemany('INSERT INTO tissue VALUES(?,?)',((k,'cardiovascular' if k.startswith(('Heart','Artery')) else 'blood' if k=='Whole_Blood' else 'digestive') for k in p[0]['org_tpm']))
insert('organ_pair',d['organ_pairs'])
insert('host',p)
insert('peptide',p)
for x in p:
    uid=x['ensg']
    for name,key in [('expression','org_tpm'),('clinical','clin'),('cell_profile','sc_prof')]:
        db.executemany('INSERT INTO '+name+' VALUES(?,?,?)',[(uid,k,v) for k,v in x[key].items()])
    if x['construct']:
        db.execute('INSERT INTO validation VALUES(?,?)',(uid,json.dumps(x['construct'])))
    for direction in 'AB':
        a,b,prog,r,fdr,n=[x['dir'+direction+'_'+k] for k in ('src','tgt','prog','r','fdr','n')]
        db.execute('INSERT INTO top_axis VALUES(?,?,?,?,?,?,?,?,?,?)',(uid,direction,a or None,b or None,prog or None,r,fdr,n,x['score'+direction],x['is_gold'+direction]))
insert('feedback',[dict(r,id=i+1) for i,r in enumerate(d['feedback_loops'])])
db.row_factory=sqlite3.Row
for r in db.execute('SELECT * FROM feedback_details ORDER BY id'):
    assert all(r[k]==v for k,v in d['feedback_loops'][r['id']-1].items()),r['id']
assert not db.execute('PRAGMA foreign_key_check').fetchall()
assert db.execute('PRAGMA integrity_check').fetchone()[0]=='ok'
for q,n in [('host',1258),('peptide',1258),('clinical',11322),('feedback',350),('expression',17612),('organ_pair',36),('gold_candidates',111),('validation',61)]:
    total=db.execute('SELECT count(*) FROM '+q).fetchone()[0]
    print(q,total)
    assert total==n
assert db.execute('SELECT count(DISTINCT ensg) FROM gold_candidates').fetchone()[0]==110
db.commit()
db.close()
os.replace(tmp,target)

