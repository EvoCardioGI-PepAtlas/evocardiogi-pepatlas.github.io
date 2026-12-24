"""Build the normalized, portable SQLite edition from the public atlas snapshot.
Python 3.9+, standard library. Run from any directory. No network access needed.
"""
from pathlib import Path
import hashlib
import json
import os
import sqlite3

root = Path(__file__).resolve().parent
web = root / 'dist' if (root / 'dist').exists() else root
source = web / 'data/evocardiogi_atlas_v1.json'
mod14_src = web / 'data/mod14_ukbppp_plasma_pqtl_v2_2.json'
mod15_src = web / 'data/mod15_evoregen_chromatin_v2_3.json'

for required in (source, mod14_src, mod15_src):
    if not required.exists():
        raise FileNotFoundError(f'Required source JSON missing: {required}')


def reject_non_rfc8259(const):
    raise ValueError(f'Invalid non-RFC-8259 JSON constant: {const}')


def null_if_empty(value):
    return None if value == '' else value


def clean_vis_r(value):
    if value is None or value == -9.0 or value < -1.0 or value > 1.0:
        return None
    return value


payload = source.read_bytes()
d = json.loads(payload, parse_constant=reject_non_rfc8259)
p = d['peptides']

m14_bytes = mod14_src.read_bytes()
m14 = json.loads(m14_bytes, parse_constant=reject_non_rfc8259)

m15_bytes = mod15_src.read_bytes()
m15 = json.loads(m15_bytes, parse_constant=reject_non_rfc8259)

target = web / 'pepatlas.sqlite'
tmp = target.with_suffix('.building')
if tmp.exists():
    tmp.unlink()

db = sqlite3.connect(tmp)
db.executescript("""
PRAGMA foreign_keys = ON;
PRAGMA user_version = 230;

CREATE TABLE metadata(key TEXT PRIMARY KEY, value);
CREATE TABLE provenance(file TEXT PRIMARY KEY, sha256 TEXT NOT NULL);
CREATE TABLE tissue(name TEXT PRIMARY KEY, compartment TEXT NOT NULL);
CREATE TABLE organ_pair(
    cv TEXT REFERENCES tissue,
    gi TEXT REFERENCES tissue,
    n_dirA INTEGER NOT NULL,
    n_dirB INTEGER NOT NULL,
    total INTEGER NOT NULL,
    PRIMARY KEY(cv, gi),
    CHECK(total = n_dirA + n_dirB)
);
CREATE TABLE host(
    ensg TEXT PRIMARY KEY,
    symbol TEXT NOT NULL COLLATE NOCASE,
    host_biotype TEXT,
    host_track TEXT,
    mouse_ortholog TEXT
);
CREATE INDEX host_symbol_idx ON host(symbol);
CREATE INDEX idx_peptide_symbol ON host(symbol COLLATE NOCASE, host_track, ensg);
CREATE INDEX idx_peptide_track ON host(host_track, host_biotype, ensg);

CREATE TABLE peptide(
    orf_id TEXT PRIMARY KEY COLLATE NOCASE,
    orf_uid TEXT UNIQUE,
    ensg TEXT NOT NULL UNIQUE REFERENCES host,
    chrom TEXT,
    start INTEGER,
    end INTEGER,
    strand TEXT CHECK(strand IN ('+', '-')),
    orf_biotype TEXT,
    evo_tier TEXT,
    sep_class TEXT,
    sep_score REAL,
    aa_len INTEGER,
    cleavage_site INTEGER,
    mature_len INTEGER,
    aa_seq TEXT,
    mature_seq TEXT,
    kd8 REAL,
    is_ms_peptidein INTEGER CHECK(is_ms_peptidein IN (0, 1)),
    in_p1 INTEGER CHECK(in_p1 IN (0, 1)),
    in_p2_prim INTEGER CHECK(in_p2_prim IN (0, 1)),
    tau54 REAL,
    cv_gi_log2 REAL,
    top_tissue54 TEXT,
    heart_ribo REAL,
    cf_ribo REAL,
    cf_tgfb_lfc REAL,
    liver_ribo REAL,
    liver_te REAL,
    max_score REAL,
    sc_ct TEXT,
    sc_pct REAL,
    vis_niche TEXT,
    vis_r REAL CHECK(vis_r IS NULL OR (vis_r >= -1.0 AND vis_r <= 1.0)),
    CHECK(length(mature_seq) = mature_len),
    CHECK(length(aa_seq) = aa_len),
    CHECK(start < end)
);
CREATE INDEX peptide_rank ON peptide(max_score DESC);
CREATE INDEX idx_peptide_tier ON peptide(evo_tier, is_ms_peptidein, sep_class);
CREATE INDEX idx_peptide_locus ON peptide(chrom, start, end);

CREATE TABLE expression(
    ensg TEXT REFERENCES host,
    tissue TEXT REFERENCES tissue,
    median_tpm REAL,
    PRIMARY KEY(ensg, tissue)
);
CREATE INDEX exp_tissue ON expression(tissue, median_tpm DESC);

CREATE TABLE top_axis(
    ensg TEXT REFERENCES host,
    direction TEXT CHECK(direction IN ('A', 'B')),
    src TEXT REFERENCES tissue,
    tgt TEXT REFERENCES tissue,
    program TEXT,
    partial_r REAL,
    bh_fdr REAL,
    n INTEGER,
    score REAL,
    is_gold INTEGER CHECK(is_gold IN (0, 1)),
    PRIMARY KEY(ensg, direction)
);
CREATE INDEX axis_pair ON top_axis(src, tgt, bh_fdr);
CREATE INDEX axis_gold ON top_axis(is_gold, direction);
CREATE INDEX idx_top_axis_fdr ON top_axis(bh_fdr, direction);
CREATE INDEX idx_top_axis_tgt ON top_axis(tgt, src, bh_fdr);

CREATE TABLE clinical(
    ensg TEXT REFERENCES host,
    cohort TEXT,
    log2fc REAL,
    PRIMARY KEY(ensg, cohort)
);
CREATE INDEX idx_clinical_cohort ON clinical(cohort, log2fc DESC);

CREATE TABLE cell_profile(
    ensg TEXT REFERENCES host,
    cell_type TEXT,
    value REAL,
    PRIMARY KEY(ensg, cell_type)
);
CREATE INDEX idx_cell_type ON cell_profile(cell_type, value DESC);

CREATE TABLE validation(
    ensg TEXT PRIMARY KEY REFERENCES host,
    source_json TEXT
);

CREATE TABLE feedback(
    id INTEGER PRIMARY KEY,
    cardio_organ TEXT REFERENCES tissue,
    digestive_organ TEXT REFERENCES tissue,
    n_same_donors INTEGER,
    cardio_sep_ensg TEXT REFERENCES host,
    digestive_sep_ensg TEXT REFERENCES host,
    r_coupled_partial REAL,
    p_val REAL,
    fdr_bh REAL CHECK(fdr_bh >= 0.0 AND fdr_bh <= 1.0),
    is_gold_pair INTEGER CHECK(is_gold_pair IN (0, 1))
);
CREATE INDEX feedback_pair ON feedback(cardio_organ, digestive_organ);
CREATE INDEX idx_feedback_pair ON feedback(is_gold_pair, cardio_organ, digestive_organ, fdr_bh);
CREATE INDEX idx_feedback_cardio ON feedback(cardio_sep_ensg);
CREATE INDEX idx_feedback_gi ON feedback(digestive_sep_ensg);

CREATE VIEW gold_candidates AS
SELECT h.ensg, h.symbol, p.orf_id, p.mature_len, a.direction, a.src, a.tgt, a.partial_r, a.bh_fdr, a.n
FROM host h
JOIN peptide p USING(ensg)
JOIN top_axis a USING(ensg)
WHERE a.is_gold = 1;

CREATE VIEW feedback_details AS
SELECT f.*,
       ca.symbol AS cardio_sep_symbol,
       cb.symbol AS digestive_sep_symbol,
       pa.orf_uid AS cardio_sep_orf,
       pb.orf_uid AS digestive_sep_orf,
       pa.evo_tier AS cardio_evo_tier,
       pb.evo_tier AS digestive_evo_tier
FROM feedback f
JOIN host ca ON ca.ensg = f.cardio_sep_ensg
JOIN host cb ON cb.ensg = f.digestive_sep_ensg
JOIN peptide pa ON pa.ensg = ca.ensg
JOIN peptide pb ON pb.ensg = cb.ensg;

CREATE TABLE plasma_platform_audit(
    platform_key TEXT PRIMARY KEY,
    platform_label TEXT,
    unique_hgnc INTEGER,
    gencode_pc_cov_pct REAL,
    trackA_gold_hit INTEGER,
    trackA_all_hit INTEGER,
    trackA_blindspot_pct REAL,
    trackB_hit INTEGER,
    trackB_pct REAL,
    effectors_hit INTEGER,
    effectors_pct REAL
);

CREATE TABLE plasma_convergent_protein(
    symbol TEXT PRIMARY KEY COLLATE NOCASE,
    evogi_role TEXT,
    n_pop_domains INTEGER,
    ir_mval_r REAL,
    sema_step1_eff REAL,
    sema_wtindep_eff REAL,
    crohn16yr_hr REAL,
    cz67_n_diseases INTEGER,
    protage204 INTEGER CHECK(protage204 IN (0, 1)),
    organ_clock TEXT
);

CREATE TABLE ukbppp_tier1_pqtl(
    id INTEGER PRIMARY KEY,
    sep_symbol TEXT COLLATE NOCASE,
    sep_ensg TEXT REFERENCES host,
    is_gold INTEGER CHECK(is_gold IN (0, 1)),
    evo_tier TEXT,
    chrom TEXT,
    snp_pos_hg38 INTEGER,
    rsID TEXT,
    dist_to_sep_gene_bp INTEGER,
    nearest_gencode_pc_gene TEXT COLLATE NOCASE,
    dist_to_nearest_pc_bp INTEGER,
    pqtl_type TEXT CHECK(pqtl_type IN ('cis', 'trans')),
    target_protein TEXT COLLATE NOCASE,
    beta REAL,
    se REAL,
    neg_log10_p REAL,
    target_ir_r REAL,
    target_sema_eff REAL,
    target_crohn_hr REAL,
    target_organ_clock TEXT,
    n_target_clinical_links INTEGER
);
CREATE INDEX ukbppp_tier1_sep_idx ON ukbppp_tier1_pqtl(sep_symbol, neg_log10_p DESC);
CREATE INDEX idx_pqtl_ensg ON ukbppp_tier1_pqtl(sep_ensg);
CREATE INDEX idx_pqtl_target ON ukbppp_tier1_pqtl(target_protein COLLATE NOCASE);
CREATE INDEX idx_pqtl_rsid ON ukbppp_tier1_pqtl(rsID);

CREATE TABLE evoregen_encode_chromatin_summary(
    organ TEXT,
    evogi_group TEXT,
    n_total INTEGER,
    fetal_any_pct REAL,
    adult_any_pct REAL,
    fetal_locked_n INTEGER,
    adult_gained_n INTEGER,
    constitutive_open_n INTEGER,
    open_to_lock_ratio REAL,
    PRIMARY KEY(organ, evogi_group)
);

CREATE TABLE evoregen_threeway_bridge(
    symbol TEXT PRIMARY KEY COLLATE NOCASE,
    ensg TEXT REFERENCES host,
    evo_tier TEXT,
    bivprom2_tiers TEXT,
    heart_chromatin_state TEXT,
    liver_chromatin_state TEXT,
    detected_plasma_platforms TEXT,
    n_plasma_platforms INTEGER,
    n_pop_domains INTEGER,
    sema_step1_eff REAL
);
CREATE INDEX idx_bridge_symbol ON evoregen_threeway_bridge(symbol COLLATE NOCASE, ensg);
CREATE INDEX idx_bridge_ensg ON evoregen_threeway_bridge(ensg);
""")


def insert(table, records):
    keys = [r[1] for r in db.execute('PRAGMA table_info(' + table + ')')]
    db.executemany(
        'INSERT INTO ' + table + ' VALUES(' + ','.join('?' for _ in keys) + ')',
        ([r[k] for k in keys] for r in records),
    )


meta_map = dict(d['meta'])
meta_map['title'] = 'EvoCardioGI-PepAtlas v2.3.0 (NAR Edition)'
meta_map.update({
    'release_version': 'v2.3.0',
    'schema_user_version': 230,
    'trackA_unique_hosts': sum(1 for x in p if x['host_track'] == 'Track-A'),
    'gold_unique_hosts': sum(1 for x in p if x['is_goldA'] or x['is_goldB']),
    'ms_peptideins_in_unique_hosts': sum(1 for x in p if x['is_ms_peptidein']),
    'source': 'https://github.com/EvoCardioGI-PepAtlas/evocardiogi-pepatlas.github.io',
    'attribution': 'EvoCardioGI-PepAtlas Research Team, Z. Yu et al. 2026. Data CC BY 4.0, upstream terms apply.',
    'edition': 'Normalized SQLite export (v2.3.0 NAR Edition, 17 tables + 2 views) of core JSON + Module 14 UKB-PPP 54k pQTL + Module 15 EvoRegen ENCODE chromatin lock tables.',
})
db.executemany('INSERT INTO metadata VALUES (?, ?)', list(meta_map.items()))
db.execute('INSERT INTO provenance VALUES (?, ?)', (source.name, hashlib.sha256(payload).hexdigest()))
db.executemany(
    'INSERT INTO tissue VALUES (?, ?)',
    (
        (k, 'cardiovascular' if k.startswith(('Heart', 'Artery')) else 'blood' if k == 'Whole_Blood' else 'digestive')
        for k in p[0]['org_tpm']
    ),
)
insert('organ_pair', d['organ_pairs'])

host_records = [
    {
        'ensg': x['ensg'],
        'symbol': x['symbol'],
        'host_biotype': null_if_empty(x['host_biotype']),
        'host_track': null_if_empty(x['host_track']),
        'mouse_ortholog': null_if_empty(x['mouse_ortholog']),
    }
    for x in p
]
insert('host', host_records)

peptide_records = []
for x in p:
    rec = dict(x)
    for nullable_str in ('top_tissue54', 'sc_ct', 'vis_niche', 'orf_biotype', 'evo_tier', 'sep_class'):
        rec[nullable_str] = null_if_empty(rec[nullable_str])
    rec['vis_r'] = clean_vis_r(rec['vis_r'])
    rec['is_ms_peptidein'] = 1 if rec['is_ms_peptidein'] else 0
    rec['in_p1'] = 1 if rec['in_p1'] else 0
    rec['in_p2_prim'] = 1 if rec['in_p2_prim'] else 0
    peptide_records.append(rec)
insert('peptide', peptide_records)

for x in p:
    uid = x['ensg']
    for name, key in [('expression', 'org_tpm'), ('clinical', 'clin'), ('cell_profile', 'sc_prof')]:
        db.executemany('INSERT INTO ' + name + ' VALUES (?, ?, ?)', [(uid, k, v) for k, v in x[key].items()])
    if x['construct']:
        db.execute('INSERT INTO validation VALUES (?, ?)', (uid, json.dumps(x['construct'])))
    for direction in 'AB':
        a, b, prog, r, fdr, n = [x['dir' + direction + '_' + k] for k in ('src', 'tgt', 'prog', 'r', 'fdr', 'n')]
        db.execute(
            'INSERT INTO top_axis VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?)',
            (uid, direction, a or None, b or None, prog or None, r, fdr, n, x['score' + direction], 1 if x['is_gold' + direction] else 0),
        )

insert('feedback', [dict(r, id=i + 1, is_gold_pair=1 if r['is_gold_pair'] else 0) for i, r in enumerate(d['feedback_loops'])])

db.execute('INSERT INTO provenance VALUES (?, ?)', (mod14_src.name, hashlib.sha256(m14_bytes).hexdigest()))
db.executemany(
    'INSERT INTO plasma_platform_audit VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)',
    [
        (
            r['platform_key'],
            r['platform_label'],
            r['unique_hgnc'],
            r['gencode_pc_cov_pct'],
            r['trackA_gold_hit'],
            r['trackA_all_hit'],
            r['trackA_blindspot_pct'],
            r['trackB_hit'],
            r['trackB_pct'],
            r['effectors_hit'],
            r['effectors_pct'],
        )
        for r in m14['pillar1_blindspot_audit']['platform_table']
    ],
)
db.executemany(
    'INSERT INTO plasma_convergent_protein VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?)',
    [
        (
            r['symbol'],
            null_if_empty(r['evogi_role']),
            r['n_pop_domains'],
            r.get('IR_All5Plat_Mval_r'),
            r.get('Sema_STEP1_Obesity_eff'),
            r.get('Sema_STEP1_WeightIndep_eff'),
            r.get('Crohn16yr_HR'),
            r.get('CZ67_n_diseases'),
            1 if r.get('Argentieri2024_ProtAge204') else 0,
            null_if_empty(r.get('Wang2026_OrganClock') or r.get('Oh2025_OrganClock')),
        )
        for r in m14['pillar2_population_convergence']['top_convergent_proteins']
    ],
)
db.executemany(
    'INSERT INTO ukbppp_tier1_pqtl VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)',
    [
        (
            i + 1,
            r['sep_symbol'],
            r['sep_ensg'],
            1 if r['is_gold'] else 0,
            null_if_empty(r['evo_tier']),
            r['chrom'],
            r['snp_pos_hg38'],
            r['rsID'],
            r['dist_to_sep_gene_bp'],
            null_if_empty(r['nearest_gencode_pc_gene']),
            r['dist_to_nearest_pc_bp'],
            r['pqtl_type'],
            r['target_protein'],
            r['beta'],
            r['se'],
            r['neg_log10_p'],
            r.get('target_IR_Mval_r'),
            r.get('target_Sema_STEP1_eff'),
            r.get('target_Crohn16yr_HR'),
            null_if_empty(r.get('target_Wang2026_OrganClock')),
            r.get('n_target_clinical_links'),
        )
        for i, r in enumerate(m14['pillar3_pqtl_firewall']['tier1_isolated_pqtls'])
    ],
)

db.execute('INSERT INTO provenance VALUES (?, ?)', (mod15_src.name, hashlib.sha256(m15_bytes).hexdigest()))
db.executemany(
    'INSERT INTO evoregen_encode_chromatin_summary VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?)',
    [
        (
            r['organ'],
            r['group'],
            r['n_total'],
            r['fetal_any_pct'],
            r['adult_any_pct'],
            r['fetal_locked_closed_n'],
            r['adult_gained_open_n'],
            r['constitutive_open_n'],
            r['postnatal_open_to_lock_ratio'],
        )
        for r in m15['pillar1_encode_chromatin_dynamics']['organ_summary']
    ],
)
db.executemany(
    'INSERT INTO evoregen_threeway_bridge VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?)',
    [
        (
            r['symbol'],
            r['ensg'],
            null_if_empty(r['evo_tier']),
            null_if_empty(r['bivprom2_tiers']),
            null_if_empty(r['heart_chromatin_state']),
            null_if_empty(r['liver_chromatin_state']),
            null_if_empty(r['detected_plasma_platforms']),
            r['n_plasma_platforms'],
            r['n_pop_domains'],
            r.get('sema_step1_eff'),
        )
        for r in m15['pillar4_threeway_bivprom2_plasma_bridges']
    ],
)

db.commit()
db.execute('ANALYZE')
db.commit()
db.execute('VACUUM')
db.execute('PRAGMA user_version = 230')
db.commit()

db.row_factory = sqlite3.Row
for r in db.execute('SELECT * FROM feedback_details ORDER BY id'):
    assert all(r[k] == v for k, v in d['feedback_loops'][r['id'] - 1].items()), r['id']
assert not db.execute('PRAGMA foreign_key_check').fetchall()
assert db.execute('PRAGMA integrity_check').fetchone()[0] == 'ok'
assert db.execute('PRAGMA user_version').fetchone()[0] == 230
assert db.execute("SELECT count(*) FROM peptide WHERE vis_r = -9.0 OR vis_niche = '' OR sc_ct = '' OR top_tissue54 = ''").fetchone()[0] == 0
assert db.execute("SELECT count(*) FROM host WHERE mouse_ortholog = ''").fetchone()[0] == 0
assert db.execute("SELECT value FROM metadata WHERE key = 'title'").fetchone()[0] == 'EvoCardioGI-PepAtlas v2.3.0 (NAR Edition)'

expected_counts = [
    ('metadata', len(meta_map)),
    ('provenance', 3),
    ('tissue', 14),
    ('organ_pair', 36),
    ('host', 1258),
    ('peptide', 1258),
    ('expression', 17612),
    ('top_axis', 2516),
    ('clinical', 11322),
    ('cell_profile', 7284),
    ('validation', 61),
    ('feedback', 350),
    ('gold_candidates', 111),
    ('feedback_details', 350),
    ('plasma_platform_audit', 7),
    ('plasma_convergent_protein', 50),
    ('ukbppp_tier1_pqtl', 56),
    ('evoregen_encode_chromatin_summary', 18),
    ('evoregen_threeway_bridge', 29),
]
for q, n in expected_counts:
    total = db.execute('SELECT count(*) FROM ' + q).fetchone()[0]
    print(q, total)
    assert total == n, f'{q}: expected {n}, got {total}'

assert db.execute('SELECT count(DISTINCT ensg) FROM gold_candidates').fetchone()[0] == 110
tables = [r[0] for r in db.execute("SELECT name FROM sqlite_master WHERE type='table' AND name NOT LIKE 'sqlite_%' ORDER BY name")]
views = [r[0] for r in db.execute("SELECT name FROM sqlite_master WHERE type='view' ORDER BY name")]
explicit_idx = [r[0] for r in db.execute("SELECT name FROM sqlite_master WHERE type='index' AND sql IS NOT NULL ORDER BY name")]
assert len(tables) == 17, f'Expected 17 tables, got {len(tables)}: {tables}'
assert len(views) == 2, f'Expected 2 views, got {len(views)}: {views}'
print(f'Verified {len(tables)} tables, {len(views)} views, {len(explicit_idx)} explicit indexes, user_version=230.')

db.close()
os.replace(tmp, target)
