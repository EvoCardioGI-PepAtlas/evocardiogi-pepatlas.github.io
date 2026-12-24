"""Create a portable, fully embedded edition and the GitHub Pages release."""
from pathlib import Path
import base64
import json
import mimetypes
import re
import shutil
import sys
import tempfile
import zipfile

here = Path(__file__).resolve().parent
web = here / 'dist' if (here / 'dist').exists() else here
out = (
    Path(sys.argv[1]).resolve()
    if len(sys.argv) > 1
    else (Path(tempfile.gettempdir()) / 'EvoCardioGI-PepAtlas-offline').resolve()
)
out.mkdir(exist_ok=True, parents=True)

MIME_TYPES = {
    '.png': 'image/png',
    '.jpg': 'image/jpeg',
    '.jpeg': 'image/jpeg',
    '.webp': 'image/webp',
    '.svg': 'image/svg+xml',
    '.pdf': 'application/pdf',
    '.cff': 'text/plain;charset=utf-8',
    '.txt': 'text/plain;charset=utf-8',
    '.md': 'text/markdown;charset=utf-8',
    '.json': 'application/json;charset=utf-8',
    '.sqlite': 'application/vnd.sqlite3',
}


def mime_for(path: Path) -> str:
    if path.name == 'LICENSE':
        return 'text/plain;charset=utf-8'
    ext = path.suffix.lower()
    if ext in MIME_TYPES:
        return MIME_TYPES[ext]
    guessed, _ = mimetypes.guess_type(path.name)
    return guessed or 'application/octet-stream'


def encoded(p: Path) -> str:
    return base64.b64encode(p.read_bytes()).decode('ascii')


def dataurl(name: str, mime: str) -> str:
    return 'data:' + mime + ';base64,' + encoded(web / name)


def norm_rel(ref: str) -> str:
    return re.sub(r'^\./', '', ref.strip())


doc = (web / 'index.html').read_text(encoding='utf-8')
doc = doc.replace('<head>', '<head>\n<!-- ' + (web / 'LICENSE').read_text(encoding='utf-8').replace('--', '—') + ' -->', 1)


def style(m):
    return '<style>\n' + (web / norm_rel(m[1])).read_text(encoding='utf-8') + '\n</style>'


doc = re.sub(r'<link\s+rel="stylesheet"\s+href="([^"]+)"\s*/?>', style, doc)

# Embed all verified figures (PNG/PDF/SVG), open-access JSON bundles, CITATION.cff, LICENSE, and SQLite.
# Defer byte decoding of gallery figures and bulk downloads until a visitor opens the relevant view.
figure_files = sorted(
    p for p in (web / 'figures').glob('*') if p.is_file() and p.name != '.DS_Store' and not p.name.startswith('._')
)
data_files = sorted(
    p for p in (web / 'data').glob('*.json') if p.is_file() and not p.name.startswith('._')
)
extra_files = [p for p in (web / 'CITATION.cff', web / 'LICENSE', web / 'pepatlas.sqlite') if p.exists()]

embedded = {}
for p in figure_files + data_files + extra_files:
    key = p.relative_to(web).as_posix()
    if key != 'data/evocardiogi_atlas_v1.json':
        embedded[key] = [mime_for(p), encoded(p)]

loader = """<script>
(function(){
 const resources=EMBEDDED_OBJECT;
 const urls=new Map();
 window.embeddedURL=function(name){
  const key=String(name||'').replace(/^\\.\\//,'');
  if(!urls.has(key)){
   if(key==='data/evocardiogi_atlas_v1.json'){
    urls.set(key,URL.createObjectURL(new Blob([JSON.stringify(window.EVOCARDIOGI_ATLAS)],{type:'application/json'})));
   }else{
    const entry=resources[key];
    if(!entry)return name;
    const [type,payload]=entry,bytes=atob(payload),buf=new Uint8Array(bytes.length);
    for(let i=0;i<buf.length;i++)buf[i]=bytes.charCodeAt(i);
    urls.set(key,URL.createObjectURL(new Blob([buf],{type})));
   }
  }
  return urls.get(key);
 };
 document.querySelectorAll('img[data-file]').forEach(el=>{el.src=window.embeddedURL(el.dataset.file)});
 document.querySelectorAll('a[data-href]').forEach(el=>{el.href=window.embeddedURL(el.dataset.href)});
})();
</script>
""".replace('EMBEDDED_OBJECT', json.dumps(embedded, separators=(',', ':')))

# Rewrite all relative ./figures/, ./data/, and root metadata references in index.html BEFORE inlining JS.
doc = re.sub(r'src="(?:\./)?(figures/[^"]+)"', r'data-file="\1"', doc)
doc = re.sub(
    r'href="(?:\./)?((?:figures|data)/[^"]+|LICENSE|CITATION\.cff|pepatlas\.sqlite)"',
    r'data-href="\1" href="#"',
    doc,
)
doc = re.sub(
    r"""openLightbox\(\s*(['"])(?:\./)?(figures/[^'"]+)\1""",
    r"openLightbox(window.embeddedURL('\2')",
    doc,
)

# Verify every rewritten data-file / data-href exists in embedded payload (or core JSON).
for attr in ('data-file', 'data-href'):
    for ref in re.findall(attr + r'="([^"]+)"', doc):
        assert ref == 'data/evocardiogi_atlas_v1.json' or ref in embedded, f'Missing embedded asset for {attr}: {ref}'

# Ensure no unrewritten relative ./figures/ or ./data/ paths remain in index.html markup.
assert 'src="./figures/' not in doc and 'href="./figures/' not in doc and 'href="./data/' not in doc


def script(m):
    rel = norm_rel(m[1])
    code = (web / rel).read_text(encoding='utf-8')
    assert '</script' not in code.lower(), f'Unexpected </script in {rel}'
    return (loader if Path(rel).name == 'atlas.js' else '') + '<script>\n' + code + '\n</script>'


doc = re.sub(r'<script\s+src="([^"]+)"[^>]*></script>', script, doc)
doc = re.sub(r'(?:\./)?assets/mark\.svg', lambda _: dataurl('assets/mark.svg', 'image/svg+xml'), doc)
doc = re.sub(r'(?:\./)?assets/axis\.jpg', lambda _: dataurl('assets/axis.jpg', 'image/jpeg'), doc)

assert '<script src=' not in doc and 'rel="stylesheet"' not in doc
assert 'src="./figures/' not in doc and 'href="./figures/' not in doc and 'href="./data/' not in doc

standalone = out / 'EvoCardioGI-PepAtlas.html'
standalone.write_text(doc, encoding='utf-8')
shutil.copyfile(web / 'pepatlas.sqlite', out / 'pepatlas.sqlite')

github = out / 'EvoCardioGI-PepAtlas-GitHub.zip'
with zipfile.ZipFile(github, 'w', zipfile.ZIP_DEFLATED, compresslevel=6) as z:
    for p in sorted(web.rglob('*')):
        if not p.is_file():
            continue
        if p.name == '.DS_Store' or p.name.startswith('._'):
            continue
        if '.git' in p.parts or '.openai' in p.parts or '_site' in p.parts:
            continue
        if p == out or out in p.parents:
            continue
        if p.suffix in ('.building', '.zip') or p == standalone:
            continue
        z.write(p, p.relative_to(web).as_posix())
    if web != here:
        for name in [
            'README.md',
            'rebuild.py',
            'checks.cjs',
            'package_offline.py',
            '.github/workflows/deploy-pages.yml',
            '_headers',
            '.zenodo.json',
        ]:
            if (here / name).exists():
                z.write(here / name, name)

expected_pngs = [p for p in figure_files if p.suffix.lower() == '.png']
expected_pdfs = [p for p in figure_files if p.suffix.lower() == '.pdf']
expected_svgs = [p for p in figure_files if p.suffix.lower() == '.svg']
assert len(expected_pngs) >= 20, f'Expected >=20 PNG figures, found {len(expected_pngs)}'

with zipfile.ZipFile(github) as z:
    assert z.testzip() is None
    names = set(z.namelist())
    assert z.read('index.html') == (web / 'index.html').read_bytes()
    assert z.read('pepatlas.sqlite') == (out / 'pepatlas.sqlite').read_bytes()
    png_count = sum(k.startswith('figures/') and k.endswith('.png') for k in names)
    pdf_count = sum(k.startswith('figures/') and k.endswith('.pdf') for k in names)
    svg_count = sum(k.startswith('figures/') and k.endswith('.svg') for k in names)
    json_count = sum(k.startswith('data/') and k.endswith('.json') for k in names)
    assert png_count == len(expected_pngs), f'PNG mismatch: {png_count} != {len(expected_pngs)}'
    assert pdf_count == len(expected_pdfs), f'PDF mismatch: {pdf_count} != {len(expected_pdfs)}'
    assert svg_count == len(expected_svgs), f'SVG mismatch: {svg_count} != {len(expected_svgs)}'
    assert json_count == len(data_files), f'JSON mismatch: {json_count} != {len(data_files)}'
    print(f'Archive entries: {len(names)} (PNG={png_count}, PDF={pdf_count}, SVG={svg_count}, JSON={json_count})')

for key, (mime, b) in embedded.items():
    assert base64.b64decode(b) == (web / key).read_bytes(), f'Embedded mismatch: {key}'

print(f'Normalized data, embedded downloads ({len(embedded)} assets) and images verified in {out}')
for f in sorted(out.iterdir()):
    print(f.name, f.stat().st_size)
