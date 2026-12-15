"""Create a portable, fully embedded edition and the GitHub Pages release."""
from pathlib import Path
import json,base64,zipfile,shutil,re,sys,hashlib
here=Path(__file__).resolve().parent
web=here/'dist' if (here/'dist').exists() else here
out=Path(sys.argv[1]).resolve()
out.mkdir(exist_ok=True,parents=True)
def encoded(p):return base64.b64encode(p.read_bytes()).decode('ascii')
def dataurl(name,mime):return 'data:'+mime+';base64,'+encoded(web/name)
doc=(web/'index.html').read_text()
doc=doc.replace('<head>','<head>\n<!-- '+(web/'LICENSE').read_text().replace('--','—')+' -->')
def style(m):return '<style>\n'+(web/m[1]).read_text()+'\n</style>'
doc=re.sub('<link rel="stylesheet" href="(.*?)">',style,doc)
# HTML carries the same verified files as the directory build, using local blob URLs.
# Defer byte decoding of research figures and downloads until a visitor opens the relevant view.
embedded={}
for p in sorted(list((web/'figures').glob('*'))+list((web/'data').glob('*.json'))+[web/'CITATION.cff',web/'pepatlas.sqlite']):
    mime={'.png':'image/png','.pdf':'application/pdf','.cff':'text/plain;charset=utf-8','.json':'application/json','.sqlite':'application/vnd.sqlite3'}[p.suffix]
    key=str(p.relative_to(web))
    if key!='data/evocardiogi_atlas_v1.json':embedded[key]=[mime,encoded(p)]
loader="""<script>
(function(){
 const resources=EMBEDDED_OBJECT;
 const urls=new Map();
 window.embeddedURL=function(name){
  if(!urls.has(name)){
   if(name==='data/evocardiogi_atlas_v1.json'){
    urls.set(name,URL.createObjectURL(new Blob([JSON.stringify(window.EVOCARDIOGI_ATLAS)],{type:'application/json'})));
   }else{
    const [type,payload]=resources[name],bytes=atob(payload),buf=new Uint8Array(bytes.length);
    for(let i=0;i<buf.length;i++)buf[i]=bytes.charCodeAt(i);
    urls.set(name,URL.createObjectURL(new Blob([buf],{type})));
   }
  }
  return urls.get(name);
 };
 document.querySelectorAll('img[data-file]').forEach(el=>{el.src=window.embeddedURL(el.dataset.file)});
})();
</script>
""".replace('EMBEDDED_OBJECT',json.dumps(embedded,separators=(',',':')))
doc=doc.replace('src="./figures/','data-file="figures/')
def script(m):
    code=(web/m[1]).read_text()
    assert '</script' not in code.lower()
    return (loader if m[1]=='atlas.js' else '')+'<script>\n'+code+'\n</script>'
doc=re.sub('<script src="([^"]+)"></script>',script,doc)
doc=doc.replace('assets/mark.svg',dataurl('assets/mark.svg','image/svg+xml')).replace('assets/axis.jpg',dataurl('assets/axis.jpg','image/jpeg'))
assert '<script src=' not in doc and 'rel="stylesheet"' not in doc and 'src="./' not in doc
standalone=out/'EvoCardioGI-PepAtlas.html'
standalone.write_text(doc)
shutil.copyfile(web/'pepatlas.sqlite',out/'pepatlas.sqlite')
github=out/'EvoCardioGI-PepAtlas-GitHub.zip'
with zipfile.ZipFile(github,'w',zipfile.ZIP_DEFLATED,compresslevel=6) as z:
    for p in sorted(web.rglob('*')):
        if p.is_file() and p.name!='.DS_Store' and not p.name.startswith('._') and '.git' not in p.parts and '.openai' not in p.parts:
            if p.suffix in ['.building','.zip'] or p==standalone:continue
            z.write(p,p.relative_to(web))
    if web!=here:
        for name in ['README.md','rebuild.py','checks.cjs','package_offline.py','.github/workflows/deploy-pages.yml','_headers','.zenodo.json']:
            z.write(here/name,name)
with zipfile.ZipFile(github) as z:
    assert z.testzip() is None
    assert z.read('index.html')==(web/'index.html').read_bytes()
    assert z.read('pepatlas.sqlite')==(out/'pepatlas.sqlite').read_bytes()
    print('Archive entries',len(z.namelist()))
    assert sum(k.startswith('figures/') and k.endswith('.png') for k in z.namelist())==18
for key,(mime,b) in embedded.items():assert base64.b64decode(b)==(web/key).read_bytes()
print('Normalized data, embedded downloads and images verified.')
for f in out.iterdir():print(f.name,f.stat().st_size)

