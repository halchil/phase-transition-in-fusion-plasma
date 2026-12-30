import json,urllib.request,urllib.parse,time,pathlib,re
from concurrent.futures import ThreadPoolExecutor
P=pathlib.Path(__file__).parent
def g(d):
    for a in range(4):
        try:
            with urllib.request.urlopen(urllib.request.Request('https://api.crossref.org/works/'+urllib.parse.quote(d,safe='/().'),headers={'User-Agent':'literature-survey/1.0'}),timeout=25) as r: return d,json.load(r)['message']
        except urllib.error.HTTPError as e:
            if e.code==404: return d,None
        except Exception: pass
        time.sleep(1.5*(a+1))
    return d,None
if __name__=='__main__':
    ds=[x.strip() for x in (P/'dois.txt').read_text().split() if x.strip()]
    with ThreadPoolExecutor(3) as ex: r=dict(ex.map(g,ds))
    (P/'raw/crossref_meta.json').write_text(json.dumps(r,ensure_ascii=False),encoding='utf8')
    for d,m in r.items():
        print(d,'|', 'NOT FOUND' if not m else f"{(m.get('author') or [{}])[0].get('family')} {m['issued']['date-parts'][0][0]} | {m['title'][0][:100]} | {m['container-title'][0][:25]} {m.get('volume')} | abs={'abstract' in m}")
