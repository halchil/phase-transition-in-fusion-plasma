"""Keyword search in Crossref. Saves raw hits (reproducible record of the survey)."""
import json, urllib.request, urllib.parse, time, datetime, pathlib
from concurrent.futures import ThreadPoolExecutor
OUT = pathlib.Path(__file__).parent/'raw'
KW = """thermonuclear ignition bifurcation tokamak
tokamak thermal stability burning plasma
fusion plasma thermal runaway alpha heating
fusion plasma bistability multiple equilibria ignition
hysteresis ignited plasma thermal equilibrium
L-H transition theory bifurcation shear flow
H-L back transition hysteresis tokamak
predator prey model turbulence zonal flow L-H transition
self-organized criticality plasma transport
nonequilibrium phase transitions absorbing states universality
critical slowing down plasma tokamak transition
stochastic model L-H transition noise probabilistic
transport barrier bifurcation hysteresis tokamak
ignition contour operating space tokamak POPCON
Landau theory phase transition plasma confinement
directed percolation plasma turbulence laminar
finite size scaling turbulence transition plasma
fusion reactivity improved formulas cross sections
burn control fusion reactor helium ash accumulation
thermonuclear instability ignited tokamak temperature excursion
Lawson criterion triple product breakeven
alpha heating JET DTE1 observation electron heating
TFTR alpha particle heating deuterium tritium
ITER physics basis confinement scaling H-mode
L-H transition power threshold scaling
burning plasma phase transition statistical mechanics
early warning signals critical transitions
bremsstrahlung synchrotron radiation losses fusion plasma power balance
burn propagation thermonuclear wave magnetized plasma
bifurcation burning plasma transport barrier alpha power self-consistent""".splitlines()
def q(k):
    u = 'https://api.crossref.org/works?'+urllib.parse.urlencode({'query.bibliographic':k,'rows':12,'filter':'type:journal-article','select':'DOI,title,author,issued,container-title,is-referenced-by-count'})
    for a in range(4):
        try:
            with urllib.request.urlopen(urllib.request.Request(u,headers={'User-Agent':'literature-survey/1.0'}),timeout=25) as r:
                return k, json.load(r)['message']['items']
        except Exception as e:
            err=e; time.sleep(2*(a+1))
    return k, {'error':str(err)}
if __name__=='__main__':
    with ThreadPoolExecutor(3) as ex: res=dict(ex.map(q,KW))
    (OUT/'crossref_hits.json').write_text(json.dumps({'date':datetime.date.today().isoformat(),'hits':res},ensure_ascii=False,indent=1),encoding='utf8')
    seen=set()
    for k,v in res.items():
        print('##',k, '' if isinstance(v,list) else v)
        for i in (v if isinstance(v,list) else []):
            if i['DOI'] in seen: continue
            seen.add(i['DOI'])
            print(f"{i['DOI']} | {i.get('title',['?'])[0][:95]} | {(i.get('author') or [{}])[0].get('family','')} {i['issued']['date-parts'][0][0]} | {(i.get('container-title') or [''])[0][:28]} | c{i['is-referenced-by-count']}")
