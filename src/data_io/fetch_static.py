"""HDB5 と TCV L-H データの取得。既存ファイルは、ハッシュが manifest と一致すれば再取得しない。"""
import csv, hashlib, pathlib, urllib.request
R = pathlib.Path(__file__).resolve().parents[2]
URL = {'hdb5': 'https://raw.githubusercontent.com/digiLab-ai/Magnetic-Fusion-Performance/HEAD/HDB5V2.3.xlsx', 'tcv_lh': 'https://zenodo.org/api/records/14996664/files/lhdatabase.h5/content'}
def main():
    M = {r['dataset_id']: r for r in csv.DictReader(open(R/'data/data_manifest.csv', encoding='utf8'))}; bad = 0
    for k, u in URL.items():
        p = R/M[k]['path']; h = lambda b: hashlib.sha256(b).hexdigest() == M[k]['sha256']
        if p.exists() and h(p.read_bytes()): print(k, 'ok (cached)'); continue
        b = urllib.request.urlopen(u, timeout=120).read()
        if not h(b): print(k, 'HASH MISMATCH - not saved'); bad = 1; continue
        p.parent.mkdir(parents=True, exist_ok=True); p.write_bytes(b); print(k, 'downloaded')
    return bad
if __name__ == '__main__': raise SystemExit(main())
