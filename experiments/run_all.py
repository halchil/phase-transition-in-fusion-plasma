"""Run every experiment:  python -m experiments.run_all --profile quick|full [--only exp05 exp12] [--force]
Finished experiments are skipped when code, profile and data are unchanged, so an interrupted run resumes."""
import argparse, datetime, hashlib, importlib, json, os, pathlib, platform, subprocess, time, traceback, warnings
from concurrent.futures import ProcessPoolExecutor
from importlib.metadata import version
ROOT = pathlib.Path(__file__).resolve().parents[1]; MAN = ROOT/'results/run_manifest.json'
ZERO = ['exp01', 'exp02', 'exp03', 'exp04', 'exp05', 'exp06', 'exp07', 'exp08', 'exp09', 'exp11', 'exp16', 'exp18', 'exp19', 'exp21', 'exp23']
LATE = ['exp10']; EXT = ['exp12', 'exp13', 'exp14', 'exp17', 'exp20', 'exp22']; HEAVY = ['exp15']; REVIEW = ['exp24']
def code_hash():
    h = hashlib.sha256(); [h.update(p.read_bytes().replace(b'\r\n', b'\n')) for d in ('src', 'experiments') for p in sorted((ROOT/d).rglob('*.py')) if p.name != 'run_all.py' and p.parent.name != 'analysis']; return h.hexdigest()[:16]
def job(a):
    n, full, thr = a; os.environ['NUMBA_NUM_THREADS'] = str(thr); warnings.filterwarnings('ignore'); t = time.time(); m = importlib.import_module('experiments.'+('zero' if n in ZERO+LATE else 'review' if n in REVIEW else 'ext'))
    try: getattr(m, n)(full); s = 'ok'
    except Exception: s = traceback.format_exc()[-1500:]
    return n, s, round(time.time()-t, 1)
if __name__ == '__main__':
    p = argparse.ArgumentParser(); p.add_argument('--profile', choices=['quick', 'full'], default='quick'); p.add_argument('--only', nargs='*'); p.add_argument('--force', action='store_true'); a = p.parse_args(); H = code_hash(); M = json.loads(MAN.read_text(encoding='utf8')) if MAN.exists() else {'runs': {}}
    git = lambda *x: subprocess.run(['git', *x], cwd=ROOT, capture_output=True, text=True).stdout.strip()
    try: gpu = subprocess.run(['nvidia-smi', '--query-gpu=name,memory.total', '--format=csv,noheader'], capture_output=True, text=True).stdout.strip()
    except OSError: gpu = 'none'
    M['environment'] = dict(python=platform.python_version(), os=platform.platform(), cpu=platform.processor(), cores=os.cpu_count(), gpu_detected=gpu, gpu_used=False, libraries={k: version(k) for k in ('numpy', 'scipy', 'numba', 'matplotlib', 'pandas', 'SALib', 'h5py')}); bad = 0
    def stage(names, workers, thr):
        global bad
        todo = [n for n in names if (not a.only or n in a.only) and (a.force or not ((r := M['runs'].get(n)) and r['status'] == 'ok' and r['code'] == H and r['profile'] == a.profile))]
        with ProcessPoolExecutor(max(1, min(workers, len(todo) or 1))) as ex:
            for n, s, t in ex.map(job, [(n, a.profile == 'full', thr) for n in todo]):
                bad += s != 'ok'; M['runs'][n] = dict(status=s, seconds=t, code=H, profile=a.profile, finished=datetime.datetime.now().isoformat(timespec='seconds'), git=git('rev-parse', 'HEAD'), dirty=bool(git('status', '--porcelain')), seeds='fixed in source (see experiments/ext.py)', outputs=[f'results/tables/{n}.json', f'results/datasets/{n}.npz']); MAN.parent.mkdir(exist_ok=True); MAN.write_text(json.dumps(M, indent=1), encoding='utf8'); print(n, s if s != 'ok' else 'ok', t, 's', flush=True)
    stage(ZERO, 6, 1); stage(LATE, 1, 1); stage(EXT, 3, 5); stage(HEAVY, 1, os.cpu_count()-2); stage(REVIEW, 1, 1); raise SystemExit(bad > 0)
