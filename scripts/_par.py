import sys, time, importlib, traceback
from concurrent.futures import ProcessPoolExecutor
def one(a):
    t = time.time()
    try: getattr(importlib.import_module("experiments."+a[0]), a[1])(a[2]); return a[1], 'ok', time.time()-t
    except Exception: return a[1], traceback.format_exc()[-700:], time.time()-t
if __name__ == '__main__':
    J = [(sys.argv[1], n, sys.argv[2] == 'full') for n in sys.argv[3:]]
    with ProcessPoolExecutor(8) as ex:
        for r in ex.map(one, J): print(*r)
