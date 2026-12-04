"""Segmented parallel download with resume (one process writes each part file; parts are appended in order at the end).
usage: python tools/parallel_download.py URL OUT_PATH [segments=12] [parallel=8]
If OUT_PATH exists it is treated as a valid prefix of the file (e.g. a partially finished single curl download that has been stopped)."""
import os, subprocess, sys, shutil, time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

url, out = sys.argv[1], Path(sys.argv[2]); nseg = int(sys.argv[3]) if len(sys.argv) > 3 else 12; par = int(sys.argv[4]) if len(sys.argv) > 4 else 8
# TOTAL_BYTES: size given explicitly for presigned URLs that reject HEAD requests
if os.environ.get('TOTAL_BYTES'): total = int(os.environ['TOTAL_BYTES'])
else:
    head = subprocess.run(['curl', '-sI', '-L', url], capture_output=True, text=True).stdout; total = int([l for l in head.splitlines() if l.lower().startswith('content-length')][-1].split(':')[1])
base = out.stat().st_size if out.exists() else 0
assert base <= total; tmp = out.parent / (out.name + '.parts'); tmp.mkdir(exist_ok=True)
step = -(-(total - base) // nseg); segs = [(i, base + i * step, min(base + (i + 1) * step, total) - 1) for i in range(nseg) if base + i * step < total]


def fetch(seg):
    i, a, b = seg; part = tmp / f'part{i:03d}'; want = b - a + 1
    for attempt in range(10):
        have = part.stat().st_size if part.exists() else 0
        if have == want: return
        piece = tmp / f'part{i:03d}.piece'
        r = subprocess.run(['curl', '-sL', '-r', f'{a + have}-{b}', '-o', str(piece), url])
        if piece.exists():
            if r.returncode == 0:
                with open(part, 'ab') as f, open(piece, 'rb') as g: shutil.copyfileobj(g, f, 1 << 24)
            piece.unlink()
        time.sleep(1)
    raise SystemExit(f'segment {i} failed')


t0 = time.time()
with ThreadPoolExecutor(par) as ex: list(ex.map(fetch, segs))
with open(out, 'ab') as f:
    for i, a, b in segs:
        with open(tmp / f'part{i:03d}', 'rb') as p: shutil.copyfileobj(p, f, 1 << 24)
assert out.stat().st_size == total, (out.stat().st_size, total)
shutil.rmtree(tmp); print(f'done {out.name} {total} bytes in {time.time() - t0:.0f}s')
