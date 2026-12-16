"""Clip viewer: browse the loom-evoked freezes of CS flies as videos, cut on
demand from the original videos on the lab computer, with the focal fly's
pixel change and nearest-fly distance under them. Nothing is stored on disk
except your labels (annotations.csv next to the index).

Each clip runs from PRE_S before to POST_S after the onset of the loom that
evoked the freeze. It is cut when you open it: one ffmpeg call on the lab
computer (over one shared ssh connection), the whole frame in grey, kept in
memory (LRU) and served to the browser, which does the cropping, follows the
fly and draws the overlays. The traces come from dataset_resolved, read here.

    python3 server.py                  # then open http://localhost:8765
    python3 server.py --index other_clips.csv --port 8766 --contact 70

The index is clips.csv written by clips_freeze_break.m (WRITE_CLIPS = false):
one row per freeze with its rows (MATLAB, 1-based), its event frame in the
video and the video path. Loom onsets are the starts of the looming_bout runs
of dataset_resolved (loom k = run k), as in load_flies_new. jump_start (the fly
jumped in the bout right before the freeze) comes from the bouts table through
clips.csv; the jump frames drawn on the clip are the `jumps` column of
dataset_resolved, which jump_start is computed from.
Standard library only; needs ssh key access to the lab computer, ffmpeg there
and locally.
"""
import argparse
import csv
import json
import os
import subprocess
import tempfile
import threading
import time
from collections import OrderedDict
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from urllib.parse import parse_qs, urlparse

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[3]
DEFAULT_INDEX = REPO / 'figures/collision_analysis/video_analysis/CS/freeze_break_clips_contact70/clips.csv'
DEFAULT_RESOLVED = '/Users/marcocolnaghi/experimental_data/004--social_ddm/dataset_resolved'

FPS = 60
MM_PER_PX = 0.06          # CS videos
DIST_TO_MM = 3 / 50       # dist_min is mm x 50/3 (= CS video pixels)
PRE_S, POST_S = 1, 12     # clip window around the loom onset
PC_SMOOTH = 6             # pixel-change window centre: mean of the last 6 valid centroids

ap = argparse.ArgumentParser()
ap.add_argument('--index', default=str(DEFAULT_INDEX))
ap.add_argument('--resolved', default=DEFAULT_RESOLVED, help='dataset_resolved folder')
ap.add_argument('--contact', type=float, default=70, help='contact threshold, dist_min units')
ap.add_argument('--host', default='100.108.236.33')
ap.add_argument('--port', type=int, default=8765)
ap.add_argument('--ffmpeg', default='/opt/homebrew/bin/ffmpeg', help='local ffmpeg')
ap.add_argument('--cache', type=int, default=80, help='clips kept in memory (~1.5 MB each)')
args = ap.parse_args()

INDEX = Path(args.index)
NOTES = INDEX.with_name('annotations.csv')
SSH = ['ssh', '-o', 'BatchMode=yes', '-o', 'ConnectTimeout=20', '-o', 'ServerAliveInterval=15',
       '-o', 'ServerAliveCountMax=4', '-o', 'ControlMaster=auto', '-o', 'ControlPath=/tmp/cm_viewer_%C',
       '-o', 'ControlPersist=600', args.host]

# --- index ---
INT = ['fly', 'nloom', 'onset_row', 'end_row', 'frames_observed', 'frames_full', 'jump_start',
       'event_frame_video']
with open(INDEX, newline='') as fh:
    CLIPS = list(csv.DictReader(fh))
for i, c in enumerate(CLIPS):
    c['id'] = i
    for k in INT:
        c[k] = int(float(c[k]))
    c['dist_min'] = float(c['dist_min']) if c['dist_min'] not in ('', 'NaN') else None
    c['frame0'] = c['event_frame_video'] - (c['end_row'] - 1)   # video frame of 0-based row 0
PUBLIC = [{k: c[k] for k in ('id', 'fly', 'loom', 'nloom', 'outcome', 'onset_row', 'end_row',
                             'frames_observed', 'frames_full', 'jump_start', 'dist_min', 'video_id')} for c in CLIPS]


# --- dataset_resolved, per fly ---
fly_cache = OrderedDict()
fly_lock = threading.Lock()


def nan_or(v):
    try:
        f = float(v)
    except ValueError:
        return None
    return None if f != f else f


def load_fly(fly):
    """Columns of <...>.fly<N>.csv needed here, and the loom onsets/offsets
    (0-based rows of the looming_bout runs)."""
    with fly_lock:
        if fly in fly_cache:
            fly_cache.move_to_end(fly)
            return fly_cache[fly]
    files = list(Path(args.resolved).glob(f'*.fly{fly}.csv'))
    if len(files) != 1:
        raise RuntimeError(f'{len(files)} dataset_resolved files for fly {fly}')
    x, y, pc, dist, loom, jumps = [], [], [], [], [], []
    with open(files[0], newline='') as fh:
        for r in csv.DictReader(fh):
            x.append(nan_or(r['fly_x_mm']))
            y.append(nan_or(r['fly_y_mm']))
            pc.append(nan_or(r['pixelchange']))
            dist.append(nan_or(r['dist_min']))
            loom.append(r['looming_bout'] not in ('0', '', 'NaN'))
            if r['jumps'] not in ('0', '', 'NaN'):
                jumps.append(len(loom) - 1)
    on = [i for i in range(len(loom)) if loom[i] and (i == 0 or not loom[i - 1])]
    off = [i + 1 for i in range(len(loom)) if loom[i] and (i == len(loom) - 1 or not loom[i + 1])]
    d = {'x': x, 'y': y, 'pc': pc, 'dist': dist, 'loom_on': on, 'loom_off': off, 'jumps': jumps, 'n': len(loom)}
    with fly_lock:
        fly_cache[fly] = d
        while len(fly_cache) > 30:
            fly_cache.popitem(last=False)
    return d


def window(c):
    """0-based rows [r0, r1) of the clip, and the fly data."""
    d = load_fly(c['fly'])
    if len(d['loom_on']) < c['nloom']:
        raise RuntimeError(f"fly {c['fly']}: {len(d['loom_on'])} looms in looming_bout, need loom {c['nloom']}")
    lo = d['loom_on'][c['nloom'] - 1]
    r0 = max(0, lo - round(PRE_S * FPS), -c['frame0'])
    r1 = min(d['n'], lo + round(POST_S * FPS))
    return r0, r1, lo, d


def pc_centres(d, r0, r1):
    """Centre of the pixel-change window at each row of [r0, r1): the mean of
    the last PC_SMOOTH valid centroids, the current one included (Mirjam's
    Bonsai workflow, as in snapshots_freeze_break.m), in pixels."""
    last, out = [], []
    for r in range(max(0, r0 - 600), r1):
        if d['x'][r] is not None and d['y'][r] is not None:
            last = (last + [(d['x'][r], d['y'][r])])[-PC_SMOOTH:]
        if r >= r0:
            out.append([round(sum(p[i] for p in last) / len(last) / MM_PER_PX, 2) for i in (0, 1)]
                       if last else None)
    return out


def trace(c):
    r0, r1, lo, d = window(c)
    k = c['nloom'] - 1
    before = [j for j in d['jumps'] if j < c['onset_row'] - 1]
    px = lambda v: None if v is None else round(v / MM_PER_PX, 2)   # noqa: E731
    mm = lambda v: None if v is None else round(v * DIST_TO_MM, 3)  # noqa: E731
    return {
        'n': r1 - r0, 'row0': r0, 'fps': FPS, 'mm_per_px': MM_PER_PX,
        'contact_px': args.contact, 'contact_mm': args.contact * DIST_TO_MM,
        # events, as 0-based frames of the clip
        'loom_on': lo - r0, 'loom_off': d['loom_off'][k] - r0,
        'freeze_on': c['onset_row'] - 1 - r0, 'event': c['end_row'] - 1 - r0,
        'jumps': [j - r0 for j in d['jumps'] if r0 <= j < r1],
        # the last jump before the freeze, negative when it is before the clip
        'jump_last': before[-1] - r0 if c['jump_start'] and before else None,
        'x': [px(v) for v in d['x'][r0:r1]], 'y': [px(v) for v in d['y'][r0:r1]],
        'pc': d['pc'][r0:r1], 'dist_mm': [mm(v) for v in d['dist'][r0:r1]],
        'pc_centre': pc_centres(d, r0, r1),
    }


def note_key(c):
    return f"{c['fly']}_{c['onset_row']}"


# --- labels: one row per freeze (fly, onset_row), kept across index rebuilds ---
notes_lock = threading.Lock()


def load_notes():
    if not NOTES.exists():
        return {}
    with open(NOTES, newline='') as fh:
        return {f"{r['fly']}_{r['onset_row']}": r for r in csv.DictReader(fh)}


def save_note(clip, label, note):
    with notes_lock:
        rows = load_notes()
        key = note_key(clip)
        if not label and not note:
            rows.pop(key, None)
        else:
            rows[key] = {'fly': clip['fly'], 'nloom': clip['nloom'], 'onset_row': clip['onset_row'],
                         'outcome': clip['outcome'], 'label': label, 'note': note,
                         'modified': time.strftime('%Y-%m-%d %H:%M:%S')}
        tmp = NOTES.with_suffix('.tmp')
        with open(tmp, 'w', newline='') as fh:
            w = csv.DictWriter(fh, fieldnames=['fly', 'nloom', 'onset_row', 'outcome', 'label', 'note', 'modified'])
            w.writeheader()
            for r in sorted(rows.values(), key=lambda r: (int(r['fly']), int(r['onset_row']))):
                w.writerow(r)
        os.replace(tmp, NOTES)


def notes_by_id():
    rows = load_notes()
    out = {}
    for c in CLIPS:
        r = rows.get(note_key(c))
        if r:
            out[c['id']] = {'label': r['label'], 'note': r['note']}
    return out


# --- clips ---
cache = OrderedDict()
cache_lock = threading.Lock()
key_locks = {}


def make_clip(c, crf):
    """mp4 bytes of the whole frame, in grey, over the clip window."""
    r0, r1, _, _ = window(c)
    start, n = c['frame0'] + r0, r1 - r0
    remote = (f'ffmpeg -v error -ss {start / FPS:.6f} -i "{c["video_path"]}" -frames:v {n} -vf format=gray -an '
              f'-c:v libx264 -preset veryfast -crf {crf} -pix_fmt yuv420p -r {FPS} '
              f'-f mp4 -movflags frag_keyframe+empty_moov -')
    with tempfile.TemporaryDirectory() as td:
        frag, out = Path(td, 'frag.mp4'), Path(td, 'out.mp4')
        for attempt in range(2):
            with open(frag, 'wb') as fh:
                p = subprocess.run(SSH + [remote], stdout=fh, stderr=subprocess.PIPE, timeout=180)
            if p.returncode == 0 and frag.stat().st_size > 0:
                break
            time.sleep(2)
        else:
            raise RuntimeError(p.stderr.decode(errors='replace').strip() or 'ssh/ffmpeg failed')
        # index in front, so browsers can seek
        subprocess.run([args.ffmpeg, '-v', 'error', '-y', '-i', str(frag), '-c', 'copy',
                        '-movflags', '+faststart', str(out)], check=True, timeout=60)
        return out.read_bytes()


def get_clip(cid, crf):
    key = (cid, crf)
    with cache_lock:
        if key in cache:
            cache.move_to_end(key)
            return cache[key]
        lock = key_locks.setdefault(key, threading.Lock())
    with lock:                      # one fetch per clip, even if asked twice at once
        with cache_lock:
            if key in cache:
                return cache[key]
        t = time.time()
        data = make_clip(CLIPS[cid], crf)
        print(f"clip {cid} (fly {CLIPS[cid]['fly']} loom {CLIPS[cid]['nloom']}): "
              f"{len(data) / 1e6:.1f} MB in {time.time() - t:.1f} s", flush=True)
        with cache_lock:
            cache[key] = data
            while len(cache) > args.cache:
                cache.popitem(last=False)
            key_locks.pop(key, None)
        return data


class Handler(BaseHTTPRequestHandler):
    def log_message(self, *a):
        pass

    def send(self, code, body, ctype, extra=None):
        self.send_response(code)
        self.send_header('Content-Type', ctype)
        self.send_header('Content-Length', str(len(body)))
        self.send_header('Cache-Control', 'no-store')
        for k, v in (extra or {}).items():
            self.send_header(k, v)
        self.end_headers()
        if self.command != 'HEAD':
            self.wfile.write(body)

    def json(self, obj, code=200):
        self.send(code, json.dumps(obj).encode(), 'application/json')

    def do_HEAD(self):
        self.do_GET()

    def do_GET(self):
        u = urlparse(self.path)
        q = {k: v[0] for k, v in parse_qs(u.query).items()}
        try:
            if u.path in ('/', '/index.html'):
                self.send(200, (HERE / 'index.html').read_bytes(), 'text/html; charset=utf-8')
            elif u.path == '/api/clips':
                self.json({'clips': PUBLIC, 'notes': notes_by_id(), 'index': str(INDEX),
                           'annotations': str(NOTES), 'fps': FPS, 'pre_s': PRE_S, 'post_s': POST_S})
            elif u.path.startswith('/api/trace/'):
                self.json(trace(CLIPS[int(u.path.split('/')[3])]))
            elif u.path.startswith('/clip/'):
                cid = int(u.path.split('/')[2].split('.')[0])
                self.serve_bytes(get_clip(cid, int(q.get('crf', 23))))
            else:
                self.send(404, b'not found', 'text/plain')
        except (BrokenPipeError, ConnectionResetError):
            pass
        except Exception as e:  # noqa: BLE001
            print('error:', self.path, e, flush=True)
            try:
                self.send(500, str(e).encode(), 'text/plain')
            except (BrokenPipeError, ConnectionResetError):
                pass

    def serve_bytes(self, data):
        """With byte ranges: Safari will not play a video without them."""
        rng = self.headers.get('Range')
        extra = {'Accept-Ranges': 'bytes'}
        if rng and rng.startswith('bytes='):
            first, last = rng[6:].split(',')[0].split('-', 1)
            total = len(data)
            if first == '':                                 # last N bytes
                a, b = max(0, total - int(last)), total - 1
            else:
                a, b = int(first), min(int(last) if last else total - 1, total - 1)
            extra['Content-Range'] = f'bytes {a}-{b}/{total}'
            self.send(206, data[a:b + 1], 'video/mp4', extra)
        else:
            self.send(200, data, 'video/mp4', extra)

    def do_POST(self):
        u = urlparse(self.path)
        if u.path != '/api/note':
            return self.send(404, b'not found', 'text/plain')
        body = json.loads(self.rfile.read(int(self.headers.get('Content-Length', 0))) or b'{}')
        save_note(CLIPS[int(body['id'])], body.get('label', ''), body.get('note', ''))
        self.json({'ok': True})


if __name__ == '__main__':
    print(f'{len(CLIPS)} clips from {INDEX}')
    print(f'labels saved to {NOTES}')
    print(f'open http://localhost:{args.port}', flush=True)
    ThreadingHTTPServer(('127.0.0.1', args.port), Handler).serve_forever()
