"""Download the public data. Files that are already complete are skipped.

python get_data.py small    Swarm A, 31 March to 2 June 2024, for the small test
python get_data.py full     Swarm A and B, 2014 to 2026, and NOAA's daily reports (about 4.1 GB)
"""
import json, os, subprocess, sys, zipfile
from concurrent.futures import ThreadPoolExecutor
from urllib.parse import quote

ESA = 'https://swarm-diss.eo.esa.int/'
FOLDER = 'swarm/Level2daily/Latest_baselines/POD/RD/Sat_'
GFZ = 'https://kp.gfz.de/app/files/Kp_ap_Ap_SN_F107_since_1932.txt'
NOAA = 'ftp://ftp.swpc.noaa.gov/pub/warehouse'


def curl(url, out=None, limit=60):
    # servers sometimes stall, so give up on a slow connection and start again
    cmd = ['curl', '-sS', '-f', '--connect-timeout', '15', '--speed-limit', '2000', '--speed-time', '15', '-m', str(limit)]
    for _ in range(6):
        r = subprocess.run(cmd + (['-o', out] if out else []) + [url], capture_output=True)
        if r.returncode == 0: return r.stdout
    raise RuntimeError(f'{url}: {r.stderr.decode().strip()}')


def orbit_list(sat):
    """One file per day, the newest version of each."""
    for _ in range(5):
        try: files = json.loads(curl(f'{ESA}?do=list&pos=0&maxfiles=9000&file={quote(FOLDER + sat, safe="")}', limit=100))['results']; break
        except ValueError: continue            # the list was cut off
    days = {}
    for f in files:
        if f['name'].endswith('.ZIP'):
            day = f['name'].split('_')[-2][:8]
            if day not in days or f['name'][-8:] > days[day]['name'][-8:]: days[day] = f
    return days


def orbit(f):
    out = f"data/orbits/{f['name']}"
    if os.path.exists(out) and os.path.getsize(out) == f['size']: return
    curl(f"{ESA}?do=download&file={quote(f['path'], safe='')}", out)
    if os.path.getsize(out) != f['size'] or zipfile.ZipFile(out).testzip(): os.remove(out); return f['name']


def forecasts():
    """NOAA's daily reports: one archive per year, single files for 2026."""
    for y in range(2013, 2026):
        out = f'data/forecasts/{y}_RSGA.tar.gz'
        if not os.path.exists(out): curl(f'{NOAA}/{y}/{y}_RSGA.tar.gz', out)
    new = 'data/forecasts/2026'; os.makedirs(new, exist_ok=True)
    size = {l.split()[-1]: int(l.split()[4]) for l in curl(f'{NOAA}/2026/RSGA/').decode().splitlines() if l.endswith('RSGA.txt')}
    left = lambda: [n for n, s in size.items() if not os.path.exists(f'{new}/{n}') or os.path.getsize(f'{new}/{n}') != s]
    for _ in range(6):                         # many files over one connection, a new one each is far slower
        n = left()
        for i in range(0, len(n), 60):
            subprocess.run(['curl', '-s', '--connect-timeout', '15', '--speed-limit', '100', '--speed-time', '20', '-m', '300', '-Q', 'TYPE I', '--remote-name-all', '--output-dir', new] + [f'{NOAA}/2026/RSGA/{x}' for x in n[i:i+60]])
    return left()


if __name__ == '__main__':
    full = {'small': False, 'full': True}[sys.argv[1]]
    for d in ('orbits', 'indices', 'forecasts'): os.makedirs(f'data/{d}', exist_ok=True)
    if not os.path.exists('data/indices/' + GFZ.split('/')[-1]): curl(GFZ, 'data/indices/' + GFZ.split('/')[-1])
    want = [f for s in ('AB' if full else 'A') for d, f in sorted(orbit_list(s).items()) if full or '20240331' <= d <= '20240602']
    print(len(want), 'orbit files, %.2f GB' % (sum(f['size'] for f in want) / 1e9))
    with ThreadPoolExecutor(5) as p:
        reports = p.submit(forecasts) if full else None
        failed = [n for n in p.map(orbit, want) if n] + (reports.result() if full else [])
    print('failed:', failed or 'none')
