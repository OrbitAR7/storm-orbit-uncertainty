"""NOAA's daily report (issued 22:00 UTC): predicted planetary Ap and F10.7 for the next three days."""
import glob, re, tarfile, numpy as np

MONTHS = 'Jan Feb Mar Apr May Jun Jul Aug Sep Oct Nov Dec'.split()


def mjd(year, month, day):
    return int((np.datetime64(f'{year:04d}-{month:02d}-{day:02d}') - np.datetime64('1858-11-17')).astype(int))


def read_report(text):
    """(issue day, [Ap day 1..3], [F10.7 day 1..3]). None if it was issued late, has gaps or is clearly mistyped."""
    head = re.search(r':Issued:\s*(\d{4})\s+(\w{3})\w*\s+(\d{1,2})\s+(\d{4})', text)
    if not head: return None
    day = mjd(int(head[1]), MONTHS.index(head[2].title()) + 1, int(head[3]))
    a = re.search(r'Predicted\s+Afr/Ap\s+(\d{1,2})\s+\w{3}\s*-\s*\d{1,2}\s+\w{3}\s+(\d+)/(\d+)\s*-\s*(\d+)/(\d+)\s*-\s*(\d+)/(\d+)', text)
    f = re.search(r'Predicted\s+(\d{1,2})\s+\w{3}\s*-\s*\d{1,2}\s+\w{3}\s+(\d+)/(\d+)/(\d+)', text)
    if not a or not f: return None
    first = (np.datetime64('1858-11-17') + np.timedelta64(day + 1, 'D')).astype(object).day
    if int(a[1]) != first or int(f[1]) != first: return None      # the forecast must start on the day after the issue
    ap, flux = [int(a[i]) for i in (3, 5, 7)], [int(f[i]) for i in (2, 3, 4)]
    if min(flux) < 60 or ap == flux: return None                  # one table typed into the other
    return day, ap, flux


def read_all(folder='data/forecasts'):
    """Arrays: issue day (MJD), predicted Ap (n, 3), predicted F10.7 (n, 3), and the names of unreadable reports."""
    out, bad = {}, []
    texts = []
    for p in sorted(glob.glob(f'{folder}/*_RSGA.tar.gz')):
        with tarfile.open(p) as t: texts += [(m.name, t.extractfile(m).read().decode('latin1')) for m in t.getmembers() if m.isfile()]
    for p in sorted(glob.glob(f'{folder}/2026/*.txt')): texts.append((p, open(p, encoding='latin1').read()))
    for name, text in texts:
        r = read_report(text)
        if r is None: bad.append(name)
        else: out[r[0]] = r[1:]
    days = np.array(sorted(out)); return days, np.array([out[d][0] for d in days], float), np.array([out[d][1] for d in days], float), bad


class Forecasts:
    """What NOAA's latest usable report said before a given day began."""
    def __init__(self, folder='data/forecasts'): self.day, self.ap, self.flux, self.bad = read_all(folder)
    def at(self, start):
        """Predicted Ap and F10.7 for the days start, start+1, start+2, and the age of the report in days."""
        i = np.searchsorted(self.day, start) - 1; age = int(start - 1 - self.day[i]); j = np.minimum(np.arange(3) + age, 2)
        return self.ap[i][j], self.flux[i][j], age
