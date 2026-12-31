"""Esegue le varianti di Method_Of_Moments in cartelle separate."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import os
import re
import subprocess
import sys

base = Path(__file__).resolve().parent
repo = base.parents[2]
exe = Path(os.environ.get('MAMMA', repo / 'bin/MAMMA')).resolve()
inputs = repo / 'EXAMPLES/Method_Of_Moments'
variants = {
    'standard': {},
    'fine_2m5': {'DZ_LIMIT': '2.5'},
    'stima_2p1': {'U1_IN': '2.1'},
    'due_momenti': {'N_MOM': '2'},
}


def run(name):
    overrides = variants[name]
    d = base / name / 'MoM'
    d.mkdir(parents=True, exist_ok=True)
    for p in inputs.glob('*.inp'):
        data = p.read_bytes()
        if p.name == 'conduit_solver.inp':
            for key, value in overrides.items():
                entry = f'{key}={value},'.encode()
                data, count = re.subn(rb'\b' + key.encode() + rb'\s*=[^,]*,', entry, data)
                if key == 'DZ_LIMIT' and not count:
                    group = b'&STEADY_BOUNDARY_CONDITIONS'
                    assert group in data
                    data = data.replace(group, group + b'\n ' + entry)
                else:
                    assert count == 1, key
        (d / p.name).write_bytes(data)
    with (d / 'run.log').open('w') as log:
        proc = subprocess.run([exe], cwd=d, stdin=subprocess.DEVNULL,
                              stdout=log, stderr=subprocess.STDOUT, timeout=1400,
                              env=dict(os.environ, GFORTRAN_UNBUFFERED_ALL='1'))
    log = (d / 'run.log').read_text()
    print(name, proc.returncode, log.splitlines()[-1:], flush=True)
    return proc.returncode == 0 and 'Time taken' in log and 'Saved outlet' in log


if __name__ == '__main__':
    with ThreadPoolExecutor(4) as pool:
        results = list(pool.map(run, sys.argv[1:] or variants))
    if not all(results):
        sys.exit(1)
