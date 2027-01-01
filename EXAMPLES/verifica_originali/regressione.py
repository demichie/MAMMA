"""Esegue gli esempi in cartelle temporanee, senza modificare gli input."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import os
import shutil
import subprocess
import sys
import tempfile

from verifica import analyze
from momenti.controlli import check

examples = Path(__file__).resolve().parents[1]
exe = Path(os.environ.get('MAMMA', examples.parent / 'bin/MAMMA')).resolve()
cases = {
    'SHV': 'SHV_Degruyter_2012',
    'MSH': 'MSH_Degruyter_2012',
    'MoM': 'Method_Of_Moments',
    **{k: f'Rhyolites_Geometries/{k}' for k in ('Cylindrical', 'NC1', 'NC2')},
    **{k: f'PARICUTIN/serie_21/{k}' for k in ('ST_9', 'ST_10', 'ST_11')},
}


def run(name):
    src = examples / cases[name]
    with tempfile.TemporaryDirectory(prefix='mamma-') as tmp:
        d = Path(tmp) / name
        d.mkdir()
        for pattern in ('*.inp', 'Data*.txt'):
            for path in src.glob(pattern):
                shutil.copyfile(path, d / path.name)
        log = d / 'run.log'
        with log.open('w') as stream:
            result = subprocess.run([exe], cwd=d, stdin=subprocess.DEVNULL,
                                    stdout=stream, stderr=subprocess.STDOUT, timeout=1400)
        if result.returncode or 'Saved outlet' not in log.read_text():
            raise RuntimeError(name + '\n' + log.read_text()[-1500:])
        output = log.read_text()
        expected = 'Solver: shooting' if name == 'MoM' else 'Solver: global BDF2'
        if expected not in output:
            raise RuntimeError(f'{name} expected {expected}\n{output[-1500:]}')
        if name not in ('MoM', 'SHV'):
            layer = 'local refinement' if name.startswith('ST_') else 'asymptotic'
            if 'Fragmentation: ' + layer not in output:
                raise RuntimeError(f'{name} expected {layer}\n{output[-1500:]}')
        row = check(d.parent) if name == 'MoM' else analyze(d)
        if not row or row[2] != 'OK':
            raise RuntimeError((name, row))


if __name__ == '__main__':
    if not __debug__:
        sys.exit('Eseguire Python senza -O per abilitare i controlli')
    with ThreadPoolExecutor(4) as pool:
        list(pool.map(run, sys.argv[1:] or cases))
