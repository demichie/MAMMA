"""Verifica sui dati salvati, inclusi i residui ricalcolati dopo lo shooting."""
from pathlib import Path
import math
import csv
import re


def analyze(d):
    inp = (d/'conduit_solver.inp').read_text()

    def par(k, default='0'):
        m = re.search(r'\b'+k+r'\s*=\s*([^,]+),', inp)
        return float(m[1] if m else default)

    def get(txt, k): return float(next(l.split()[-1] for l in txt.splitlines() if k in l))
    log = (d/'run.log').read_text()
    if 'Time taken' not in log:
        return
    n = int(par('N_CRY'))
    ng = int(par('N_GAS'))
    nm = int(par('N_MOM'))
    nv = 6+2*ng+(2*n*nm+int(par('N_COMPONENTS')) if nm else n)
    width = nv+7+2*ng+2*n
    out = (d/'MAMMA.out').read_text()
    ex = next(d.glob('*_exit.std')).read_text()
    dk = list(map(float, (d/'dakota.out').read_text().split()))
    v = list(map(float, next(d.glob('*_p.std')).read_text().split()))
    assert len(v) % width == 0 and all(map(math.isfinite, v)), d
    a = [v[i:i+width] for i in range(0, len(v), width)]
    x = a[-1]
    def gas(x): return sum(x[6+ng:6+2*ng])

    def flow(x):
        m1 = (1-gas(x))*x[nv+1]
        m2 = sum(x[6+ng+i]*x[nv+2+i] for i in range(ng))
        f = m1*x[3]+m2*x[4]
        return f*math.pi*x[-1]**2, f/(m1+m2)
    q = [flow(r)[0] for r in a]
    err = max(abs(y/q[0]-1) for y in q)
    u = flow(x)[1]
    eps = par('EPS_CONV')
    br, dp, dm = map(float, next(l for l in log.splitlines()
                     if 'Outlet residuals' in l).split()[-3:])
    mach = get(out, 'Mach number')
    p = min(x[1], x[2])
    rp = p/par('P_OUT')-1
    def ok(x, y): return math.isclose(x, y, rel_tol=1e-9, abs_tol=1e-12)
    bad = []
    if not (a[0][0] == par('Z0') and x[0] == par('ZN') and all(b[0] > r[0] for r, b in zip(a, a[1:]))):
        bad.append('quota')
    if not (br <= eps and ((abs(rp) <= eps and mach <= 1.001) or (abs(mach-1) <= .001 and rp >= 0))):
        bad.append('sbocco')
    if abs(dp-rp) > 1e-8 or abs(mach-1-dm) > 1e-8:
        bad.append('ripetizione')
    if err >= 1e-8:
        bad.append('massa')
    for txt, fields in [(out, {'Total Gas volume fraction': gas(x), 'Mass flow rate': q[-1], 'Exit mixture velocity': u, 'Exit Temperature': x[5]}), (ex, {'Gas volume fraction': gas(x), 'Mass_flow_rate': q[-1]})]:
        fields.update({'Pressure 1': x[1], 'Pressure 2': x[2], 'Crystals volume fraction': sum(
            x[-n-1:-1]), 'Liquid/particles velocity': x[3], 'Gas velocity': x[4], 'Mach number': mach})
        for k, y in fields.items():
            if not ok(get(txt, k), y):
                bad.append(k)
    if len(dk) != 10 or not all(ok(v, y) for v, y in zip(dk, [gas(x), *x[1:6], mach, u, q[-1], get(out, 'Fragmentation')])):
        bad.append('dakota')
    frag = next((x for x in a if gas(x) >= par('FRAG_THR')-1.e-12),
                None) if 'EXPLOSIVE_FLAG=T' in inp else None
    if frag and gas(frag)-par('FRAG_THR') > 1.01e-9:
        bad.append('soglia')
    h = max(b[0]-r[0] for r, b in zip(a, a[1:]))
    print(str(d), len(a), round(p, 4), round(u, 5), round(
        mach, 7), round(q[-1], 4), '%.2g' % err, bad)
    return [d.name, d.parent.name, '+'.join(bad) or 'OK', len(a), h, par('U1_IN'), a[0][3], x[1], x[2], mach, u, q[0], q[-1], err, par('ZN')-frag[0] if frag else '', br, dp, rp, eps]


if __name__ == '__main__':
    base = Path(__file__).resolve().parent
    with open(base/'verifica.csv', 'w', newline='') as f:
        w = csv.writer(f)
        w.writerow('caso prova anomalie punti dz_max_m stima_iniziale_m_s u_in_m_s p1_Pa p2_Pa Mach u_mix_m_s Qin_kg_s Qout_kg_s errore_Q_max_rel profondita_frag_m intervallo_rel residuo_P_shooting residuo_P_salvato eps_conv'.split())
        for log in sorted(base.glob('*/*/run.log')):
            row = analyze(log.parent)
            if row:
                w.writerow(row)
